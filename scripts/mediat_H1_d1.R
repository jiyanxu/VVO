# copied from code/ to cloud_r/, 2026.03.07

# mediat_d1_1229.R

# mediat_d1_1204.R


# forward direction

library(tidyverse)
library(mediation)
library(doParallel)
library(foreach)
library(ggplot2)
library(progressr)

# helper to pick x0/x1 for a continuous contrast
.choose_xvals <- function(x, method = c("sd", "iqr")) {
  method <- match.arg(method)
  x <- x[is.finite(x)]
  if (method == "sd") {
    x0 <- mean(x, na.rm = TRUE)
    x1 <- x0 + sd(x, na.rm = TRUE)
  } else {
    x0 <- as.numeric(quantile(x, 0.25, na.rm = TRUE))
    x1 <- as.numeric(quantile(x, 0.75, na.rm = TRUE))
  }
  list(x0 = x0, x1 = x1)
}

mediation_analysis <- function(
    data_df,
    list_df,
    my_sims = 1000,
    output_base = "../mediation_tmp",
    output_suffix = NULL,
    n_cores = max(1, detectCores() - 2),
    contrast_method = c("sd","iqr")  # NEW: choose contrast for continuous X
) {
  contrast_method <- match.arg(contrast_method)
  
  # Setup output directories
  timestamp <- format(Sys.time(), "%Y%m%d_%H%M%S")
  suffix <- if (!is.null(output_suffix)) output_suffix else timestamp
  output_dir <- file.path(output_base, paste0("mediation_", suffix))
  dir.create(file.path(output_dir, "mediation_fig"), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(output_dir, "sensitivity_fig"), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(output_dir, "mediation_tmp"), showWarnings = FALSE)
  dir.create(file.path(output_dir, "logs"), showWarnings = FALSE)
  
  message("Output will be saved in: ", output_dir)
  
  master_log <- file.path(output_dir, "master_log.txt")
  write(paste("Analysis started at:", Sys.time()), master_log)
  
  # Parallel
  cluster_xu <- makeCluster(n_cores)
  registerDoParallel(cluster_xu)
  clusterExport(cluster_xu, c("data_df", "list_df", ".choose_xvals", "output_dir",
                              "my_sims", "contrast_method"), envir = environment())
  clusterEvalQ(cluster_xu, {
    library(dplyr)
    library(mediation)
    library(ggplot2)
    library(foreach)
  })
  
  # Progress
  handlers(handler_progress(format = "[:bar] :percent (:eta remaining)", clear = FALSE))
  
  results <- NULL
  with_progress({
    p <- progressor(along = 1:nrow(list_df))
    
    results <- foreach(
      ncount = 1:nrow(list_df),
      .combine = bind_rows,
      .errorhandling = "pass",
      .packages = c("dplyr", "mediation", "ggplot2")
    ) %dopar% {
      
      # default row
      result_template <- tibble(
        Exposure = NA_character_,
        Mediator = NA_character_,
        Outcome = NA_character_,
        X0 = NA_real_, X1 = NA_real_,
        
        ACME_Estimate = NA_real_,
        ACME_Lower_CI = NA_real_,
        ACME_Upper_CI = NA_real_,
        ACME_P_Value = NA_real_,
        
        ADE_Estimate = NA_real_,
        ADE_Lower_CI = NA_real_,
        ADE_Upper_CI = NA_real_,
        ADE_P_Value = NA_real_,
        
        Total_Effect_Estimate = NA_real_,
        Total_Effect_Lower_CI = NA_real_,
        Total_Effect_Upper_CI = NA_real_,
        Total_Effect_P_Value = NA_real_,
        
        Proportion_Mediated = NA_real_,
        Prop_Mediated_Lower_CI = NA_real_,
        Prop_Mediated_Upper_CI = NA_real_,
        Prop_P_Value           = NA_real_,
        
        N_Samples = NA_integer_,
        Status = "Failed"
      )
      
      current_row <- list_df[ncount, ]
      current_exposure <- current_row$x_name   # column name in data_df's 'nutrient' (string like "dr1tchol")
      current_mediator <- current_row$mic_name
      current_outcome  <- current_row$biom_name
      
      safe_exposure <- gsub("[^[:alnum:]]", "_", current_exposure)
      safe_mediator <- gsub("[^[:alnum:]]", "_", current_mediator)
      safe_outcome  <- gsub("[^[:alnum:]]", "_", current_outcome)
      
      log_file <- file.path(output_dir, "logs", sprintf("task_%04d.log", ncount))
      cat(paste("Task", ncount, "started at:", Sys.time(), "\n"), file = log_file)
      
      # wrap the whole task
      out <- tryCatch({
        # slice the data for the current (genus, biomarker, nutrient)
        df_sub <- data_df %>%
          filter(mic_name == current_mediator,
                 biom_name == current_outcome,
                 x_name == current_exposure) %>%
          mutate(
            Female = as.factor(Female), 
            Diet   = as.factor(Diet)
          )
        
        # ---- complete-case mask WITHOUT using model.frame() ----
        required_vars <- c( "Female", "Age_year", "BMI", "Diet",
                            "x_value_z", "mic_value_log_z", "biom_value_log_z")
        
        df_cc <- df_sub %>%
          filter(if_all(all_of(required_vars), ~ is.finite(.))) %>%
          droplevels()
        
        # log diagnostics
        cat(sprintf("n_sub=%d; complete_cases=%d; dropped=%d\n",
                    nrow(df_sub), nrow(df_cc), nrow(df_sub) - nrow(df_cc)),
            file = log_file, append = TRUE)
        
        if (nrow(df_cc) < 20) {
          result_template$Mediator <- current_mediator
          result_template$Outcome <- current_outcome
          result_template$Exposure <- current_exposure
          result_template$N_Samples <- nrow(df_cc)
          result_template$Status <- "Insufficient complete cases"
          return(result_template)
        }
        
        # contrast on cleaned data
        xvals <- .choose_xvals(df_cc$x_value_z, method = contrast_method)
        
        # ---- mediator model: always additive (Path A) ----
        model_mediator <- lm(
          mic_value_log_z ~ x_value_z + Age_year + BMI   + Female, # + Diet
          data = df_cc
        )
        
        # ---- outcome model: additive for most biomarkers,
        #      interaction only when biom_name == "lab_Selen" (Path C) ----
        # if (identical(current_outcome, "lab_Selen")) {
        #   # Path C with interaction Nutr_PC2 * Diet
        #   model_outcome <- lm(
        #     biom_value_log_z ~ x_value_z * Diet + mic_value_log_z +
        #       Female + Age_year + BMI,
        #     data = df_cc
        #   )
        # } else {
          # default additive model
          model_outcome <- lm(
            biom_value_log_z ~ x_value_z + mic_value_log_z +
              Female + Age_year + BMI, # + Diet,
            data = df_cc
          )
        # }
        
        set.seed(123)
        med_test <- mediate(
          model.m = model_mediator,
          model.y = model_outcome,
          treat = "x_value_z",
          mediator = "mic_value_log_z",
          treat.value = xvals$x1,
          control.value = xvals$x0,
          boot = TRUE,
          sims = my_sims
        )
        
        
        summ <- summary(med_test)
        
        # (small fix: N_Samples should be complete cases)
        res <- result_template %>%
          mutate(
            Mediator = current_mediator,
            Outcome = current_outcome,
            Exposure = current_exposure,
            X0 = xvals$x0, X1 = xvals$x1,
            
            ACME_Estimate = summ$d0,
            ACME_Lower_CI = summ$d0.ci[1],
            ACME_Upper_CI = summ$d0.ci[2],
            ACME_P_Value  = summ$d0.p,
            
            ADE_Estimate  = summ$z0,
            ADE_Lower_CI  = summ$z0.ci[1],
            ADE_Upper_CI  = summ$z0.ci[2],
            ADE_P_Value   = summ$z0.p,
            
            Total_Effect_Estimate = summ$tau.coef,
            Total_Effect_Lower_CI = summ$tau.ci[1],
            Total_Effect_Upper_CI = summ$tau.ci[2],
            Total_Effect_P_Value  = summ$tau.p,
            
            Proportion_Mediated   = summ$n0,
            Prop_Mediated_Lower_CI = summ$n0.ci[1],
            Prop_Mediated_Upper_CI = summ$n0.ci[2],
            Prop_P_Value           = summ$n0.p,   # ← this is your prop_p
            
            N_Samples = nrow(df_cc),
            Status = "Success"
          )
        
        
        # plots (only if ACME significant)
        options(bitmapType = "cairo")
        
        if (!is.na(res$ACME_P_Value) && res$ACME_P_Value < 0.05) {
          plot_base <- paste0(safe_exposure, "_", safe_mediator, "_", safe_outcome)
          
          # mediation effect plot
          png(file.path(output_dir, "mediation_fig", paste0(plot_base, ".png")),
              width = 8, height = 6, units = "in", res = 300)
          try(plot(med_test), silent = TRUE)
          title(main = plot_base, cex.main = 1.2, font.main = 2)
          dev.off()
          
          # sensitivity plots
          sens_test <- try(medsens(med_test, rho.by = 0.1, effect.type = "indirect", sims = my_sims), silent = TRUE)
          if (!inherits(sens_test, "try-error")) {
            png(file.path(output_dir, "sensitivity_fig", paste0(plot_base, "_sens_rho_residual.png")),
                width = 8, height = 6, units = "in", res = 300)
            try(plot(sens_test, sens.par = "rho", r.type = "residual"), silent = TRUE)
            dev.off()
            
            png(file.path(output_dir, "sensitivity_fig", paste0(plot_base, "_sens_R2_total.png")),
                width = 8, height = 6, units = "in", res = 300)
            try(plot(sens_test, sens.par = "R2", r.type = "total"), silent = TRUE)
            dev.off()
          }
        }
        
        res
      }, error = function(e) {
        cat(paste("ERROR:", conditionMessage(e), "\n"), file = log_file, append = TRUE)
        result_template$Mediator <- current_mediator
        result_template$Outcome <- current_outcome
        result_template$Exposure <- current_exposure
        result_template$Status <- paste("Error:", conditionMessage(e))
        result_template
      })
      
      p(sprintf("Task %d/%d", ncount, nrow(list_df)))
      out
    }
  })
  
  stopCluster(cluster_xu)
  write(paste("Analysis completed at:", Sys.time()), master_log, append = TRUE)
  saveRDS(results, file = file.path(output_dir, "mediation_results.RDS"))
  message("Mediation and sensitivity analysis complete. Results saved to: ", output_dir)
  return(results)
}
