# mediation_utils.R


## 1. NIG -----------
library(tidyverse)
library(mediation)
library(doParallel)
library(foreach)

mediation_analysis <- function(
    data_df, list_df,
    direction = c("forward", "reverse"),
    mediator_extra_covars = NULL,
    outcome_extra_covars = NULL,
    analysis_label = "primary",
    my_sims = 1000, x0 = 0, x1 = 1,
    output_base = "revision_res/", output_suffix = NULL,
    n_cores = max(1, parallel::detectCores() - 2),
    run_sensitivity = TRUE, save_plots = FALSE) {
  
  direction <- match.arg(direction)
  
  timestamp <- format(Sys.time(), "%Y%m%d_%H%M%S")
  suffix <- if (is.null(output_suffix)) timestamp else output_suffix
  output_dir <- file.path(
    output_base,
    paste0("mediation_", direction, "_", analysis_label, "_", suffix)
  )
  
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(output_dir, "logs"), showWarnings = FALSE)
  
  if (save_plots) {
    dir.create(file.path(output_dir, "mediation_fig"), showWarnings = FALSE)
    dir.create(file.path(output_dir, "sensitivity_fig"), showWarnings = FALSE)
  }
  
  message("Direction: ", direction)
  message("Analysis: ", analysis_label)
  message("Output: ", output_dir)
  
  base_covars <- c("NIG1_z", "dr1tkcal", "Diet", "Female", "Age_year", "BMI")
  
  mediator_extra_text <- if (length(mediator_extra_covars) == 0) {
    "None"
  } else {
    paste(mediator_extra_covars, collapse = "; ")
  }
  
  outcome_extra_text <- if (length(outcome_extra_covars) == 0) {
    "None"
  } else {
    paste(outcome_extra_covars, collapse = "; ")
  }
  
  result_template <- tibble(
    Direction = NA_character_,
    Analysis_Model = NA_character_,
    biom_version = NA_character_,
    Exposure = NA_character_,
    Mediator = NA_character_,
    Outcome = NA_character_,
    Mediator_Extra_Covars = NA_character_,
    Outcome_Extra_Covars = NA_character_,
    X0 = NA_real_, X1 = NA_real_,
    Path_A_Estimate = NA_real_, Path_A_P_Value = NA_real_,
    Path_B_Estimate = NA_real_, Path_B_P_Value = NA_real_,
    Cprime_Estimate = NA_real_, Cprime_P_Value = NA_real_,
    ACME_Estimate = NA_real_, ACME_Lower_CI = NA_real_,
    ACME_Upper_CI = NA_real_, ACME_P_Value = NA_real_,
    ADE_Estimate = NA_real_, ADE_Lower_CI = NA_real_,
    ADE_Upper_CI = NA_real_, ADE_P_Value = NA_real_,
    Total_Effect_Estimate = NA_real_,
    Total_Effect_Lower_CI = NA_real_,
    Total_Effect_Upper_CI = NA_real_,
    Total_Effect_P_Value = NA_real_,
    Proportion_Mediated = NA_real_,
    Prop_Mediated_Lower_CI = NA_real_,
    Prop_Mediated_Upper_CI = NA_real_,
    Prop_P_Value = NA_real_,
    N_Samples = NA_integer_,
    Status = "Failed"
  )
  
  cl <- parallel::makeCluster(n_cores)
  doParallel::registerDoParallel(cl)
  on.exit(parallel::stopCluster(cl), add = TRUE)
  
  results <- foreach(
    i = seq_len(nrow(list_df)),
    .combine = bind_rows,
    .errorhandling = "pass",
    .packages = c("dplyr", "mediation")
  ) %dopar% {
    
    current <- list_df[i, ]
    version <- current$biom_version
    exposure <- current$x_name
    mic_target <- current$mic_name
    bio_target <- current$bio_name
    
    if (direction == "forward") {
      mediator_var <- "mic_value_z"
      outcome_var <- "biom_value_z"
      mediator_label <- mic_target
      outcome_label <- bio_target
    } else {
      mediator_var <- "biom_value_z"
      outcome_var <- "mic_value_z"
      mediator_label <- bio_target
      outcome_label <- mic_target
    }
    
    log_file <- file.path(
      output_dir, "logs",
      sprintf("task_%03d_%s_%s.log", i, direction, version)
    )
    
    out <- tryCatch({
      
      df_sub <- data_df %>%
        filter(
          biom_version == version,
          mic_name == mic_target,
          bio_name == bio_target,
          x_name == exposure
        )
      
      required_vars <- unique(c(
        "x_value_z", "mic_value_z", "biom_value_z",
        base_covars,
        mediator_extra_covars,
        outcome_extra_covars
      ))
      
      missing_vars <- setdiff(required_vars, names(df_sub))
      
      if (length(missing_vars) > 0) {
        stop(
          "Missing variables: ",
          paste(missing_vars, collapse = ", ")
        )
      }
      
      numeric_required <- required_vars[
        vapply(df_sub[required_vars], is.numeric, logical(1))
      ]
      
      df_cc <- df_sub %>%
        filter(if_all(all_of(required_vars), ~ !is.na(.x))) %>%
        filter(if_all(all_of(numeric_required), is.finite)) %>%
        mutate(Diet = droplevels(as.factor(Diet))) %>%
        droplevels()
      
      mediator_terms <- unique(c(
        "x_value_z",
        mediator_extra_covars,
        base_covars
      ))
      
      outcome_terms <- unique(c(
        "x_value_z",
        mediator_var,
        outcome_extra_covars,
        base_covars
      ))
      
      mediator_formula <- reformulate(
        mediator_terms,
        response = mediator_var
      )
      
      outcome_formula <- reformulate(
        outcome_terms,
        response = outcome_var
      )
      
      cat(
        sprintf(
          paste0(
            "rows=%d; complete=%d\n",
            "direction=%s\n",
            "mediator=%s\n",
            "outcome=%s\n",
            "mediator formula: %s\n",
            "outcome formula: %s\n"
          ),
          nrow(df_sub), nrow(df_cc),
          direction,
          mediator_label,
          outcome_label,
          paste(deparse(mediator_formula), collapse = ""),
          paste(deparse(outcome_formula), collapse = "")
        ),
        file = log_file
      )
      
      if (nrow(df_cc) < 20) {
        return(result_template %>% mutate(
          Direction = direction,
          Analysis_Model = analysis_label,
          biom_version = version,
          Exposure = exposure,
          Mediator = mediator_label,
          Outcome = outcome_label,
          Mediator_Extra_Covars = mediator_extra_text,
          Outcome_Extra_Covars = outcome_extra_text,
          X0 = x0, X1 = x1,
          N_Samples = nrow(df_cc),
          Status = "Insufficient complete cases"
        ))
      }
      
      if (
        sd(df_cc$x_value_z) == 0 ||
        sd(df_cc[[mediator_var]]) == 0 ||
        sd(df_cc[[outcome_var]]) == 0
      ) {
        return(result_template %>% mutate(
          Direction = direction,
          Analysis_Model = analysis_label,
          biom_version = version,
          Exposure = exposure,
          Mediator = mediator_label,
          Outcome = outcome_label,
          Mediator_Extra_Covars = mediator_extra_text,
          Outcome_Extra_Covars = outcome_extra_text,
          X0 = x0, X1 = x1,
          N_Samples = nrow(df_cc),
          Status = "Zero variance"
        ))
      }
      
      # Mediator model: Path a
      model_mediator <- lm(
        mediator_formula,
        data = df_cc
      )
      
      # Outcome model: Path b + direct effect c'
      model_outcome <- lm(
        outcome_formula,
        data = df_cc
      )
      
      # Store explicit formulas in model calls for mediation bootstrap refitting
      model_mediator$call$formula <- mediator_formula
      model_outcome$call$formula <- outcome_formula
      
      set.seed(123)
      
      cat(
        "model_mediator call: ",
        paste(deparse(model_mediator$call$formula), collapse = ""),
        "\n",
        file = log_file,
        append = TRUE
      )
      
      cat(
        "model_outcome call: ",
        paste(deparse(model_outcome$call$formula), collapse = ""),
        "\n",
        file = log_file,
        append = TRUE
      )
      
      med_test <- mediate(
        model.m = model_mediator,
        model.y = model_outcome,
        treat = "x_value_z",
        mediator = mediator_var,
        control.value = x0,
        treat.value = x1,
        boot = TRUE,
        sims = my_sims
      )
      
      summ <- summary(med_test)
      
      coef_m <- summary(model_mediator)$coefficients
      coef_y <- summary(model_outcome)$coefficients
      
      res <- result_template %>% mutate(
        Direction = direction,
        Analysis_Model = analysis_label,
        biom_version = version,
        Exposure = exposure,
        Mediator = mediator_label,
        Outcome = outcome_label,
        Mediator_Extra_Covars = mediator_extra_text,
        Outcome_Extra_Covars = outcome_extra_text,
        X0 = x0, X1 = x1,
        
        Path_A_Estimate = coef_m["x_value_z", "Estimate"],
        Path_A_P_Value = coef_m["x_value_z", "Pr(>|t|)"],
        
        Path_B_Estimate = coef_y[mediator_var, "Estimate"],
        Path_B_P_Value = coef_y[mediator_var, "Pr(>|t|)"],
        
        Cprime_Estimate = coef_y["x_value_z", "Estimate"],
        Cprime_P_Value = coef_y["x_value_z", "Pr(>|t|)"],
        
        ACME_Estimate = summ$d.avg,
        ACME_Lower_CI = summ$d.avg.ci[1],
        ACME_Upper_CI = summ$d.avg.ci[2],
        ACME_P_Value = summ$d.avg.p,
        
        ADE_Estimate = summ$z.avg,
        ADE_Lower_CI = summ$z.avg.ci[1],
        ADE_Upper_CI = summ$z.avg.ci[2],
        ADE_P_Value = summ$z.avg.p,
        
        Total_Effect_Estimate = summ$tau.coef,
        Total_Effect_Lower_CI = summ$tau.ci[1],
        Total_Effect_Upper_CI = summ$tau.ci[2],
        Total_Effect_P_Value = summ$tau.p,
        
        Proportion_Mediated = summ$n.avg,
        Prop_Mediated_Lower_CI = summ$n.avg.ci[1],
        Prop_Mediated_Upper_CI = summ$n.avg.ci[2],
        Prop_P_Value = summ$n.avg.p,
        
        N_Samples = nrow(df_cc),
        Status = "Success"
      )
      
      if (
        run_sensitivity &&
        !is.na(res$ACME_P_Value) &&
        res$ACME_P_Value < 0.05
      ) {
        
        sens_test <- try(
          medsens(
            med_test,
            rho.by = 0.1,
            effect.type = "indirect",
            sims = my_sims
          ),
          silent = TRUE
        )
        
        if (save_plots && !inherits(sens_test, "try-error")) {
          
          plot_base <- paste(
            direction,
            analysis_label,
            version,
            mediator_label,
            outcome_label,
            sep = "_"
          )
          
          plot_base <- gsub(
            "[^[:alnum:]_]",
            "_",
            plot_base
          )
          
          png(
            file.path(
              output_dir,
              "mediation_fig",
              paste0(plot_base, ".png")
            ),
            width = 8, height = 6,
            units = "in", res = 300
          )
          
          plot(med_test)
          dev.off()
          
          png(
            file.path(
              output_dir,
              "sensitivity_fig",
              paste0(plot_base, "_rho.png")
            ),
            width = 8, height = 6,
            units = "in", res = 300
          )
          
          plot(
            sens_test,
            sens.par = "rho",
            r.type = "residual"
          )
          dev.off()
        }
      }
      
      res
      
    }, error = function(e) {
      
      cat(
        "ERROR: ",
        conditionMessage(e),
        "\n",
        file = log_file,
        append = TRUE
      )
      
      result_template %>% mutate(
        Direction = direction,
        Analysis_Model = analysis_label,
        biom_version = version,
        Exposure = exposure,
        Mediator = mediator_label,
        Outcome = outcome_label,
        Mediator_Extra_Covars = mediator_extra_text,
        Outcome_Extra_Covars = outcome_extra_text,
        X0 = x0, X1 = x1,
        Status = paste("Error:", conditionMessage(e))
      )
    })
    
    out
  }
  
  saveRDS(
    results,
    file.path(output_dir, "mediation_results.RDS")
  )
  
  write_csv(
    results,
    file.path(output_dir, "mediation_results.csv")
  )
  
  message("Completed: ", output_dir)
  
  list(
    results = results,
    output_dir = output_dir
  )
}
## end-----------

## 2. Categorical --------------
# mediation_categorical_utils.R
# Diet (three-level categorical exposure) -> genus CLR-z -> biomarker-z
# Compatible with existing mediat_data and mediat_list input structures.
# This is an exploratory alternative-exposure analysis, not a replacement for
# the primary NIG2 analysis. Requires: dplyr, tidyr, tibble, mediation, foreach,
# doParallel (for n_cores > 1), readr.

library(dplyr)
library(tidyr)
library(foreach)

mediation_analysis_categorical <- function(
    data_df, list_df,
    contrasts = tibble::tibble(control = c("omnivore", "omnivore"),
                               treatment = c("vegan", "vegetarian")),
    base_covars = c("dr1tkcal", "Female", "Age_year", "BMI"),
    mediator_extra_covars = NULL, outcome_extra_covars = NULL,
    analysis_label = "Diet_exposure", my_sims = 1000,
    output_base = "../mediation_tmp", output_suffix = NULL,
    n_cores = 1, seed = 123) {
  
  stopifnot(is.data.frame(data_df), is.data.frame(list_df),
            all(c("biom_version", "mic_name", "bio_name") %in% names(list_df)),
            all(c("control", "treatment") %in% names(contrasts)),
            length(seed) == 1, my_sims >= 10, n_cores >= 1)
  if (!all(contrasts$control == "omnivore")) {
    stop("This implementation uses omnivore as the regression reference: control must be 'omnivore'.")
  }
  if (!all(contrasts$treatment %in% c("vegan", "vegetarian"))) {
    stop("Treatment must be 'vegan' or 'vegetarian'.")
  }
  stopifnot(!anyDuplicated(contrasts), !anyNA(contrasts))
  if ("Diet" %in% c(base_covars, mediator_extra_covars, outcome_extra_covars)) {
    stop("Diet is the exposure and must not also be included as a covariate.")
  }
  if (any(c("x_value_z", "NIG2_z") %in% c(base_covars, mediator_extra_covars, outcome_extra_covars))) {
    stop("NIG2 must not be adjusted for in this alternative-exposure analysis.")
  }
  
  tasks <- list_df %>%
    dplyr::distinct(.data$biom_version, .data$mic_name, .data$bio_name) %>%
    tidyr::crossing(contrasts)
  
  suffix <- if (is.null(output_suffix)) format(Sys.time(), "%Y%m%d_%H%M%S") else output_suffix
  output_dir <- file.path(output_base, paste0("mediation_categorical_", analysis_label, "_", suffix))
  dir.create(file.path(output_dir, "logs"), recursive = TRUE, showWarnings = FALSE)
  
  if (n_cores > 1) {
    cl <- parallel::makeCluster(n_cores)
    doParallel::registerDoParallel(cl)
    on.exit({parallel::stopCluster(cl); foreach::registerDoSEQ()}, add = TRUE)
  } else {
    foreach::registerDoSEQ()
  }
  
  # results <- foreach::foreach(i = seq_len(nrow(tasks)), .combine = dplyr::bind_rows,
  #                             .packages = c("dplyr", "mediation", "tibble")) %dopar% {
  results <- foreach::foreach(
    i = seq_len(nrow(tasks)),
    .combine = dplyr::bind_rows,
    .packages = c("dplyr", "mediation", "tibble"),
    .export = c(
      "tasks", "data_df", "base_covars",
      "mediator_extra_covars", "outcome_extra_covars",
      "analysis_label", "my_sims", "seed"
    )
  ) %dopar% {
                                task <- tasks[i, ]
                                version <- task$biom_version
                                genus <- task$mic_name
                                biom <- task$bio_name
                                control <- task$control
                                treatment <- task$treatment
                                term <- paste0("Diet", treatment)
                                
                                row <- tibble::tibble(
                                  Analysis_Model = analysis_label, biom_version = version,
                                  Exposure = "Diet", Control_Group = control, Treatment_Group = treatment,
                                  Mediator = genus, Outcome = biom,
                                  Mediator_Extra_Covars = paste(mediator_extra_covars, collapse = "; "),
                                  Outcome_Extra_Covars = paste(outcome_extra_covars, collapse = "; "),
                                  N_Samples = NA_integer_, N_Control = NA_integer_, N_Treatment = NA_integer_,
                                  Path_A_Estimate = NA_real_, Path_A_P_Value = NA_real_,
                                  Path_B_Estimate = NA_real_, Path_B_P_Value = NA_real_,
                                  Cprime_Estimate = NA_real_, Cprime_P_Value = NA_real_,
                                  Path_C_Estimate = NA_real_, Path_C_P_Value = NA_real_,
                                  ACME_Estimate = NA_real_, ACME_Lower_CI = NA_real_,
                                  ACME_Upper_CI = NA_real_, ACME_P_Value = NA_real_,
                                  ADE_Estimate = NA_real_, ADE_Lower_CI = NA_real_,
                                  ADE_Upper_CI = NA_real_, ADE_P_Value = NA_real_,
                                  Total_Effect_Estimate = NA_real_, Total_Effect_Lower_CI = NA_real_,
                                  Total_Effect_Upper_CI = NA_real_, Total_Effect_P_Value = NA_real_,
                                  Status = "Failed"
                                )
                                
                                tryCatch({
                                  df_sub <- data_df %>%
                                    dplyr::filter(.data$biom_version == version, .data$mic_name == genus,
                                                  .data$bio_name == biom)
                                  
                                  required <- unique(c("Diet", "mic_value_z", "biom_value_z", base_covars,
                                                       mediator_extra_covars, outcome_extra_covars))
                                  missing <- setdiff(required, names(df_sub))
                                  if (length(missing) > 0) stop("Missing columns: ", paste(missing, collapse = ", "))
                                  
                                  df_cc <- df_sub %>%
                                    dplyr::mutate(Diet = factor(tolower(trimws(as.character(.data$Diet))),
                                                                levels = c("omnivore", "vegetarian", "vegan")))
                                  df_cc <- df_cc[stats::complete.cases(df_cc[, required, drop = FALSE]), , drop = FALSE]
                                  nums <- required[vapply(df_cc[required], is.numeric, logical(1))]
                                  if (length(nums)) {
                                    df_cc <- df_cc %>% dplyr::filter(dplyr::if_all(dplyr::all_of(nums), is.finite))
                                  }
                                  if ("sample_id" %in% names(df_cc) && anyDuplicated(df_cc$sample_id)) {
                                    stop("Duplicated sample_id for this genus–biomarker pair")
                                  }
                                  n_group <- table(df_cc$Diet)
                                  row$N_Samples <- nrow(df_cc)
                                  row$N_Control <- unname(as.integer(n_group[control]))
                                  row$N_Treatment <- unname(as.integer(n_group[treatment]))
                                  if (nrow(df_cc) < 20 || any(n_group < 5)) stop("Insufficient observations in one or more dietary groups")
                                  if (stats::sd(df_cc$mic_value_z) == 0 || stats::sd(df_cc$biom_value_z) == 0) {
                                    stop("Zero variance in mediator or outcome")
                                  }
                                  
                                  model_mediator <- stats::lm(stats::reformulate(c("Diet", base_covars,
                                                                                   mediator_extra_covars), response = "mic_value_z"), data = df_cc)
                                  model_outcome <- stats::lm(stats::reformulate(c("Diet", "mic_value_z", base_covars,
                                                                                  outcome_extra_covars), response = "biom_value_z"), data = df_cc)
                                  model_total <- stats::lm(stats::reformulate(c("Diet", base_covars,
                                                                                outcome_extra_covars), response = "biom_value_z"), data = df_cc)
                                  
                                  # Store resolved formulas for bootstrap refitting
                                  model_mediator$call[[2L]] <- stats::formula(model_mediator)
                                  model_outcome$call[[2L]] <- stats::formula(model_outcome)
                                  model_total$call[[2L]] <- stats::formula(model_total)
                                  
                                  set.seed(123)
                                  fit <- mediation::mediate(model.m = model_mediator, model.y = model_outcome,
                                                            treat = "Diet", mediator = "mic_value_z",
                                                            control.value = control, treat.value = treatment,
                                                            boot = TRUE, boot.ci.type = "perc", sims = my_sims)
                                  summ <- summary(fit)
                                  cm <- summary(model_mediator)$coefficients
                                  cy <- summary(model_outcome)$coefficients
                                  ct <- summary(model_total)$coefficients
                                  if (!all(c(term, "mic_value_z") %in% rownames(cy)) ||
                                      !term %in% rownames(cm) || !term %in% rownames(ct)) {
                                    stop("Missing or aliased coefficient for dietary contrast")
                                  }
                                  
                                  row$Path_A_Estimate <- cm[term, "Estimate"]
                                  row$Path_A_P_Value <- cm[term, "Pr(>|t|)"]
                                  row$Path_B_Estimate <- cy["mic_value_z", "Estimate"]
                                  row$Path_B_P_Value <- cy["mic_value_z", "Pr(>|t|)"]
                                  row$Cprime_Estimate <- cy[term, "Estimate"]
                                  row$Cprime_P_Value <- cy[term, "Pr(>|t|)"]
                                  row$Path_C_Estimate <- ct[term, "Estimate"]
                                  row$Path_C_P_Value <- ct[term, "Pr(>|t|)"]
                                  row$ACME_Estimate <- summ$d.avg
                                  row$ACME_Lower_CI <- summ$d.avg.ci[1]
                                  row$ACME_Upper_CI <- summ$d.avg.ci[2]
                                  row$ACME_P_Value <- summ$d.avg.p
                                  row$ADE_Estimate <- summ$z.avg
                                  row$ADE_Lower_CI <- summ$z.avg.ci[1]
                                  row$ADE_Upper_CI <- summ$z.avg.ci[2]
                                  row$ADE_P_Value <- summ$z.avg.p
                                  row$Total_Effect_Estimate <- summ$tau.coef
                                  row$Total_Effect_Lower_CI <- summ$tau.ci[1]
                                  row$Total_Effect_Upper_CI <- summ$tau.ci[2]
                                  row$Total_Effect_P_Value <- summ$tau.p
                                  row$Status <- "Success"
                                  row
                                }, error = function(e) {
                                  row$Status <- paste("Error:", conditionMessage(e))
                                  row
                                })
                              }
  
  # BH-FDR is calculated across BOTH pre-specified contrasts within each
  # biomarker specification; do not interpret as validation of NIG2-selected pairs.
  results <- results %>%
    dplyr::group_by(.data$biom_version) %>%
    dplyr::mutate(ACME_FDR = stats::p.adjust(.data$ACME_P_Value, method = "BH")) %>%
    dplyr::ungroup()
  
  readr::write_csv(results, file.path(output_dir, "mediation_categorical_results.csv"))
  saveRDS(results, file.path(output_dir, "mediation_categorical_results.rds"))
  message("Completed: ", output_dir)
  list(results = results, output_dir = output_dir)
}

## end ----
