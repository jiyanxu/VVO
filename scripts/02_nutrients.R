# VVO/scripts/02_nutrients.R
## 2026.10.15

# Revision 1 – Nutrient gradient analyses
#
# Naming convention:
#
# food_abs
#   Food-derived absolute nutrient intake
#   No energy adjustment
#
# food_dens
#   Food-derived nutrient density per 1000 kcal
#   Energy-adjusted
#   PRIMARY analysis
#
# food_dens_tlog
#   Food-derived nutrient density per 1000 kcal
#   Targeted log transformation of strongly right-skewed nutrients
#   Sensitivity analysis
#
# foodsup_dens
#   Food + supplement-derived nutrient exposure per 1000 kcal
#   Supplement-inclusive sensitivity analysis
#
# Main PCA / NIG object names:
#   pca_food_abs
#   pca_food_dens
#   pca_food_dens_tlog
#   pca_foodsup_dens
#
#   NIG1_food_abs / NIG2_food_abs
#   NIG1_food_dens / NIG2_food_dens
#   NIG1_food_dens_tlog / NIG2_food_dens_tlog
#   NIG1_foodsup_dens / NIG2_foodsup_dens
#
# Primary revised NIG2:
#   NIG2_food_dens


# 0. setup -----------
# Clean environment
rm(list = ls())

# Set global options
# Global options
options(stringsAsFactors = FALSE)

# Load libraries
library(tidyverse)
library(ggplot2)

library(dendextend)
library(ggdendro)
library(patchwork)
library(scales)
library(effectsize)
library(e1071)

library(factoextra)
library(ggrepel)

library(car)
library(ggbeeswarm)


# (Optional) check package versions for reproducibility
sessionInfo()

# 1. Define paths, parameters ----------

# Define paths
data_dir <- "data_git"
data_tmp_dir <- file.path(data_dir, "tmp")
output_dir <- "res"
fig_dir <- file.path(output_dir, "fig")
table_dir <- file.path(output_dir, "table")

# Create directories if not exist
dir.create(data_tmp_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(table_dir, showWarnings = FALSE, recursive = TRUE)

# Define parameters
set.seed(123)

diet_levels <- c("Vegan", "Vegetarian", "Omnivore")
grpcol_diet <- c(Vegan = "#01665e", Vegetarian = "#80cdc1", Omnivore = "#a6611a")


# 2. Load data ------------

metadata <- readRDS(file.path(data_dir, "raw/metadata_update.rds"))
str(metadata)

legend <-  readRDS(file.path(data_dir, "raw/legend_update.rds"))
str(legend)

# 3. Nutrient feature tables --------------

# Naming convention:
#
# food_abs
#   Food-derived absolute nutrient intake
#   No energy adjustment
#
# food_dens
#   Food-derived nutrient density per 1000 kcal
#   Energy-adjusted
#   PRIMARY analysis
#
# food_dens_tlog
#   Food-derived nutrient density per 1000 kcal
#   Targeted log transformation of strongly right-skewed nutrients
#   Sensitivity analysis
#
# Note:
#   Column names are kept identical across all feature tables.
#   Preprocessing is indicated by the dataframe/list name rather
#   than prefixes/suffixes in individual nutrient names.



# 3.1 Define nutrient variables

# All dietary variables starting with dr1t:
# 29 nutrients + total energy intake (dr1tkcal)
nutrient_features <- metadata %>%
  dplyr::select(starts_with("dr1t"))

ncol(nutrient_features)
# 30


# Nutrient annotation
nutrient_annotation <- legend %>%
  dplyr::filter(type == "nutrient")


# Check agreement between metadata and annotation
setdiff(colnames(nutrient_features),nutrient_annotation$col_name)

setdiff(nutrient_annotation$col_name, colnames(nutrient_features))


# Total dietary energy
energy_var <- "dr1tkcal"


# Nutrient variables used as PCA features
# Exclude total energy itself
nutrient_vars <- setdiff(colnames(nutrient_features), energy_var)

length(nutrient_vars)
# 29


# Basic checks
stopifnot(
  energy_var %in% colnames(metadata),
  length(nutrient_vars) == 29,
  all(nutrient_vars %in% colnames(metadata)))

# 3.2 QC of total energy intake

summary(metadata[[energy_var]])

sum(is.na(metadata[[energy_var]]))
sum(metadata[[energy_var]] <= 0, na.rm = TRUE)


# Energy density cannot be calculated if energy is missing or <= 0
stopifnot(
  !anyNA(metadata[[energy_var]]),
  all(metadata[[energy_var]] > 0))


# 3.3 food_abs
# Food-derived absolute nutrient intake

nutrient_food_abs <- metadata %>%
  dplyr::select(all_of(nutrient_vars))

dim(nutrient_food_abs)
# 104 x 29


# QC
stopifnot(
  ncol(nutrient_food_abs) == 29,
  !anyNA(nutrient_food_abs),
  all(is.finite(as.matrix(nutrient_food_abs))))

# 3.4 food_dens
# Food-derived nutrient density per 1000 kcal
# PRIMARY nutrient feature table

nutrient_food_dens <- nutrient_food_abs %>%
  dplyr::mutate(dplyr::across(everything(), ~ .x / metadata[[energy_var]] * 1000) )


dim(nutrient_food_dens)
# 104 x 29


# Column names intentionally remain unchanged
identical(colnames(nutrient_food_abs),colnames(nutrient_food_dens))
# TRUE


# QC
stopifnot(
  ncol(nutrient_food_dens) == 29,
  !anyNA(nutrient_food_dens),
  all(is.finite(as.matrix(nutrient_food_dens)))
)

# 3.5 Identify strongly right-skewed nutrient densities
skew_food_dens <- sapply(nutrient_food_dens,
  function(x) {e1071::skewness(x,na.rm = TRUE,type = 2)})


skew_food_dens <- tibble::tibble(
  variable = names(skew_food_dens),
  skewness = as.numeric(skew_food_dens)) %>%
  dplyr::arrange(dplyr::desc(skewness))


skew_food_dens


# Targeted log transformation:
# transform only strongly right-skewed nutrient densities
# Skewness > 1 is used as a predefined distributional criterion for this sensitivity analysis, 
#   not as a linear-model assumption.
tlog_vars <- skew_food_dens %>%
  dplyr::filter(skewness > 1) %>%
  dplyr::pull(variable)


length(tlog_vars)
tlog_vars

# 3.6 Targeted log-transformation function

target_log <- function(x) {
  
  # Nutrient intake should not contain negative values
  if (any(x < 0, na.rm = TRUE)) {
    stop("Negative values detected in nutrient data.")
  }
  
  # If all observations are strictly positive:
  # ordinary natural-log transformation
  if (all(x > 0, na.rm = TRUE)) {
    return(log(x))
  }
  
  # If zeros are present:
  # use half of the minimum positive observation as pseudocount
  positive_values <- x[x > 0 & !is.na(x)]
  
  if (length(positive_values) == 0) {
    stop("Variable contains no positive values.")
  }
  
  pseudocount <- min(positive_values) / 2
  
  log(x + pseudocount)
}
## end ---------

# 3.7 food_dens_tlog
# Energy-adjusted nutrient densities with targeted log
# Sensitivity analysis

nutrient_food_dens_tlog <- nutrient_food_dens %>%
  dplyr::mutate(dplyr::across(all_of(tlog_vars),target_log)
  )


dim(nutrient_food_dens_tlog)
# 104 x 29


# Column names remain identical
stopifnot(identical(colnames(nutrient_food_abs),  colnames(nutrient_food_dens)),
  identical(colnames(nutrient_food_dens), colnames(nutrient_food_dens_tlog)))


# QC
stopifnot(!anyNA(nutrient_food_dens_tlog),all(is.finite(as.matrix(nutrient_food_dens_tlog))))

# 3.8 Compare skewness before and after targeted log

skew_food_dens_tlog <- sapply(
  nutrient_food_dens_tlog,
  function(x) {e1071::skewness(x, na.rm = TRUE, type = 2)})


skew_compare <- tibble::tibble(
  variable = nutrient_vars,
  
  skew_food_dens = sapply(
    nutrient_food_dens,
    function(x) {e1071::skewness(x,na.rm = TRUE,type = 2)}),
  
  skew_food_dens_tlog = as.numeric(
    skew_food_dens_tlog[nutrient_vars]),
  
  transformed = nutrient_vars %in% tlog_vars) %>%
  dplyr::arrange(dplyr::desc(abs(skew_food_dens)))


skew_compare

## supp table S2 ---------------------
# 1. PCA: targeted-log nutrient densities 

pca_food_dens_tlog <- prcomp(
  nutrient_food_dens_tlog %>% dplyr::select(all_of(nutrient_vars)),
  center = TRUE, scale. = TRUE)

# Variance explained
pca_tlog_variance <- summary(pca_food_dens_tlog)$importance

pca_tlog_variance[2, 1:2]
# PC1: ~31.5%
# PC2: ~20.6%


# 2. Supplementary Table S2 - Panel C 

# supp_s2_panel_c <- tibble::tibble(
#   variable = nutrient_vars,
#   center = pca_food_dens_tlog$center[nutrient_vars],
#   scale = pca_food_dens_tlog$scale[nutrient_vars],
#   NIG1_loading = pca_food_dens_tlog$rotation[nutrient_vars, "PC1"],
#   NIG2_loading = pca_food_dens_tlog$rotation[nutrient_vars, "PC2"]
# )  
#   # dplyr::mutate(
#   #   dplyr::across(where(is.numeric), ~ round(.x, 4))
#   # )
# 
# print(supp_s2_panel_c, n = Inf)
# 
# supp_s2_panel_c <- supp_s2_panel_c %>% 
#   left_join(nutrient_annotation, by =c("variable" = "col_name"))
# 
# supp_s2_panel_c <- supp_s2_panel_c %>%
#   mutate(
#     `Full name` = as.character(full_label),
#     `Full name` = stringr::str_replace_all(`Full name`, "/d", "/1,000 kcal"),
#     `Full name` = if_else(
#       variable %in% tlog_vars,
#       sub("\\)$", "; log-transformed)", `Full name`),
#       `Full name`
#     )
#   )

# 1. Orient PCA components 

# PCA signs are arbitrary.
# PC1: positive mean loading
# PC2: positive SFA loading = animal-leaning NIG2

pc1_sign_food_dens_tlog <- ifelse(mean(pca_food_dens_tlog$rotation[, "PC1"]) >= 0, 1, -1)

pc2_sign_food_dens_tlog <- ifelse(pca_food_dens_tlog$rotation["dr1tsfa", "PC2"] >= 0, 1, -1)


# 2. Supplementary Table S2 - Panel C 

supp_s2_panel_c <- tibble::tibble(
  variable = rownames(pca_food_dens_tlog$rotation),
  Analysis = "Food only (targeted log-transformed)",
  `Scaling mean` = unname(pca_food_dens_tlog$center),
  `Scaling SD` = unname(pca_food_dens_tlog$scale),
  `PC1 loading` = unname(pca_food_dens_tlog$rotation[, "PC1"] * pc1_sign_food_dens_tlog),
  `PC2 loading` = unname(pca_food_dens_tlog$rotation[, "PC2"] * pc2_sign_food_dens_tlog)
) %>%
  left_join(nutrient_annotation, by = c("variable" = "col_name")) %>%
  mutate(
    label = as.character(label),
    `Full name` = stringr::str_replace_all(as.character(full_label), "/d", "/1,000 kcal"),
    `Full name` = if_else(
      variable %in% tlog_vars,
      sub("\\)$", "; log-transformed)", `Full name`),
      `Full name`
    )
  ) %>%
  arrange(tolower(label)) %>%
  select(Analysis, variable, label, `Full name`,
         `Scaling mean`, `Scaling SD`, `PC1 loading`, `PC2 loading`)


# 3. QC 

stopifnot(
  nrow(supp_s2_panel_c) == 29,
  !anyNA(supp_s2_panel_c$label),
  !anyNA(supp_s2_panel_c$`Full name`),
  supp_s2_panel_c$`PC2 loading`[supp_s2_panel_c$variable == "dr1tsfa"] > 0
)

print(supp_s2_panel_c, n = Inf)

# 4. Export 
write.csv(supp_s2_panel_c,file.path(table_dir,"supp_s2_panel_c_food_dens_tlog.csv"))












# 3.9 Optional overview of zeros
nutrient_zero_summary <- tibble::tibble(
  variable = nutrient_vars,  
  n_zero = sapply(nutrient_food_dens, function(x) sum(x == 0, na.rm = TRUE) ),
  pct_zero = sapply(nutrient_food_dens, function(x) mean(x == 0, na.rm = TRUE) * 100)) %>%
  dplyr::arrange(dplyr::desc(pct_zero))


nutrient_zero_summary

# 3.10 Collect nutrient feature tables
## -- nutrient_data ----
nutrient_data <- list(
  
  # Absolute food-derived nutrient intake
  food_abs = nutrient_food_abs,
  
  # Energy-adjusted nutrient density
  # PRIMARY
  food_dens = nutrient_food_dens,
  
  # Energy-adjusted + targeted log
  # Sensitivity
  food_dens_tlog = nutrient_food_dens_tlog
  
)


names(nutrient_data)
# "food_abs" "food_dens" "food_dens_tlog"


# Confirm identical feature universe across preprocessing schemes
stopifnot(identical(colnames(nutrient_data$food_abs), colnames(nutrient_data$food_dens)),
          identical(colnames(nutrient_data$food_dens),colnames(nutrient_data$food_dens_tlog)))


# Example:
nutrient_data$food_abs$dr1tsodi
nutrient_data$food_dens$dr1tsodi
nutrient_data$food_dens_tlog$dr1tsodi


saveRDS(nutrient_data,  file.path(data_tmp_dir, "nutrient_data.rds"))


# 4. Diet-associated variation in energy-adjusted nutrients ----------
## --> Fig 2a -----------

# For each of the 29 food-derived nutrient densities:
#
#   nutrient density ~ Diet + Age + BMI + Sex + total energy intake
#
# Diet-associated explained variance is quantified using:
#   - semi-partial R2 (delta R2): unique proportion of total variance
#     explained by Diet
#   - partial R2: proportion of residual variance explained by Diet
#
# Nutrients are subsequently ordered according to a descriptive
# Spearman-correlation dendrogram. The clustering is NOT used
# for feature selection.



# 4.1 Prepare model data
identical(rownames(metadata), rownames(nutrient_food_dens))
# TRUE


nutrient_dens_model <- dplyr::bind_cols(
  metadata %>% dplyr::select(Diet,Age_year,BMI,Female,all_of(energy_var)), 
  nutrient_food_dens)


dim(nutrient_dens_model)
# 104 x 34


# 4.2 Function: Diet-associated explained variance
run_nutrient_diet_lm <- function(var, data, energy_var = "dr1tkcal") {
  
  dat <- data %>%
    dplyr::select(y = all_of(var),Diet, Age_year, BMI, Female, energy = all_of(energy_var)) %>%
    tidyr::drop_na()
  
  # Full model
  fit_full <- lm(y ~ Diet + Age_year + BMI + Female + energy, data = dat)
  
  # Reduced model:
  # identical covariates, but without Diet
  fit_reduced <- lm(y ~ Age_year + BMI + Female + energy,  data = dat )
  
  # Nested-model comparison:
  # overall contribution of the 3-level Diet variable (2 df)
  cmp <- anova(fit_reduced, fit_full)
  
  r2_full <- summary(fit_full)$r.squared
  r2_reduced <- summary(fit_reduced)$r.squared
  
  # Unique proportion of TOTAL outcome variance explained by Diet
  # = delta R2
  diet_semi_R2 <- r2_full - r2_reduced
  
  # Proportion of variance remaining after the covariates
  # that is explained by Diet
  diet_partial_R2 <- diet_semi_R2 / (1 - r2_reduced)
  
  tibble::tibble(
    variable = var,
    n = nrow(dat),
    
    R2_full = r2_full,
    R2_reduced = r2_reduced,
    
    diet_semi_R2 = diet_semi_R2,
    diet_partial_R2 = diet_partial_R2,
    
    F_diet = cmp$F[2],
    df_diet = cmp$Df[2],
    p_diet = cmp$`Pr(>F)`[2]
  )
}
# end ----



# 4.3 Run models for all 29 nutrient densities
nutrient_diet_res <- purrr::map_dfr(
  nutrient_vars,
  run_nutrient_diet_lm,
  data = nutrient_dens_model,
  energy_var = energy_var
) %>%
  dplyr::mutate(padj_diet = p.adjust(p_diet, method = "BH"))


nutrient_diet_res


# QC
stopifnot(nrow(nutrient_diet_res) == 29,all(nutrient_diet_res$n == nrow(metadata)))

# 4.4 Nutrient co-consumption structure
#     Descriptive hierarchical clustering only

nutrient_cor <- cor(
  nutrient_food_dens,
  method = "spearman",
  use = "pairwise.complete.obs"
)


# Distance based on positive co-variation:
# strongly positively correlated nutrients cluster together
nutrient_dist <- as.dist(1 - nutrient_cor)

nutrient_hc <- hclust(nutrient_dist,method = "average")

# Nutrient order defined exclusively by the dendrogram
nutrient_order <- nutrient_hc$labels[nutrient_hc$order]

nutrient_order


# 4.5 Prepare Fig. 2a data

nutrient_diet_plotdat <- nutrient_diet_res %>%
  dplyr::left_join(nutrient_annotation,  by = c("variable" = "col_name")) %>%
  dplyr::mutate(
    significance = dplyr::if_else(padj_diet < 0.1,"FDR","NS"),
    significance = factor(significance, levels = c("FDR", "NS")))

# QC
stopifnot(
  nrow(nutrient_diet_plotdat) == 29,
  !anyNA(nutrient_diet_plotdat$label))

table(nutrient_diet_plotdat$significance)

# 4.6 Nutrient co-consumption dendrogram

library(tidyverse)
library(dendextend)

### 1. Spearman correlation and hierarchical clustering

cor_mat_dens <- cor(nutrient_food_dens, method = "spearman",use = "pairwise.complete.obs")

# Descriptive co-consumption structure:
# positively correlated nutrient densities cluster together
dist_mat_dens <- as.dist(1 - cor_mat_dens)

hc_dens <- hclust(dist_mat_dens,method = "average")

dend_dens <- as.dendrogram(hc_dens)


### 2. Nutrient label mapping

label_vec <- nutrient_annotation %>%
  dplyr::filter(col_name %in% nutrient_vars) %>%
  dplyr::select(col_name, label) %>%
  dplyr::distinct(col_name, label) %>%
  tibble::deframe()

stopifnot(all(labels(dend_dens) %in% names(label_vec)))


### 3. Reverse dendrogram orientation

dend_dens_rev <- dendextend::rotate(dend_dens,rev(labels(dend_dens)))


### 4. Save actual dendrogram order

actual_dend_order <- labels(dend_dens_rev)

nutrient_dend_order_df <- tibble::tibble(
  order = seq_along(actual_dend_order),
  variable = actual_dend_order,
  label = unname(label_vec[actual_dend_order]))

nutrient_dend_order_df

stopifnot(
  nrow(nutrient_dend_order_df) == 29,
  !anyNA(nutrient_dend_order_df$label),
  length(unique(nutrient_dend_order_df$variable)) == 29)


### 5. Prepare publication-style dendrogram

dend_plot <- dend_dens_rev

old_labels <- labels(dend_plot)

labels(dend_plot) <- label_vec[old_labels]

dend_plot <- dend_plot %>%
  assign_values_to_leaves_nodePar(value = "black",  nodePar = "lab.col" ) %>%
  assign_values_to_leaves_nodePar(value = 0.75, nodePar = "lab.cex") %>%
  assign_values_to_leaves_nodePar(value = 1,  nodePar = "lab.font")


### 6. Plot dendrogram

axis_ticks <- pretty( c(0, max(hc_dens$height)),  n = 5)

axis_labels <- round( 1 - axis_ticks, 2)

pdf(file.path(fig_dir,"r1_nutrient_density_dendrogram.pdf"),  width = 9,  height = 4.5)

par(mfrow = c(1, 1),mar = c(10, 4.5, 3, 2))

plot(dend_plot, main = "Nutrient co-consumption structure", axes = FALSE,  ylab = "",  leaflab = "perpendicular")

axis(2, at = axis_ticks,labels = axis_labels, las = 0,  cex.axis = 0.75,  mgp = c(3, 0.3, 0),  tcl = -0.25)

title(ylab = "Spearman's rho",line = 1.5)

dev.off()


svg(file.path(fig_dir,"r1_nutrient_density_dendrogram.svg"),width = 9,height = 4.5)

par(mfrow = c(1, 1),mar = c(10, 4.5, 3, 2))

plot(dend_plot, main = "Nutrient co-consumption structure",  axes = FALSE,  ylab = "",  leaflab = "perpendicular")

axis(2, at = axis_ticks,  labels = axis_labels,  las = 0,  cex.axis = 0.75,  mgp = c(3, 0.3, 0),  tcl = -0.25)

title(ylab = "Spearman's rho",  line = 1.5)

dev.off()




# 4.7 Apply dendrogram order to Fig. 2a barplot
nutrient_diet_plotdat <- nutrient_diet_plotdat %>%
  dplyr::mutate(label = factor(label, levels = rev(nutrient_dend_order_df$label)) )

levels(nutrient_diet_plotdat$label)

# 4.8 Fig. 2a: Diet-associated explained variance

p_diet_sR2 <- ggplot(nutrient_diet_plotdat, aes(x = label)) +
  
  # Overall R2 of the full model
  geom_col(aes(y = R2_full),fill = "grey85",color = "grey60", width = 0.60) +
  
  # Diet-specific semi-partial R2
  geom_col(aes(y = diet_semi_R2,fill = significance), width = 0.55) +
  scale_fill_manual(values = c("FDR" = "#4C72B0", "NS"  = "#C9A66B"),
    labels = c("FDR-adjusted p < 0.1","Not significant"), drop = FALSE) +
  scale_y_continuous(breaks = c(0, 0.2, 0.4),labels = c("0.0", "0.2", "0.4"),    
                     expand = expansion(mult = c(0, 0.02))) +
  coord_flip() +
  theme_bw(base_size = 14, base_family = "sans") +
  theme(axis.text = element_text(color = "black"),
        axis.title = element_text(color = "black"),
        axis.title.y = element_text(color = "black",margin = margin(r = 10)),
        axis.title.x = element_text(color = "black",margin = margin(t = 10),size = 12),
        legend.text = element_text(color = "black"),
        legend.title = element_text(color = "black")) +
  labs(x = "", y = expression("Explained variance (" * R^2 * ")"), fill = "Significance")

p_diet_sR2


nutrient_diet_plotdat %>%
  arrange(label) %>%
  dplyr::select(variable,label, R2_full,diet_semi_R2, p_diet, padj_diet,significance)

ggsave(file.path(fig_dir, "p_diet_sR2.png"), p_diet_sR2, width = 5.5, height = 7,  dpi = 300)
ggsave(file.path(fig_dir, "p_diet_sR2.svg"), p_diet_sR2, width = 5.5, height = 7)




# 5. Main nutrient-gradient PCA: food_dens ------------
## --> Fig 2b -----------

# 5.1 PCA using all 29 energy-adjusted nutrients
stopifnot(ncol(nutrient_food_dens) == 29,
  identical(rownames(metadata), rownames(nutrient_food_dens)))

pca_food_dens <- prcomp(nutrient_food_dens, center = TRUE, scale. = TRUE)
summary(pca_food_dens)

## Fig. S2: PCA characterization --------------------


## Eigenvalues and explained variance 
var_exp_food_dens <- pca_food_dens$sdev^2 / sum(pca_food_dens$sdev^2)

pca_eig_food_dens <- tibble(
  PC = paste0("PC", seq_along(pca_food_dens$sdev)),
  eigenvalue = pca_food_dens$sdev^2,
  explained_variance = var_exp_food_dens,
  cumulative_variance = cumsum(var_exp_food_dens))

pca_eig_food_dens %>% slice_head(n = 5)


## Nutrient coordinates, cos2 and contributions 

# For standardized PCA, nutrient-PC correlations = loading * PC SD
# cos2 = squared nutrient-PC correlation
# contribution (%) = squared loading * 100

rotation_food_dens <- pca_food_dens$rotation
coord_food_dens_5pc <- sweep(rotation_food_dens[, 1:5, drop = FALSE], 2, pca_food_dens$sdev[1:5], "*")

cos2_food_dens <- coord_food_dens_5pc^2

pca_var_food_dens <- tibble(
  col_name = rownames(rotation_food_dens),
  NIG1_loading = rotation_food_dens[, "PC1"] * pc1_sign_food_dens,
  NIG2_loading = rotation_food_dens[, "PC2"] * pc2_sign_food_dens,
  cor_NIG1 = coord_food_dens_5pc[, "PC1"] * pc1_sign_food_dens,
  cor_NIG2 = coord_food_dens_5pc[, "PC2"] * pc2_sign_food_dens,
  cos2_NIG1 = cos2_food_dens[, "PC1"],
  cos2_NIG2 = cos2_food_dens[, "PC2"],
  cos2_dim12 = rowSums(cos2_food_dens[, 1:2, drop = FALSE]),
  contrib_NIG1 = 100 * rotation_food_dens[, "PC1"]^2,
  contrib_NIG2 = 100 * rotation_food_dens[, "PC2"]^2
) %>%
  left_join(nutrient_annotation %>% distinct(col_name, .keep_all = TRUE) %>%
              select(col_name, label), by = "col_name") %>%
  mutate(label = if_else(is.na(label) | label == "", col_name, label))

stopifnot(nrow(pca_var_food_dens) == 29)

pca_var_food_dens %>%
  arrange(desc(contrib_NIG2)) %>%
  select(col_name, label, NIG1_loading, NIG2_loading,
         cos2_dim12, contrib_NIG1, contrib_NIG2)

# Check that contributions sum to 100% for each component
colSums(pca_var_food_dens %>% select(contrib_NIG1, contrib_NIG2))

expected_contrib <- 100 / nrow(pca_var_food_dens)
expected_contrib
# 3.448276


# Panel a: Scree plot 
scree_df <- pca_eig_food_dens %>%
  slice_head(n = 5) %>%
  mutate(PC = factor(PC, levels = paste0("PC", 1:5)))

p_scree <- ggplot(scree_df, aes(x = PC, y = explained_variance)) +
  geom_col(fill = "grey70", color = "grey40", width = 0.85) +
  geom_text(aes(label = sprintf("%.1f", explained_variance)),
            vjust = -0.35, size = 3.5) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(x = NULL, y = "Explained variance (%)") +
  theme_classic(base_size = 12, base_family = "sans") +
  theme(axis.text.x = element_text(size = 10),
        axis.text.y = element_text(size = 10))

p_scree

ggsave(file.path(fig_dir, "p_scree.png"), p_scree, width = 4, height = 3, dpi = 300)
ggsave(file.path(fig_dir, "p_scree.svg"), p_scree, width = 4, height = 3)


## Panel b: Cumulative cos2 across NIG1-NIG2 

nutrient_labels <- setNames(pca_var_food_dens$label, pca_var_food_dens$col_name)

p_cos2_bar <- ggplot(pca_var_food_dens, aes(x = forcats::fct_reorder(col_name, cos2_dim12, .desc = TRUE),
      y = cos2_dim12)) +
  geom_col(fill = "grey70", color = "grey40", width = 0.75) +
  scale_x_discrete(labels = nutrient_labels, expand = expansion(add = c(0.6, 0.5))) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  labs(x = NULL, y = "Representation quality") +
  theme_classic(base_size = 12, base_family = "sans") +
  theme(axis.text.x = element_text(size = 9, angle = 45, hjust = 1, face = "plain"),
        axis.text.y = element_text(size = 10))

p_cos2_bar

ggsave(file.path(fig_dir, "p_cos2_bar.png"), p_cos2_bar, width = 6, height = 3.5, dpi = 300)
ggsave(file.path(fig_dir, "p_cos2_bar.svg"), p_cos2_bar, width = 6, height = 3.5)


## Panel c: Nutrient cos2 across PC1-PC5 

var_order <- pca_var_food_dens %>%
  arrange(desc(cos2_dim12)) %>%
  pull(col_name)

cos2_df <- as.data.frame(cos2_food_dens) %>%
  rownames_to_column("col_name") %>%
  pivot_longer(cols = starts_with("PC"), names_to = "PC", values_to = "cos2") %>%
  mutate(
    PC = factor(PC, levels = paste0("PC", 1:5)),
    col_name = factor(col_name, levels = rev(var_order)))

p_cos2_bubble <- ggplot(cos2_df, aes(x = PC, y = col_name)) +
  geom_tile(fill = "white", color = "grey85", linewidth = 0.3) +
  geom_point(aes(size = cos2, fill = cos2),
             shape = 21, color = "grey75", stroke = 0.2, alpha = 0.95) +
  scale_size(range = c(0.5, 8), guide = "none") +
  scale_fill_gradient(low = "#ffffcc", high = "#800026", name = expression(cos^2)) +
  scale_x_discrete(expand = expansion(add = 0)) +
  scale_y_discrete(labels = nutrient_labels, expand = expansion(add = 0)) +
  labs(x = "Principal components", y = NULL) +
  theme_test(base_size = 12, base_family = "sans") +
  theme(
    axis.text.x = element_text(size = 10, color = "black",angle = 45, hjust = 1),
    axis.text.y = element_text(size = 9, color = "black", face = "plain"),
    panel.grid = element_blank())

p_cos2_bubble

ggsave(file.path(fig_dir, "p_cos2_bubble.png"), p_cos2_bubble, width = 4.5, height = 7, dpi = 300)
ggsave(file.path(fig_dir, "p_cos2_bubble.svg"), p_cos2_bubble, width = 4.5, height = 7)

## Panel d: Contributions to NIG1 
contrib_ymax <- 1.1 * max(pca_var_food_dens$contrib_NIG1, pca_var_food_dens$contrib_NIG2)

p_contrib_PC1 <- ggplot(pca_var_food_dens,
                        aes(x = forcats::fct_reorder(col_name, contrib_NIG1, .desc = TRUE), y = contrib_NIG1)) +
  geom_col(fill = "grey50") +
  geom_hline(yintercept = expected_contrib, linetype = "dashed", color = "red") +
  scale_x_discrete(labels = nutrient_labels, expand = expansion(add = c(0.6, 0.5))) +
  scale_y_continuous(limits = c(0, 8), expand = expansion(mult = c(0, 0))) +
  labs(x = NULL, y = "Contribution to NIG1 (%)") +
  theme_classic(base_size = 12, base_family = "sans") +
  theme(axis.text.x = element_text(size = 9, color= "black", angle = 45, hjust = 1, face = "plain"),
        axis.text.y = element_text(size = 10, color= "black"))

p_contrib_PC1

ggsave(file.path(fig_dir, "p_contrib_PC1.png"), p_contrib_PC1, width = 6, height = 3.5, dpi = 300)
ggsave(file.path(fig_dir, "p_contrib_PC1.svg"), p_contrib_PC1, width = 6, height = 3.5)

## Panel e: Contributions to NIG2 

p_contrib_PC2 <- ggplot(pca_var_food_dens, 
                        aes(x = forcats::fct_reorder(col_name, contrib_NIG2, .desc = TRUE), y = contrib_NIG2)) +
  geom_col(fill = "grey50") +
  geom_hline(yintercept = expected_contrib, linetype = "dashed", color = "red") +
  scale_x_discrete(labels = nutrient_labels, expand = expansion(add = c(0.6, 0.5))) +
  scale_y_continuous(limits = c(0, 12), breaks = seq(0, 12, by = 2), expand = expansion(mult = c(0, 0))) +
  labs(x = NULL, y = "Contribution to NIG2 (%)") +
  theme_classic(base_size = 12, base_family = "sans") +
  theme(
    axis.text.x = element_text(size = 9, color= "black", angle = 45, hjust = 1, face = "plain"),
    axis.text.y = element_text(size = 10, color= "black"))

p_contrib_PC2

ggsave(file.path(fig_dir, "p_contrib_PC2.png"), p_contrib_PC2, width = 6, height = 3.5, dpi = 300)
ggsave(file.path(fig_dir, "p_contrib_PC2.svg"), p_contrib_PC2, width = 6, height = 3.5)

## PCA results QC 

# All 29 nutrients represented
nrow(pca_var_food_dens)
# 29

# Contributions sum to 100% for each PC
colSums(pca_var_food_dens %>% select(contrib_NIG1, contrib_NIG2))
# 100, 100

# Cumulative cos2 lies between 0 and 1
range(pca_var_food_dens$cos2_dim12)
stopifnot(all(pca_var_food_dens$cos2_dim12 <= 1 + 1e-10))

# Most influential nutrients for NIG2
pca_var_food_dens %>%
  arrange(desc(contrib_NIG2)) %>%
  select(label, NIG2_loading, cor_NIG2, cos2_NIG2, contrib_NIG2) %>%
  print(n = 29)

# Total variance explained by NIG1 and NIG2
sum(var_exp_food_dens[1:2])


## Fig S2 end -------------


# Explained variance
var_exp_food_dens <- 100 * (
  pca_food_dens$sdev^2 /
    sum(pca_food_dens$sdev^2)
)

round(var_exp_food_dens[1:6], 1)
# expected:
# PC1 ~ 30.2%
# PC2 ~ 21.2%


# 5.2 Orient NIG2 for biological interpretation

# PCA signs are arbitrary.
# Orient PC2 so that SFA has a positive loading:
# positive NIG2 = animal-leaning
# negative NIG2 = plant-leaning

pc1_sign_food_dens <- ifelse( mean(pca_food_dens$rotation[, "PC1"]) >= 0,  1,  -1)
pc2_sign_food_dens <- ifelse( pca_food_dens$rotation["dr1tsfa", "PC2"] >= 0,  1,  -1)


# PCA scores

scores_food_dens <- as.data.frame(pca_food_dens$x[, 1:2, drop = FALSE]) %>%
  tibble::rownames_to_column("sample_id") %>%
  dplyr::rename(PC1_raw = PC1,PC2_raw = PC2) %>%
  dplyr::mutate(NIG1 = PC1_raw * pc1_sign_food_dens,
                NIG2 = PC2_raw * pc2_sign_food_dens,
                Diet = metadata$Diet)

# Check orientation
scores_food_dens %>%
  dplyr::group_by(Diet) %>%
  dplyr::summarise(mean_NIG2 = mean(NIG2),median_NIG2 = median(NIG2),.groups = "drop")
# Diet       mean_NIG2 median_NIG2
# <ord>          <dbl>       <dbl>
# 1 omnivore       2.02        1.75 
# 2 vegetarian    -0.246      -0.533
# 3 vegan         -1.82       -2.18 


# Add revised NIG scores back to metadata
metadata$NIG1_food_dens <- scores_food_dens$NIG1
metadata$NIG2_food_dens <- scores_food_dens$NIG2


# 5.3 PCA loadings

pca_food_dens_loading <- as.data.frame(pca_food_dens$rotation[, 1:2, drop = FALSE]) %>%
  tibble::rownames_to_column("col_name") %>%
  dplyr::rename(PC1_loading_raw = PC1,PC2_loading_raw = PC2) %>%
  dplyr::mutate(NIG1_loading = PC1_loading_raw * pc1_sign_food_dens,
                NIG2_loading = PC2_loading_raw * pc2_sign_food_dens) %>%
  dplyr::left_join(nutrient_annotation, by = "col_name")

pca_food_dens_loading %>%
  dplyr::arrange(desc(NIG2_loading)) %>%
  dplyr::select(col_name, label,NIG1_loading, NIG2_loading)


# 5.4 Variable coordinates and cumulative cos2

# For PCA on standardized variables:
# variable coordinates = loading * PC standard deviation
# These correspond to correlations between nutrient variables and PCs.

coord_food_dens <- sweep(
  pca_food_dens$rotation[, 1:2, drop = FALSE], MARGIN = 2,
  STATS = pca_food_dens$sdev[1:2], FUN = "*")


nutr_coord_food_dens <- as.data.frame(coord_food_dens) %>%
  tibble::rownames_to_column("col_name") %>%
  dplyr::rename(PC1_coord_raw = PC1,PC2_coord_raw = PC2 ) %>%
  dplyr::mutate(NIG1 = PC1_coord_raw * pc1_sign_food_dens,    
                NIG2 = PC2_coord_raw * pc2_sign_food_dens,
                # cumulative quality of representation on PC1 + PC2
                cos2_dim12 = NIG1^2 + NIG2^2) %>%
  dplyr::left_join(nutrient_annotation,  by = "col_name") %>%
  dplyr::mutate(label = dplyr::if_else(is.na(label) | label == "",col_name,label))


nutr_coord_food_dens %>%
  dplyr::arrange(desc(cos2_dim12)) %>%
  dplyr::select(col_name, label,NIG1, NIG2, cos2_dim12)

# Supplementary Table S2: PCA scaling parameters and loadings --------

# 1. Food-derived PCA
supp_pca_food <- tibble(
  col_name = rownames(pca_food_dens$rotation),
  Analysis = "Food-derived",
  `Scaling mean` = unname(pca_food_dens$center),
  `Scaling SD` = unname(pca_food_dens$scale),
  `PC1 loading` = unname(pca_food_dens$rotation[, "PC1"] * pc1_sign_food_dens),
  `PC2 loading` = unname(pca_food_dens$rotation[, "PC2"] * pc2_sign_food_dens))

supp_pca_food

write.csv(supp_pca_food, file.path(table_dir, "supp_pca_food.csv"))


# 5.5 Prepare nutrient arrows for biplot

arrow_mult <- 4
label_size <- 3.2

nutr_coord_food_dens_plot <- nutr_coord_food_dens %>%
  dplyr::mutate(NIG1s = NIG1 * arrow_mult,  NIG2s = NIG2 * arrow_mult ) %>%
  # IMPORTANT:
  # long / high-cos2 arrows are drawn first;
  # short / low-cos2 arrows are drawn later and remain visible on top
  dplyr::arrange(dplyr::desc(cos2_dim12))


# Check drawing order
nutr_coord_food_dens_plot %>%
  dplyr::select(label, NIG1s, NIG2s, cos2_dim12)

# 5.6 Main Fig. 2b biplot

library(ggplot2)
library(ggrepel)
library(ggnewscale)

scores_food_dens_plot <- scores_food_dens %>%
  mutate(Diet = factor(stringr::str_to_title(as.character(Diet)), levels = diet_levels))

stopifnot(!anyNA(scores_food_dens_plot$Diet))

## Nutrient label function --------------------
np <- nutr_coord_food_dens_plot

nutr_label <- function(dat, hjust, nudge_x, nudge_y,
                       box_padding = 0.35, point_padding = 0.25, force = 2) {
  ggrepel::geom_text_repel(
    data = dat,
    aes(x = NIG1s, y = NIG2s, label = label, color = cos2_dim12),
    size = label_size, family = "sans", hjust = hjust, max.overlaps = Inf,
    box.padding = box_padding, point.padding = point_padding,
    force = force, force_pull = 0.05,
    nudge_x = nudge_x, nudge_y = nudge_y,
    segment.size = 0.15, seed = 123, inherit.aes = FALSE)
}
## end ---------

p_biplot_food_dens <- ggplot() +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey60") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey60") +
  
  # Participant scores
  geom_point(
    data = scores_food_dens_plot,
    aes(x = NIG1, y = NIG2, fill = Diet),
    size = 3, alpha = 0.7, shape = 21, color = "white", stroke = 0.4
  ) +
  scale_fill_manual(values = grpcol_diet, breaks = diet_levels, name = "Dietary group") +
  
  # Nutrient arrows
  geom_segment(
    data = np,
    aes(x = 0, y = 0, xend = NIG1s, yend = NIG2s, color = cos2_dim12),
    linewidth = 0.7, arrow = grid::arrow(length = grid::unit(0.20, "cm")),
    inherit.aes = FALSE
  ) +
  
  # Nutrient labels: four quadrants
  nutr_label(subset(np, NIG2s >= 0 & NIG1s < 0 &
                      !label %in% c("Protein", "Alcohol")),
             hjust = 1, nudge_x = -1.2, nudge_y = 0.8) +
  
  nutr_label(subset(np, NIG2s >= 0 & NIG1s >= 0 &
                      !label %in% c("Protein", "Alcohol")),
             hjust = 0, nudge_x = 1.8, nudge_y = 0.8) +
  
  nutr_label(subset(np, NIG2s < 0 & NIG1s < 0 &
                      !label %in% c("Protein", "Alcohol")),
             hjust = 1, nudge_x = -1.2, nudge_y = -0.8) +
  
  nutr_label(subset(np, NIG2s < 0 & NIG1s >= 0 &
                      !label %in% c("Protein", "Alcohol", "PUFA")),
             hjust = 0, nudge_x = 1.2, nudge_y = -0.8) +
  
  # Manually adjusted labels
  nutr_label(subset(np, label == "Protein"),
             hjust = 1, nudge_x = 1.3, nudge_y = 0.15,
             box_padding = 0.30, point_padding = 0.20, force = 1) +
  
  nutr_label(subset(np, label == "Alcohol"),
             hjust = 0, nudge_x = 0.8, nudge_y = 0.6,
             box_padding = 0.30, point_padding = 0.20, force = 1) +
  
  nutr_label(subset(np, label == "PUFA"),
             hjust = 0, nudge_x = 0.5, nudge_y = 0.1,
             box_padding = 0.30, point_padding = 0.20, force = 1) +
  
  scale_color_gradientn(
    colors = c("#008DFF", "#F4B400", "#FF0054"),
    name = expression("Cumulative " * cos^2)
  ) +
  
  labs(
    x = paste0("NIG1 (PC1, ", round(var_exp_food_dens[1], 1), "%)"),
    y = paste0("NIG2 (PC2, ", round(var_exp_food_dens[2], 1), "%)"),
    title = NULL
  ) +
  theme_test(base_size = 14, base_family = "sans") +
  theme(
    legend.position = "right",
    panel.grid = element_line(color = "grey85")
  )

p_biplot_food_dens



# without sample id
ggsave(file.path(fig_dir, "p_biplot_food_dens.png"), p_biplot_food_dens, width = 8, height = 6,  dpi = 300)
ggsave(file.path(fig_dir, "p_biplot_food_dens.svg"), p_biplot_food_dens, width = 8, height = 6)



# 5.7 Diet-group differences in NIG1 and NIG2 --------------------

scores_food_dens <- scores_food_dens %>%
  mutate(Diet = factor(stringr::str_to_title(as.character(Diet)), levels = diet_levels))

stopifnot(!anyNA(scores_food_dens$Diet))


# 5.7.1 ANOVA + Tukey HSD

run_nig_anova <- function(data, outcome) {
  formula_nig <- reformulate("Diet", response = outcome)
  fit <- aov(formula_nig, data = data)
  
  shapiro_res <- shapiro.test(residuals(fit))
  levene_res <- car::leveneTest(formula_nig, data = data)
  anova_res <- summary(fit)
  
  tukey_df <- as.data.frame(TukeyHSD(fit)$Diet) %>%
    tibble::rownames_to_column("comparison") %>%
    mutate(
      group1 = stringr::str_split_fixed(comparison, "-", 2)[, 1],
      group2 = stringr::str_split_fixed(comparison, "-", 2)[, 2],
      p_adj = `p adj`,
      p.signif = case_when(
        p_adj < 0.001 ~ "***",
        p_adj < 0.01 ~ "**",
        p_adj < 0.05 ~ "*",
        TRUE ~ "ns" )) %>%
    select(comparison, group1, group2, diff, lwr, upr, p_adj, p.signif)
  
  list(fit = fit, shapiro = shapiro_res, levene = levene_res,
       anova = anova_res, tukey = tukey_df)
}
## end ----

# 5.7.2 NIG1 statistics

stat_NIG1_food_dens <- run_nig_anova(scores_food_dens, "NIG1")

stat_NIG1_food_dens$shapiro
stat_NIG1_food_dens$levene
stat_NIG1_food_dens$anova
stat_NIG1_food_dens$tukey

kruskal.test(NIG1 ~ Diet, data = scores_food_dens)


# 5.7.3 NIG2 statistics 

stat_NIG2_food_dens <- run_nig_anova(scores_food_dens, "NIG2")

stat_NIG2_food_dens$shapiro
stat_NIG2_food_dens$levene
stat_NIG2_food_dens$anova
stat_NIG2_food_dens$tukey

kruskal.test(NIG2 ~ Diet, data = scores_food_dens)


# 5.8 Prepare Tukey annotations --------------------

make_tukey_positions <- function(tukey_df, y, step = 0.08) {
  y_span <- diff(range(y, na.rm = TRUE))
  tukey_df %>%mutate(y.position = max(y, na.rm = TRUE) +   y_span * step * row_number())
}
## end ----

tuk_NIG1 <- make_tukey_positions(stat_NIG1_food_dens$tukey, scores_food_dens$NIG1)
tuk_NIG2 <- make_tukey_positions(stat_NIG2_food_dens$tukey, scores_food_dens$NIG2)

tuk_NIG1
tuk_NIG2


# 5.9 Boxplots: NIG1 and NIG2 --------------------

p_nig_base <- ggplot(scores_food_dens, aes(x = Diet, color = Diet)) +
  geom_boxplot(
    width = 0.75, fill = NA, linewidth = 0.6,
    outlier.shape = 21, outlier.size = 2.2,
    outlier.stroke = 0.6, outlier.alpha = 0.6
  ) +
  scale_color_manual(values = grpcol_diet, breaks = diet_levels) +
  scale_x_discrete(expand = expansion(mult = c(0.8, 0.8))) +
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.20))) +
  labs(x = NULL) +
  theme_classic(base_family = "sans", base_size = 14) +
  theme(
    axis.line = element_line(linewidth = 0.6),
    axis.ticks = element_line(linewidth = 0.5),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    legend.position = "none",
    plot.margin = margin(5, 5, 5, 5)
  )


# NIG2
p_biplot_NIG2 <- p_nig_base +
  aes(y = NIG2) +
  labs(y = "NIG2")

p_biplot_NIG2_sig <- p_biplot_NIG2 +
  ggpubr::stat_pvalue_manual(
    tuk_NIG2, label = "p.signif", xmin = "group1", xmax = "group2",
    y.position = "y.position", tip.length = 0.008,
    bracket.size = 0.4, size = 4.5, family = "sans"
  )

p_biplot_NIG2_sig


# NIG1
p_biplot_NIG1 <- p_nig_base +
  aes(y = NIG1) +
  labs(y = "NIG1")

p_biplot_NIG1_sig <- p_biplot_NIG1 +
  ggpubr::stat_pvalue_manual(
    tuk_NIG1, label = "p.signif", xmin = "group1", xmax = "group2",
    y.position = "y.position", tip.length = 0.008,
    bracket.size = 0.4, size = 4.5, family = "sans"
  )

p_biplot_NIG1_sig


ggsave(file.path(fig_dir,"p_biplot_NIG2_food_dens_sig.png"),p_biplot_NIG2_sig,width = 2,height = 8, dpi=300)
ggsave(file.path(fig_dir,"p_biplot_NIG2_food_dens_sig.svg"),p_biplot_NIG2_sig,width = 2,height = 8)

ggsave(file.path(fig_dir, "p_biplot_NIG1_food_dens.png"), p_biplot_NIG1,width = 2,height = 8, dpi=300)
ggsave(file.path(fig_dir, "p_biplot_NIG1_food_dens.svg"), p_biplot_NIG1,width = 2,height = 8)




## update end
library(effectsize)

eta_squared(stat_NIG1_food_dens$fit,  partial = FALSE)

eta_squared(stat_NIG2_food_dens$fit,  partial = FALSE)


library(emmeans)

# NIG2
emm_NIG2 <- emmeans(stat_NIG2_food_dens$fit,~ Diet)

d_NIG2 <- eff_size(
  emm_NIG2,
  sigma = sigma(stat_NIG2_food_dens$fit),
  edf = df.residual(stat_NIG2_food_dens$fit),
  method = "pairwise")

d_NIG2

# NIG1
emm_NIG1 <- emmeans(stat_NIG1_food_dens$fit,~ Diet)

d_NIG1 <- eff_size(
  emm_NIG1,
  sigma = sigma(stat_NIG1_food_dens$fit),
  edf = df.residual(stat_NIG1_food_dens$fit),
  method = "pairwise")

d_NIG1





## --> Fig S3 -----------
## Supplementary Fig. S3: NIG1/NIG2 and demographics --------------------

## Prepare data 
scores_use <- scores_food_dens %>% 
  rename(NIG1 = "NIG1_food_dens", NIG2 = "NIG2_food_dens")


df <- metadata %>%
  tibble::rownames_to_column("sample_id") %>%
  dplyr::select(sample_id, Female, Age_year, BMI) %>%
  left_join(scores_use %>% dplyr::select(sample_id, NIG1, NIG2),
            by = "sample_id") %>%
  mutate(Sex = factor(as.character(Female), levels = c("0", "1"),
                      labels = c("Male", "Female")))

stopifnot(nrow(df) == 104, !anyNA(df$NIG1), !anyNA(df$NIG2))

fmt_p <- function(p) {
  if (p < 1e-3) formatC(p, format = "e", digits = 2)
  else formatC(p, format = "f", digits = 3)
}


## Sex: Wilcoxon tests and boxplots 

plot_sex_nig <- function(data, yvar) {
  test_res <- wilcox.test(reformulate("Sex", response = yvar),
                          data = data, exact = FALSE)
  
  ggplot(data, aes(x = Sex, y = .data[[yvar]], fill = Sex)) +
    geom_boxplot(width = 0.6, alpha = 0.5, outlier.shape = NA,
                 color = "grey20", linewidth = 0.4) +
    geom_point(position = position_jitter(width = 0.12, height = 0, seed = 123),
               size = 1.6, alpha = 0.7, shape = 16, color = "grey75") +
    scale_fill_manual(values = c(Male = "grey75", Female = "grey45")) +
    scale_y_continuous(breaks = scales::breaks_pretty(n = 5),
                       expand = expansion(mult = c(0.02, 0.15))) +
    annotate("text", x = 1.5, y = Inf,
             label = paste0("Wilcoxon, p = ", fmt_p(test_res$p.value)),
             vjust = 1.2, size = 3.6) +
    labs(x = NULL, y = yvar) +
    theme_classic(base_size = 14, base_family = "sans") +
    theme(legend.position = "none")
}

p_female_NIG1 <- plot_sex_nig(df, "NIG1")
p_female_NIG2 <- plot_sex_nig(df, "NIG2")

p_female_NIG1
p_female_NIG2


## Age and BMI: Spearman correlations 

cor_tests <- list(
  age_NIG1 = cor.test(df$Age_year, df$NIG1, method = "spearman", exact = FALSE),
  bmi_NIG1 = cor.test(df$BMI, df$NIG1, method = "spearman", exact = FALSE),
  age_NIG2 = cor.test(df$Age_year, df$NIG2, method = "spearman", exact = FALSE),
  bmi_NIG2 = cor.test(df$BMI, df$NIG2, method = "spearman", exact = FALSE)
)

cor_labels <- purrr::map_chr(
  cor_tests,
  ~ paste0("Spearman \u03c1 = ", sprintf("%.2f", unname(.x$estimate)),
           "\np = ", fmt_p(.x$p.value))
)

cor_labels


## Age and BMI: Scatterplots 

make_nig_plot <- function(data, xvar, yvar, xlab, label_txt) {
  ggplot(data, aes(x = .data[[xvar]], y = .data[[yvar]])) +
    geom_point(alpha = 0.7, size = 1.6, shape = 16, color = "grey75") +
    geom_smooth(method = "lm", formula = y ~ x, se = TRUE,
                color = "black", fill = "grey70", linewidth = 0.6) +
    annotate("text", x = Inf, y = Inf, label = label_txt,
             hjust = 1.08, vjust = 1.35, size = 3.6) +
    scale_y_continuous(breaks = scales::breaks_pretty(n = 5),
                       expand = expansion(mult = c(0.02, 0.08))) +
    labs(x = xlab, y = yvar) +
    theme_classic(base_size = 14, base_family = "sans") +
    theme(
      axis.line = element_line(linewidth = 0.5),
      axis.ticks = element_line(linewidth = 0.5)
    )
}

# NIG1
p_age_NIG1 <- make_nig_plot(df, "Age_year", "NIG1", "Age (years)", cor_labels["age_NIG1"])
p_bmi_NIG1 <- make_nig_plot(df, "BMI", "NIG1", "BMI", cor_labels["bmi_NIG1"])

# NIG2
p_age_NIG2 <- make_nig_plot(df, "Age_year", "NIG2", "Age (years)", cor_labels["age_NIG2"])
p_bmi_NIG2 <- make_nig_plot(df, "BMI", "NIG2", "BMI", cor_labels["bmi_NIG2"])

p_age_NIG1
p_bmi_NIG1
p_age_NIG2
p_bmi_NIG2


## Export individual panels

plots_sfig3 <- list(
  p_female_NIG1 = p_female_NIG1,
  p_age_NIG1 = p_age_NIG1,
  p_bmi_NIG1 = p_bmi_NIG1,
  p_female_NIG2 = p_female_NIG2,
  p_age_NIG2 = p_age_NIG2,
  p_bmi_NIG2 = p_bmi_NIG2
)

for (nm in names(plots_sfig3)) {
  for (ext in c("png", "svg")) {
    ggsave(file.path(fig_dir, paste0(nm, ".", ext)),
           plot = plots_sfig3[[nm]], width = 3, height = 3, dpi = 300)
  }
}
# end ----

### PCA input and QC ------------------------------------

pca_inputs <- list(
  Food_absolute = nutrient_food_abs,
  Food_density = nutrient_food_dens,
  Food_density_tlog = nutrient_food_dens_tlog
)

stopifnot(
  all(vapply(pca_inputs, nrow, integer(1)) == 104),
  all(vapply(pca_inputs, ncol, integer(1)) == 29),
  identical(colnames(nutrient_food_abs), colnames(nutrient_food_dens)),
  identical(colnames(nutrient_food_dens), colnames(nutrient_food_dens_tlog)),
  identical(rownames(nutrient_food_abs), rownames(nutrient_food_dens)),
  identical(rownames(nutrient_food_dens), rownames(nutrient_food_dens_tlog)),
  setequal(rownames(nutrient_food_dens), rownames(metadata))
)

# Match energy intake by sample ID
energy <- metadata[rownames(nutrient_food_dens), "dr1tkcal"]

stopifnot(
  length(energy) == 104,
  !anyNA(energy),
  all(is.finite(energy))
)


### Recalculate PCA -------------------------------------

pca_check <- lapply(pca_inputs,  function(x) prcomp(x, center = TRUE, scale. = TRUE))


# 3. Calculate explained variance and energy correlation --

get_pca_summary <- function(pca, analysis, energy) {
  var_exp <- 100 * pca$sdev^2 / sum(pca$sdev^2)
  cor_result <- cor.test(pca$x[, "PC1"], energy, method = "spearman", exact = FALSE)
  tibble::tibble(
    Analysis = analysis,
    PC1_variance = var_exp[1],
    PC2_variance = var_exp[2],
    PC1_PC2_cumulative = sum(var_exp[1:2]),
    PC1_energy_rho = unname(cor_result$estimate),
    PC1_energy_p = cor_result$p.value )}
### end ----

pca_energy_summary <- dplyr::bind_rows(
  Map(function(pca, analysis) get_pca_summary(pca, analysis, energy),
    pca_check, names(pca_check)))

print(pca_energy_summary, n = Inf, width = Inf)


### NIG2 robustness to targeted log transformation ------
#  NIG2 robustness after sign alignment 

# Align scores
nig2_food_dens <- pca_food_dens$x[, "PC2"] * pc2_sign_food_dens
nig2_food_dens_tlog <- pca_food_dens_tlog$x[, "PC2"] * pc2_sign_food_dens_tlog

# Align loadings
loading_food_dens <- pca_food_dens$rotation[, "PC2"] * pc2_sign_food_dens
loading_food_dens_tlog <- pca_food_dens_tlog$rotation[, "PC2"] * pc2_sign_food_dens_tlog


# Spearman correlations
cor_scores <- cor.test(nig2_food_dens, nig2_food_dens_tlog,
                       method = "spearman", exact = FALSE)

cor_loadings <- cor.test(loading_food_dens, loading_food_dens_tlog,
                         method = "spearman", exact = FALSE)

tibble::tibble(
  Comparison = c("NIG2 scores", "NIG2 loadings"),
  Spearman_rho = c(unname(cor_scores$estimate), unname(cor_loadings$estimate)),
  p_value = c(cor_scores$p.value, cor_loadings$p.value))

nig2_cor <- cor.test(
  pca_check$Food_density$x[, "PC2"],
  pca_check$Food_density_tlog$x[, "PC2"],
  method = "spearman",
  exact = FALSE)

nig2_cor


# Correlation of PC2 loadings
nig2_loading_cor <- cor.test(
  pca_check$Food_density$rotation[, "PC2"],
  pca_check$Food_density_tlog$rotation[, "PC2"],
  method = "spearman",
  exact = FALSE)

nig2_loading_cor



