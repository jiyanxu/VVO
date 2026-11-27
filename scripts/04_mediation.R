# VVO/scripts/04_mediation.R
# 2026.10.22






# 0. Setup -----------
# Clean environment
rm(list = ls())

# Set global options
# Global options
options(stringsAsFactors = FALSE)

# Load libraries
library(tidyverse)
library(ggplot2)
library(dplyr)
library(tidyr)
library(purrr)
library(broom)

library(scales)

library(ggalluvial)

# (Optional) check package versions for reproducibility
sessionInfo()

# 1. Define paths, parameters ----------

# Define paths
data_dir <- "data_git"
data_tmp_dir <- file.path(data_dir, "tmp")
output_dir <- "revision_res"
fig_dir <- file.path(output_dir, "fig")
table_dir <- file.path(output_dir, "table")
scripts_dir <- "revision_scripts"


# Create directories if not exist
dir.create(data_tmp_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(table_dir, showWarnings = FALSE, recursive = TRUE)

# Define parameters
set.seed(123)

grpcol_diet <- c("omnivore" = "#a6611a",
                 "vegetarian" = "#80cdc1",
                 "vegan" = "#01665e")

# 2. Load data ------------
metadata <- readRDS(file.path(data_dir, "raw/metadata_update.rds"))
legend <- readRDS(file.path(data_dir, "raw/legend_update.rds"))

NIG_data <- readRDS("data_git/tmp_supp_all/NIG_data.rds")
NIG_food_dens <- NIG_data$food_dens

microbiome_count_data <- readRDS("data_git/tmp/microbiome_count_data.rds")
reps_bio <- readRDS(file.path(data_tmp_dir, "reps_bio.rds"))

biomarker_label_map <- legend %>%
  filter(type == "biomarker") %>%
  mutate(col_name = as.character(col_name)) %>%
  select(col_name, label) %>%
  tibble::deframe()

str(biomarker_label_map)



# 3. Each path -------------

## 3.1 Path a: NIG2 - genus ------------


### Part 1, main -------------
genus_unrarefied <- microbiome_count_data$genus$unrarefied
# 104 x 191

stopifnot(
  nrow(genus_unrarefied) == 104,
  all(rowSums(genus_unrarefied) > 0))

# Check sample IDs
stopifnot(setequal(
  rownames(genus_unrarefied),
  rownames(metadata)))


## 3.1.1 Genus filtering 

prev_min <- 0.10
mean_min <- 1e-4

# Relative abundance calculated from unrarefied genus counts
genus_rel <- sweep(genus_unrarefied,1,rowSums(genus_unrarefied),"/")

genus_filter <- genus_rel %>%
  as.data.frame() %>%
  summarise(across(everything(),list(
        prevalence = ~ mean(.x > 0, na.rm = TRUE),
        mean_abund = ~ mean(.x, na.rm = TRUE) ))) %>%
  pivot_longer(
    cols = everything(),
    names_to = c("genus", ".value"),
    names_pattern = "(.*)_(prevalence|mean_abund)") %>%
  filter(prevalence >= prev_min,
         mean_abund >= mean_min)

genus_keep <- genus_filter$genus

nrow(genus_filter)
# 108

genus_filter

## 3.1.2 CLR transformation 
clr_transform <- function(x, pseudocount = 1) {
  x <- as.matrix(x) + pseudocount
  log_x <- log(x)
  sweep(log_x, 1, rowMeans(log_x), FUN = "-")
}
### end ----

# CLR is calculated using the full unrarefied genus composition
genus_clr <- clr_transform(genus_unrarefied, pseudocount = 1)

# Retain filtered genera only after CLR transformation
genus_clr_keep <- genus_clr[ , genus_keep,  drop = FALSE]

# Long format + genus-wise standardization
genus_clr_long <- genus_clr_keep %>%
  as.data.frame() %>%
  rownames_to_column("sample_id") %>%
  pivot_longer(cols = -sample_id, names_to = "mic_name",values_to = "mic_value_clr") %>%
  group_by(mic_name) %>%
  mutate(mic_value_clr_z = as.numeric(scale(mic_value_clr)) ) %>%
  ungroup()

# QC
mic_stats_a <- genus_clr_long %>%
  group_by(mic_name) %>%
  summarise(
    mean_z = mean(mic_value_clr_z, na.rm = TRUE),
    sd_z = sd(mic_value_clr_z, na.rm = TRUE),
    n = sum(!is.na(mic_value_clr_z)),
    .groups = "drop")

summary(mic_stats_a$mean_z)
summary(mic_stats_a$sd_z)

## 3.1.3 Merge NIG scores and metadata

nig_scores <- NIG_food_dens$scores %>%
  select(sample_id,  NIG1,NIG2) %>%
  mutate(
    NIG1_z = as.numeric(scale(NIG1)),
    NIG2_z = as.numeric(scale(NIG2)))

meta_mediation <- metadata %>%
  rownames_to_column("sample_id") %>%
  left_join(nig_scores,  by = "sample_id" ) %>%
  mutate(Diet = factor(Diet,levels = c("omnivore","vegetarian", "vegan"), ordered = FALSE))

stopifnot(nrow(meta_mediation) == 104)

colSums(is.na(meta_mediation[c("Female","Age_year","BMI","dr1tkcal","NIG1_z", "NIG2_z", "Diet")]))

df_path_a <- genus_clr_long %>%
  left_join(meta_mediation %>%
              dplyr::select(sample_id,NIG1_z,  NIG2_z,  dr1tkcal, Diet, Female, Age_year, BMI),
            by = "sample_id")

cat("Rows:", nrow(df_path_a), "\n")
cat("Samples:", n_distinct(df_path_a$sample_id), "\n")
cat("Genera:", n_distinct(df_path_a$mic_name), "\n")

# Expected:
# Rows:    11232
# Samples: 104
# Genera:  108

## 3.1.4 Path a models 

results_path_a <- df_path_a %>%
  group_by(mic_name) %>%
  nest() %>%
  mutate(tidy = map(data, ~ lm(mic_value_clr_z ~ NIG2_z +NIG1_z +dr1tkcal +Diet +Female +Age_year +BMI,data = .x) %>%
                      broom::tidy())) %>%
  select(mic_name,tidy) %>%
  unnest(tidy)

effects_path_a <- results_path_a %>%
  filter(term == "NIG2_z") %>%
  ungroup() %>%
  mutate(p_adj = p.adjust(p.value,method = "BH")) %>%
  left_join(genus_filter,  by = c("mic_name" = "genus")) %>%
  arrange(p.value)

effects_path_a

# Nominal Path-a candidates
candidate_path_a <- effects_path_a %>%
  filter(p.value < 0.05)

nrow(candidate_path_a)
# 15

candidate_path_a_genera <- candidate_path_a %>%
  pull(mic_name)

effects_path_a %>%
  summarise(
    n_tested = n(),
    n_nominal = sum(p.value < 0.05),
    n_fdr05 = sum(p_adj < 0.05),
    n_fdr10 = sum(p_adj < 0.10))

# Expected:
# n_tested = 108
# n_nominal = 15
# n_fdr05 = 0
# n_fdr10 = 0

## 3.1.5 Figure data

mic_order_a <- candidate_path_a %>%
  arrange(estimate) %>%
  pull(mic_name)

heat_df_a <- candidate_path_a %>%
  transmute(mic_name = factor(mic_name, levels = mic_order_a), variable = "NIG2",  estimate,
            sig_label = case_when(
              p.value < 0.001 ~ "***",
              p.value < 0.01 ~ "**",
              p.value < 0.05 ~ "*",
              TRUE ~ ""))

heat_df_prev <- candidate_path_a %>%
  transmute(mic_name = factor(mic_name, levels = mic_order_a),
            variable = "Prevalence", prevalence)

heat_df_relabund <- candidate_path_a %>%
  transmute(mic_name = factor(mic_name, levels = mic_order_a),
            variable = "Relative abundance",
            mean_rel_abundance = mean_abund )

maxv_a <- max(abs(heat_df_a$estimate),na.rm = TRUE)
maxv_a

maxv_a_plot <- 0.5

p_heat_a <- ggplot(heat_df_a, aes(x = mic_name, y = variable, fill = estimate)) +
  geom_tile(color = "grey70",linewidth = 0.3) +
  geom_text(aes(label = sig_label), size = 3.8, color = "black") +
  scale_fill_gradient2(low = "#2166ac", mid = "grey98", high = "#b2182b", midpoint = 0,
    limits = c(-maxv_a_plot, maxv_a_plot),
    breaks = c(-maxv_a_plot, 0, maxv_a_plot),
    labels = scales::number_format(accuracy = 0.1),
    name = "Standardized\nregression coefficient" ) +
  labs(x = "Genera",y = NULL) +
  theme_minimal(base_size = 12, base_family = "sans") +
  theme(axis.text.x = element_text(size = 9,color = "black",face = "italic",
      angle = 45, hjust = 1, vjust = 1),
    axis.text.y = element_text(size = 11, color = "black"),
    axis.title.x = element_text(size = 11,color = "black"),
    legend.position = "right",
    legend.direction = "vertical",
    legend.title = element_text(size = 10),
    legend.text = element_text(size = 9),
    panel.grid = element_blank(),
    plot.margin = margin(50, 5, 5, 100)) +
  coord_equal()

p_heat_a

p_prev_a <- ggplot(heat_df_prev,aes(x = mic_name, y = variable, fill = prevalence)) +
  geom_tile(color = "grey70", linewidth = 0.3) +
  geom_text(aes(label = scales::number(prevalence * 100,accuracy = 1)),size = 3,color = "black") +
  scale_fill_gradient(low = "grey98", high = "grey30",limits = c(0, 1), breaks = c(0, 0.5, 1),
    labels = function(x) {scales::number(x * 100, accuracy = 1)},
    name = "Prevalence (%)") +
  labs(x = "Genera",y = NULL) +
  theme_minimal(base_size = 12, base_family = "sans") +
  theme(axis.text.x = element_text(size = 9,color = "black",face = "italic", angle = 45,hjust = 1,vjust = 1),
        axis.text.y = element_text(size = 11,color = "black"),
        axis.title.x = element_text(size = 11,color = "black"),
        legend.position = "right",
        legend.direction = "vertical",
        legend.title = element_text(size = 10),
        legend.text = element_text(size = 9),
        panel.grid = element_blank(),
        plot.margin = margin(50, 5, 5, 100)) +
  coord_equal()

p_prev_a


p_relabund_a <- ggplot(heat_df_relabund, aes(x = mic_name,y = variable, fill = mean_rel_abundance)) +
  geom_tile(color = "grey70", linewidth = 0.3) +
  geom_text(aes(label = scales::number(mean_rel_abundance * 100,accuracy = 0.01)),size = 2.3,color = "black") +
  scale_fill_gradient(low = "grey98",  high = "#1fbef4",
                      labels = function(x) {scales::number(x * 100, accuracy = 0.01)},
    name = "Mean relative\nabundance (%)") +
  labs(x = "Genera",y = NULL) +
  theme_minimal(base_size = 12, base_family = "sans") +
  theme(axis.text.x = element_text(size = 9,color = "black",face = "italic",angle = 45, hjust = 1,vjust = 1),
    axis.text.y = element_text(size = 11, color = "black"),
    axis.title.x = element_text(size = 11,color = "black"),
    legend.position = "right",
    legend.direction = "vertical",
    legend.title = element_text(size = 10),
    legend.text = element_text(size = 9),
    panel.grid = element_blank(),
    plot.margin = margin(50, 5, 5, 100)) +
  coord_equal()

p_relabund_a


## Plot size based on number of genera  
n_taxa_a <- n_distinct(heat_df_a$mic_name)
plot_w_a <- max(8, 0.28 * n_taxa_a)

plot_h_a <- 3.8

ggsave(file.path(fig_dir, "path_a_NIG2_heatmap.png"), p_heat_a, width = plot_w_a, height = plot_h_a,dpi = 300)
ggsave(file.path(fig_dir, "path_a_NIG2_heatmap.svg"), p_heat_a, width = plot_w_a, height = plot_h_a)

ggsave(file.path(fig_dir, "path_a_prevalence.png"), p_prev_a, width = plot_w_a, height = plot_h_a,dpi = 300)
ggsave(file.path(fig_dir, "path_a_prevalence.svg"), p_prev_a, width = plot_w_a, height = plot_h_a)

ggsave(file.path(fig_dir, "path_a_relative_abundance.png"), p_relabund_a, width = plot_w_a, height = plot_h_a, dpi = 300)
ggsave(file.path(fig_dir, "path_a_relative_abundance.svg"), p_relabund_a, width = plot_w_a, height = plot_h_a)


### Part 2, QC and supp tables -----------------

# 2.1 Abundance characteristics
# → Table SZ Part A
# 
# 2.2 Leave-one-out robustness
# → Table SZ Part B
# 
# 2.3 DFBETA / Cook's distance
#     → internal QC
# 
# 2.4 Detailed investigation of flagged genera
#     → internal QC / SMPL70
# 
# 2.5 Full 108-genus associations
#     → Table SA
    

# Use exactly the same model specification throughout Path a QC
path_a_formula <- mic_value_clr_z ~ NIG2_z + NIG1_z + dr1tkcal + Diet + Female + Age_year + BMI

## 2.1 Abundance characteristics of nominal Path-a genera 

candidate_abundance_qc <- genus_rel %>%
  as.data.frame() %>%
  rownames_to_column("sample_id") %>%
  dplyr::select(sample_id, all_of(candidate_path_a_genera)) %>%
  pivot_longer(cols = -sample_id, names_to = "mic_name",values_to = "rel_abundance") %>%
  group_by(mic_name) %>%
  summarise(
    n_nonzero = sum(rel_abundance > 0),
    prevalence = mean(rel_abundance > 0),
    mean_rel_abundance = mean(rel_abundance),
    max_rel_abundance = max(rel_abundance),
    max_fraction_total = max(rel_abundance) / sum(rel_abundance),
    .groups = "drop")

candidate_abundance_qc


abundance_qc_check <- candidate_path_a %>%
  ungroup() %>%
  dplyr::select(mic_name, prevalence_main = prevalence, mean_abund_main = mean_abund) %>%
  left_join(candidate_abundance_qc %>%
      dplyr::select(mic_name,prevalence_qc = prevalence,mean_abund_qc = mean_rel_abundance), by = "mic_name")

stopifnot(
  isTRUE(all.equal(abundance_qc_check$prevalence_main,abundance_qc_check$prevalence_qc)),
  isTRUE(all.equal(abundance_qc_check$mean_abund_main,abundance_qc_check$mean_abund_qc)))


path_a_supp_A <- candidate_path_a %>%
  ungroup() %>%
  dplyr::select(mic_name, estimate, std.error,p.value,p_adj) %>%
  left_join(candidate_abundance_qc, by = "mic_name") %>%
  mutate(
    prevalence_percent = prevalence * 100,
    mean_rel_abundance_percent = mean_rel_abundance * 100,
    max_rel_abundance_percent = max_rel_abundance * 100,
    max_fraction_total_percent = max_fraction_total * 100 ) %>%
  dplyr::select(mic_name, estimate, std.error,p.value,p_adj,n_nonzero,
    prevalence_percent, mean_rel_abundance_percent, max_rel_abundance_percent,max_fraction_total_percent) %>%
  arrange(p.value)

path_a_supp_A

write.csv(path_a_supp_A,file.path(table_dir, "path_a_supp_A.csv"),row.names = FALSE)

## Leave-one-out robustness analysis
run_path_a_loo <- function(dat) {fit_full <- lm(path_a_formula,data = dat)
  
  coef_full <- coef(summary(fit_full))
  beta_full <- coef_full["NIG2_z", "Estimate"]
  p_full <- coef_full["NIG2_z", "Pr(>|t|)"]
  
  loo_res <- map_dfr(seq_len(nrow(dat)),function(i) {
    fit_loo <- lm(path_a_formula, data = dat[-i, ])
    cc <- coef(summary(fit_loo))
    tibble(sample_removed = dat$sample_id[i],
        beta = cc["NIG2_z", "Estimate"],
        p = cc["NIG2_z", "Pr(>|t|)"]  )})
  
  tibble(
    beta_full = beta_full,
    p_full = p_full,
    beta_min = min(loo_res$beta),
    beta_max = max(loo_res$beta),
    max_abs_delta_beta = max(
      abs(loo_res$beta - beta_full)),
    direction_preserved = all(sign(loo_res$beta) == sign(beta_full)),
    proportion_p05 = mean(loo_res$p < 0.05))
}
### end --------

path_a_loo <- df_path_a %>%
  filter(mic_name %in% candidate_path_a_genera) %>%
  group_by(mic_name) %>%
  nest() %>%
  mutate(loo = map(data,run_path_a_loo)) %>%
  dplyr::select(mic_name,loo) %>%
  unnest(loo)

path_a_loo_supp <- path_a_loo %>%
  mutate(direction_preserved = if_else(direction_preserved,"Yes","No"),
    loo_p05_percent = proportion_p05 * 100) %>%
  dplyr::select(mic_name, beta_min, beta_max,max_abs_delta_beta,direction_preserved,loo_p05_percent) %>%
  arrange(desc(max_abs_delta_beta))

path_a_loo_supp

path_a_loo_table <- path_a_loo_supp %>%
  dplyr::select(mic_name, beta_min, beta_max, max_abs_delta_beta, direction_preserved,loo_p05_percent)

write.csv(path_a_loo_table, file.path(table_dir, "path_a_loo_supp.csv"),row.names = FALSE)


## Internal QC: DFBETA and Cook's distance  
path_a_influence <- df_path_a %>%
  filter(mic_name %in% candidate_path_a_genera) %>%
  group_by(mic_name) %>%
  nest() %>%
  mutate(influence = map(data,  ~ {
        fit <- lm(path_a_formula, data = .x)
        tibble(max_abs_dfbeta_NIG2 = max(abs(dfbetas(fit)[, "NIG2_z"]), na.rm = TRUE),
          n_influential_NIG2 = sum(abs(dfbetas(fit)[, "NIG2_z"]) > 2 / sqrt(nobs(fit)), na.rm = TRUE),
          max_cooks = max(cooks.distance(fit),na.rm = TRUE),
          n_cooks_gt_4n = sum(cooks.distance(fit) > 4 / nobs(fit),na.rm = TRUE))} )) %>%
  dplyr::select(mic_name, influence) %>%
  unnest(influence)

path_a_influence

## Automatically identify unstable genera
flagged_path_a_genera <- path_a_loo_supp %>%
  filter(direction_preserved == "No"|loo_p05_percent < 100) %>%
  pull(mic_name)

flagged_path_a_genera


get_path_a_loo_detail <- function(dat) {
  fit_full <- lm(path_a_formula,data = dat)
  beta_full <- coef(fit_full)["NIG2_z"]
  map_dfr(seq_len(nrow(dat)), function(i) {
    fit_loo <- lm(path_a_formula, data = dat[-i, ])
      cc <- coef(summary(fit_loo))
      tibble(
        sample_removed = dat$sample_id[i],
        beta = cc["NIG2_z", "Estimate"],
        p = cc["NIG2_z", "Pr(>|t|)"],
        beta_change = cc["NIG2_z", "Estimate"] - beta_full)})
}
### end ---------------

loo_detail_flagged <- df_path_a %>%
  filter(mic_name %in% flagged_path_a_genera) %>%
  group_by(mic_name) %>%
  nest() %>%
  mutate(loo = map(data,  get_path_a_loo_detail)) %>%
  dplyr::select(mic_name,  loo) %>%
  unnest(loo)

loo_detail_flagged %>%
  group_by(mic_name) %>%
  slice_max(abs(beta_change),n = 3, with_ties = FALSE )


## Optional: inspect a specific influential sample
check_sample_influence <- function(dat, sample) {
  fit <- lm(path_a_formula, data = dat)
  tibble(
    sample_id = dat$sample_id,
    NIG2_z = dat$NIG2_z,
    mic_value_clr_z = dat$mic_value_clr_z,
    leverage = hatvalues(fit),
    studentized_residual = rstudent(fit),
    cooks_d = cooks.distance(fit),
    dfbeta_NIG2 = dfbetas(fit)[, "NIG2_z"]) %>%
    filter(sample_id == sample)
}
### end ----------

df_path_a %>%
  filter(mic_name %in%  flagged_path_a_genera) %>%
  group_by(mic_name) %>%
  nest() %>%
  mutate(SMPL70 = map(data, ~ check_sample_influence(.x,"SMPL70"))) %>%
  dplyr::select(mic_name, SMPL70) %>%
  unnest(SMPL70)



## Supplementary Table SA - 
## NIG2, NIG1, energy intake and dietary group

path_a_diet_test <- df_path_a %>%
  group_by(mic_name) %>%
  nest() %>%
  mutate(diet_test = map(data,~ { fit <- lm(path_a_formula, data = .x)
        tab <- drop1(fit,  test = "F")
        tibble(Diet_F = tab["Diet", "F value"],
               Diet_p = tab["Diet", "Pr(>F)"] ) } ) ) %>%
  dplyr::select(mic_name,  diet_test) %>%
  unnest(diet_test)


path_a_dietary_terms <- results_path_a %>%
  ungroup() %>%
  filter(term %in%  c("NIG2_z", "NIG1_z", "dr1tkcal")) %>%
  dplyr::select(mic_name, term, estimate, std.error,p.value) %>%
  pivot_wider(names_from = term,values_from = c(estimate, std.error,p.value))

path_a_full_supp <- path_a_dietary_terms %>%
  left_join(path_a_diet_test, by = "mic_name") %>%
  mutate(NIG2_p_adj = p.adjust(p.value_NIG2_z,method = "BH"),
    NIG1_p_adj = p.adjust(p.value_NIG1_z,method = "BH"),
    energy_p_adj = p.adjust(p.value_dr1tkcal,method = "BH"),
    Diet_p_adj = p.adjust(Diet_p, method = "BH")) %>%
  arrange(p.value_NIG2_z)

path_a_full_supp

write.csv(path_a_full_supp, file.path(table_dir,"path_a_full_supp_SA.csv"), row.names = FALSE)


## optional 
p_path_a_extreme <- ggplot(df_path_a %>%  
                              filter(mic_name %in% c( "Enterobacter", "Enterobacteriaceae_g_un")),
                           aes(x = NIG2_z, y = mic_value_clr_z)) +
  geom_point() +
  geom_smooth(method = "lm", se = FALSE) +
  geom_text(data = ~ filter(.x, sample_id == "SMPL70"),
    aes(label = sample_id),   vjust = -0.8) +
  facet_wrap(~ mic_name, scales = "free_y") +
  theme_classic()

p_path_a_extreme

ggsave(file.path(fig_dir, "p_path_a_extreme.png"), p_path_a_extreme, width =7, height =5, dpi =300)

genus_unrarefied %>%
  as.data.frame() %>%
  rownames_to_column("sample_id") %>%
  filter(sample_id == "SMPL70") %>%
  dplyr::select(sample_id,Enterobacter, Enterobacteriaceae_g_un)

genus_rel %>%
  as.data.frame() %>%
  rownames_to_column("sample_id") %>%
  dplyr::select(sample_id, Enterobacter,Enterobacteriaceae_g_un) %>%
  arrange(desc(Enterobacter))

genus_rel %>%
  as.data.frame() %>%
  rownames_to_column("sample_id") %>%
  dplyr::select(sample_id,Enterobacter, Enterobacteriaceae_g_un) %>%
  arrange(desc(Enterobacteriaceae_g_un))




## 3.2 Path c: NIG2 - blood biomarkers ----------------

library(dplyr)
library(tidyr)
library(purrr)
library(broom)
library(e1071)
library(ggplot2)
library(scales)


## 3.2.0 Setup 

reps_bio <- readRDS(file.path(data_tmp_dir, "reps_bio.rds"))
bio_keep <- reps_bio

path_c_formula <- bio_value_z ~  NIG2_z + NIG1_z + dr1tkcal + Diet + Female + Age_year + BMI


### Part 1, main --------------

## 3.2.1 Primary Path c analysis: raw-z biomarkers
bio_raw_long <- meta_mediation %>%
  dplyr::select(sample_id,all_of(bio_keep), NIG2_z, NIG1_z, dr1tkcal, Diet, Female, Age_year, BMI) %>%
  pivot_longer(cols = all_of(bio_keep), names_to = "bio_name",values_to = "bio_value_raw") %>%
  group_by(bio_name) %>%
  mutate(bio_value_z = as.numeric(scale(bio_value_raw))) %>%
  ungroup()

cat("Rows:", nrow(bio_raw_long), "\n")
cat("Samples:", n_distinct(bio_raw_long$sample_id), "\n")
cat("Biomarkers:", n_distinct(bio_raw_long$bio_name), "\n")


## Fit 43 primary models
models_path_c_raw <- bio_raw_long %>%
  group_by(bio_name) %>%
  nest() %>%
  mutate(fit_raw = map(data,~ lm(path_c_formula, data = .x)))

results_path_c_raw <- models_path_c_raw %>%
  mutate(tidy_raw = map(fit_raw, broom::tidy),
         n_model = map_int(fit_raw, nobs)) %>%
  dplyr::select(bio_name,  n_model,  tidy_raw) %>%
  unnest(tidy_raw)

# Extract Path c = NIG2 coefficient
effects_path_c_raw <- results_path_c_raw %>%
  filter(term == "NIG2_z") %>%
  ungroup() %>%
  mutate(p_adj = p.adjust(p.value, method = "BH")) %>%
  arrange(p.value)

effects_path_c_raw %>%
  summarise(
    n_tested = n(),
    n_nominal = sum(p.value < 0.05),
    n_fdr05 = sum(p_adj < 0.05),
    n_fdr10 = sum(p_adj < 0.10) )


# Primary candidate biomarkers
candidate_path_c_raw <- effects_path_c_raw %>%
  filter(p.value < 0.05)

candidate_path_c_raw

candidate_path_c_raw_biomarkers <- candidate_path_c_raw %>%
  pull(bio_name)

candidate_path_c_raw_biomarkers

## 3.2.2 Primary-model diagnostics 
## INTERNAL QC + basis for targeted-log sensitivity
diagnostics_path_c_raw <- models_path_c_raw %>%
  mutate(diagnostics = map(fit_raw, ~ tibble(
    residual_skewness_raw = e1071::skewness(residuals(.x),  na.rm = TRUE, type = 2),
        max_cooks_raw = max(cooks.distance(.x), na.rm = TRUE)) )) %>%
  dplyr::select(bio_name, diagnostics) %>%
  unnest(diagnostics) %>%
  arrange(desc(residual_skewness_raw))

diagnostics_path_c_raw


bio_tlog_vars <- diagnostics_path_c_raw %>%
  filter(residual_skewness_raw > 1) %>%
  pull(bio_name)

length(bio_tlog_vars)
bio_tlog_vars


biomarker_legend <- legend %>%
  filter(type == "biomarker") %>%
  dplyr::select(
    bio_name = col_name,
    display_label = label,
    full_name = full_label)

path_c_primary_supp <- effects_path_c_raw %>%
  left_join(biomarker_legend, by = "bio_name") %>%
  dplyr::select(bio_name, display_label,full_name,n_model,estimate, std.error,p.value,p_adj) %>%
  arrange(p.value)

path_c_primary_supp

write.csv(path_c_primary_supp, file.path(table_dir,"path_c_primary_raw_all_biomarkers.csv"),row.names = FALSE)



path_c_raw_qc %>%
  filter(bio_name %in% candidate_path_c_raw_biomarkers)

## 3.2.3 Main figure: primary raw-z Path c results 
## OUTPUT: MAIN FIGURE

biom_order_c <- candidate_path_c_raw %>%
  arrange(estimate) %>%
  pull(bio_name)

heat_df_c_main <- candidate_path_c_raw %>%
  mutate(bio_name = factor(bio_name, levels = biom_order_c),
    sig_label = case_when(
      p.value < 0.001 ~ "***",
      p.value < 0.01  ~ "**",
      p.value < 0.05  ~ "*",
      TRUE            ~ ""),
    variable = "Path c")

biomarker_label_map_sub <- biomarker_label_map[biom_order_c]

p_heat_c_main <- ggplot(heat_df_c_main, aes(x = variable,  y = bio_name, fill = estimate)) +
  geom_tile(color = "grey70", linewidth = 0.3) +
  geom_text(aes(label = sig_label), size = 3.8, color = "black") +
  scale_fill_gradient2(low = "#2166ac", mid = "grey98", high = "#b2182b", midpoint = 0,    
                       limits = c(-0.5, 0.5), breaks = c(-0.5, 0, 0.5), labels = number_format(accuracy = 0.1),
                       name = "Standardized\nregression coefficient") +
  scale_y_discrete(labels = biomarker_label_map_sub) +
  labs(x = NULL,y = "Biomarkers") +
  theme_minimal(base_size = 12, base_family = "sans") +
  theme(axis.text.y = element_text(size = 10, color = "black"),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.title.y = element_text(size = 11,color = "black"),
    panel.grid = element_blank(),
    legend.position = "right",
    plot.margin = margin(10, 10, 10, 80)) +
  coord_equal()

p_heat_c_main


ggsave(file.path(fig_dir, "path_c_primary_raw_heatmap.png"),p_heat_c_main,
       width = 4.5, height = max(3.5, 0.55 * length(biom_order_c)),  dpi = 300)

ggsave(file.path(fig_dir, "path_c_primary_raw_heatmap.svg"),p_heat_c_main,
       width = 4.5, height = max(3.5, 0.55 * length(biom_order_c)))



### Part 2, QC and supp tables ---------------

## 3.2.5 Targeted-log sensitivity analysis 
## SUPPLEMENTARY ANALYSIS

target_log <- function(x) {
  
  if (any(x < 0, na.rm = TRUE)) {stop("Negative values detected.")}
  if (all(x > 0, na.rm = TRUE)) {return(log(x))}
  
  positive_values <- x[x > 0 & !is.na(x)]
  
  if (length(positive_values) == 0) {stop("Variable contains no positive values.")}
  
  pseudocount <- min(positive_values) / 2
  log(x + pseudocount)}
### end ----

bio_tlog_wide <- meta_mediation %>%
  dplyr::select(sample_id,all_of(bio_keep)) %>%
  mutate(across(all_of(bio_tlog_vars),target_log))

bio_tlog_long <- bio_tlog_wide %>%
  pivot_longer(cols = -sample_id, names_to = "bio_name",values_to = "bio_value_tlog") %>%
  group_by(bio_name) %>%
  mutate(bio_value_z = as.numeric(scale(bio_value_tlog))) %>%  
  ungroup()

df_path_c_tlog <- bio_tlog_long %>%
  left_join(meta_mediation %>%
      dplyr::select(sample_id,NIG2_z,NIG1_z,dr1tkcal,Diet,Female,Age_year,BMI),
      by = "sample_id")


# Fit same model specification
models_path_c_tlog <- df_path_c_tlog %>%
  group_by(bio_name) %>%
  nest() %>%
  mutate(fit_tlog = map(data,  ~ lm(path_c_formula, data = .x))
  )

results_path_c_tlog <- models_path_c_tlog %>%
  mutate(tidy_tlog = map(fit_tlog,  broom::tidy ),
    n_model = map_int(fit_tlog, nobs)) %>%
  dplyr::select(bio_name,n_model,tidy_tlog) %>%
  unnest(tidy_tlog)

effects_path_c_tlog <- results_path_c_tlog %>%
  filter(term == "NIG2_z") %>%
  ungroup() %>%
  mutate(p_adj = p.adjust(p.value,method = "BH")) %>%
  arrange(p.value)



## 3.2.6 Compare primary raw-z and targeted-log specifications 
## OUTPUT: SUPPLEMENTARY TABLE

path_c_compare <- effects_path_c_raw %>%
  dplyr::select(bio_name, beta_raw = estimate,p_raw = p.value,FDR_raw = p_adj) %>%
  left_join(effects_path_c_tlog %>%
      dplyr::select(bio_name, beta_tlog = estimate, p_tlog = p.value,FDR_tlog = p_adj), by = "bio_name") %>%
  left_join(diagnostics_path_c_raw %>%
      dplyr::select(bio_name, residual_skewness_raw), by = "bio_name") %>%
  left_join(biomarker_legend, by = "bio_name") %>%
  mutate(transformed = bio_name %in% bio_tlog_vars,
    primary_candidate = bio_name %in% candidate_path_c_raw_biomarkers) %>%
  dplyr::select(bio_name,  display_label, full_name,residual_skewness_raw,transformed, primary_candidate,
    beta_raw, p_raw,FDR_raw,beta_tlog,p_tlog,FDR_tlog) %>%
  arrange(p_raw)

path_c_compare

write.csv(path_c_compare, file.path(table_dir,"path_c_raw_vs_targeted_log_all_biomarkers.csv"), row.names = FALSE)


## QC: unchanged biomarkers must produce identical results
path_c_identity_check <- path_c_compare %>%
  filter(!transformed) %>%
  summarise(max_beta_difference = max(abs(beta_raw - beta_tlog)),
            max_p_difference =max(abs(p_raw - p_tlog)))

path_c_identity_check

stopifnot(
  path_c_identity_check$max_beta_difference < 1e-12,
  path_c_identity_check$max_p_difference < 1e-12)

path_c_compare_nominal <- path_c_compare %>%
  filter(p_raw < 0.05 | p_tlog < 0.05)

path_c_compare_nominal




## * 3.2.9 Supplementary figure: raw vs targeted-log 
## OUTPUT: SUPPLEMENTARY FIGURE
## Fixed primary candidate set defined by raw-z analysis

heat_df_c_sens <- path_c_compare %>%
  filter(bio_name %in%  candidate_path_c_raw_biomarkers) %>%
  dplyr::select(bio_name, beta_raw, p_raw, beta_tlog,p_tlog) %>%
  pivot_longer(cols = c(beta_raw, beta_tlog), names_to = "version",values_to = "estimate") %>%
  mutate(p.value = case_when(version == "beta_raw" ~ p_raw,  version == "beta_tlog" ~ p_tlog),
    version = recode(version, beta_raw = "Raw", beta_tlog = "Targeted log"),
    version = factor(version, levels = c("Raw", "Targeted log")),
    bio_name = factor(bio_name, levels = biom_order_c),
    sig_label = case_when(
      p.value < 0.001 ~ "***",
      p.value < 0.01  ~ "**",
      p.value < 0.05  ~ "*",
      TRUE            ~ ""))


p_heat_c_sens <- ggplot(heat_df_c_sens, aes(x = version,y = bio_name, fill = estimate)) +
  geom_tile(color = "grey70",linewidth = 0.3) +
  geom_text(aes(label = sig_label), size = 3.8, color = "black") +
  scale_fill_gradient2(low = "#2166ac", mid = "grey98", high = "#b2182b",
                       midpoint = 0,limits = c(-0.5, 0.5),breaks = c(-0.5, 0, 0.5),
                       labels = number_format(accuracy = 0.1),
    name ="Standardized\nregression coefficient") +
  scale_y_discrete(labels = biomarker_label_map_sub) +
  labs(x = NULL, y = "Biomarkers") +
  theme_minimal(base_size = 12, base_family = "sans") +
  theme(axis.text.y = element_text(size = 10, color = "black"),
        axis.text.x = element_text(size = 10, color = "black"),
        axis.title.y = element_text(size = 11, color = "black"),
        panel.grid = element_blank(),
        legend.position = "right",
        plot.margin = margin(10, 10, 10, 80)) +
  coord_equal()

p_heat_c_sens


ggsave(file.path(fig_dir, "path_c_raw_vs_targeted_log_sensitivity.png"), p_heat_c_sens,
       width = 6, height = max(3.5, 0.55 * length(biom_order_c)), dpi = 300)

ggsave(file.path(fig_dir, "path_c_raw_vs_targeted_log_sensitivity.svg"), p_heat_c_sens,
       width = 6, height = max(3.5, 0.55 * length(biom_order_c)))


## 3.3 Path b: genus - biomarker associations ----------------

library(dplyr)
library(tidyr)
library(purrr)
library(broom)
library(ggplot2)
library(scales)


## 3.3.0 Setup
## Candidate sets are fixed by primary Path a and Path c analyses

keep_for_b_mic <- candidate_path_a_genera
keep_for_b_biom <- candidate_path_c_raw_biomarkers

length(keep_for_b_mic)   # 15
length(keep_for_b_biom)  # 5

keep_for_b_biom
# lab_scrp, lab_MCV, lab_niacin, lab_FT4, lab_FERI

path_b_formula <- biom_value_z ~
  mic_value_clr_z + NIG2_z + NIG1_z + dr1tkcal + Diet +
  Female + Age_year + BMI

# 3.3.1 Prepare Path b data
genus_path_b <- df_path_a %>%
  filter(mic_name %in% keep_for_b_mic) %>%
  dplyr::select(sample_id, mic_name, mic_value_clr_z) %>%
  distinct()

cat(
  "Samples:", n_distinct(genus_path_b$sample_id),
  "\nGenera:", n_distinct(genus_path_b$mic_name),
  "\nRows:", nrow(genus_path_b), "\n")

stopifnot(
  n_distinct(genus_path_b$mic_name) == 15,
  !anyDuplicated(genus_path_b[c("sample_id", "mic_name")]))

biom_path_b_raw <- bio_raw_long %>%
  filter(bio_name %in% keep_for_b_biom) %>%
  transmute(sample_id, bio_name, biom_value_z = bio_value_z, biom_version = "raw_z")

biom_path_b_tlog <- bio_tlog_long %>%
  filter(bio_name %in% keep_for_b_biom) %>%
  transmute(sample_id,bio_name,biom_value_z = bio_value_z,biom_version = "tlog_z")

biom_path_b_both <- bind_rows(biom_path_b_raw,biom_path_b_tlog)

path_b_covariates <- meta_mediation %>%
  dplyr::select(sample_id,NIG2_z, NIG1_z,dr1tkcal,Diet,Female,Age_year, BMI)

df_path_b <- biom_path_b_both %>%
  left_join(genus_path_b, by = "sample_id") %>%
  left_join(path_b_covariates,by = "sample_id") %>%
  filter(!is.na(bio_name),!is.na(mic_name))

# 3.3.2 Minimal QC
pair_counts_path_b <- df_path_b %>%
  group_by(biom_version,bio_name, mic_name) %>%
  summarise(n_rows = n(),  
            n_complete = sum(complete.cases(
              biom_value_z, mic_value_clr_z,NIG2_z, NIG1_z,dr1tkcal,Diet,Female,Age_year,BMI)),
    .groups = "drop")

pair_counts_path_b %>%
  group_by(biom_version) %>%
  summarise(
    n_pairs = n(),
    min_n = min(n_complete),
    median_n = median(n_complete),
    max_n = max(n_complete),
    .groups = "drop")

# Expected: 75 pairs per specification
stopifnot(all(pair_counts_path_b %>% count(biom_version) %>% pull(n) == 75))


# 3.3.3 Fit Path b models
models_path_b <- df_path_b %>%
  group_by(biom_version,bio_name,mic_name) %>%
  nest() %>%
  mutate(fit = map(data,~ lm(path_b_formula, data = .x)),
         n_model = map_int(fit, nobs),
         tidy = map(fit, broom::tidy))

results_path_b <- models_path_b %>%
  dplyr::select(biom_version, bio_name, mic_name,n_model,tidy) %>%
  unnest(tidy)

effects_path_b <- results_path_b %>%
  filter(term == "mic_value_clr_z") %>%
  ungroup() %>%
  group_by(biom_version) %>%
  mutate(p_adj = p.adjust(p.value,method = "BH")) %>%
  ungroup()


### Part 1, main --------------

# 3.3.4 PRIMARY Path b results
## PRIMARY ANALYSIS

effects_path_b_raw <- effects_path_b %>%
  filter(biom_version == "raw_z") %>%
  arrange(p.value)

effects_path_b_raw %>%
  summarise(
    n_tests = n(),
    n_nominal = sum(p.value < 0.05),
    n_fdr05 = sum(p_adj < 0.05),
    n_fdr10 = sum(p_adj < 0.10))

effects_path_b_raw %>%
  filter(p.value < 0.05)

## SENSITIVITY ANALYSIS

effects_path_b_tlog <- effects_path_b %>%
  filter(biom_version == "tlog_z") %>%
  arrange(p.value)

effects_path_b_tlog %>%
  summarise(
    n_tests = n(),
    n_nominal = sum(p.value < 0.05),
    n_fdr05 = sum(p_adj < 0.05),
    n_fdr10 = sum(p_adj < 0.10))

# 3.3.5 MAIN FIGURE: raw-z Path b
## OUTPUT: MAIN FIGURE

mic_order_b <- candidate_path_a %>%
  arrange(estimate) %>%
  pull(mic_name)

biom_order_b <- candidate_path_c_raw %>%
  arrange(estimate) %>%
  pull(bio_name)

heat_df_b_main <- effects_path_b_raw %>%
  mutate(mic_name = factor(mic_name,levels = mic_order_b),
    bio_name = factor(bio_name,levels = biom_order_b),
    sig_label = case_when(
      p.value < 0.001 ~ "***",
      p.value < 0.01  ~ "**",
      p.value < 0.05  ~ "*",
      TRUE            ~ ""))

max(abs(heat_df_b_main$estimate), na.rm = TRUE)
# 0.245


maxv_b_plot <- 0.5

p_heat_b_main <- ggplot(heat_df_b_main, aes(x = mic_name, y = bio_name, fill = estimate)) +
  geom_tile(color = "grey90",linewidth = 0.2) +
  geom_tile(data = heat_df_b_main %>%  filter(p.value < 0.05),fill = NA,color = "black",linewidth = 0.4) +
  geom_text(aes(label = sig_label), size = 3.5, color = "black") +
  scale_fill_gradient2(low = "#2166ac",mid = "white",high = "#b2182b",midpoint = 0,
    limits = c(-maxv_b_plot, maxv_b_plot),
    breaks = c(-maxv_b_plot, 0, maxv_b_plot),
    labels = number_format(accuracy = 0.1),
    name = "Standardized\nregression coefficient") +
  scale_y_discrete(labels = biomarker_label_map) +
  labs(x = "Genera",y = "Biomarkers") +
  theme_minimal(base_size = 12, base_family = "sans") +
  theme(axis.text.x = element_text(angle = 45,hjust = 1,vjust = 1,face = "italic"),
    axis.text.y = element_text(color = "black"),
    panel.grid = element_blank(),
    legend.position = "bottom") +
  coord_equal()

p_heat_b_main

ggsave(file.path(fig_dir, "path_b_primary_raw_heatmap.png"),p_heat_b_main, width = 8, height = 5,  dpi = 300)
ggsave(file.path(fig_dir, "path_b_primary_raw_heatmap.svg"),p_heat_b_main, width = 8, height = 5)



### Part 2, QC and supp tables ---------------

# 3.3.6 SUPPLEMENT: raw vs targeted-log table

## OUTPUT: SUPPLEMENTARY TABLE SD
path_b_compare <- effects_path_b %>%
  dplyr::select(biom_version, bio_name, mic_name, n_model,estimate, std.error,p.value,p_adj) %>%
  pivot_wider(names_from = biom_version,
              values_from = c(n_model,estimate, std.error,p.value,p_adj)) %>%
  mutate(transformed = bio_name %in% bio_tlog_vars,
    direction_consistent = sign(estimate_raw_z) == sign(estimate_tlog_z),
    beta_difference =  estimate_tlog_z -  estimate_raw_z)

path_b_compare <- path_b_compare %>%
  left_join(biomarker_legend,  by = "bio_name") %>%
  dplyr::select(mic_name,bio_name,display_label,full_name,transformed,
    n_model_raw_z,  estimate_raw_z, std.error_raw_z, p.value_raw_z, p_adj_raw_z,  
    n_model_tlog_z, estimate_tlog_z, std.error_tlog_z, p.value_tlog_z,  p_adj_tlog_z,
    direction_consistent, beta_difference) %>%
  arrange(bio_name, p.value_raw_z,mic_name)

path_b_compare

path_b_supp <- path_b_compare %>%
  dplyr::select(mic_name, bio_name, display_label,full_name,transformed, n_model_raw_z,
    estimate_raw_z, std.error_raw_z, p.value_raw_z,p_adj_raw_z,
    estimate_tlog_z, std.error_tlog_z, p.value_tlog_z, p_adj_tlog_z)

write.csv(path_b_supp,file.path(table_dir,"Table_SD_path_b_raw_vs_targeted_log.csv"),row.names = FALSE)


# 3.3.7 Internal sensitivity QC
## INTERNAL QC
## Non-transformed biomarkers must yield identical results
path_b_identity_check <- path_b_compare %>%
  filter(!transformed) %>%
  summarise(max_beta_difference = max(abs(estimate_raw_z -estimate_tlog_z), na.rm = TRUE),
    max_p_difference = max(abs(p.value_raw_z -p.value_tlog_z), na.rm = TRUE))

path_b_identity_check

stopifnot(
  path_b_identity_check$max_beta_difference < 1e-12,
  path_b_identity_check$max_p_difference < 1e-12)




# 4. Mediation: NIG2 -> genus -> biomarker ----------------

library(tidyverse)
library(mediation)
library(ggplot2)
library(patchwork)

source(file.path(scripts_dir, "mediation_utils.R"))


## Part 1, main --------------

# Prepare the fixed 15-genus x 5-biomarker task set
mediat_list <- df_path_b %>%
  distinct(biom_version, bio_name, mic_name) %>%
  mutate(x_name = "NIG2") %>%
  dplyr::select(biom_version, x_name, mic_name, bio_name) %>%
  arrange(biom_version, bio_name, mic_name)

mediat_list %>% count(biom_version)

stopifnot(
  nrow(mediat_list) == 150,
  all(table(mediat_list$biom_version) == 75))

# Prepare mediation data
mediat_data <- df_path_b %>%
  transmute(biom_version, sample_id, x_name = "NIG2", x_value_z = NIG2_z,
    mic_name, mic_value_z = mic_value_clr_z, bio_name, biom_value_z,
    NIG1_z, dr1tkcal, Diet, Female, Age_year, BMI)

mediat_data %>%
  count(biom_version, bio_name, mic_name) %>%
  summarise(min_n = min(n), median_n = median(n),max_n = max(n))

# Primary forward mediation
# raw_z = primary analysis; tlog_z = sensitivity specification
med_forward <- mediation_analysis(
  data_df = mediat_data,
  list_df = mediat_list,
  direction = "forward",
  analysis_label = "primary",
  my_sims = 1000,
  output_suffix = "1000")

res_forward <- med_forward$results
# or:
res_forward <- readRDS(file.path(output_dir, "mediation_forward_primary_1000/mediation_results.RDS"))

# BH correction separately within raw-z and targeted-log specifications
res_forward_adj <- res_forward %>%
  group_by(biom_version) %>%
  mutate(ACME_FDR = p.adjust(ACME_P_Value,method = "BH")) %>%
  ungroup()

# Overall forward summary
res_forward_adj %>%
  group_by(biom_version) %>%
  summarise(
    n_tests = n(),
    n_success = sum(Status == "Success"),
    n_ACME_nominal = sum(ACME_P_Value < 0.05, na.rm = TRUE),
    n_ACME_FDR05 = sum(ACME_FDR < 0.05, na.rm = TRUE),
    n_ACME_FDR10 = sum(ACME_FDR < 0.10, na.rm = TRUE),
    .groups = "drop")

# Primary main results are defined only from raw-z
main_acme <- res_forward_adj %>%
  filter(biom_version == "raw_z", Status == "Success",ACME_P_Value < 0.05) %>%
  arrange(ACME_P_Value)


# Main Fig. 4c: alluvial plot of nominal forward mediation results

library(ggalluvial)
library(ggnewscale)

alluvial_df <- main_acme %>%
  left_join(biomarker_legend %>%
      dplyr::select(bio_name, display_label), by = c("Outcome" = "bio_name")) %>%
  mutate(Exposure = "NIG2",
    # Display labels with line breaks for long genus names
    Mediator_label = dplyr::recode(
      Mediator,
      "Clostridium_sensu_stricto_1" =
        "Clostridium\nsensu\nstricto 1",
      "Eubacterium_ventriosum_group" =
        "Eubacterium\nventriosum\ngroup",
      "Eubacterium_coprostanoligenes_group_uncultured" =
        "Eubacterium\ncoprostanoligenes\ngroup",
      .default = str_replace_all(Mediator, "_", " ")
    ),
    
    Outcome_label = display_label,
    weight = abs(ACME_Estimate),
    
    direction = if_else(ACME_Estimate > 0, "Positive","Negative")) %>%
  mutate(Mediator_label = forcats::fct_reorder(Mediator_label,weight, .desc = TRUE),
         Outcome_label = forcats::fct_reorder(Outcome_label, weight, .desc = TRUE))


p_alluvial <- ggplot(alluvial_df, aes(axis1 = Exposure,axis2 = Mediator_label, axis3 = Outcome_label, y = weight)) +
  # Ribbon width represents |ACME|
  geom_alluvium(aes(fill = direction),width = 0.16, knot.pos = 0.42,alpha = 0.23, color = "white", linewidth = 0.6) +
  scale_fill_manual(values = c("Positive" = "#ef8a62","Negative" = "#67a9cf"),name = "ACME direction") +
  ggnewscale::new_scale_color() +
  # Wider strata to accommodate genus labels
  geom_stratum(aes(color = factor(after_stat(x))),width = 0.48,fill = "white",linewidth = 1.1) +
  scale_color_manual(values = c("1" = "#3998abff","2" = "#f28e2bff","3" = "#7b6fa6ff"), guide = "none") +
  geom_text(stat = "stratum", aes(label = after_stat(stratum)), size = 3.5, lineheight = 0.95,  
            family = "sans", color = "black") +
  scale_x_discrete(limits = c("Dietary feature","Genus","Biomarkers"),
                   expand = c(0.16, 0.03)) +
  labs(x = NULL,y = NULL) +
  theme_void(base_size = 14,base_family = "sans") +
  theme(axis.text.x = element_text(size = 12, face = "plain", color = "black",margin = margin(t = 5)),
        legend.position = "bottom",
        legend.title = element_text(size = 11,face = "plain"),
        legend.text = element_text(size = 10),
        plot.margin = margin(t = 10,r = 20,b = 10,l = 20))

p_alluvial

ggsave(file.path(fig_dir, "p_alluvial_1120.png"), p_alluvial, width = 6, height = 4,  bg = "white", dpi = 300)
ggsave(file.path(fig_dir, "p_alluvial_1120.svg"), p_alluvial, width = 6, height = 4,  bg = "white" )




## Part 2, QC and supp tables ---------------

# Check model completion
res_forward_adj %>%
  count(biom_version, Status)

res_forward_adj %>%
  filter(Status != "Success") %>%
  dplyr::select(biom_version, Mediator, Outcome, N_Samples, Status)

# Compare raw-z and targeted-log forward mediation internally
forward_compare <- res_forward_adj %>%
  filter(Status == "Success") %>%
  dplyr::select(biom_version,  Mediator,Outcome,Path_B_Estimate,Path_B_P_Value,
    ACME_Estimate,ACME_Lower_CI,ACME_Upper_CI,ACME_P_Value,ACME_FDR,
    ADE_Estimate, Total_Effect_Estimate,Proportion_Mediated) %>%
  pivot_wider(
    names_from = biom_version,
    values_from = c(Path_B_Estimate,Path_B_P_Value,
      ACME_Estimate,ACME_Lower_CI,ACME_Upper_CI,ACME_P_Value, ACME_FDR,
      ADE_Estimate, Total_Effect_Estimate,Proportion_Mediated)) %>%
  mutate(ACME_direction_consistent =  sign(ACME_Estimate_raw_z) ==  sign(ACME_Estimate_tlog_z),
    ACME_abs_difference =  abs(ACME_Estimate_raw_z -ACME_Estimate_tlog_z) )

# MCV and FT4 were not transformed and should be identical
forward_compare %>%
  filter(Outcome %in% c("lab_MCV", "lab_FT4")) %>%
  summarise(
    max_path_b_diff = max(abs(Path_B_Estimate_raw_z - Path_B_Estimate_tlog_z), na.rm = TRUE),
    max_ACME_diff = max(abs(ACME_Estimate_raw_z - ACME_Estimate_tlog_z), na.rm = TRUE),
    max_ACME_p_diff = max(abs(ACME_P_Value_raw_z - ACME_P_Value_tlog_z), na.rm = TRUE))

# Supplementary Table SE:
# complete forward mediation results for raw-z and targeted-log specifications
med_forward_supp <- res_forward_adj %>%
  left_join(biomarker_legend,  by = c("Outcome" = "bio_name")) %>%
  dplyr::select(biom_version, Mediator, Outcome, display_label, full_name,N_Samples,
    Path_A_Estimate, Path_A_P_Value, Path_B_Estimate, Path_B_P_Value,
    ACME_Estimate, ACME_Lower_CI, ACME_Upper_CI, ACME_P_Value, ACME_FDR,
    ADE_Estimate, Total_Effect_Estimate,Proportion_Mediated, Status) %>%
  arrange(biom_version,  ACME_P_Value)

write_csv(med_forward_supp, file.path(table_dir,"Table_SE_forward_mediation.csv"))

# Reverse-order mediation is exploratory and supplementary only
med_reverse <- mediation_analysis(
  data_df = mediat_data,
  list_df = mediat_list,
  direction = "reverse",
  analysis_label = "primary",
  my_sims = 1000,
  output_suffix = "1000")

res_reverse_adj <- med_reverse$results %>%
  group_by(biom_version) %>%
  mutate(ACME_FDR = p.adjust(ACME_P_Value,method = "BH")) %>%
  ungroup()

res_reverse_adj %>%
  group_by(biom_version) %>%
  summarise(
    n_tests = n(),
    n_success = sum(Status == "Success"),
    n_ACME_nominal = sum(ACME_P_Value < 0.05, na.rm = TRUE),
    n_ACME_FDR05 = sum(ACME_FDR < 0.05, na.rm = TRUE),
    n_ACME_FDR10 = sum(ACME_FDR < 0.10, na.rm = TRUE),
    .groups = "drop")

# Supplementary Table SF:
# complete exploratory reverse-order mediation results
med_reverse_supp <- res_reverse_adj %>%
  left_join(biomarker_legend,  by = c("Mediator" = "bio_name")) %>%
  dplyr::select(biom_version, Mediator,  display_label, full_name,Outcome,
    Path_A_Estimate,Path_A_P_Value,Path_B_Estimate,Path_B_P_Value,
    ACME_Estimate,ACME_Lower_CI,ACME_Upper_CI,ACME_P_Value,ACME_FDR,
    ADE_Estimate, Total_Effect_Estimate,Proportion_Mediated,Status) %>%
  arrange(biom_version, ACME_P_Value)

write_csv(med_reverse_supp, file.path(table_dir,"Table_SF_reverse_mediation.csv"))

# Compare nominal forward and reverse results in the primary raw-z specification
forward_nominal_pairs <- res_forward_adj %>%
  filter(biom_version == "raw_z",  Status == "Success", ACME_P_Value < 0.05) %>%
  transmute(mic_name = Mediator,bio_name = Outcome, forward_nominal = TRUE)

reverse_nominal_pairs <- res_reverse_adj %>%
  filter( biom_version == "raw_z",Status == "Success",ACME_P_Value < 0.05 ) %>%
  transmute(mic_name = Outcome, bio_name = Mediator,reverse_nominal = TRUE)

forward_reverse_overlap <- full_join(forward_nominal_pairs,reverse_nominal_pairs, by = c("mic_name", "bio_name")) %>%
  mutate(forward_nominal = replace_na(forward_nominal, FALSE),
    reverse_nominal = replace_na(reverse_nominal, FALSE))

forward_reverse_overlap


# Prepare reviewer-targeted sensitivity covariates
supp_daily_wide <- readRDS("data_git/tmp_supp_all/supp_daily_wide.rds")

meta_mediation_sens <- meta_mediation %>%
  left_join(supp_daily_wide,by = "sample_id") %>%
  mutate(B12_supp_use = factor(if_else(dr1tvitb12_supp_daily > 0, "yes","no"), levels = c("no", "yes")),
         iodine_supp_use = factor(if_else(dr1tiodine_supp_daily > 0, "yes", "no"), levels = c("no", "yes")) )

table(meta_mediation_sens$B12_supp_use)
# no yes 
# 43  61
table(meta_mediation_sens$iodine_supp_use)
# no yes 
# 85  19 


sens_covariates <- meta_mediation_sens %>%
  dplyr::select(sample_id,lab_mma,lab_HT2,dr1talc,dr1tiodine,B12_supp_use,iodine_supp_use)

mediat_data_sens <- mediat_data %>%
  left_join(sens_covariates,  by = "sample_id")

# Targeted sensitivity is restricted to the four nominal primary forward results
targeted_paths <- main_acme %>%
  transmute(mic_name = Mediator,bio_name = Outcome) %>%
  filter(bio_name %in%  c("lab_MCV", "lab_FT4"))

stopifnot(
  nrow(targeted_paths) == 4,
  sum(targeted_paths$bio_name == "lab_MCV") == 3,
  sum(targeted_paths$bio_name == "lab_FT4") == 1
)

mediat_list_MCV_targeted <- mediat_list %>%
  filter(biom_version == "raw_z", bio_name == "lab_MCV") %>%
  semi_join(targeted_paths, by = c("mic_name", "bio_name"))

mediat_list_FT4_targeted <- mediat_list %>%
  filter(biom_version == "raw_z", bio_name == "lab_FT4") %>%
  semi_join(targeted_paths, by = c("mic_name", "bio_name"))

# S0 is the primary raw-z forward result; do not rerun it
sens_S0 <- res_forward_adj %>%
  filter(biom_version == "raw_z",  Status == "Success") %>%
  semi_join(targeted_paths %>% transmute(Mediator = mic_name,  Outcome = bio_name),
    by = c("Mediator", "Outcome")) %>%
  mutate(Analysis_Model = case_when(Outcome == "lab_MCV" ~ "MCV_S0",  Outcome == "lab_FT4" ~ "FT4_S0"))

# MCV S1: + MMA + holoTC
med_MCV_S1 <- mediation_analysis(
  data_df = mediat_data_sens,
  list_df = mediat_list_MCV_targeted,
  direction = "forward",
  outcome_extra_covars = c("lab_mma",  "lab_HT2"),
  analysis_label = "MCV_S1",
  my_sims = 1000,
  output_suffix = "1000")

# MCV S2: + MMA + holoTC + B12 supplement use + alcohol
med_MCV_S2 <- mediation_analysis(
  data_df = mediat_data_sens,
  list_df = mediat_list_MCV_targeted,
  direction = "forward",
  outcome_extra_covars = c("lab_mma", "lab_HT2","B12_supp_use", "dr1talc"),
  analysis_label = "MCV_S2",
  my_sims = 1000,
  output_suffix = "1000")

# FT4 S1: + dietary iodine intake
med_FT4_S1 <- mediation_analysis(
  data_df = mediat_data_sens,
  list_df = mediat_list_FT4_targeted,
  direction = "forward",
  outcome_extra_covars = "dr1tiodine",
  analysis_label = "FT4_S1",
  my_sims = 1000,
  output_suffix = "1000")

# FT4 S2: + dietary iodine intake + iodine supplement use
med_FT4_S2 <- mediation_analysis(
  data_df = mediat_data_sens,
  list_df = mediat_list_FT4_targeted,
  direction = "forward",
  outcome_extra_covars = c("dr1tiodine","iodine_supp_use"),
  analysis_label = "FT4_S2",
  my_sims = 1000,
  output_suffix = "1000")

med_MCV_S1_res <- med_MCV_S1$results
med_MCV_S2_res <- med_MCV_S2$results
med_FT4_S1_res <- med_FT4_S1$results
med_FT4_S2_res <- med_FT4_S2$results

med_MCV_S1_res <- readRDS(file.path(output_dir,"mediation_forward_MCV_S1_1000/mediation_results.RDS"))
med_MCV_S2_res <- readRDS(file.path(output_dir,"mediation_forward_MCV_S2_1000/mediation_results.RDS"))
med_FT4_S1_res <- readRDS(file.path(output_dir,"mediation_forward_FT4_S1_1000/mediation_results.RDS"))
med_FT4_S2_res <- readRDS(file.path(output_dir,"mediation_forward_FT4_S2_1000/mediation_results.RDS"))

med_targeted_sens <- bind_rows(
  sens_S0,
  # med_MCV_S1$results,
  # med_MCV_S2$results,
  # med_FT4_S1$results,
  # med_FT4_S2$results
  med_MCV_S1_res,
  med_MCV_S2_res,
  med_FT4_S1_res,
  med_FT4_S2_res
  ) %>%
  mutate(Model = str_extract(Analysis_Model, "S[0-2]"),
    Model = factor(Model, levels = c("S0", "S1", "S2")),
    Model_description = case_when(
      Analysis_Model == "MCV_S0" ~  "Primary model",
      Analysis_Model == "MCV_S1" ~  "+ MMA + holoTC",
      Analysis_Model == "MCV_S2" ~  "+ MMA + holoTC + vitamin B12 supplement use + alcohol intake",
      Analysis_Model == "FT4_S0" ~  "Primary model",
      Analysis_Model == "FT4_S1" ~  "+ dietary iodine intake",
      Analysis_Model == "FT4_S2" ~  "+ dietary iodine intake + iodine supplement use"))

med_targeted_sens %>%
  count(Analysis_Model)

# Supplementary Table SG:
# reviewer-targeted sensitivity analyses for the four nominal forward relationships
med_targeted_sens_table <- med_targeted_sens %>%
  left_join(biomarker_legend,  by = c("Outcome" = "bio_name")) %>%
  dplyr::select(Analysis_Model,  Model_description,  Mediator,  Outcome,  display_label,  full_name,
    N_Samples,Path_A_Estimate,Path_A_P_Value, Path_B_Estimate, Path_B_P_Value,
    ACME_Estimate,  ACME_Lower_CI, ACME_Upper_CI, ACME_P_Value,
    ADE_Estimate,  Total_Effect_Estimate,  Proportion_Mediated, Status) %>%
  arrange(Outcome, Mediator, Analysis_Model)

write_csv(med_targeted_sens_table, file.path(table_dir, "Table_SG_targeted_mediation_sensitivity.csv"))

# Prepare one combined supplementary sensitivity figure
plot_targeted_sens <- med_targeted_sens %>%
  mutate(Outcome_label = dplyr::recode(Outcome,  "lab_MCV" = "MCV","lab_FT4" = "FT4"),
    Mediator_label = dplyr::recode(Mediator,
      "Clostridium_sensu_stricto_1" = "Clostridium sensu stricto 1",
      "Eubacterium_ventriosum_group" =  "Eubacterium ventriosum group",
      "Eubacterium_coprostanoligenes_group_uncultured" =  "Eubacterium coprostanoligenes group",
      .default = str_replace_all(Mediator, "_", " ")))

cols_sens <- c("S0" = "#AE017E","S1" = "#DD3497", "S2" = "#F768A1")

acme_xlim <- range(c(plot_targeted_sens$ACME_Lower_CI, plot_targeted_sens$ACME_Upper_CI), na.rm = TRUE)


p_med_sens <- ggplot(plot_targeted_sens,aes(x = ACME_Estimate,y = Mediator_label, colour = Model)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey60") +
  geom_errorbarh(aes(xmin = ACME_Lower_CI,xmax = ACME_Upper_CI),
    position = position_dodge(width = 0.55), height = 0.12, linewidth = 0.7) +
  geom_point(position = position_dodge(width = 0.55), size = 2.6) +
  scale_colour_manual(values = cols_sens) +
  coord_cartesian(xlim = acme_xlim) +
  facet_grid(rows = vars(Outcome_label), scales = "free_y", space = "free_y") +
  labs(x = "ACME estimate (95% CI)",y = NULL, colour = "Model") +
  theme_classic(base_size = 11, base_family = "sans") +
  theme(axis.text.y = element_text(face = "italic", color = "black"),
    strip.background = element_rect(fill = "grey95",color = "grey80", linewidth = 0.6),
    strip.text.y = element_text(face = "bold",color = "black",size = 11),
    panel.spacing.y = unit(0.8, "lines"),
    legend.position = "right")

p_med_sens

ggsave(file.path(fig_dir, "SuppFig_targeted_mediation_sensitivity.png"),  p_med_sens,
       width = 7,  height = 4,  dpi = 300)

ggsave(file.path(fig_dir, "SuppFig_targeted_mediation_sensitivity.svg"),  p_med_sens,
       width = 7, height = 4)


## modify 
# Prepare combined supplementary sensitivity figure
plot_targeted_sens <- med_targeted_sens %>%
  mutate(Outcome_label = factor(dplyr::recode(Outcome, "lab_MCV" = "MCV", "lab_FT4" = "FT4"), levels = c("MCV", "FT4")),
    Mediator_label = factor(Mediator, levels = c(
        "Eubacterium_coprostanoligenes_group_uncultured",
        "Eubacterium_ventriosum_group",
        "Clostridium_sensu_stricto_1")),
    Model = factor(Model, levels = c("S2", "S1", "S0")) )


# Genus labels: three lines with partial italics 
genus_labels_sens <- c(
  "Clostridium_sensu_stricto_1" =
    "<i>Clostridium</i><br>sensu<br>stricto 1",
  "Eubacterium_ventriosum_group" =
    "<i>Eubacterium<br>ventriosum</i><br>group",
  "Eubacterium_coprostanoligenes_group_uncultured" =
    "<i>Eubacterium<br>coprostanoligenes</i><br>group")


cols_sens <- c("S0" = "#AE017E","S1" = "#DD3497",  "S2" = "#F768A1")

acme_xlim <- range( c(0, plot_targeted_sens$ACME_Lower_CI,plot_targeted_sens$ACME_Upper_CI),na.rm = TRUE)

pos_sens <- position_dodge(width = 0.55)


## Forest plot ----------
p_med_sens <- ggplot(plot_targeted_sens, aes(x = ACME_Estimate, y = Mediator_label,
      colour = Model, group = Model)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey60") +
  geom_errorbarh(aes(xmin = ACME_Lower_CI, xmax = ACME_Upper_CI),
                 position = pos_sens, height = 0.12, linewidth = 0.7 ) +
  geom_point(position = pos_sens, size = 2.6) +
  scale_y_discrete(labels = genus_labels_sens) +
  scale_colour_manual(values = cols_sens, breaks = c("S0", "S1", "S2")) +
  coord_cartesian(xlim = acme_xlim) +
  facet_grid(rows = vars(Outcome_label),scales = "free_y", space = "free_y") +
  labs(x = "ACME estimate (95% CI)", y = NULL, colour = "Model") +
  theme_classic(base_size = 11, base_family = "sans") +
  theme(axis.text.y = ggtext::element_markdown(colour = "black", size = 10, lineheight = 0.95),
        strip.background = element_rect(fill = "grey95", colour = "grey80", linewidth = 0.6 ),
        strip.text.y = element_text(face = "bold", colour = "black", size = 11),
        panel.spacing.y = unit(0.8, "lines"),
        legend.position = "right" )

p_med_sens

ggsave(file.path(fig_dir, "SFig7.png"), p_med_sens, width = 6, height = 4, dpi = 300)
ggsave(file.path(fig_dir, "SFig7.svg"), p_med_sens, width = 6, height = 4)

