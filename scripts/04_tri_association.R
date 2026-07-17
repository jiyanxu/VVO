# 04_tri_association.R


# Title:        association: diatery pattern - microbiome - biomarkers
# Description:  linear model based association analyses
# Author:       Jiyan Xu
# Date:         2026-06-08
# Project:      VVO
# Input:        
#   - data/input/metadata.rds
#   - data/input/legend.rds
#   - data/input/gen_abund.rds
#   - data/tmp/metadata_reps_pca.rds
# Output:      
#   - res/fig/p_path_a_z_horizontal_n.svg
#   - res/fig/p_prev_a_horizontal_n.svg
#   - res/fig/p_relabund_a_horizontal_n.svg
#   - res/fig/p_heat_c_z_n.svg
#   - res/fig/p_heat_b_maxv_allcol.svg
#   - res/fig/p_alluvial.svg
#   - res/mediation_20260717_010306/mdt_res_d1_adj.csv  # would differ as the time changes
#   - res/mediation_20260717_011011/mdt_res_d2_adj.csv  # would differ as the time changes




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
library(mediation)
library(ggalluvial)

# (Optional) check package versions for reproducibility
sessionInfo()

# 1. Define paths, parameters ----------

# Define paths
scripts_dir <- "scripts"
data_dir <- "data"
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

grpcol_diet <- c("omnivore" = "#a6611a",
                 "vegetarian" = "#80cdc1",
                 "vegan" = "#01665e")



# 2. Load data ------------
# metadata and Nutrient gradient
metadata_reps_pca <- readRDS(file.path(data_tmp_dir, "metadata_reps_pca.rds"))
str(metadata_reps_pca)

# microbes data
gen_abund <- readRDS(file.path(data_dir, "input/gen_abund.rds"))
str(gen_abund)

colSums(gen_abund)
rowSums(gen_abund)

# biomarker data
reps_bio <- readRDS(file.path(data_tmp_dir, "reps_bio.rds"))
legend <- readRDS(file.path(data_dir, "input/legend.rds"))



# 3. Nutr_PC2/NIG2 - genus - biomarkers ----------------

## 3.1___d1: lm  ------ 

### a--------- path a, lm ---------

library(dplyr)
library(tidyr)
library(purrr)
library(broom)


prev_min  <- 0.10
mean_min  <- 1e-4


# --- 1)  prevalence & mean_abund 
gen_abund_rel <- gen_abund %>%
  sweep(1, rowSums(.), "/")


gen_minst <- gen_abund_rel %>%
  summarise(across( everything(),  list(prevalence = ~ mean(. > 0),  mean_abund = ~ mean(.)))) %>%
  pivot_longer(everything(),names_to = c("genus", ".value"),names_pattern = "(.*)_(prevalence|mean_abund)") %>%
  filter(prevalence >= prev_min,mean_abund >= mean_min)

# 108

gen_minst_names <- gen_minst$genus
# 108


# --- 2)  long-format   / log1p / z 
gen_at_minst <- gen_abund %>% dplyr::select(all_of(gen_minst_names))

gen_rel_minst <- gen_abund_rel %>% dplyr::select(all_of(gen_minst_names))

gen_minst_long <- gen_rel_minst %>%
  as.data.frame() %>%
  rownames_to_column("sample_id") %>%
  pivot_longer(cols = -sample_id,
               names_to = "mic_name",
               values_to = "mic_value_rel") %>%
  mutate(mic_value_log = log1p(mic_value_rel) )


# --- 3)  z-score 

# filtered by sd, and do z-score
gen_minst_long_fz <- gen_minst_long %>%
  # filter(mic_name %in% keep_mic_for_reg) %>%   
  filter(mic_name %in% gen_minst_names) %>%   # test 
  group_by(mic_name) %>%
  mutate(
    mic_value_log_z = as.numeric(scale(mic_value_log))
  ) %>%
  ungroup()

#   QC：check z2 : mean/sd
mic_stats_a <- gen_minst_long_fz %>%
  group_by(mic_name) %>%
  summarise(mean_z = mean(mic_value_log_z, na.rm = TRUE),
            sd_z   = sd(mic_value_log_z, na.rm = TRUE),
            n = sum(!is.na(mic_value_log_z))) %>%
  arrange(desc(sd_z))


# --- 5) merge metadata（incl. Nutr_PC2_z）
src_meta <- metadata_reps_pca %>%
  mutate(Nutr_PC2_z = as.numeric(scale(Nutr_PC2))) %>% 
  rownames_to_column("sample_id")

# merge X/metadata(src_meta with scaled X) and M/Microbe abundance
df_path_a <- gen_minst_long_fz %>%
  left_join(src_meta %>% dplyr::select(sample_id, Nutr_PC2_z, Female, Age_year, BMI, Diet),
            by = "sample_id")  # include Diet if you want interaction later

cat("df_path_a rows:", nrow(df_path_a), "\n")
cat("unique samples:", n_distinct(df_path_a$sample_id), "\n")
cat("unique genus kept for reg:", length(unique(df_path_a$mic_name)), "\n")

# --- 6) Path A: for each genus: mic ~ Nutr_PC2_z + covariates 
#  mic_value_log_z2 - outcome
#  model: mic_value_log_z2 ~ Nutr_PC2_z + covariates
results_path_a <- df_path_a %>%
  group_by(mic_name) %>%
  nest() %>%
  mutate(tidy = map(data, ~ lm(mic_value_log_z ~ Nutr_PC2_z + Female + Age_year + BMI, data = .x) %>%
                 broom::tidy())
  ) %>%
  dplyr::select(mic_name, tidy) %>%
  unnest(tidy)

effects_path_a <- results_path_a %>%
  filter(term == "Nutr_PC2_z") %>%
  arrange(p.value)

keep_for_b_mic <- effects_path_a %>%
  filter(p.value < 0.05) %>%
  pull(mic_name) %>%
  unique()
keep_for_b_mic
# 15

# [1] "Butyricimonas"            "Oscillospiraceae_g_un"    "Blautia"                  "Prevotella_9"             "Enterobacter"            
# [6] "Butyricicoccaceae_g_un"   "Eubacterium_hallii_group" "Alloprevotella"           "Prevotella"               "Lachnospiraceae_UCG-008" 
# [11] "Coprococcus"              "Erysipelatoclostridium"   "Holdemania"               "Gordonibacter"            "Bacteroides"     


### path a, viz ----

heat_df_a_z <- effects_path_a %>%
  filter(p.value < 0.05) %>%
  transmute(mic_name, estimate, p.value) %>%
  mutate(np_sig_label = case_when(
    p.value < 0.001 & estimate > 0 ~ "+++",
    p.value < 0.001 & estimate < 0 ~ "---",
    p.value < 0.01  & estimate > 0 ~ "++",
    p.value < 0.01  & estimate < 0 ~ "--",
    p.value < 0.05   & estimate > 0 ~ "+",
    p.value < 0.05   & estimate < 0 ~ "-"
  )) %>%  
  arrange(estimate) %>%    
  ungroup() %>%   
  mutate(mic_name = fct_reorder(mic_name, estimate),
    variable = "NIG2")  

maxv_a <- max(abs(heat_df_a_z$estimate), na.rm = TRUE)
maxv_a
# [1] 0.3821592


#### prev ------------

### * rotate -------------

#### abundance ~ NIG2 ------
library(tidyverse)
library(scales)

maxv <- 0.4

# order
heat_df_a_z_plot <- heat_df_a_z %>%
  mutate(mic_name = as.character(mic_name),
    mic_name = factor(mic_name, levels = unique(mic_name)),
    variable = factor(variable, levels = unique(variable))  )

# horizontal heatmap
p_path_a_z_h <- ggplot(heat_df_a_z_plot, aes(x = mic_name, y = variable, fill = estimate)) +
  geom_tile(color = "grey70", linewidth = 0.3) +
  geom_text(aes(label = np_sig_label),size = 3, colour = "black") +
  scale_fill_gradient2( low = "#2166ac",  mid = "grey98",  high = "#b2182b", midpoint = 0,
    limits = c(-maxv, maxv),  breaks = c(-maxv, 0, maxv),  labels = number_format(accuracy = 0.1),
    name = paste0("Standardized\nregression coefficient") ) +
  labs( x = "Genera",  y = NULL ) +
  theme_minimal(base_size = 12, base_family = "sans") +
  theme(axis.text.x = element_text(size = 9,color = "black",face = "italic",angle = 45, hjust = 1,vjust = 1 ),
    axis.text.y = element_text(size = 11,color = "black" ),
    axis.title.x = element_text(size = 11,color = "black" ), # margin = margin(t = 15) 
    axis.title = element_text(size = 11, color = "black"),
    legend.position = "right",
    legend.direction = "vertical",
    legend.title = element_text(size = 10),
    legend.text = element_text(size = 9),
    panel.grid = element_blank(),
    plot.margin = margin(5, 5, 5, 50) ) +
  coord_equal()

print(p_path_a_z_h)

n_taxa <- length(unique(heat_df_a_z_plot$mic_name))
n_var  <- length(unique(heat_df_a_z_plot$variable))

plot_w_h <- max(8, 0.28 * n_taxa )
plot_h_h <- max(3.8, 0.6 * n_var)

ggsave(file.path(fig_dir, "p_path_a_z_horizontal_n.png"), p_path_a_z_h, width = plot_w_h, height = plot_h_h,  dpi = 300)
ggsave(file.path(fig_dir, "p_path_a_z_horizontal_n.svg"), p_path_a_z_h, width = plot_w_h, height = plot_h_h)


#### prevalence ----------------

# taxa of interest from heat_df_a_z
mic_keep <- heat_df_a_z %>%
  pull(mic_name) %>%
  as.character() %>%
  unique()

# calculate prevalence from rarefied count table
prev_df <- gen_abund %>%
  select(any_of(mic_keep)) %>%
  summarise(across(everything(),  ~ mean(.x > 0, na.rm = TRUE)) ) %>%
  pivot_longer(cols = everything(), names_to = "mic_name",values_to = "prevalence")

# combine order from heat_df_a_z
heat_df_prev <- tibble(mic_name = mic_keep) %>%
  left_join(prev_df, by = "mic_name") %>%
  mutate( mic_name = factor(mic_name, levels = mic_keep),
    variable = "Prevalence" )

# horizontal prevalence heatmap
p_prev_a_h <- ggplot(heat_df_prev,aes(x = mic_name, y = variable, fill = prevalence)) +
  geom_tile(color = "white", linewidth = 0.4) +
  geom_text(aes(label = scales::number(prevalence * 100, accuracy = 1)),
    size = 3,  family = "sans"  ) +
  scale_fill_gradient(low = "white",high = "grey30",limits = c(0, 1),
                      labels = function(x) scales::number(x * 100, accuracy = 1),
                      name = "Prevalence (%)" ) +
  labs( x = "Genera",  y = NULL ) +
  theme_classic(base_size = 12, base_family = "sans") +
  theme(axis.text.x = element_text( size = 9, color = "black", face = "italic", angle = 45, hjust = 1,vjust = 1),
    axis.text.y = element_blank(),
    axis.ticks = element_blank(),
    axis.line = element_blank(),
    axis.title.x = element_text(size = 11,color = "black"),    # margin = margin(t = 15)
    legend.position = "right",
    legend.title = element_text(size = 10),
    legend.text = element_text(size = 9),
    # plot.margin = margin(10, 10, 80, 10)
    plot.margin = margin(5, 5, 5, 50)
  ) +
  coord_equal()

print(p_prev_a_h)

ggsave(file.path(fig_dir, "p_prev_a_horizontal_n.png"), p_prev_a_h,
  width = plot_w_h, height = max(2.5, plot_h_h - 0.4),  dpi = 300)

ggsave(file.path(fig_dir, "p_prev_a_horizontal_n.svg"), p_prev_a_h,
  width = plot_w_h, height = max(2.5, plot_h_h - 0.4))


#### relative abundance ---------------
# calculate mean relative abundance from rarefied count table
rel_abund_df <- gen_abund %>%
  mutate(sample_total_count = rowSums(across(everything()), na.rm = TRUE)) %>%
  select(any_of(mic_keep), sample_total_count) %>%
  mutate(across(all_of(intersect(mic_keep, colnames(gen_abund))),  ~ .x / sample_total_count)) %>%
  summarise(across( all_of(intersect(mic_keep, colnames(gen_abund))),  ~ mean(.x, na.rm = TRUE) ) ) %>%
  pivot_longer( cols = everything(),names_to = "mic_name",  values_to = "mean_rel_abundance"  )


# combine order from heat_df_a_z
heat_df_relabund <- tibble(mic_name = mic_keep) %>%
  left_join(rel_abund_df, by = "mic_name") %>%
  mutate(mic_name = factor(mic_name, levels = mic_keep),
         variable = "Relative abundance" )

# horizontal mean relative abundance heatmap
p_relabund_a_h <- ggplot(heat_df_relabund, aes(x = mic_name, y = variable, fill = mean_rel_abundance)) +
  geom_tile(color = "grey", linewidth = 0.3) +
  geom_text(aes(label = scales::number(mean_rel_abundance * 100, accuracy = 0.01)), size = 3, family = "sans") +
  scale_fill_gradient(low = "white",high = "#ec7014",labels = function(x) scales::number(x * 100, accuracy = 0.01),
    name = "Mean relative\nabundance (%)" ) +
  labs( x = "Genera",   y = NULL) +
  theme_classic(base_size = 12, base_family = "sans") +
  theme(axis.text.x = element_text(size = 9,color = "black",face = "italic",angle = 45, hjust = 1,vjust = 1),
    axis.text.y = element_blank(),
    axis.ticks = element_blank(),
    axis.line = element_blank(),
    axis.title.x = element_text(size = 11,color = "black" ),
    legend.position = "right",
    legend.title = element_text(size = 10),
    legend.text = element_text(size = 9),
    plot.margin = margin(5, 5, 5, 50)
  ) +
  coord_equal()

print(p_relabund_a_h)

ggsave(file.path(fig_dir, "p_relabund_a_horizontal_n.png"), p_relabund_a_h,
  width = plot_w_h, height = max(2.5, plot_h_h - 0.4), dpi = 300)

ggsave(file.path(fig_dir, "p_relabund_a_horizontal_n.svg"),  p_relabund_a_h,
  width = plot_w_h, height = max(2.5, plot_h_h - 0.4))


### c--------- path c, lm ---------

library(tidyverse)
library(broom)
library(purrr)
library(scales)

metadata_reps_pca <- readRDS(file.path(data_tmp_dir, "metadata_reps_pca.rds"))
reps_bio <- readRDS(file.path(data_tmp_dir, "reps_bio.rds"))
legend <- readRDS(file.path(data_dir, "input/legend.rds"))


Mat_diet_demo_pc2_long_z <- metadata_reps_pca %>%
  rownames_to_column("sample_id") %>%
  mutate(Nutr_PC2_z = as.numeric(scale(Nutr_PC2)) ) %>%
  transmute(sample_id, Diet, Female, Age_year, BMI,x_name = "Nutr_PC2",x_value = Nutr_PC2,Nutr_PC2_z)

head(Mat_diet_demo_pc2_long_z)


biomarker_label_map <- legend %>%
  filter(type == "biomarker") %>%
  mutate(col_name = as.character(col_name)) %>%
  select(col_name, label) %>%
  tibble::deframe()

str(biomarker_label_map)


reps_bio

# --- log1p + z-score  
biom_keep_long_z <- metadata_reps_pca[, reps_bio] %>%
  as.data.frame() %>%
  rownames_to_column("sample_id") %>%
  pivot_longer(cols = -sample_id, names_to = "biom_name", values_to = "biom_value") %>%
  mutate(biom_value_log = log1p(biom_value)) %>%
  group_by(biom_name) %>%
  # scale within each biomarker (z-score)
  mutate(biom_value_log_z = as.numeric(scale(biom_value_log))) %>%
  ungroup()

df_path_c_fk_z <- biom_keep_long_z %>%
  left_join(Mat_diet_demo_pc2_long_z %>% select(sample_id, Nutr_PC2_z, Female, Age_year, BMI, Diet),
            by = "sample_id")


# modelling 
results_path_c_fk_z <- df_path_c_fk_z %>%
  group_by(biom_name) %>%
  nest() %>%
  mutate(fit = map2(data, biom_name,
      ~ lm(biom_value_log_z ~ Nutr_PC2_z + Female + Age_year + BMI, data = .x)),
    tidy = map(fit, broom::tidy)) %>%
  select(biom_name, tidy) %>%
  unnest(tidy)


effects_path_c_fk_z  <- results_path_c_fk_z %>%
  filter(term == "Nutr_PC2_z") %>%
  arrange(p.value)

keep_for_b_biom <- effects_path_c_fk_z %>%
  filter(p.value < 0.05) %>%
  pull(biom_name) %>%
  unique()

keep_for_b_biom
# 8
# [1] "lab_VITK1"   "lab_ldlchol" "lab_VITE"    "lab_thromb"  "lab_MCV"     "lab_FT3"     "lab_FT4"     "lab_VITB2"  


#### path c, viz -------------------------------

heat_df_c_z <- effects_path_c_fk_z %>%
  filter(p.value < 0.05) %>%
  transmute(biom_name, estimate, p.value) %>%
  mutate(sig_label = case_when(
    p.value < 0.001 & estimate > 0 ~ "+++",
    p.value < 0.001 & estimate < 0 ~ "---",
    p.value < 0.01 & estimate > 0 ~ "++",
    p.value < 0.01 & estimate < 0 ~ "--",
    p.value < 0.05 & estimate > 0 ~ "+",
    p.value < 0.05 & estimate < 0 ~ "-")) %>%
  arrange(estimate)%>%
  ungroup() %>%                  
  mutate(biom_name = factor(biom_name, levels = unique(biom_name), ordered = TRUE),
         variable = "Nutr_PC2_z") 


biomarker_label_map_sub <- biomarker_label_map[levels(heat_df_c_z$biom_name)]



maxv_c <- max(abs(heat_df_c_z$estimate), na.rm = TRUE)
maxv_c
# [1] 0.3893932   

maxv <- 0.4

p_heat_c_z <- ggplot(heat_df_c_z, aes(x = variable, y = biom_name, fill = estimate)) +
  geom_tile(color = "grey70", size = 0.3) +
  geom_text(aes(label = sig_label), size = 3.8, colour = "black") +
  scale_fill_gradient2(
    low = "#2166ac", mid = "grey98", high = "#b2182b",
    midpoint = 0, limits = c(-maxv, maxv),
    breaks = c(-maxv, 0, maxv),
    labels = number_format(accuracy = 0.1),
    name = "Std. regression coeff"
  ) +
  scale_y_discrete(labels = biomarker_label_map_sub) +
  labs(x = "NIG2", y = "Biomarkers") +
  theme_minimal(base_size = 12, base_family = "sans") +
  theme(
    axis.text.y = element_text(size = 10, color = "black"),
    axis.text.x  = element_blank(),
    axis.ticks.x = element_blank(),
    axis.title.x = element_text(size = 11, color = "black"),
    panel.grid = element_blank(),
    plot.margin = margin(10, 10, 10, 80)
  ) +
  coord_equal()

print(p_heat_c_z)

ggsave(file.path(fig_dir, "p_heat_c_z_n.png"), p_heat_c_z, width = 7, height = max(3, 0.4 * nrow(heat_df_c_z)),  dpi = 300)
ggsave(file.path(fig_dir, "p_heat_c_z_n.svg"), p_heat_c_z, width = 7, height = max(3, 0.4 * nrow(heat_df_c_z)) )





### b---------  path b -----------


# - build long df：filter biom, join mic, join covariates
df_path_b_fz  <- biom_keep_long_z %>%
  as.data.frame() %>%
  filter(biom_name %in% keep_for_b_biom) %>%
  left_join(gen_minst_long_fz %>%
      filter(mic_name %in% keep_for_b_mic) %>%
      select(sample_id, mic_name, mic_value_log, mic_value_log_z),  
    by = "sample_id") %>%
  left_join(Mat_diet_demo_pc2_long_z %>% select(sample_id, Nutr_PC2_z, Female, Age_year, BMI, Diet),
    by = "sample_id") %>%
  filter(!is.na(mic_name) & !is.na(biom_name))

# QC: pair counts
message("rows after join: ", nrow(df_path_b_fz))
pair_counts <- df_path_b_fz  %>% count(biom_name, mic_name, name = "n_pair")
message("pairs (= unique biom × mic) : ", nrow(pair_counts))
message("min n per pair: ", min(pair_counts$n_pair), "; median: ", median(pair_counts$n_pair))

# QC: if correctly scaled
mic_stats_b <- df_path_b_fz  %>%
  group_by(mic_name) %>%
  summarise(mean_m = mean(mic_value_log_z, na.rm = TRUE), sd_m = sd(mic_value_log_z, na.rm = TRUE), n = sum(!is.na(mic_value_log_z))) %>%
  arrange(sd_m)
biom_stats_b <- df_path_b_fz  %>%
  group_by(biom_name) %>%
  summarise(mean_b = mean(biom_value_log_z, na.rm = TRUE), sd_b = sd(biom_value_log_z, na.rm = TRUE), n = sum(!is.na(biom_value_log_z))) %>%
  arrange(sd_b)

message("mic sd range: ", min(mic_stats_b$sd_m, na.rm = TRUE), " - ", max(mic_stats_b$sd_m, na.rm = TRUE))
message("biom sd range: ", min(biom_stats_b$sd_b, na.rm = TRUE), " - ", max(biom_stats_b$sd_b, na.rm = TRUE))



# modelling：biom_value_log_z ~ mic_value_log_z + covariates 
results_path_b_fz <- df_path_b_fz %>%
  group_by(biom_name, mic_name) %>%
  nest() %>%
  mutate(fit = map(data, ~ lm(biom_value_log_z ~ mic_value_log_z + Female + Age_year + BMI, data = .x)),
    tidy = map(fit, broom::tidy)) %>%
  select(biom_name, mic_name, tidy) %>%
  unnest(tidy)


effects_path_b_fz <- results_path_b_fz %>%
  filter(term == "mic_value_log_z") %>%
  arrange(p.value)

unique(effects_path_b_fz$term)

# QC: if scaled
df_check <- df_path_b_fz %>%
  summarise(sd_mic = sd(mic_value_log_z, na.rm = TRUE),
    mean_mic = mean(mic_value_log_z, na.rm = TRUE),
    sd_biom = sd(biom_value_log_z, na.rm = TRUE),
    mean_biom = mean(biom_value_log_z, na.rm = TRUE),
    n = n() )
print(df_check)

# check the dictribution of Path B estimate 
effects_path_b_fz %>%
  filter(term == "mic_value_log_z") %>%
  summarise(min_est = min(estimate, na.rm = TRUE),
    q01 = quantile(estimate, 0.01, na.rm = TRUE),
    q05 = quantile(estimate, 0.05, na.rm = TRUE),
    q50 = median(estimate, na.rm = TRUE),
    q95 = quantile(estimate, 0.95, na.rm = TRUE),
    q99 = quantile(estimate, 0.99, na.rm = TRUE),
    max_est = max(estimate, na.rm = TRUE)
  ) %>% print()

pair_sig_path_b_fz <- effects_path_b_fz %>% 
  filter(p.value < 0.05)


heat_df_b_fz <- effects_path_b_fz %>%
  dplyr::select(biom_name, mic_name, estimate, p.value) %>%
  mutate(
    estimate_sig = if_else(p.value < 0.05, estimate, NA_real_),
    np_sig_label = case_when(
      p.value < 0.001 & estimate > 0 ~ "+++",
      p.value < 0.001 & estimate < 0 ~ "---",
      p.value < 0.01  & estimate > 0 ~ "++",
      p.value < 0.01  & estimate < 0 ~ "--",
      p.value < 0.05   & estimate > 0 ~ "+",
      p.value < 0.05   & estimate < 0 ~ "-",
      TRUE                          ~ ""
    )
  )

maxv_b <- max(abs(heat_df_b_fz$estimate_sig), na.rm = TRUE)
maxv_b 

maxv <- 0.4

scale_fill_common <- scale_fill_gradient2(
  low = "#2166ac", mid = "white", high = "#b2182b",
  midpoint = 0, limits = c(-maxv, maxv),
  breaks = seq(-maxv, maxv, by = 0.2),
  labels = scales::number_format(accuracy = 0.1),
  name = "Standardized\nregression coefficient",
  na.value = "white"
)

# order: 
# genus as in heat_df_a_z$mic_name
# biomarker as in heat_df_c_z$biom_name
heat_df_b_fz2 <- heat_df_b_fz %>%
  mutate(mic_name = factor(
      mic_name, levels = heat_df_a_z %>%  pull(mic_name) %>%as.character() %>%  unique()),
    biom_name = factor(
      biom_name,  levels = heat_df_c_z %>%pull(biom_name) %>% as.character() %>% unique()))



# all in color
p_heat_b_maxv_allcol <- ggplot(heat_df_b_fz2, 
                               aes(x = mic_name, y = biom_name)) +
  geom_tile(aes(fill = estimate), color = "grey90", size = 0.2) +
  geom_tile(data = filter(heat_df_b_fz2, p.value < 0.05),
            aes(x = mic_name, y = biom_name),
            fill = NA, color = "black", size = 0.35) +
  geom_text(aes(label = np_sig_label), size = 3.5, colour = "black") +
  scale_fill_common +   
  labs(x = "Genera", y = "Biomarkers") +
  theme_minimal(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, face = "italic"),
    panel.grid = element_blank(),
    legend.position = "bottom"
  ) +
  coord_equal() +
  scale_y_discrete(labels = biomarker_label_map)

print(p_heat_b_maxv_allcol)


ggsave(file.path(fig_dir, "p_heat_b_maxv_allcol.png"), p_heat_b_maxv_allcol, width = 8, height = 6,  dpi = 300)
ggsave(file.path(fig_dir, "p_heat_b_maxv_allcol.svg"), p_heat_b_maxv_allcol, width = 8, height = 6 )


## 3.2___d1. run mediation with scaled NIG2 and biomarkers ------------

### list----

head(effects_path_b_fz)

mediat_list <- effects_path_b_fz %>%
  distinct(mic_name, biom_name) %>%
  mutate(x_name = "Nutr_PC2") %>%
  select(x_name, mic_name, biom_name)
head(mediat_list)

saveRDS(mediat_list, file.path(data_tmp_dir, "mediat_list.rds"))


### data--------------

mediat_data <- df_path_b_fz %>% 
  mutate(x_name = "Nutr_PC2") %>% 
  rename(x_value_z ="Nutr_PC2_z")


saveRDS(mediat_data, file.path(data_tmp_dir, "mediat_data.rds"))


### run mediation  ----------
## list
mediat_list <- readRDS(file.path(data_tmp_dir, "mediat_list.rds"))

## data
mediat_data <- readRDS(file.path(data_tmp_dir, "mediat_data.rds"))

summary(mediat_data$x_value_z)
sd(mediat_data$x_value_z, na.rm = TRUE)
IQR(mediat_data$x_value_z, na.rm = TRUE)

hist(mediat_data$x_value_z, breaks = 20)
boxplot(mediat_data$x_value_z, horizontal = TRUE)

library(mediation)
source(file.path(scripts_dir, "mediat_H1_d1.R"))

mediation_results <- mediation_analysis(
  list_df = mediat_list,
  data_df = mediat_data,
  my_sims = 1000 ,  # = 10 for test, = 1000 for final
  contrast_method = "sd",  # "sd", "iqr"
  output_base = file.path(output_dir),
  output_suffix = NULL
)

mdt_res_d1 <- readRDS(file.path(output_dir, "mediation_20260717_010306/mediation_results.RDS"))  # update the actual dir

nrow(mdt_res_d1)
# [1] 120

error_rows <- mdt_res_d1%>%
  filter(grepl("^Error", Status, ignore.case = TRUE))

error_rows$Status

mdt_res_d1_adj <- mdt_res_d1 %>% 
  mutate(ACME_P_Value_adj = p.adjust(ACME_P_Value, method = "BH"),
         Prop_P_Value_adj = p.adjust(Prop_P_Value, method = "BH"), )

mdt_res_d1_sig <- mdt_res_d1 %>% 
  filter(ACME_P_Value < 0.05 & Prop_P_Value < 0.05 )

nrow(mdt_res_d1_sig)
# 9

print(mdt_res_d1_sig)

mdt_res_d1_adj_sig <- mdt_res_d1_adj %>% 
  filter(ACME_P_Value_adj < 0.1 & Prop_P_Value_adj < 0.1) 

nrow(mdt_res_d1_adj_sig)
# 0

write_csv(mdt_res_d1_adj, file.path(output_dir, "mediation_20260717_010306/mdt_res_d1_adj.csv"))



### Alluvial plot ---------------

library(tidyverse)
library(ggalluvial)
library(ggnewscale)


# biomarker label mapping
biomarker_map <- legend %>%
  filter(type == "biomarker") %>%
  dplyr::select(col_name, label) %>%
  distinct()

# prepare dataframe
alluvial_df <- mdt_res_d1_sig %>%
  left_join(biomarker_map,  by = c("Outcome" = "col_name")) %>%
  mutate(Exposure = "NIG2",  
         Mediator = str_replace_all(Mediator, "_", " "),
         Outcome_label = label,
         weight = abs(ACME_Estimate),
         direction = ifelse(ACME_Estimate > 0, "Positive", "Negative")) %>%
  # optional ordering
  mutate(Mediator = forcats::fct_reorder(Mediator, weight, .desc = TRUE),
    Outcome_label = forcats::fct_reorder(Outcome_label, weight, .desc = TRUE))


# alluvial plot

p_alluvial <- ggplot(alluvial_df, aes(axis1 = Exposure, axis2 = Mediator, axis3 = Outcome_label, y = weight)) + 
  # flows
  geom_alluvium(aes(fill = direction),  width = 0.16, knot.pos = 0.42,  alpha = 0.4,  color = "white",  linewidth = 0.9) +
  scale_fill_manual(values = c("Positive" = "#ef8a62","Negative" = "#67a9cf"), name = "ACME direction") +
  # strata with colored borders
  new_scale_color() +
  geom_stratum(aes(color = factor(after_stat(x))), width = 0.30, fill = "white", linewidth = 1.3) +
  scale_color_manual(values = c("1" = "#3998abff", "2" = "#f28e2bff", "3" = "#7b6fa6ff"),  guide = "none") +
  # labels
  geom_text(stat = "stratum",  aes(label = after_stat(stratum)),  size = 3.8,  family = "sans",  color = "black") +
  # x labels
  scale_x_discrete(limits = c("Nutrient gradient",  "Genera", "Biomarkers"), expand = c(0.2, 0.02)) +
  labs(x = NULL,  y = NULL,  title = NULL  ) +
  theme_void(base_size = 14, base_family = "sans") +
  theme(legend.position = "right",
        axis.text.x = element_text(size = 12,  face = "plain",  color = "black"),
        legend.title = element_text(size = 11,  face = "plain" ),
        legend.text = element_text( size = 10 ),
        plot.margin = margin(t = 10,r = 20, b = 10, l = 20 ))

p_alluvial

ggsave(file.path(fig_dir, "p_alluvial.png"), p_alluvial, width = 10, height = 4,  bg = "white", dpi = 300)
ggsave(file.path(fig_dir, "p_alluvial.svg"), p_alluvial, width = 10, height = 4, bg = "white" )


## 3.3___d2: lm  ------ 

### b--------- path b -----------

# modelling：biom_value_log_z ~ mic_value_log_z + covariates 
results_path_br_fz <- df_path_b_fz %>%
  group_by(biom_name, mic_name) %>%
  nest() %>%
  mutate(fit = map(data, ~ lm(mic_value_log_z ~ biom_value_log_z + Female + Age_year + BMI, data = .x)),
         tidy = map(fit, broom::tidy)) %>%
  dplyr::select(biom_name, mic_name, tidy) %>%
  unnest(tidy)


effects_path_br_fz <- results_path_br_fz %>%
  filter(term == "biom_value_log_z") %>%
  arrange(p.value)

unique(effects_path_br_fz$term)



# check the dictribution of Path B estimate 
effects_path_br_fz %>%
  filter(term == "biom_value_log_z") %>%
  summarise(min_est = min(estimate, na.rm = TRUE),
            q01 = quantile(estimate, 0.01, na.rm = TRUE),
            q05 = quantile(estimate, 0.05, na.rm = TRUE),
            q50 = median(estimate, na.rm = TRUE),
            q95 = quantile(estimate, 0.95, na.rm = TRUE),
            q99 = quantile(estimate, 0.99, na.rm = TRUE),
            max_est = max(estimate, na.rm = TRUE)
  ) %>% print()

pair_sig_path_br_fz <- effects_path_br_fz %>% 
  filter(p.value < 0.05)


heat_df_br_fz <- effects_path_br_fz %>%
  dplyr::select(biom_name, mic_name, estimate, p.value) %>%
  mutate(
    estimate_sig = if_else(p.value < 0.05, estimate, NA_real_),
    np_sig_label = case_when(
      p.value < 0.001 & estimate > 0 ~ "+++",
      p.value < 0.001 & estimate < 0 ~ "---",
      p.value < 0.01  & estimate > 0 ~ "++",
      p.value < 0.01  & estimate < 0 ~ "--",
      p.value < 0.05   & estimate > 0 ~ "+",
      p.value < 0.05   & estimate < 0 ~ "-",
      TRUE                          ~ ""
    )
  )

maxv_br <- max(abs(heat_df_br_fz$estimate_sig), na.rm = TRUE)
maxv_br 

maxv <- 0.4

scale_fill_common <- scale_fill_gradient2(
  low = "#2166ac", mid = "white", high = "#b2182b",
  midpoint = 0, limits = c(-maxv, maxv),
  breaks = seq(-maxv, maxv, by = 0.2),
  labels = scales::number_format(accuracy = 0.1),
  name = "Standardized\nregression coefficient",
  na.value = "white"
)

# order: 
# genus as in heat_df_a_z$mic_name
# biomarker as in heat_df_c_z$biom_name
heat_df_br_fz2 <- heat_df_br_fz %>%
  mutate(mic_name = factor(
    mic_name, levels = heat_df_a_z %>%  pull(mic_name) %>%as.character() %>%  unique()),
    biom_name = factor(
      biom_name,  levels = heat_df_c_z %>%pull(biom_name) %>% as.character() %>% unique()))



# all in color
p_heat_br_maxv_allcol <- ggplot(heat_df_br_fz2, 
                               aes(x = biom_name, y = mic_name)) +
  geom_tile(aes(fill = estimate), color = "grey90", size = 0.2) +
  geom_tile(data = filter(heat_df_br_fz2, p.value < 0.05),
            aes(x = biom_name, y = mic_name),
            fill = NA, color = "black", size = 0.35) +
  geom_text(aes(label = np_sig_label), size = 3.5, colour = "black") +
  scale_fill_common +   
  labs(x = "Genera", y = "Biomarkers") +
  theme_minimal(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
    axis.text.y = element_text( hjust = 1, vjust = 1, face = "italic"),
    panel.grid = element_blank(),
    legend.position = "bottom"
  ) +
  coord_equal() +
  scale_x_discrete(labels = biomarker_label_map)

print(p_heat_br_maxv_allcol)


ggsave(file.path(fig_dir, "p_heat_br_maxv_allcol.png"), p_heat_br_maxv_allcol, width = 6, height = 8,  dpi = 300)
ggsave(file.path(fig_dir, "p_heat_br_maxv_allcol.svg"), p_heat_br_maxv_allcol, width = 6, height = 8 )



## 3.4___d2. run mediation with scaled NIG2 and biomarkers ------------



###  run mediation  ----------
# ## list
# mediat_list <- readRDS(file.path(data_tmp_dir, "mediat_list.rds"))
# 
# ## data
# mediat_data <- readRDS(file.path(data_tmp_dir, "mediat_data.rds"))
# 
# summary(mediat_data$x_value_z)
# sd(mediat_data$x_value_z, na.rm = TRUE)
# IQR(mediat_data$x_value_z, na.rm = TRUE)
# 
# hist(mediat_data$x_value_z, breaks = 20)
# boxplot(mediat_data$x_value_z, horizontal = TRUE)

library(mediation)
source(file.path(scripts_dir, "mediat_H1_d2.R"))

mediation_results <- mediation_analysis(
  list_df = mediat_list,
  data_df = mediat_data,
  my_sims = 1000 ,  # = 10 for test, = 1000 for final
  contrast_method = "sd",  # "sd", "iqr"
  output_base = file.path(output_dir),
  output_suffix = NULL
)

mdt_res_d2 <- readRDS(file.path(output_dir, "mediation_20260717_011011/mediation_results.RDS"))

nrow(mdt_res_d2)
# [1] 120

error_rows <- mdt_res_d2%>%
  filter(grepl("^Error", Status, ignore.case = TRUE))

error_rows$Status

mdt_res_d2_adj <- mdt_res_d2 %>% 
  mutate(ACME_P_Value_adj = p.adjust(ACME_P_Value, method = "BH"),
         Prop_P_Value_adj = p.adjust(Prop_P_Value, method = "BH"), )

mdt_res_d2_sig <- mdt_res_d2 %>% 
  filter(ACME_P_Value < 0.05 & Prop_P_Value < 0.05 )

nrow(mdt_res_d2_sig)
# 9

print(mdt_res_d2_sig)

mdt_res_d2_adj_sig <- mdt_res_d2_adj %>% 
  filter(ACME_P_Value_adj < 0.1 & Prop_P_Value_adj < 0.1) 

nrow(mdt_res_d2_adj_sig)
# 0

write_csv(mdt_res_d2_adj, file.path(output_dir, "mediation_20260717_011011/mdt_res_d2_adj.csv"))




identical(mdt_res_d1$Mediator, mdt_res_d2$Outcome)
# [1] TRUE
identical(mdt_res_d1$Outcome, mdt_res_d2$Mediator)
# [1] TRUE
