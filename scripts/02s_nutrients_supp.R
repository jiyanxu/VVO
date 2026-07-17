## 2_nutrient_supp.R

# Description:  test the effect of supplement to Dietary pattern
# Author:       Jiyan Xu
# Date:         2026-05-20
# Project:      VVO
# Input:        
#   - data/input/metadata.rds
#   - data/input/legend.rds
#   - data/input/supp_daily_wide.rds"))
#   - data/input/food_supp_map_anno.rds"))
# Output:    
#   - data/tmp_supp/metadata_nutr_total.rds
#   - data/tmp_supp/nutrient_annotation_total.rds
#   - data/tmp_supp/reps_nutr_total.rds
#   - data/tmp_supp/metadata_reps_pca_total.rds
#   - res_supp/table/dietary_gradient_scaling_parameters_total.csv
#   - res_supp/table/Nutr_mod_para_total.csv
#   - res_supp/fig/p_diet_sR2_total.svg
#   - res_supp/fig/p_dend_total.svg
#   - res_supp/fig/p_diet_sR2_reps_total.svg
#   - res_supp/fig/p_biplot_coord_cos2_total_mult4.svg
#   - res_supp/figp_biplot_pc2_total_sig.svg.svg
#   - res_supp/p_biplot_pc1_total.svg
#   - res_supp/p_pc2_compare.svg
#   - res_supp/p_pca_shift.svg
#   - res_supp/p_NIG2_total_med_box.svg



# 0. Setup -----------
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
library(scales)

library(factoextra)
library(ggrepel)

library(car)
library(ggbeeswarm)
library(ggpubr)

# (Optional) check package versions for reproducibility
sessionInfo()





# 1. Define paths, parameters ----------

# Define paths
data_dir <- "data"
data_tmp_dir <- file.path(data_dir, "tmp_supp")
output_dir <- "res_supp"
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


grpcol_lean <- c( "plant_leaning"  = "#99d594",
                  "animal_leaning" = "#fc8d59")



# 2. ---- START -------
#  use the supp feature table to see what we could find

# hypothesis: suppose the supplement are absorbed as well as natural food
## sensitivity / simplifying assumption
metadata <- readRDS(file.path(data_dir, "input/metadata.rds"))
legend <- readRDS(file.path(data_dir, "input/legend.rds"))

supp_daily_wide <- readRDS(file.path(data_dir, "input/supp_daily_wide.rds"))
food_supp_map_anno <- readRDS(file.path(data_dir, "input/food_supp_map_anno.rds"))


food_daily_wide <- metadata %>% 
  select(starts_with("dr1t")) %>% 
  rename_with(~ paste0(.x, "_food"))

food_cols <- names(food_daily_wide) %>%
  str_subset("_food$") %>%
  str_remove("_food$")
# 30

nutrient_daily_wide <- food_daily_wide %>%
  rownames_to_column("sample_id") %>% 
  full_join(supp_daily_wide, by = "sample_id")

for (x in food_cols) {
  food_col <- paste0(x, "_food")
  supp_col <- paste0(x, "_supp_daily")
  total_col <- paste0(x, "_daily")
  
  if (food_col %in% names(nutrient_daily_wide)) {
    nutrient_daily_wide[[total_col]] <-
      nutrient_daily_wide[[food_col]] + coalesce(nutrient_daily_wide[[supp_col]], 0)
  }
}

library(tidyverse)

n_food <- names(nutrient_daily_wide) %>%
  str_subset("_food$") %>%
  length()

n_supp <- names(nutrient_daily_wide) %>%
  str_subset("_supp_daily$") %>%
  length()

n_daily <- names(nutrient_daily_wide) %>%
  str_subset("_daily$") %>%
  str_subset("(?<!supp)_daily$", negate = FALSE) %>%
  length()

tibble(type = c("food", "supp_daily", "daily_total"),
  n_col = c(n_food, n_supp, n_daily))
# A tibble: 3 × 2
# type        n_col
# <chr>       <int>
# 1 food           30
# 2 supp_daily     16
# 3 daily_total    30



## vis -----------
library(tidyverse)

##  Overview --------------

plot_df <- nutrient_daily_wide %>%
  pivot_longer( cols = -sample_id,
    names_to = c("food_col", "source"),
    names_pattern = "^(dr1t[a-z0-9]+)_(food|supp_daily|daily)$",
    values_to = "value" ) %>%
  filter( !is.na(food_col),
    source %in% c("food", "supp_daily", "daily"),
    food_col %in% food_cols ) %>%
  left_join(food_supp_map_anno %>%
      select(food_col, food_full_label, food_label, food_unit, supp_col, supp_name) %>%
      distinct(),
      by = "food_col" ) %>%
  mutate(source = factor(source,
      levels = c("food", "supp_daily", "daily"),
      labels = c("Food", "Supplement", "Total")),
    food_label = fct_reorder(food_label, value, .fun = median, .desc = TRUE))

p_nutrient_source_lg1p <- ggplot(plot_df, aes(x = source, y = value, fill = source)) +
  geom_violin(trim = FALSE, alpha = 0.35, linewidth = 0.2) +
  geom_boxplot(width = 0.18, outlier.size = 0.5, alpha = 0.8) +
  facet_wrap(~ food_label, scales = "free_y", ncol = 4) +
  scale_y_continuous(trans = "log1p") +
  labs(x = NULL, y = "Daily intake (log1p scale)") +
  theme_classic(base_size = 11, base_family = "sans") +
  theme(legend.position = "none", strip.text = element_text(size = 9))

p_nutrient_source_lg1p

# ggsave(file.path(fig_dir, "p_nutrient_source_lg1p.png"), p_nutrient_source_lg1p, width = 12, height = 12,  dpi = 300)
# ggsave(file.path(fig_dir, "p_nutrient_source.svg"), p_nutrient_source , width = 12, height = 12)



## .--- a --------------
### diet R2 -------------
daily_total_cols <- names(nutrient_daily_wide) %>%
  str_subset("_daily$") %>%
  setdiff(names(nutrient_daily_wide) %>%
      str_subset("_supp_daily$"))

length(daily_total_cols)
# should be 30

nutrient_features_total <- nutrient_daily_wide %>%
  select(sample_id, all_of(daily_total_cols))

metadata_nutr_total <- metadata %>%
  rownames_to_column("sample_id") %>%
  left_join(nutrient_features_total,by = "sample_id")

saveRDS(metadata_nutr_total, file.path(data_tmp_dir, "metadata_nutr_total.rds"))


library(tidyverse)

nutrients_total <- daily_total_cols

partial_r2_results_total <- purrr::map_dfr(nutrients_total, function(nutr) {
 
   full_formula <- as.formula(paste(nutr, "~ Diet + Age_year + Female + BMI"))
  reduced_formula <- as.formula(paste(nutr, "~ Age_year + Female + BMI"))
  
  fit_full <- lm(full_formula, data = metadata_nutr_total)
  fit_reduced <- lm(reduced_formula, data = metadata_nutr_total)
  
  RSS_full <- deviance(fit_full)
  RSS_reduced <- deviance(fit_reduced)
  
  partial_R2 <- (RSS_reduced - RSS_full) / RSS_reduced
  
  tibble( nutrient = nutr,
    R2_model = summary(fit_full)$r.squared,
    partial_R2 = partial_R2,
    p_Diet = anova(fit_full)["Diet", "Pr(>F)"])
}) %>%
  mutate(p_adj = p.adjust(p_Diet, method = "BH"),
    sig = case_when(p_adj < 0.1 ~ "FDR-adjusted p < 0.1",
      TRUE ~ "Not significant"))



nutrient_annotation <- legend %>% 
  filter(type == "nutrient")

add_cols <- food_supp_map_anno %>% 
  filter(relation_type %in% c("direct", "direct_or_close")) %>%
  pull(food_col) %>%
  unique()

add_cols
# [1] "dr1tcalc"       "dr1tmagn"       "dr1tiron"       "dr1tvita"       "dr1tvitd"       "dr1tvite"       "dr1tvitb1"     
# [8] "dr1tb2"         "dr1tniacinequi" "dr1tvitb6"      "dr1tvitb12"     "dr1tvitc"       "dr1tfa"         "dr1tzinc"      
# [15] "dr1tiodine"     "dr1tcholine"


nutrient_annotation_total <- nutrient_annotation %>%
  mutate(col_name = paste0(as.character(col_name), "_daily"),
    has_supp = str_remove(col_name, "_daily$") %in% add_cols
  ) %>%
  mutate(label = if_else(has_supp, paste0(label, "+supp"), label),
    full_label = if_else( has_supp, str_replace(full_label, "\\)$", ", food + supplement)"),full_label)
  ) %>%
  select(type, col_name, full_label, label)

saveRDS(nutrient_annotation_total, file.path(data_tmp_dir, "nutrient_annotation_total.rds"))



plot_df_total <- partial_r2_results_total %>%
  left_join(nutrient_annotation_total,  by = c("nutrient" = "col_name")) %>%
  mutate(sig = factor(sig,levels = c("FDR-adjusted p < 0.1", "Not significant")) ) %>%
  arrange(sig, desc(partial_R2)) %>%
  mutate(label = factor(label, levels = rev(unique(label))) )

p_diet_sR2_total <- ggplot(plot_df_total, aes(x = label)) +
  # overall R²
  geom_col( aes(y = R2_model),fill = "grey85",color = "grey60",  width = 0.6) +
  # Diet partial R²
  geom_col( aes(y = partial_R2, fill = sig),  width = 0.55) +
  scale_fill_manual(values = c("FDR-adjusted p < 0.1" = "#4C72B0",  "Not significant" = "grey60" )) +
  coord_flip() +
  theme_bw(base_size = 14, base_family = "sans") +
  theme(axis.text = element_text(color = "black"),
    axis.title = element_text(color = "black"),
    axis.title.y = element_text(color = "black",margin = margin(r = 10)),
    axis.title.x = element_text(color = "black",margin = margin(t = 10),size = 12),
    legend.text = element_text(color = "black"),
    legend.title = element_text(color = "black")) +
  labs( x = "",  y = "Explained variance (R²)",  fill = "Significance")

p_diet_sR2_total

ggsave(file.path(fig_dir, "p_diet_sR2_total.png"), p_diet_sR2_total, width = 5.5, height = 7,  dpi = 300)
ggsave(file.path(fig_dir, "p_diet_sR2_total.svg"), p_diet_sR2_total, width = 5.5, height = 7)






### dendrogram -----------------
library(dendextend)
library(ggdendro)
library(patchwork)
library(scales)
library(tidyverse)

# 30 total nutrient columns
daily_total_cols <- names(nutrient_daily_wide) %>%
  str_subset("_daily$") %>%
  setdiff(names(nutrient_daily_wide) %>% str_subset("_supp_daily$"))

# total nutrient feature table
nutrient_features_total <- nutrient_daily_wide %>%
  select(sample_id, all_of(daily_total_cols)) %>%
  column_to_rownames("sample_id")

# order by updated label
var_order_total <- plot_df_total %>%
  arrange(label) %>%
  pull(nutrient)

# Spearman correlation matrix
cor_mat_total <- cor( nutrient_features_total[, var_order_total],
  method = "spearman",use = "pairwise.complete.obs")

dist_mat_total <- as.dist(1 - abs(cor_mat_total))
hc_total <- hclust(dist_mat_total, method = "average")
dend_total <- as.dendrogram(hc_total)
dend_rot_total <- dendextend::rotate(dend_total, var_order_total)

ddata_total <- dendro_data(dend_rot_total, type = "rectangle")
seg_total <- ddata_total$segments

p_dend_total <- ggplot(seg_total) +
  geom_segment( aes(x = x, y = y, xend = xend, yend = yend),
    colour = "grey30", linewidth = 0.6) +
  geom_hline( yintercept = 0.3, linetype = "22", colour = "firebrick3", linewidth = 0.6, alpha = 0.8) +
  annotate("text",  x = Inf, y = 0.3, label = "ρ = 0.7", hjust = 1.1, vjust = -0.5, colour = "firebrick3", size = 3) +
  scale_y_continuous( name = "Spearman correlation (|ρ|)",
    breaks = 1 - seq(0.2, 1.0, 0.2),
    labels = function(x) scales::number(1 - x, accuracy = 0.1),
    expand = expansion(mult = c(0, 0.02))) +
  coord_flip() +
  theme_minimal(base_size = 10, base_family = "sans") +
  theme(axis.text.y  = element_blank(),
    axis.title.y = element_blank(),
    axis.ticks.y = element_blank(),
    panel.grid   = element_blank(),
    plot.margin  = margin(5.5, 5.5, 5.5, 5.5)  )

p_dend_total

ggsave(file.path(fig_dir, "p_dend_total.png"), p_dend_total, width = 2.0, height = 7, dpi = 300)
ggsave(file.path(fig_dir, "p_dend_total.svg"), p_dend_total, width = 2.0, height = 7)



### reps------------
h_cut <- 0.3

nutrient_cluster_total <- cutree(hc_total, h = h_cut) %>%
  tibble( nutrient = names(.),
    cluster  = as.integer(.))

nutrient_cluster_r2_total <- nutrient_cluster_total %>%
  left_join(partial_r2_results_total %>%
      select(nutrient, partial_R2, p_Diet, p_adj),
    by = "nutrient" )

reps_nutrients_total <- nutrient_cluster_r2_total %>%
  group_by(cluster) %>%
  arrange(desc(partial_R2), .by_group = TRUE) %>%
  slice(1) %>%
  ungroup()

reps_nutrients_total

reps_nutr_total <- reps_nutrients_total$nutrient
reps_nutr_total 
# [1] "dr1tvitc_daily"       "dr1tiron_daily"       "dr1tvitd_daily"       "dr1talc_daily"        "dr1tniacinequi_daily"
# [6] "dr1tcarb_daily"       "dr1tpota_daily"       "dr1tzinc_daily"       "dr1tpufa_daily"       "dr1tcalc_daily"      
# [11] "dr1tsodi_daily"       "dr1tmufa_daily"       "dr1tfa_daily"         "dr1tiodine_daily"     "dr1tcholine_daily"   
# [16] "dr1tfibe_daily"       "dr1tchol_daily"       "dr1tvitb12_daily"     "dr1tsfa_daily"


saveRDS(reps_nutr_total, file.path(data_tmp_dir, "reps_nutr_total.rds"))


### reps label in diet R2 plot-----------

plot_df_total2 <- plot_df_total %>%
  mutate(is_reps = nutrient %in% reps_nutrients_total$nutrient)

p_diet_sR2_reps_total <- ggplot(plot_df_total2, aes(x = label)) +
  geom_col(aes(y = R2_model),
    fill  = "grey85",  color = "grey60",width = 0.6 ) +
  geom_col( aes(y = partial_R2, fill = sig),width = 0.55) +
  scale_y_continuous(expand = expansion(mult = c(1.25, 0.02))) +
  scale_fill_manual(values = c( "FDR-adjusted p < 0.1" = "#4C72B0","Not significant" = "grey60")) +
  coord_flip() +
  scale_x_discrete(labels = NULL) +
  geom_text(data = plot_df_total2 %>% filter(!is_reps),
    aes(y = -0.03, label = label),
    hjust = 1,  size = 3.5,   family = "sans",  fontface = "plain") +
  geom_text(data = plot_df_total2 %>% filter(is_reps),
    aes(y = -0.03, label = label),
    hjust = 1,  size = 3.5,   family = "sans",  fontface = "bold", color = "black") +
  theme_classic(base_size = 11, base_family = "sans") +
  theme(text = element_text(family = "sans"),
    axis.title.y = element_text(margin = margin(r = 10)),
    axis.title.x = element_text(margin = margin(t = 10))
  ) +
  labs( x = NULL,  y = "Explained variance (R²)",   fill = "Significance" )

p_diet_sR2_reps_total

ggsave(file.path(fig_dir, "p_diet_sR2_reps_total.png"), p_diet_sR2_reps_total, width = 5.5, height = 7, dpi = 300)
ggsave(file.path(fig_dir, "p_diet_sR2_reps_total.svg"), p_diet_sR2_reps_total, width = 5.5, height = 7)




## .--- b --------------
## use new total data:

# reps_nutr_total
# Nutrient_reps_total
# nutrient_annotation_total
# metadata_total  - nutrient_daily_wide - metadata_nutr_total
# 
# metadata_nutr_total <- metadata_updata %>% 
#   rownames_to_column("sample_id") %>% 
#   select(sample_id:Diet_dur_y) %>% 
#   left_join(nutrient_daily_wide)

# head(reps_nutr)
# [1] "dr1talc"  "dr1tcarb" "dr1tfa"   "dr1tcalc" "dr1tvite" "dr1tsodi"

# reverse the order
reps_nutr_total_rev <- rev(reps_nutr_total)

### Scaling -----------

# Scaling parameters (total intake)

nutrient_df_total <- metadata_nutr_total[, reps_nutr_total_rev]

nutrient_scaled_total <- scale(nutrient_df_total)

center_total <- attr(nutrient_scaled_total, "scaled:center")
scale_sd_total <- attr(nutrient_scaled_total, "scaled:scale")

scaling_parameters_total <- tibble(
  nutrient = names(center_total),
  mean = center_total,
  sd = scale_sd_total
) %>%
  as.data.frame() %>%
  left_join(
    nutrient_annotation_total %>%
      rename(nutrient = "col_name") %>%
      select(-type),
    by = "nutrient"
  )

scaling_parameters_total

write_csv(scaling_parameters_total, file.path(table_dir, "dietary_gradient_scaling_parameters_total.csv"))



### PCA -------------
Nutrient_reps_total <- metadata_nutr_total %>%
  select(sample_id, all_of(reps_nutr_total_rev)) %>% 
  column_to_rownames("sample_id")

### 
library(FactoMineR)

res.pca.total <- PCA(Nutrient_reps_total, graph = FALSE)

print(res.pca.total)



# library(factoextra)
# 
# eig.val.total <- get_eigenvalue(res.pca.total)
# 
# eig.val.total



## 1. variance explained by PCx

p_scree_total <- fviz_eig(
  res.pca.total,addlabels = TRUE,  ylim = c(0, 40),
  barfill = "grey70",  barcolor = "grey40",  linecolor = "black",  ncp = 10) +
  theme_classic(base_size = 14, base_family = "sans") +
  scale_y_continuous(expand = expansion(mult = c(0, 0)) ) +
  scale_x_discrete(expand = expansion(add = c(0.2, 1)) ) +
  labs(title = NULL)

p_scree_total

## consider to take PC1 and PC2

ggsave(file.path(fig_dir, "p_scree_total.png"), p_scree_total, width = 6,height = 5, dpi = 300)
ggsave(file.path(fig_dir, "p_scree_total.svg"), p_scree_total, width = 6,height = 5)



## compare 1

## retrieve the PCA result of food only
metadata <- readRDS(file.path(data_dir, "input/metadata.rds"))
nutrient_features <- metadata %>%   dplyr::select(starts_with("dr1t"))
reps_nutr <- readRDS("data/tmp/reps_nutr.rds")
Nutrient_reps <- nutrient_features %>%
  dplyr::select(all_of(rev(reps_nutr)))

library(FactoMineR)
res.pca <- PCA(Nutrient_reps, graph = FALSE);
print(res.pca)

library(factoextra)
eig.val <- get_eigenvalue(res.pca)


## PCA reusult of +supp
Nutrient_reps_total <- metadata_nutr_total %>%
  select(sample_id, all_of(reps_nutr_total_rev)) %>% 
  column_to_rownames("sample_id")

### 
library(FactoMineR)

res.pca.total <- PCA(Nutrient_reps_total, graph = FALSE)

print(res.pca.total)



library(factoextra)

eig.val.total <- get_eigenvalue(res.pca.total)


## take PC1 and PC2 ---------------

### biplot------
## points + arrow


nutr_reps_pca_total <- prcomp(Nutrient_reps_total,scale. = TRUE)

summary(nutr_reps_pca_total)

# 1.
# PCA scores to plot the points
scores_total_raw <- as.data.frame(nutr_reps_pca_total$x[, 1:2]) %>%
  rownames_to_column("sample_id") %>%
  rename(PC1_raw = PC1,PC2_raw = PC2) %>%
  mutate(# PC1 = -PC1_raw,  # PC2 = -PC2_raw,
    Diet = metadata_nutr_total$Diet) 

# anchor sample
anchor_id <- "SMPL69"

anchor_row <- scores_total_raw %>%
  filter(sample_id == anchor_id)

# automatically orient PCs
pc1_sign <- ifelse(anchor_row$PC1_raw > 0, 1, -1)
pc2_sign <- ifelse(anchor_row$PC2_raw < 0, 1, -1)

scores_total <- scores_total_raw %>%
  mutate( PC1 = PC1_raw * pc1_sign,
    PC2 = PC2_raw * pc2_sign,
    Diet = metadata_nutr_total$Diet) 

saveRDS(scores_total, file.path(data_tmp_dir, "scores_total.rds"))

## save parameters
library(factoextra)

nutr_reps_pca_total <- prcomp(Nutrient_reps_total,scale. = TRUE)

summary(nutr_reps_pca_total)

nutr_reps_pca_loading_total <- round( nutr_reps_pca_total$rotation[, 1:2],  2) %>%
  as.data.frame() %>%
  rownames_to_column("col_name") %>%
  # mutate(
  #   PC2 = -PC2   # keep dr1tchol with positive PC2
  # ) %>%
  mutate( PC1 = PC1 * pc1_sign,  PC2 = PC2 * pc2_sign ) %>%
  left_join(nutrient_annotation_total %>%
              select(-type),  by = "col_name" ) %>%
  rename( nutrient = "col_name",PC1_loading = "PC1",PC2_loading = "PC2" )

nutr_reps_pca_loading_total

Nutr_mod_para_total <- scaling_parameters_total %>%
  left_join(nutr_reps_pca_loading_total %>%
              select(nutrient, PC1_loading, PC2_loading),
            by = "nutrient" ) %>%
  select( nutrient, label, full_label, everything()  )

write_csv(Nutr_mod_para_total,file.path(table_dir, "Nutr_mod_para_total.csv"))



# 2.
# Explained variance on X/Y axis
var_exp_total <- round(100 * summary(nutr_reps_pca_total)$importance[2, 1:2],  1)
var_exp_total


# 3.
# PCA variable coordinates and cos2 from FactoMineR

library(FactoMineR)

res.pca.total <- PCA(Nutrient_reps_total, graph = FALSE)

print(res.pca.total)

var_total <- get_pca_var(res.pca.total)

cos2_dim12_df_total <- as.data.frame(
  var_total$cos2[, 1:2, drop = FALSE]
) %>%
  rownames_to_column("col_name") %>%
  mutate(cos2_dim12 = Dim.1 + Dim.2 ) %>%
  select(col_name, cos2_dim12)


# 4.
# add arrows to show the nutrient vectors
arrow_mult <- 4
label_size <- 5

nutr_coord_total <- as.data.frame(
  var_total$coord[, 1:2, drop = FALSE]
) %>%
  rownames_to_column("col_name") %>%
  rename(PC1_raw = Dim.1, PC2_raw = Dim.2 ) %>%
  # mutate(PC1 = PC1_raw, PC2 = -PC2_raw) %>%
  mutate(PC1 = PC1_raw, PC2 = PC2_raw) %>%
  left_join(nutrient_annotation_total, by = "col_name" ) 
  # rename( PC1_raw = Dim.1,PC2_raw = Dim.2 ) %>%
  # mutate( PC1 = PC1_raw * pc1_sign,  PC2 = PC2_raw * pc2_sign ) %>%
  # left_join(nutrient_annotation_total,  by = "col_name"  )

# Add cos2 for arrow/label color
nutr_coord_cos2_total <- nutr_coord_total %>%
  left_join(cos2_dim12_df_total, by = "col_name" ) %>%
  mutate(label = if_else(is.na(label) | label == "", col_name, label ),
    PC1s = PC1 * arrow_mult,
    PC2s = PC2 * arrow_mult )

# 5.
# plot
library(ggnewscale)
library(ggrepel)

p_biplot_coord_cos2_total <- ggplot() +
  geom_hline(yintercept = 0,linetype = "dashed",color = "grey60") +
  geom_vline(xintercept = 0,linetype = "dashed",color = "grey60") +
  # sample scores
  geom_point(data = scores_total,  aes(PC1, PC2, fill = Diet),
    size = 3,   alpha = 0.7,  shape = 21,   color = "white",  stroke = 0.4) +
 
  # # add sample id
  # geom_text_repel(data = scores_total,aes(PC1, PC2, label = sample_id),   
  #                 size = 2.5, family = "sans", color = "grey20", max.overlaps = 50,
  #                 box.padding = 0.3,point.padding = 0.2,segment.size = 0.15,  show.legend = FALSE ) +
  
  # scale_fill_manual(values = grpcol_diet, name = "Dietary group") +
  
  scale_fill_manual(values = grpcol_diet, 
                    breaks = c("omnivore", "vegetarian", "vegan"),
                    labels = c("Omnivore", "Vegetarian", "Vegan"),
                    name = "Dietary group") +
  ggnewscale::new_scale_color() +
  # arrows
  geom_segment(data = nutr_coord_cos2_total,
    aes(x = 0,y = 0,xend = PC1s,yend = PC2s,color = cos2_dim12),
    linewidth = 0.7,
    arrow = arrow(length = unit(0.2, "cm")),
    inherit.aes = FALSE
  ) +
  # upper labels
  geom_text_repel(
    data = subset(nutr_coord_cos2_total, PC2s >= 0),
    aes(PC1s,  PC2s, label = label, color = cos2_dim12),
    size = label_size,
    family = "sans",
    max.overlaps = Inf,
    box.padding = 0.35,
    point.padding = 0.25,
    force = 2,
    force_pull = 0.05,
    nudge_x = 1.4,
    nudge_y = 1.2,
    segment.size = 0.15,
    inherit.aes = FALSE
  ) +
  
  # lower labels
  geom_text_repel(
    data = subset(nutr_coord_cos2_total, PC2s < 0),
    aes(PC1s, PC2s, label = label, color = cos2_dim12 ),
    size = label_size,
    family = "sans",
    max.overlaps = Inf,
    box.padding = 0.35,
    point.padding = 0.25,
    force = 2,
    force_pull = 0.05,
    nudge_x = 1.4,
    nudge_y = -1.2,
    segment.size = 0.15,
    inherit.aes = FALSE
  ) +
  scale_color_gradientn(
    colors = c( "#008DFF",  "#F4B400",  "#FF0054"),
    # name = expression(cos^2 ~ "(PC1 + PC2)")
    name = expression("Cumulative " * cos^2)
    ) +
  scale_x_continuous( breaks = c(-8, -6, -4, -2, 0, 2, 4, 6, 8) ) +
  scale_y_continuous( breaks = c(-4, -2, 0, 2, 4) ) +
  labs( 
    x = paste0("Total-intake NIG1 (PC1, ", var_exp_total[1], "%)"),
    y = paste0("Total-intake NIG2 (PC2, ", var_exp_total[2], "%)"),
    title = "") +
  theme_test(base_size = 14, base_family = "sans") +
  theme(legend.position = "right",
    panel.grid = element_line(color = "grey85")  )

p_biplot_coord_cos2_total

# without id
ggsave(file.path(fig_dir, "p_biplot_coord_cos2_total_mult4.png"),  p_biplot_coord_cos2_total,
  width = 8,  height = 6,  dpi = 300)
ggsave(file.path(fig_dir, "p_biplot_coord_cos2_total_mult4.svg"),  p_biplot_coord_cos2_total,
  width = 8,  height = 6)

# with id
ggsave(file.path(fig_dir, "p_biplot_coord_cos2_total_mult4_id.png"),  p_biplot_coord_cos2_total,
       width = 10,  height = 8,  dpi = 300)
# ggsave(file.path(fig_dir, "p_biplot_coord_cos2_total_mult4_id.svg"),  p_biplot_coord_cos2_total,
#         width = 8,  height = 6)



### boxplot-------------


# pc2
metadata_reps_pca_total <- metadata_nutr_total %>%
  # rownames_to_column("sample_id") %>%
  left_join(scores_total %>% select(sample_id, PC1, PC2),by = "sample_id") %>%
  rename( Nutr_PC1_total = PC1,  Nutr_PC2_total = PC2) %>%
  column_to_rownames("sample_id") %>% 
  select(Nutr_PC1_total, Nutr_PC2_total, everything())

saveRDS(metadata_reps_pca_total, file.path(data_tmp_dir, "metadata_reps_pca_total.rds"))
metadata_reps_pca_total <- readRDS(file.path(data_tmp_dir, "metadata_reps_pca_total.rds"))

aov_res_total <- aov( Nutr_PC2_total ~ Diet,  data = metadata_reps_pca_total)

shapiro.test(residuals(aov_res_total))

qqnorm(residuals(aov_res_total))
qqline(residuals(aov_res_total))


library(car)

leveneTest(Nutr_PC2_total ~ Diet,data = metadata_reps_pca_total)

summary(aov_res_total)
#              Df Sum Sq Mean Sq F value   Pr(>F)    
# Diet          2  88.63   44.32    27.9 2.26e-10 ***
# Residuals   101 160.45    1.59                     
# ---
# Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1


TukeyHSD(aov_res_total)

tuk_df_total <- TukeyHSD(aov_res_total)$Diet %>%
  as.data.frame() %>%
  rownames_to_column("comparison") %>%
  mutate(
    group1 = str_split_fixed(comparison, "-", 2)[, 1],
    group2 = str_split_fixed(comparison, "-", 2)[, 2],
    p_adj = `p adj`
  ) %>%
  select(group1, group2, p_adj) %>%
  mutate(
    y.position = 3.6 + rev(seq(0.2, by = 0.8, length.out = n()))
  )

tuk_df_total$p.signif <- cut(
  tuk_df_total$p_adj,
  breaks = c(-Inf, 0.001, 0.01, 0.1, Inf),
  labels = c("***", "**", "*", "ns")
)

p_biplot_pc2_total <- ggplot(
  metadata_reps_pca_total,
  aes(x = Diet,  y = Nutr_PC2_total,color = Diet)
) +
  geom_boxplot(
    width = 0.75,
    fill = NA,
    size = 0.6,
    outlier.shape = 21,
    outlier.size = 2.2,
    outlier.stroke = 0.6,
    outlier.alpha = 0.6
  ) +
  scale_color_manual(values = grpcol_diet) +
  scale_x_discrete(expand = expansion(mult = c(0.8, 0.8)) ) +
  scale_y_continuous( breaks = c(-4, -2, 0, 2, 4),
    expand = expansion(mult = c(0.02, 0.05))) +
  labs( x = NULL,  y = "Nutrient PC2 total"  ) +
  theme_classic(base_family = "sans",  base_size = 14 ) +
  theme(axis.line = element_line(size = 0.6),
    axis.ticks = element_line(size = 0.5),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    legend.position = "none",
    plot.margin = margin(5, 5, 5, 5)  )

p_biplot_pc2_total_sig <- p_biplot_pc2_total +
  ggpubr::stat_pvalue_manual(
    tuk_df_total,
    label = "p.signif",
    tip.length = 0.008,
    size = 4.5,
    family = "sans")

p_biplot_pc2_total_sig

ggsave(file.path(fig_dir, "p_biplot_pc2_total_sig.png"),p_biplot_pc2_total_sig,
       width = 2,  height = 8,  dpi = 300)

ggsave(file.path(fig_dir, "p_biplot_pc2_total_sig.svg"),  p_biplot_pc2_total_sig,  
       width = 2, height = 8)



## PC1
aov_res_total_pc1 <- aov( Nutr_PC1_total ~ Diet,data = metadata_reps_pca_total)

shapiro.test(residuals(aov_res_total_pc1))

qqnorm(residuals(aov_res_total_pc1))
qqline(residuals(aov_res_total_pc1))

leveneTest( Nutr_PC1_total ~ Diet,data = metadata_reps_pca_total)

summary(aov_res_total_pc1)

kruskal.test(Nutr_PC1_total ~ Diet, data = metadata_reps_pca_total)

# p-value = 0.538

p_biplot_pc1_total <- ggplot(metadata_reps_pca_total,
  aes(x = Diet,   y = Nutr_PC1_total,    color = Diet )) +
  geom_boxplot(
    width = 0.75,
    fill = NA,
    size = 0.6,
    outlier.shape = 21,
    outlier.size = 2.2,
    outlier.stroke = 0.6,
    outlier.alpha = 0.6
  ) +
  scale_color_manual(values = grpcol_diet) +
  scale_x_discrete(expand = expansion(mult = c(0.8, 0.8))) +
  scale_y_continuous(breaks = c(-4, -2, 0, 2, 4, 6, 8),
    expand = expansion(mult = c(0.02, 0.05))) +
  labs( x = NULL,  y = "Nutrient PC1 total" ) +
  theme_test( base_family = "sans",  base_size = 14 ) +
  theme(axis.line = element_line(size = 0.6),
    axis.ticks = element_line(size = 0.5),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    legend.position = "none",
    plot.margin = margin(5, 5, 5, 5)  )

p_biplot_pc1_total

ggsave(file.path(fig_dir, "p_biplot_pc1_total.png"),p_biplot_pc1_total,
       width = 2,  height = 8,  dpi = 300)
ggsave(file.path(fig_dir, "p_biplot_pc1_total.svg"),p_biplot_pc1_total,  
       width = 2,  height = 8)


# 3. --- compare to food only--------------

## cor of PC2 --------
metadata_reps_pca <- readRDS("data/tmp/metadata_reps_pca.rds")
metadata_reps_pca_total <- readRDS(file.path(data_tmp_dir, "metadata_reps_pca_total.rds"))

pc_compare <- metadata_reps_pca %>%
  rownames_to_column("sample_id") %>%
  select(sample_id, Diet, Nutr_PC1, Nutr_PC2) %>%
  rename(Nutr_PC1_food = Nutr_PC1, Nutr_PC2_food = Nutr_PC2) %>%
  left_join(
    metadata_reps_pca_total %>%
      rownames_to_column("sample_id") %>%
      select(sample_id, Nutr_PC1_total, Nutr_PC2_total),
    by = "sample_id"
  )




library(tidyverse)

p_pc_compare_linear <- ggplot(
  pc_compare,
  aes(Nutr_PC2_food, Nutr_PC2_total, color = Diet)
) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey50") +
  geom_smooth(method = "lm", se = FALSE, color = "black", linewidth = 0.8) +
  geom_point(size = 3, alpha = 0.8) +
  scale_color_manual(values = grpcol_diet) +
  theme_classic(base_size = 14)

p_pc_compare_linear

ggplot(pc_compare, aes(Nutr_PC2_food)) +
  geom_histogram(bins = 20) +
  theme_classic()

ggplot(pc_compare, aes(Nutr_PC2_total)) +
  geom_histogram(bins = 20) +
  theme_classic()

shapiro.test(pc_compare$Nutr_PC2_food)

shapiro.test(pc_compare$Nutr_PC2_total)

qqnorm(pc_compare$Nutr_PC2_food)
qqline(pc_compare$Nutr_PC2_food)

qqnorm(pc_compare$Nutr_PC2_total)
qqline(pc_compare$Nutr_PC2_total)

ggplot( pc_compare,aes(Nutr_PC2_food, Nutr_PC2_total)) +
  geom_point() +
  geom_smooth(method = "lm", se = FALSE, color = "red") +
  geom_smooth(method = "loess", se = FALSE, color = "blue") +
  theme_classic()

pc_compare %>% 
  mutate( abs_diff = abs(Nutr_PC2_total - Nutr_PC2_food)) %>%
  arrange(desc(abs_diff)) %>%
  head(10)

fit_pc <- lm( Nutr_PC2_total ~ Nutr_PC2_food,  data = pc_compare)

plot(fitted(fit_pc),residuals(fit_pc))

abline(h = 0, lty = 2)

cor.test(pc_compare$Nutr_PC2_food,pc_compare$Nutr_PC2_total,  method = "pearson")


cor_res_PC2 <- cor.test(pc_compare$Nutr_PC2_food, pc_compare$Nutr_PC2_total,  method = "pearson")

r_val <- unname(cor_res_PC2$estimate)
p_val <- cor_res_PC2$p.value
p_val
# 2.953538e-29


cor_label_PC2 <- paste0(
  "Pearson r = ", round(r_val, 2), "\n",
  "p = ", format(p_val, scientific = TRUE, digits = 3)
)
cor_label_PC2

pc2_compare <- pc_compare %>%
  mutate(abs_diff = abs(Nutr_PC2_total - Nutr_PC2_food) )

label_df_PC2 <- pc2_compare %>%
  slice_max(abs_diff, n = 10)


library(ggrepel)

p_pc2_compare <- ggplot( pc2_compare, aes(Nutr_PC2_food,  Nutr_PC2_total,  color = Diet)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed",  color = "grey50", linewidth = 0.6) +
  geom_smooth(method = "lm",se = FALSE,  color = "black",  linewidth = 0.8) +
  # geom_point(size = 3, alpha = 0.8) +
  geom_point(aes(fill = Diet), shape = 21, color = "white",  stroke = 0.25, size = 3, alpha = 0.7) +
  # geom_text_repel(data = label_df_PC2, aes(label = sample_id, color = Diet),
  #                 size = 3,  family = "sans", # color = "grey20",
  #                 box.padding = 0.3,
  #                 point.padding = 0.2,
  #                 segment.size = 0.2,
  #                 max.overlaps = Inf,
  #                 show.legend = FALSE) +
  annotate("text",
           x = min(pc_compare$Nutr_PC2_food, na.rm = TRUE),
           y = max(pc_compare$Nutr_PC2_total, na.rm = TRUE),
           label = cor_label_PC2,
           hjust = 0,  vjust = 0.5, size = 4, family = "sans") +
  # scale_color_manual(values = grpcol_diet) +
  # scale_fill_manual(values = grpcol_diet) +
  scale_fill_manual(
    values = grpcol_diet,
    breaks = c("omnivore", "vegetarian", "vegan"),
    labels = c("Omnivore", "Vegetarian", "Vegan"),
    name = "Dietary group"
  ) +
  scale_color_manual(values = grpcol_diet) +
  scale_x_continuous(limits = c(-6.2, 5),  breaks = seq(-6, 6, by = 2)) +
  scale_y_continuous(limits = c(-5, 5),  breaks = seq(-6, 6, by = 2)) +
  coord_equal() +
  labs(x = "Food-derived NIG2",
    y = "Total-intake NIG2" ) +
  theme_classic(base_size = 14,  base_family = "sans") +
  theme(legend.position = "none")

p_pc2_compare

ggsave(file.path(fig_dir, "p_pc2_compare.png"), p_pc2_compare, width = 4, height = 4, dpi = 300)
ggsave(file.path(fig_dir, "p_pc2_compare.svg"), p_pc2_compare, width = 4, height = 4)


pc2_compare %>%
  slice_max(abs_diff, n = 10) %>%
  select(sample_id, Diet, abs_diff)

ads_diff_check <- nutrient_daily_wide %>%
  left_join(metadata %>% rownames_to_column("sample_id") %>% select(sample_id, Diet, Female, BMI, Age_year), by = "sample_id") %>% 
  filter(sample_id %in% label_df_PC2$sample_id) %>%
  select(sample_id, Diet, ends_with("_supp_daily"))

ads_diff_check


## PC1
cor_res_PC1 <- cor.test(pc_compare$Nutr_PC1_food, pc_compare$Nutr_PC1_total,  method = "spearman")
cor_res_PC1


## matrix (protest) --------------
fmt_p <- function(p) {
  if (p < 1e-3) {
    formatC(p, format = "e", digits = 2)
  } else {
    formatC(p, format = "f", digits = 3)
  }
}
# end --------

library(vegan)

scores_food <- metadata_reps_pca %>%
  rownames_to_column("sample_id") %>%
  arrange(sample_id) %>%
  select(sample_id, Nutr_PC1, Nutr_PC2) %>% 
  column_to_rownames("sample_id")

scores_total <- metadata_reps_pca_total %>%
  rownames_to_column("sample_id") %>%
  arrange(sample_id) %>%
  select(sample_id, Nutr_PC1_total, Nutr_PC2_total) %>% 
  column_to_rownames("sample_id")

proc <- protest(
  X = as.matrix(scores_food),
  Y = as.matrix(scores_total),
  permutations = 9999
)

proc
# Correlation in a symmetric Procrustes rotation: 0.9139 
# Significance:  1e-04 


pc_food <- metadata_reps_pca %>%
  rownames_to_column("sample_id") %>%
  select(sample_id, Diet, Nutr_PC1, Nutr_PC2) %>%
  rename(PC1_food = Nutr_PC1,  PC2_food = Nutr_PC2)

pc_total <- metadata_reps_pca_total %>%
  rownames_to_column("sample_id") %>%
  select(sample_id, Nutr_PC1_total, Nutr_PC2_total) %>%
  rename(PC1_total = Nutr_PC1_total,PC2_total = Nutr_PC2_total)

pc_pair <- pc_food %>%
  left_join(pc_total, by = "sample_id") %>%
  mutate(shift_dist = sqrt((PC1_total - PC1_food)^2 + (PC2_total - PC2_food)^2)  )

# label most shifted samples
# label_df <- pc_pair %>%
#   slice_max(shift_dist, n = 10)


proc_label <- paste0(
  "Procrustes r = ", round(proc$t0, 2),
  "\n p = ", fmt_p(proc$signif)
)

# paired movement plot
library(ggrepel)

p_pca_shift <- ggplot() +
  geom_segment(data = pc_pair, aes(x = PC1_food, y = PC2_food,
      xend = PC1_total, yend = PC2_total,   color = Diet),
    linewidth = 0.3,  alpha = 0.8,  arrow = arrow(length = unit(0.12, "cm"))) +
  geom_point(data = pc_pair,
    aes(PC1_food, PC2_food, color = Diet),
    shape = 1,
    stroke = 1,
    size = 3,
    alpha = 0.9
  ) +
  geom_point(
    data = pc_pair,
    aes(PC1_total, PC2_total, fill = Diet),
    shape = 21,
    color = "white",
    stroke = 0.4,
    size = 3.2,
    alpha = 0.7
  ) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey70") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey70") +
  scale_color_manual(
    values = grpcol_diet,
    breaks = c("omnivore", "vegetarian", "vegan"),
    labels = c("Omnivore", "Vegetarian", "Vegan"),
    name = "Dietary group"
  ) +
  scale_fill_manual(
    values = grpcol_diet,
    breaks = c("omnivore", "vegetarian", "vegan"),
    labels = c("Omnivore", "Vegetarian", "Vegan"),
    name = "Dietary group"
  ) +
  scale_x_continuous(breaks = scales::breaks_width(2)) +
  scale_y_continuous(breaks = scales::breaks_width(2)) +
  labs(
    x = "NIG1",
    y = "NIG2",
    title = NULL
  ) +
  annotate(
    "text",
    x = -Inf,
    y = Inf,
    label = proc_label,
    hjust = -0.1,
    vjust = 1.2,
    size = 4,
    family = "sans"
  ) +
  coord_equal(clip = "off") +
  theme_test(base_size = 14, base_family = "sans") +
  theme(legend.position = "none",
    plot.margin = margin(t = 15, r = 5, b = 5, l = 5),
    panel.grid = element_line(color = "grey85"))

p_pca_shift

ggsave(file.path(fig_dir, "p_pca_shift.png"), p_pca_shift,
       width = 5,  height = 5,  dpi = 300)
ggsave(file.path(fig_dir, "p_pca_shift.svg"), p_pca_shift,  
       width = 5,  height = 5)


## loading ----------------

## RETRIEVE from only food
library(factoextra)

nutr_reps_pca <- prcomp(Nutrient_reps, scale. = TRUE)
summary(nutr_reps_pca)

nutr_reps_pca_loading <- round(nutr_reps_pca$rotation[, 1:2], 2) %>% 
  as.data.frame() %>%
  rownames_to_column("col_name") %>% 
  left_join(nutrient_annotation%>% dplyr::select(-type),by = "col_name") %>% 
  rename(nutrient="col_name", PC1_loading = "PC1", PC2_loading ="PC2") 

nutr_reps_pca_loading  


## compare

loading_compare_df <- nutr_reps_pca_loading %>%
  select(nutrient,
         PC1_loading_food = PC1_loading,
         PC2_loading_food = PC2_loading) %>%
  full_join(
    nutr_reps_pca_loading_total %>%
      mutate(nutrient = str_remove(nutrient, "_daily$")) %>%
      select(nutrient,
             PC1_loading_total = PC1_loading,
             PC2_loading_total = PC2_loading),
    by = "nutrient"
  ) %>%
  mutate(
    delta_PC1 = PC1_loading_total - PC1_loading_food,
    delta_PC2 = PC2_loading_total - PC2_loading_food
  )%>%
  arrange(desc(abs(delta_PC2)))

write_csv(loading_compare_df, file.path(table_dir,"loading_compare_df.csv"))

head(loading_compare_df)
# dr1tvitb12, dr1tvitd, dr1tvitc, dr1tiodine  





# 4.   PC1, PC2 distribution ------------------
p_PC1_dist_total <- ggplot(metadata_reps_pca_total, aes(x = Nutr_PC1_total)) +
  geom_histogram(bins = 30, fill = "grey70",color = "black",alpha = 0.6 ) +
  geom_density(aes(y = after_stat(count)),color = "#377eb8",linewidth = 1 ) +
  geom_vline(xintercept = quantile(metadata_reps_pca_total$Nutr_PC1_total,probs = c(0.25, 0.5, 0.75),na.rm = TRUE),
             linetype = "dashed",color = "red") +
  labs(title = "Distribution of Nutrient Intake Gradient 1 (NIG1)",x = "NIG1", y = "Count" ) +
  theme_classic(base_size = 12, base_family = "sans")

p_PC1_dist_total

p_PC2_dist_total <- ggplot(metadata_reps_pca_total, aes(x = Nutr_PC2_total)) +
  geom_histogram(bins = 30, fill = "grey70",color = "black",alpha = 0.6 ) +
  geom_density(aes(y = after_stat(count)),color = "#377eb8",linewidth = 1 ) +
  geom_vline(xintercept = quantile(metadata_reps_pca_total$Nutr_PC2_total,probs = c(0.25, 0.5, 0.75),na.rm = TRUE),
             linetype = "dashed",color = "red") +
  labs(title = "Distribution of Nutrient Intake Gradient 2 (NIG2)",x = "NIG2", y = "Count" ) +
  theme_classic(base_size = 12, base_family = "sans")

p_PC2_dist_total


## PC1/2 in 3 Diet 
df <- metadata_reps_pca_total

PC2_median <- median(df$Nutr_PC2_total, na.rm = TRUE)

df <- df %>%
  mutate( Nutr_PC2_grp_med = case_when(
    is.na(Nutr_PC2_total) ~ NA_character_,
    Nutr_PC2_total <= PC2_median  ~ "Low",
    Nutr_PC2_total >  PC2_median  ~ "High")
  )%>%
  mutate(
    Nutr_PC2_grp_med =  dplyr::recode(Nutr_PC2_grp_med,
                                      "Low"  = "plant_leaning",
                                      "High" = "animal_leaning"),
    Nutr_PC2_grp_med = factor(
      Nutr_PC2_grp_med,
      levels = c("plant_leaning", "animal_leaning")
    )
  )

tab_diet_lean <- table(df$Nutr_PC2_grp_med, df$Diet)
print(tab_diet_lean)
#                 omnivore vegetarian vegan
# plant_leaning         4         21    27
# animal_leaning       31         14     7

#                  omnivore vegetarian vegan
# plant_leaning         6         15    31
# animal_leaning       29         20     3

fisher_res <- fisher.test(tab_diet_lean)
print(fisher_res)

wil_res <- wilcox.test(Nutr_PC2_total ~ Nutr_PC2_grp_med, data = df)

sig_label <- cut(
  wil_res$p.value,
  breaks = c(-Inf, 0.001, 0.01, 0.05, Inf),
  labels = c("***", "**", "*", "ns")
) %>% as.character()

ymax <- max(df$Nutr_PC2_total, na.rm = TRUE)
y_pos <- ymax + 0.3 * abs(ymax)

p_NIG2_total_med_box <- ggplot(df,  aes(x = Nutr_PC2_grp_med, y = Nutr_PC2_total)) +
  geom_boxplot(aes(color = Nutr_PC2_grp_med), outlier.shape = NA, fill = NA, linewidth = 1.2,width = 0.6 ) +
  geom_quasirandom(aes(fill = Diet),shape = 21, color = "white", 
                   stroke = 0.25, dodge.width = 0.7, width = 0.12, size = 2.8, alpha = 0.7) +
  scale_color_manual(name = "Nutrient leaning group", values = grpcol_lean) +
  scale_fill_manual(name = "Dietary group", values = grpcol_diet) +
  scale_y_continuous(breaks = c(-4, -2, 0, 2, 4),
                     expand = expansion(mult = c(0.02, 0.05))) +
  labs(title = "",
       x = "", y = "NIG2(food+supp)") +
  theme_classic(base_size = 14) +
  theme(
    legend.position = "right",
    plot.title = element_text(hjust = 0.5),
    axis.text.x  = element_blank(),
    axis.ticks.x = element_blank()
  ) +
  geom_signif(
    comparisons = list(c("plant_leaning", "animal_leaning")),
    annotations = sig_label,
    y_position = y_pos,
    tip_length = 0.01,
    textsize = 4,
    color = "black"
  )
p_NIG2_total_med_box

ggsave(file.path(fig_dir, "p_NIG2_total_med_box.png"), p_NIG2_total_med_box, width = 5, height = 7,  dpi = 300)
ggsave(file.path(fig_dir, "p_NIG2_total_med_box.svg"), p_NIG2_total_med_box, width = 5, height = 7)




