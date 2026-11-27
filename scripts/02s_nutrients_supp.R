# VVO/scripts/02s_nutrients_supp.R
## 2026.10.16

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

# 0. setup ----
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


# 1. Define paths, parameters ----

# Define paths
data_dir <- "data_git"
data_tmp_dir <- file.path(data_dir, "tmp_supp_all")
output_dir <- "res_supp_all"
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


# 2. Load data ----

metadata <- readRDS(file.path(data_dir, "raw/metadata_update.rds"))
legend <- readRDS(file.path(data_dir, "raw/legend_update.rds"))

supp_daily_wide <- readRDS(file.path(data_tmp_dir, "supp_daily_wide.rds"))
food_supp_map_anno <- readRDS(file.path(data_tmp_dir, "food_supp_map_anno.rds"))
supp_map_add <- readRDS(file.path(data_tmp_dir, "supp_map_add.rds"))

nutrient_data <- readRDS(file.path(data_tmp_dir, "nutrient_data.rds"))
nutrient_food_abs <- nutrient_data$food_abs
nutrient_food_dens <- nutrient_data$food_dens

str(supp_daily_wide)
str(food_supp_map_anno)
str(supp_map_add)


# 3. Supplement-inclusive nutrients ----

energy_var <- "dr1tkcal"
nutrient_vars <- names(nutrient_food_dens)

# Supplement-addable nutrients
supp_add_vars <- supp_map_add %>%
  distinct(food_col) %>%
  pull(food_col)

length(supp_add_vars)
# 16

nutrient_annotation <- legend %>%
  dplyr::filter(type == "nutrient")

nutrient_annotation_foodsup_dens <- legend %>%
  dplyr::filter(type == "nutrient")%>%
  filter(col_name %in% nutrient_vars) %>%
  mutate(has_supp = col_name %in% supp_add_vars,
    label_foodsup = if_else(has_supp, paste0(label, "†"), label))

write.csv(nutrient_annotation_foodsup_dens, file.path(table_dir,"nutrient_annotation_foodsup_dens.csv"))

# 3.1 Basic QC and alignment

# Exactly 16 supplement-addable nutrients
stopifnot(n_distinct(supp_map_add$food_col) == 16)

# All supplement-addable nutrients are included in the nutrient dataset
stopifnot(all(supp_add_vars %in% nutrient_vars))

# All 16 daily supplement variables exist
stopifnot(all(paste0(supp_add_vars, "_supp_daily") %in% names(supp_daily_wide)))

# Check supplement missingness
supp_daily_wide %>%
  summarise(across(-sample_id, ~ sum(is.na(.x))))

sum(is.na(supp_daily_wide))

# Check nutrient dataset alignment
stopifnot(
  identical(rownames(metadata), rownames(nutrient_food_abs)),
  identical(rownames(metadata), rownames(nutrient_food_dens)),
  identical(names(nutrient_food_abs), names(nutrient_food_dens)),
  length(nutrient_vars) == 29
)

# Align supplement table to metadata by sample_id
stopifnot(setequal(rownames(metadata), supp_daily_wide$sample_id))

supp_daily_aligned <- supp_daily_wide %>%
  slice(match(rownames(metadata), sample_id)) %>%
  column_to_rownames("sample_id")

stopifnot(identical(rownames(metadata), rownames(supp_daily_aligned)))


# 3.2 Add supplement-derived intake

# Start from absolute food-derived nutrient intake
nutrient_foodsup_total <- nutrient_food_abs

# Add supplement-derived daily intake where available
for (v in supp_add_vars) {
  supp_v <- paste0(v, "_supp_daily")
  nutrient_foodsup_total[[v]] <- nutrient_foodsup_total[[v]] + supp_daily_aligned[[supp_v]]
}


# 3.3 QC after adding supplement-derived intake 
non_supp_vars <- setdiff(nutrient_vars, supp_add_vars)

# Nutrients without mapped supplements must remain unchanged
stopifnot(all(vapply(non_supp_vars, function(v) {isTRUE(all.equal(
  nutrient_foodsup_total[[v]],nutrient_food_abs[[v]], tolerance = 1e-12))}, logical(1))))

# Supplement-inclusive exposure should not be lower than food-only exposure
stopifnot(all(vapply(supp_add_vars, function(v) {all(
  nutrient_foodsup_total[[v]] >= nutrient_food_abs[[v]],  na.rm = TRUE)},logical(1))))

# Check dimensions, row order, and variable order
stopifnot(
  identical(dim(nutrient_foodsup_total), dim(nutrient_food_abs)),
  identical(rownames(nutrient_foodsup_total), rownames(metadata)),
  identical(names(nutrient_foodsup_total), nutrient_vars))


# 3.4 Energy-adjusted food + supplement exposure 
stopifnot(all(is.finite(metadata[[energy_var]]) & metadata[[energy_var]] > 0))

nutrient_foodsup_dens <- nutrient_foodsup_total

nutrient_foodsup_dens[] <- lapply(nutrient_foodsup_dens,
  function(x) x / metadata[[energy_var]] * 1000)

stopifnot(
  identical(dim(nutrient_foodsup_dens), dim(nutrient_food_dens)),
  identical(rownames(nutrient_foodsup_dens), rownames(nutrient_food_dens)),
  identical(names(nutrient_foodsup_dens), names(nutrient_food_dens)))

# Nutrients without supplement data must remain identical after energy adjustment
stopifnot(all(vapply(non_supp_vars, function(v) {isTRUE(all.equal(    
  nutrient_foodsup_dens[[v]], nutrient_food_dens[[v]],tolerance = 1e-12))}, logical(1))))


# 3.5 Add supplement sensitivity dataset to nutrient_data 
nutrient_data$foodsup_dens <- nutrient_foodsup_dens

names(nutrient_data)
# [1] "food_abs" "food_dens" "food_dens_tlog" "foodsup_dens"

saveRDS(nutrient_data,file.path(data_tmp_dir, "nutrient_data.rds"))

nutrient_data <- readRDS("data_git/tmp_supp_all/nutrient_data.rds")

str(nutrient_data)
nutrient_foodsup_dens <- nutrient_data$foodsup_dens



# 4. PCA of supplement-inclusive nutrient exposure  ----

# 4.1 Primary food-density PCA for direct comparison
pca_foodsup_dens <- prcomp(nutrient_foodsup_dens, center = TRUE,scale. = TRUE)
var_explained_foodsup_dens <-  pca_foodsup_dens$sdev^2 /sum(pca_foodsup_dens$sdev^2) * 100

var_explained_foodsup_dens[1:6]
# [1] 22.569280 14.390136 11.291804  7.532267  5.244902  4.559681

pca_food_dens <- prcomp(nutrient_food_dens, center = TRUE,  scale. = TRUE)
var_explained_food_dens <-pca_food_dens$sdev^2 /sum(pca_food_dens$sdev^2) * 100

var_explained_food_dens[1:6]
# [1] 30.153059 21.203582  8.927640  6.040550  4.419821  3.829249


# 4.2 Fix PCA axis orientation
pc1_sign_food_dens <- ifelse(mean(pca_food_dens$rotation[, "PC1"]) >= 0, 1, -1)
pc2_sign_food_dens <- ifelse(pca_food_dens$rotation["dr1tsfa",  "PC2" ] >= 0,  1,  -1)

pc1_sign_foodsup_dens <- ifelse(mean(pca_foodsup_dens$rotation[, "PC1"]) >= 0, 1, -1)
pc2_sign_foodsup_dens <- ifelse(pca_foodsup_dens$rotation["dr1tsfa",  "PC2"] >= 0,  1,  -1)

# 4.3 PCA scores
scores_food_dens <- tibble(
  sample_id = rownames(metadata),
  Diet = metadata$Diet,
  NIG1_food_dens = pca_food_dens$x[, "PC1"] * pc1_sign_food_dens,
  NIG2_food_dens = pca_food_dens$x[, "PC2"] * pc2_sign_food_dens)

scores_foodsup_dens <- tibble(
  sample_id = rownames(metadata),
  Diet = metadata$Diet,
  NIG1_foodsup_dens = pca_foodsup_dens$x[, "PC1"] * pc1_sign_foodsup_dens,
  NIG2_foodsup_dens = pca_foodsup_dens$x[, "PC2"] * pc2_sign_foodsup_dens)

# 4.4 Compare primary and supplement-inclusive NIG2 scores
scores_compare_foodsup_dens <- scores_food_dens %>%
  select(sample_id, Diet, NIG1_food_dens, NIG2_food_dens) %>%
  left_join(scores_foodsup_dens %>%
      select(sample_id, NIG1_foodsup_dens,NIG2_foodsup_dens),  by = "sample_id")

cor_NIG2_foodsup_pearson <- cor.test(
  scores_compare_foodsup_dens$NIG2_food_dens,
  scores_compare_foodsup_dens$NIG2_foodsup_dens,
  method = "pearson"
)

cor_NIG2_foodsup_spearman <- cor.test(
  scores_compare_foodsup_dens$NIG2_food_dens,
  scores_compare_foodsup_dens$NIG2_foodsup_dens,
  method = "spearman", exact = FALSE
)

cor_NIG2_foodsup_pearson


cor_NIG2_foodsup_spearman


## stable2 ------------
# 2. Food + oral supplements PCA
# Reuse the finalized pca_foodsup_dens object if already available.
# Otherwise, fit PCA using the same 29 energy-adjusted nutrient variables.
pca_foodsup_dens <- prcomp(nutrient_data$foodsup_dens, center = TRUE, scale. = TRUE)

pc1_sign_foodsup_dens <- ifelse(mean(pca_foodsup_dens$rotation[, "PC1"]) >= 0, 1, -1)
pc2_sign_foodsup_dens <- ifelse(pca_foodsup_dens$rotation["dr1tsfa", "PC2"] >= 0, 1, -1)


supp_pca_s2 <- tibble(
  col_name = rownames(pca_foodsup_dens$rotation),
  Analysis = "Food + oral supplements",
  `Scaling mean` = unname(pca_foodsup_dens$center),
  `Scaling SD` = unname(pca_foodsup_dens$scale),
  `PC1 loading` = unname(pca_foodsup_dens$rotation[, "PC1"] * pc1_sign_foodsup_dens),
  `PC2 loading` = unname(pca_foodsup_dens$rotation[, "PC2"] * pc2_sign_foodsup_dens)
) %>%
  left_join(nutrient_annotation, by = "col_name") %>%
  mutate(
    `Full name` = stringr::str_replace_all(as.character(full_label), "/d", "/1,000 kcal"),
    `Full name` = if_else(
      col_name %in% supp_add_vars,
      sub("\\)$", "; supplements included)", `Full name`),
      `Full name`
    )
  ) %>%
  arrange(col_name) %>%
  select(Analysis, col_name, label, `Full name`,
         `Scaling mean`, `Scaling SD`, `PC1 loading`, `PC2 loading`)


dim(supp_pca_s2)
supp_pca_s2
write.csv(supp_pca_s2, file.path(table_dir, "supp_pca_s2_panel_b.csv"))

sprintf("%.15f", pca_foodsup_dens$scale[1:10])


# 4.5 Compare NIG2 loading structure
identical(rownames(pca_food_dens$rotation),rownames(pca_foodsup_dens$rotation))

loading_compare_foodsup_dens <- tibble(
  variable = rownames(pca_food_dens$rotation),
  NIG2_food_dens =  pca_food_dens$rotation[, "PC2"] * pc2_sign_food_dens,
  NIG2_foodsup_dens = pca_foodsup_dens$rotation[, "PC2"] * pc2_sign_foodsup_dens) %>%
  left_join(nutrient_annotation %>%
      select(variable = col_name, label), by = "variable") %>%
  mutate(has_supp = variable %in% supp_add_vars,
    delta_loading = NIG2_foodsup_dens - NIG2_food_dens)


loading_compare_foodsup_dens %>%
  arrange(desc(abs(delta_loading)))

loading_compare_foodsup_dens %>%
  filter(variable %in% c("dr1tvitb12", "dr1tvitd", "dr1tiodine"))


cor_loading_NIG2_foodsup_dens <- cor.test(
  loading_compare_foodsup_dens$NIG2_food_dens,
  loading_compare_foodsup_dens$NIG2_foodsup_dens,
  method = "spearman",
  exact = FALSE)

cor_loading_NIG2_foodsup_dens

# 4.6 Dietary-group associations
fit_NIG1_foodsup_dens <- aov(NIG1_foodsup_dens ~ Diet,data = scores_foodsup_dens)
fit_NIG2_foodsup_dens <- aov(NIG2_foodsup_dens ~ Diet,data = scores_foodsup_dens)

summary(fit_NIG1_foodsup_dens)

summary(fit_NIG2_foodsup_dens)


tukey_NIG1_foodsup_dens <- TukeyHSD(fit_NIG1_foodsup_dens)
tukey_NIG2_foodsup_dens <- TukeyHSD(fit_NIG2_foodsup_dens)

tukey_NIG1_foodsup_dens

tukey_NIG2_foodsup_dens


eta_NIG1_foodsup_dens <- effectsize::eta_squared(fit_NIG1_foodsup_dens, partial = FALSE)
eta_NIG2_foodsup_dens <- effectsize::eta_squared(fit_NIG2_foodsup_dens, partial = FALSE)

eta_NIG1_foodsup_dens

eta_NIG2_foodsup_dens




# 5. Visualize ----


#  Fig. S5a: supplement-inclusive PCA
## --> Fig. S5a ----------

library(tidyverse)
library(ggplot2)
library(ggrepel)
library(ggnewscale)
library(grid)

diet_levels <- c("omnivore", "vegetarian", "vegan")
diet_labels <- c("Omnivore", "Vegetarian", "Vegan")

# Common NIG plotting scale
nig_limits <- c(-6, 10)
nig_breaks <- seq(-6, 10, by = 2)

scores_foodsup_dens <- scores_foodsup_dens %>%
  mutate(Diet = factor(Diet, levels = diet_levels))

var_exp_foodsup_dens <- round(var_explained_foodsup_dens[1:2], 1)


# 1 PCA variable coordinates

coord_all_foodsup_dens <- sweep(pca_foodsup_dens$rotation, 2, pca_foodsup_dens$sdev, `*`)

cos2_dim12_foodsup_dens <- (coord_all_foodsup_dens[, 1]^2 + coord_all_foodsup_dens[, 2]^2) / 
  rowSums(coord_all_foodsup_dens^2)

arrow_mult <- 4
label_size <- 3.2

nutr_coord_foodsup_dens_plot <- tibble(
  col_name = rownames(pca_foodsup_dens$rotation),
  NIG1 = coord_all_foodsup_dens[, 1] * pc1_sign_foodsup_dens,
  NIG2 = coord_all_foodsup_dens[, 2] * pc2_sign_foodsup_dens,
  cos2_dim12 = cos2_dim12_foodsup_dens) %>%
  left_join(nutrient_annotation_foodsup_dens %>%
      select(col_name, label, label_foodsup, has_supp),  by = "col_name") %>%
  mutate(
    label_plot = if_else(is.na(label_foodsup) | label_foodsup == "", col_name, label_foodsup),
    NIG1s = NIG1 * arrow_mult,
    NIG2s = NIG2 * arrow_mult) %>%
  arrange(desc(cos2_dim12))

nutrient_label_layer <- function(data, nx, ny, hj) {
  geom_text_repel(data = data,
    aes(NIG1s, NIG2s, label = label_plot, color = cos2_dim12),
    size = label_size, family = "sans", hjust = hj,
    nudge_x = nx, nudge_y = ny,
    max.overlaps = Inf, box.padding = 0.30, point.padding = 0.20,
    force = 1.5, force_pull = 0.05, segment.size = 0.15,
    seed = 123, inherit.aes = FALSE)
}
## end ------

# 2 Biplot

p_biplot_foodsup_dens <- ggplot() +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey60") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey60") +
  geom_point(
    data = scores_foodsup_dens,
    aes(NIG1_foodsup_dens, NIG2_foodsup_dens, fill = Diet),
    size = 3, alpha = 0.7, shape = 21, color = "white", stroke = 0.4
  ) +
  scale_fill_manual(
    values = grpcol_diet, breaks = diet_levels,
    labels = diet_labels, name = "Dietary group"
  ) +
  ggnewscale::new_scale_color() +
  geom_segment(
    data = nutr_coord_foodsup_dens_plot,
    aes(x = 0, y = 0, xend = NIG1s, yend = NIG2s, color = cos2_dim12),
    linewidth = 0.7, arrow = arrow(length = unit(0.2, "cm")),
    inherit.aes = FALSE
  ) +
  nutrient_label_layer(
    filter(nutr_coord_foodsup_dens_plot, NIG1s >= 0, NIG2s >= 0),
    nx = 0.8, ny = 0.6, hj = 0
  ) +
  nutrient_label_layer(
    filter(nutr_coord_foodsup_dens_plot, NIG1s < 0, NIG2s >= 0),
    nx = -0.8, ny = 0.6, hj = 1
  ) +
  nutrient_label_layer(
    filter(nutr_coord_foodsup_dens_plot, NIG1s >= 0, NIG2s < 0),
    nx = 0.8, ny = -0.6, hj = 0
  ) +
  nutrient_label_layer(
    filter(nutr_coord_foodsup_dens_plot, NIG1s < 0, NIG2s < 0),
    nx = -0.8, ny = -0.6, hj = 1
  ) +
  scale_color_gradientn(
    colors = c("#008DFF", "#F4B400", "#FF0054"),
    name = expression("Cumulative " * cos^2)
  ) +
  # scale_x_continuous(breaks = nig_breaks) +
  # scale_y_continuous(breaks = nig_breaks) +
  scale_x_continuous(breaks = scales::breaks_width(2),expand = expansion(mult = c(0.03, 0.03))) +
  scale_y_continuous(breaks = scales::breaks_width(2),expand = expansion(mult = c(0.03, 0.06))) +
  # coord_cartesian(xlim = nig_limits, ylim = nig_limits, clip = "off") +
  labs(x = paste0("Supplement-inclusive NIG1 (PC1, ", var_exp_foodsup_dens[1], "%)"),
    y = paste0("Supplement-inclusive NIG2 (PC2, ", var_exp_foodsup_dens[2], "%)")) +
  theme_test(base_size = 14, base_family = "sans") +
  theme(
    legend.position = "right",
    panel.grid = element_line(color = "grey85")
  )

p_biplot_foodsup_dens


# 3 Tukey annotation for NIG2

tuk_df_NIG2_foodsup_dens <- tukey_NIG2_foodsup_dens$Diet %>%
  as.data.frame() %>%
  rownames_to_column("comparison") %>%
  mutate(
    group1 = str_split_fixed(comparison, "-", 2)[, 1],
    group2 = str_split_fixed(comparison, "-", 2)[, 2],
    p_adj = `p adj`,
    p.signif = case_when(
      p_adj < 0.001 ~ "***",
      p_adj < 0.01 ~ "**",
      p_adj < 0.05 ~ "*",
      TRUE ~ "ns"
    )
  )

nig2_range_foodsup <- range(scores_foodsup_dens$NIG2_foodsup_dens, na.rm = TRUE)
nig2_step_foodsup <- diff(nig2_range_foodsup) * 0.10
nig2_base_foodsup <- max(nig2_range_foodsup) + nig2_step_foodsup * 0.4

tuk_df_NIG2_foodsup_dens <- tuk_df_NIG2_foodsup_dens %>%
  mutate(y.position = case_when(
    comparison == "vegetarian-omnivore" ~ nig2_base_foodsup,
    comparison == "vegan-vegetarian" ~ nig2_base_foodsup + nig2_step_foodsup,
    comparison == "vegan-omnivore" ~ nig2_base_foodsup + 2 * nig2_step_foodsup
  ))

make_nig_boxplot <- function(data, yvar, ylab) {
  ggplot(data, aes(x = Diet, y = .data[[yvar]], color = Diet)) +
    geom_boxplot(
      width = 0.75, fill = NA, linewidth = 0.6,
      outlier.shape = 21, outlier.size = 2.2,
      outlier.stroke = 0.6, outlier.alpha = 0.6
    ) +
    scale_color_manual(values = grpcol_diet) +
    scale_x_discrete(expand = expansion(mult = c(0.8, 0.8))) +
    scale_y_continuous(breaks = scales::breaks_width(2),expand = expansion(mult = c(0.03, 0.06))) +
    labs(x = NULL, y = ylab) +
    theme_classic(base_family = "sans", base_size = 14) +
    theme(
      axis.line = element_line(linewidth = 0.6),
      axis.ticks = element_line(linewidth = 0.5),
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      legend.position = "none",
      plot.margin = margin(5, 5, 5, 5)
    )
}
## end----

# 4 NIG1 boxplot
p_biplot_NIG1_foodsup_dens <- make_nig_boxplot(
  scores_foodsup_dens,
  "NIG1_foodsup_dens",
  "Supplement-inclusive NIG1"
)

p_biplot_NIG1_foodsup_dens


# 5 NIG2 boxplot
p_biplot_NIG2_foodsup_dens <- make_nig_boxplot(
  scores_foodsup_dens,
  "NIG2_foodsup_dens",
  "Supplement-inclusive NIG2"
)

p_biplot_NIG2_foodsup_dens_sig <- p_biplot_NIG2_foodsup_dens +
  ggpubr::stat_pvalue_manual(
    tuk_df_NIG2_foodsup_dens,
    label = "p.signif",
    tip.length = 0.008,
    size = 4.5,
    family = "sans"
  )

p_biplot_NIG2_foodsup_dens_sig


# 6 Save Fig. S5a components

ggsave(file.path(fig_dir, "s5a_biplot_foodsup_dens.png"), p_biplot_foodsup_dens, width = 8, height = 6, dpi = 300)
ggsave(file.path(fig_dir, "s5a_biplot_foodsup_dens.svg"), p_biplot_foodsup_dens, width = 8, height = 6)

ggsave(file.path(fig_dir, "s5a_NIG1_foodsup_dens.png"), p_biplot_NIG1_foodsup_dens, width = 2, height = 8, dpi = 300)
ggsave(file.path(fig_dir, "s5a_NIG1_foodsup_dens.svg"), p_biplot_NIG1_foodsup_dens, width = 2, height = 8)

ggsave(file.path(fig_dir, "s5a_NIG2_foodsup_dens_sig.png"), p_biplot_NIG2_foodsup_dens_sig, width = 2, height = 8, dpi = 300)
ggsave(file.path(fig_dir, "s5a_NIG2_foodsup_dens_sig.svg"), p_biplot_NIG2_foodsup_dens_sig, width = 2, height = 8)


# Fig. S5b: Procrustes-aligned PCA configurations
## --> Fig. S5b ------------

library(tidyverse)
library(vegan)
library(ggplot2)
library(grid)

diet_levels <- c("omnivore", "vegetarian", "vegan")
diet_labels <- c("Omnivore", "Vegetarian", "Vegan")

# 1 Prepare paired PCA scores
proc_data_foodsup_dens <- scores_food_dens %>%
  select(sample_id, Diet, NIG1_food_dens, NIG2_food_dens) %>%
  inner_join(
    scores_foodsup_dens %>% select(sample_id, NIG1_foodsup_dens, NIG2_foodsup_dens),
    by = "sample_id"
  ) %>%
  arrange(sample_id) %>%
  mutate(Diet = factor(Diet, levels = diet_levels))

stopifnot(
  nrow(proc_data_foodsup_dens) == 104,
  !anyDuplicated(proc_data_foodsup_dens$sample_id)
)

# 2 Build paired 2D PCA configurations
X_food_dens <- proc_data_foodsup_dens %>%
  select(NIG1_food_dens, NIG2_food_dens) %>%
  as.matrix()

Y_foodsup_dens <- proc_data_foodsup_dens %>%
  select(NIG1_foodsup_dens, NIG2_foodsup_dens) %>%
  as.matrix()

rownames(X_food_dens) <- proc_data_foodsup_dens$sample_id
rownames(Y_foodsup_dens) <- proc_data_foodsup_dens$sample_id

stopifnot(identical(rownames(X_food_dens), rownames(Y_foodsup_dens)))

# 3 Symmetric Procrustes correlation and permutation test
set.seed(123)

protest_foodsup_dens <- vegan::protest(
  X = X_food_dens,
  Y = Y_foodsup_dens,
  permutations = 9999
)

protest_foodsup_dens
# Procrustes correlation = 0.8336
# permutation p = 1e-04

# 4 Align supplement-inclusive PCA to the primary PCA reference space
proc_plot_foodsup_dens <- vegan::procrustes(
  X = X_food_dens,
  Y = Y_foodsup_dens,
  scale = TRUE,
  symmetric = FALSE
)
# symmetric = FALSE:
# X remains the primary NIG1-NIG2 reference configuration,
# Y is transformed to best match X.

# 5 Prepare aligned coordinates for plotting
proc_pair_foodsup_dens <- tibble(
  sample_id = proc_data_foodsup_dens$sample_id,
  Diet = proc_data_foodsup_dens$Diet,
  NIG1_food = proc_plot_foodsup_dens$X[, 1],
  NIG2_food = proc_plot_foodsup_dens$X[, 2],
  NIG1_foodsup_aligned = proc_plot_foodsup_dens$Yrot[, 1],
  NIG2_foodsup_aligned = proc_plot_foodsup_dens$Yrot[, 2]
) %>%
  mutate(
    shift_dist = sqrt(
      (NIG1_foodsup_aligned - NIG1_food)^2 +
        (NIG2_foodsup_aligned - NIG2_food)^2
    )
  )

proc_pair_foodsup_dens %>%
  arrange(desc(shift_dist)) %>%
  select(sample_id, Diet, shift_dist) %>%
  head(10)

# 6 Prepare annotation
proc_label_foodsup_dens <- paste0(
  "Procrustes r = ", sprintf("%.2f", protest_foodsup_dens$t0),
  "\nPermutation p = 1.0 \u00d7 10\u207b\u2074"
)

proc_label_foodsup_dens

# Place label with a little space from border and data
x_all <- c(proc_pair_foodsup_dens$NIG1_food,
           proc_pair_foodsup_dens$NIG1_foodsup_aligned)

y_all <- c(proc_pair_foodsup_dens$NIG2_food,
           proc_pair_foodsup_dens$NIG2_foodsup_aligned)

x_range <- range(x_all, na.rm = TRUE)
y_range <- range(y_all, na.rm = TRUE)

x_span <- diff(x_range)
y_span <- diff(y_range)

label_x <- x_range[1] + 0.04 * x_span
label_y <- y_range[2] + 0.18 * y_span

# 7 Plot
p_procrustes_foodsup_dens <- ggplot() +
  geom_segment(
    data = proc_pair_foodsup_dens,
    aes(
      x = NIG1_food, y = NIG2_food,
      xend = NIG1_foodsup_aligned,
      yend = NIG2_foodsup_aligned,
      color = Diet
    ),
    linewidth = 0.3, alpha = 0.75,
    arrow = arrow(length = unit(0.12, "cm"), type = "open")
  ) +
  geom_point(
    data = proc_pair_foodsup_dens,
    aes(NIG1_food, NIG2_food, color = Diet),
    shape = 1, stroke = 0.9, size = 3, alpha = 0.9
  ) +
  geom_point(
    data = proc_pair_foodsup_dens,
    aes(NIG1_foodsup_aligned, NIG2_foodsup_aligned, fill = Diet),
    shape = 21, color = "white", stroke = 0.35, size = 3.1, alpha = 0.75
  ) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey70", linewidth = 0.4) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey70", linewidth = 0.4) +
  scale_color_manual(
    values = grpcol_diet,
    breaks = diet_levels,
    labels = diet_labels,
    name = "Dietary group"
  ) +
  scale_fill_manual(
    values = grpcol_diet,
    breaks = diet_levels,
    labels = diet_labels,
    name = "Dietary group"
  ) +
  scale_x_continuous(
    breaks = scales::breaks_width(2),
    expand = expansion(mult = c(0.03, 0.03))
  ) +
  scale_y_continuous(
    breaks = scales::breaks_width(2),
    expand = expansion(mult = c(0.03, 0.06))
  ) +
  annotate(
    "text",
    x = label_x, y = label_y,
    label = proc_label_foodsup_dens,
    hjust = 0, vjust = 1,
    size = 4, family = "sans"
  ) +
  labs(x = "NIG1", y = "NIG2", title = NULL) +
  coord_equal(clip = "off") +
  theme_test(base_size = 14, base_family = "sans") +
  theme(
    legend.position = "none",
    plot.margin = margin(t = 22, r = 10, b = 5, l = 5),
    panel.grid = element_line(color = "grey85")
  )

p_procrustes_foodsup_dens

# 8 Save Fig. S5b
ggsave(file.path(fig_dir, "s5b_procrustes_foodsup_dens.png"), p_procrustes_foodsup_dens,width = 5, height = 5, dpi = 300)
ggsave(file.path(fig_dir, "s5b_procrustes_foodsup_dens.svg"), p_procrustes_foodsup_dens,width = 5, height = 5)


# 7. Fig. S5c: concordance of NIG2 scores
## --> Fig. S5c ----------

pc2_compare_foodsup_dens <- scores_compare_foodsup_dens %>%
  mutate(Diet = factor(Diet, levels = diet_levels))

# Pearson correlation: primary result
cor_NIG2_foodsup_pearson <- cor.test(
  pc2_compare_foodsup_dens$NIG2_food_dens,
  pc2_compare_foodsup_dens$NIG2_foodsup_dens,
  method = "pearson"
)

# Spearman correlation: robustness check
cor_NIG2_foodsup_spearman <- cor.test(
  pc2_compare_foodsup_dens$NIG2_food_dens,
  pc2_compare_foodsup_dens$NIG2_foodsup_dens,
  method = "spearman", exact = FALSE
)

cor_NIG2_foodsup_pearson
cor_NIG2_foodsup_spearman

r_foodsup_dens <- unname(cor_NIG2_foodsup_pearson$estimate)
ci_foodsup_dens <- cor_NIG2_foodsup_pearson$conf.int

cor_label_foodsup_dens <- paste0(
  "Pearson r = ", sprintf("%.2f", r_foodsup_dens),
  "\n95% CI: ", sprintf("%.2f", ci_foodsup_dens[1]),
  "\u2013", sprintf("%.2f", ci_foodsup_dens[2]),
  "\np < 2.2 \u00d7 10\u207b\u00b9\u2076"
)

cor_label_foodsup_dens
# Pearson r = 0.91
# 95% CI 0.87–0.94


p_NIG2_compare_foodsup_dens <- ggplot(pc2_compare_foodsup_dens, aes(x = NIG2_food_dens, y = NIG2_foodsup_dens)) +
  geom_smooth(method = "lm", se = FALSE, color = "black", linewidth = 0.8) +
  geom_point(aes(fill = Diet),  shape = 21, color = "white", stroke = 0.25, size = 3, alpha = 0.7) +
  scale_fill_manual(values = grpcol_diet,
                    breaks = c("omnivore", "vegetarian", "vegan"),
                    labels = c("Omnivore", "Vegetarian", "Vegan"),
                    name = "Dietary group") +
  annotate("text", x = -Inf, y = Inf,label = cor_label_foodsup_dens,
           hjust = -0.08, vjust = 1.25,
           size = 4, family = "sans") +
  scale_x_continuous(breaks = scales::breaks_width(2),expand = expansion(mult = c(0.03, 0.03))) +
  scale_y_continuous(breaks = scales::breaks_width(2),expand = expansion(mult = c(0.03, 0.06))) +
  labs( x = "Food-derived NIG2",  y = "Supplement-inclusive NIG2") +
  theme_classic(base_size = 14, base_family = "sans") +
  theme(legend.position = "none", plot.margin = margin(t = 15, r = 5, b = 5, l = 5))

p_NIG2_compare_foodsup_dens


ggsave(file.path(fig_dir, "s5c_NIG2_compare_foodsup_dens.png"), p_NIG2_compare_foodsup_dens, width = 4, height = 4, dpi = 300)
ggsave(file.path(fig_dir, "s5c_NIG2_compare_foodsup_dens.svg"), p_NIG2_compare_foodsup_dens, width = 4, height = 4)




# NIG LIST -----------
# PCA and NIG summary function
build_nig <- function(x, metadata, nutrient_annotation = NULL, sfa_var = "dr1tsfa") {
  
  stopifnot(
    !is.null(rownames(x)),
    all(rownames(x) %in% rownames(metadata)),
    sfa_var %in% colnames(x),
    all(is.finite(as.matrix(x)))
  )
  
  pca <- prcomp(x, center = TRUE, scale. = TRUE)
  
  # Fix PCA orientation
  pc1_sign <- ifelse(mean(pca$rotation[, "PC1"]) >= 0, 1, -1)
  pc2_sign <- ifelse(pca$rotation[sfa_var, "PC2"] >= 0, 1, -1)
  
  # Explained variance
  var_pct <- pca$sdev^2 / sum(pca$sdev^2) * 100
  
  explained_variance <- tibble(
    PC = paste0("PC", seq_along(var_pct)),
    variance_pct = var_pct,
    cumulative_pct = cumsum(var_pct)
  )
  
  # Centering and scaling parameters used by prcomp()
  scaling <- tibble(
    variable = names(pca$center),
    center = unname(pca$center),
    scale = unname(pca$scale)
  )
  
  # Oriented PCA loadings
  loadings <- tibble(
    variable = rownames(pca$rotation),
    NIG1 = pca$rotation[, "PC1"] * pc1_sign,
    NIG2 = pca$rotation[, "PC2"] * pc2_sign
  )
  
  # Variable coordinates used for PCA biplots
  coordinates <- tibble(
    variable = rownames(pca$rotation),
    NIG1 = pca$rotation[, "PC1"] * pca$sdev[1] * pc1_sign,
    NIG2 = pca$rotation[, "PC2"] * pca$sdev[2] * pc2_sign
  )
  
  coord_all <- sweep(pca$rotation, 2, pca$sdev, `*`)
  coordinates$cos2_dim12 <- (
    coord_all[, 1]^2 + coord_all[, 2]^2
  ) / rowSums(coord_all^2)
  
  # Participant scores
  meta_match <- metadata[match(rownames(x), rownames(metadata)), , drop = FALSE]
  
  scores <- tibble(
    sample_id = rownames(x),
    Diet = meta_match$Diet,
    NIG1 = pca$x[, "PC1"] * pc1_sign,
    NIG2 = pca$x[, "PC2"] * pc2_sign
  )
  
  # Add nutrient labels where available
  if (!is.null(nutrient_annotation)) {
    anno <- nutrient_annotation %>%
      select(variable = col_name, label) %>%
      distinct()
    
    scaling <- scaling %>% left_join(anno, by = "variable")
    loadings <- loadings %>% left_join(anno, by = "variable")
    coordinates <- coordinates %>% left_join(anno, by = "variable")
  }
  
  list(
    pca = pca,
    orientation = list(
      NIG1_sign = pc1_sign,
      NIG2_sign = pc2_sign,
      NIG1_rule = "mean loading positive",
      NIG2_rule = paste0(sfa_var, " loading positive")
    ),
    explained_variance = explained_variance,
    scaling = scaling,
    loadings = loadings,
    coordinates = coordinates,
    scores = scores
  )
}
# end-------

# Build all nutrient-gradient PCA versions
NIG_data <- lapply(
  nutrient_data,
  build_nig,
  metadata = metadata,
  nutrient_annotation = nutrient_annotation)

names(NIG_data)
# "food_abs" "food_dens" "food_dens_tlog" "foodsup_dens"


saveRDS(NIG_data,file.path(data_tmp_dir, "NIG_data.rds"))

str(NIG_data$food_dens)




