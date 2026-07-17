# 02_nutrients.R

# Title:        Nutrients analysis
# Description:  Proprocess the Nutrients intake data
# Author:       Jiyan Xu
# Date:         2026-04-30
# Project:      VVO
# Input:        
#   - data/input/metadata.rds
#   - data/input/legend.rds
# Output:    
#   - data/tmp/reps_nutr.rds
#   - data/tmp/metadata_reps_pca.rds
#   - res/table/dietary_gradient_scaling_parameters.csv
#   - res/table/nutr_reps_pca_coeff.csv
#   - res/fig/p_diet_sR2.svg
#   - res/fig/p_dend.svg
#   - res/fig/p_diet_sR2_reps.svg
#   - res/fig/p_biplot_nutr_reps.svg
#   - res/fig/p_biplot_pc2_sig.svg
#   - res/fig/p_biplot_pc1.svg
#   - res/fig/p_NIG2_med_box.svg
#   - res/fig/p_bmi_NIG1  and _NIG2
#   - res/fig/p_age_NIG1  and _NIG2
#   - res/fig/p_dur_NIG1  and _NIG2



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
library(patchwork)
library(scales)

library(factoextra)
library(ggrepel)

library(car)
library(ggbeeswarm)


# (Optional) check package versions for reproducibility
sessionInfo()

# 1. Define paths, parameters ----------

# Define paths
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


grpcol_lean <- c( "plant_leaning"  = "#99d594",
  "animal_leaning" = "#fc8d59")




# 2. Load data ------------

metadata <- readRDS(file.path(data_dir, "input/metadata.rds"))
str(metadata)

legend <-  readRDS(file.path(data_dir, "input/legend.rds"))
str(legend)


# 3. Nutients data overview-----------

nutrient_features <- metadata %>% 
  dplyr::select(starts_with("dr1t"))
ncol(nutrient_features)
# 30

nutrient_annotation <- legend %>% 
  filter(type == "nutrient")

setdiff(colnames(nutrient_features), nutrient_annotation$col_name)
setdiff(nutrient_annotation$col_name, colnames(nutrient_features))



## .-- Fig 1a -----------

### Diet - Nutrients (overall R² , partial R²) ----- 

nutrients <- colnames(nutrient_features)

# overall R² + Diet partial R² 
partial_r2_results <- purrr::map_dfr(nutrients, function(nutr) {
  
  full_formula    <- as.formula(paste(nutr, "~ Diet + Age_year + Female + BMI"))
  reduced_formula <- as.formula(paste(nutr, "~ Age_year + Female + BMI"))
  
  fit_full    <- lm(full_formula,    data = metadata )
  fit_reduced <- lm(reduced_formula, data = metadata )
  
  RSS_full    <- deviance(fit_full)
  RSS_reduced <- deviance(fit_reduced)
  
  partial_R2 <- (RSS_reduced - RSS_full) / RSS_reduced
  
  tibble( nutrient    = nutr,
    R2_model    = summary(fit_full)$r.squared,
    partial_R2  = partial_R2,
    p_Diet      = anova(fit_full)["Diet", "Pr(>F)"]  )
}) %>%
  mutate(p_adj = p.adjust(p_Diet, method = "BH"),
         sig = case_when(p_adj < 0.1 ~ "FDR-adjusted p < 0.1",
                          TRUE  ~ "Not significant"  ))

# merge labels + ordering  
plot_df <- partial_r2_results %>%
  left_join(nutrient_annotation, by = c("nutrient" = "col_name")) %>%
  mutate(sig = factor(sig, levels = c("FDR-adjusted p < 0.1", "Not significant"))) %>%
  arrange(sig, desc(partial_R2)) %>%
  mutate(label = factor(label , levels = rev(unique(label))))

#  plot  
p_diet_sR2 <- ggplot(plot_df, aes(x = label)) +
  # overall R² (grey)
  geom_col(aes(y = R2_model), fill  = "grey85", color = "grey60", width = 0.6) +
  # Diet partial R² (colored)
  geom_col(aes(y = partial_R2, fill = sig), width = 0.55) +
  scale_fill_manual(values = c("FDR-adjusted p < 0.1" = "#4C72B0","Not significant" = "grey60")) +
  coord_flip() +
  theme_bw(base_size = 14, base_family = "sans") +
  theme(axis.text = element_text(color = "black"),
    axis.title = element_text(color = "black"),
    axis.title.y = element_text(color = "black", margin = margin(r = 10)),
    axis.title.x = element_text(color = "black", margin = margin(t = 10), size =12),
    legend.text = element_text(color = "black"),
    legend.title = element_text(color = "black")  ) +
  labs( x = "", y = "Explained variance (R²)",fill = "Significance" )

p_diet_sR2

ggsave(file.path(fig_dir, "p_diet_sR2.png"), p_diet_sR2, width = 5.5, height = 7,  dpi = 300)
ggsave(file.path(fig_dir, "p_diet_sR2.svg"), p_diet_sR2, width = 5.5, height = 7)


### Dendrogram ----------

library(dendextend)
library(ggdendro)
library(patchwork)
library(scales)

# order
var_order <- plot_df %>%
  arrange(label) %>%       
  pull(nutrient)

saveRDS(var_order,  file.path(data_tmp_dir, "var_order.rds"))

# Spearman correlation 
cor_mat  <- cor(nutrient_features[, var_order],
                method = "spearman",
                use   = "pairwise.complete.obs")

dist_mat <- as.dist(1 - abs(cor_mat))      

hc       <- hclust(dist_mat, method = "average")
dend     <- as.dendrogram(hc)
dend_rot <- dendextend::rotate(dend,  var_order)

ddata <- dendro_data(dend_rot, type = "rectangle")
seg   <- ddata$segments


p_dend <- ggplot(seg) +
  geom_segment(aes(x = x, y = y, xend = xend, yend = yend),
               colour = "grey30",linewidth = 0.6) +
  geom_hline( yintercept = 0.3, linetype = "22",
              colour = "firebrick3",linewidth = 0.6, alpha = 0.8  ) +
  annotate("text",x = Inf, y = 0.3, label = "ρ = 0.7",
    hjust = 1.1,  vjust = -0.5, colour = "firebrick3", size = 3) +
  scale_y_continuous( name = "Spearman correlation (|ρ|)",
    breaks = 1 - seq(0.2, 1.0, 0.2),
    labels = function(x) scales::number(1 - x, accuracy = 0.1),
    expand = expansion(mult = c(0, 0.02))
  )+
  coord_flip() +
  theme_minimal(base_size = 10, base_family = "sans") +
  theme(axis.text.y  = element_blank(),
    axis.title.y = element_blank(),
    axis.ticks.y = element_blank(),
    panel.grid   = element_blank(),
    plot.margin  = margin(5.5, 5.5, 5.5, 5.5))

p_dend 

ggsave(file.path(fig_dir, "p_dend.png"), p_dend, width = 2.0, height = 7,  dpi = 300)
ggsave(file.path(fig_dir, "p_dend.svg"), p_dend, width = 2.0, height = 7)


###  Pick reps------------

# hierarchical clustering
h_cut <- 0.3  

nutrient_cluster <- cutree(hc, h = h_cut) %>%
  tibble(
    nutrient = names(.),
    cluster  = as.integer(.)
  )

nutrient_cluster_r2 <- nutrient_cluster %>%
  left_join(
    partial_r2_results %>%
      dplyr::select(nutrient, partial_R2, p_Diet, p_adj),
    by = "nutrient"
  )

reps_nutrients <- nutrient_cluster_r2 %>%
  group_by(cluster) %>%
  arrange(desc(partial_R2)) %>%
  slice(1) %>%                    
  ungroup()

reps_nutrients 

reps_nutr <- reps_nutrients$nutrient
reps_nutr # 15 representative nutrient names

saveRDS(reps_nutr,file.path(data_tmp_dir, "reps_nutr.rds"))

Nutrient_reps <- nutrient_features %>%
  dplyr::select(all_of(rev(reps_nutr)))

## visualization
plot_df2 <- plot_df %>%
  mutate(is_reps = nutrient %in% reps_nutrients$nutrient)

p_diet_sR2_reps <- ggplot(plot_df2, aes(x = label)) +
  # overall R² (grey background bar)
  geom_col( aes(y = R2_model),  fill  = "grey85",  color = "grey60",  width = 0.6 ) +
  # Diet partial R² (colored bar)
  geom_col( aes(y = partial_R2, fill = sig),  width = 0.55) +
  scale_y_continuous(expand = expansion(mult = c(1.25, 0.02))  )+
  scale_fill_manual(values = c("FDR-adjusted p < 0.1" = "#4C72B0",  "Not significant" = "grey60" )) +
  coord_flip() +
  scale_x_discrete(labels = NULL) +
  geom_text(data = plot_df2 %>% filter(!is_reps),
    aes(y  = -0.03,  label = label),
    hjust  = 1, size   = 3.5,  family = "sans", fontface = "plain") +
  # feature nutrient（in bold）
  geom_text(data = plot_df2 %>% filter(is_reps),
    aes(y  = -0.03,  label = label),
    hjust  = 1, size   = 3.5, family = "sans", fontface = "bold", color ="black")+
  theme_classic(base_size = 14, base_family = "sans") +
  theme(text = element_text(family = "sans"),
    axis.title.y = element_text(margin = margin(r = 10)),
    axis.title.x = element_text(margin = margin(t = 10))) +
  labs( x = NULL,  y = "Explained variance (R²)", fill = "Significance")

p_diet_sR2_reps


ggsave(file.path(fig_dir, "p_diet_sR2_reps.png"), p_diet_sR2_reps, width = 7, height = 7,  dpi = 300)
ggsave(file.path(fig_dir, "p_diet_sR2_reps.svg"), p_diet_sR2_reps, width = 7, height = 7)



## .-- Fig 1b -----------
head(reps_nutr)
# [1] "dr1talc"  "dr1tcarb" "dr1tfa"   "dr1tcalc" "dr1tvite" "dr1tsodi"

# reverse the order
reps_nutr_rev <- rev(reps_nutr)


### Scaling -----------
## save scaling parameters in this train cohort 
nutrient_df <- metadata [, reps_nutr_rev]

nutrient_scaled <- scale(nutrient_df)
center <- attr(nutrient_scaled, "scaled:center")
scale_sd <- attr(nutrient_scaled, "scaled:scale")

scaling_parameters <- tibble(nutrient = names(center), mean = center, sd = scale_sd) %>% 
  as.data.frame() %>%
  left_join(nutrient_annotation %>% rename(nutrient = "col_name") %>% dplyr::select(-type),by = "nutrient")
scaling_parameters

write_csv(scaling_parameters, file.path(table_dir, "dietary_gradient_scaling_parameters.csv"))

### PCA -------------


### 
library(FactoMineR)
res.pca <- PCA(Nutrient_reps, graph = FALSE);
print(res.pca)

library(factoextra)
eig.val <- get_eigenvalue(res.pca)
eig.val


## 1. variance explained by PCx


eig_lab <- data.frame(
  x = 1:5,
  y = res.pca$eig[1:5, 2],
  label = round(res.pca$eig[1:5, 2], 1)
)

p_scree <- fviz_eig(
  res.pca,
  addlabels = FALSE,
  ylim = c(0, 40),
  barfill = "grey70",
  barcolor = "grey40",
  linecolor = "black",
  ncp = 5
) +
  scale_x_discrete(labels = function(x) paste0("PC", x)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.02))) +
  geom_text(
    data = eig_lab,
    aes(x = x, y = y, label = label),
    inherit.aes = FALSE,
    vjust = -0.35,
    size = 3.5
  ) +
  labs(x = NULL, y = "Explained variance (%)", title = NULL) +
  theme_classic(base_size = 12, base_family = "sans") +
  theme(
    axis.text.x = element_text(size = 10),
    axis.text.y = element_text(size = 10)
  )

p_scree


ggsave(file.path(fig_dir, "p_scree.png"), p_scree, width = 4, height = 3, dpi = 300)
ggsave(file.path(fig_dir, "p_scree.svg"), p_scree, width = 4, height = 3)

## 2. contribution of nutrients to PCx 
fviz_contrib(res.pca, choice = "var", axes = 2,top = 20) +
  labs( title = "Top contributing nutrients to PC2",
        x = "Nutrients",
        y = "Contribution (%)")

## with ggplot
library(factoextra)
var <- get_pca_var(res.pca)
var

contrib_df <- as.data.frame(var$contrib[, 1:2, drop = FALSE]) %>%
  rownames_to_column("col_name") %>%
  rename( contrib_PC1 = Dim.1,
          contrib_PC2 = Dim.2 ) %>%
  left_join(nutrient_annotation, by = "col_name") %>%
  mutate(label = if_else(is.na(label) | label == "", col_name, label)  )

top_contrib_PC1 <- contrib_df %>%
  mutate(label = forcats::fct_reorder(label, contrib_PC1))

top_contrib_PC2 <- contrib_df %>%
  mutate(label = forcats::fct_reorder(label, contrib_PC2))

expected_contrib <- 100 / ncol(Nutrient_reps)

p_contrib_PC1 <- ggplot(top_contrib_PC1, aes(x = label, y = contrib_PC1)) +
  geom_col(fill = "grey50") +
  geom_hline( yintercept = expected_contrib,
              linetype = "dashed",
              color = "red" ) +
  scale_x_discrete(limits = rev, expand = expansion(add = c(0.6, 0.5))) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  labs(
    title = NULL,
    x = NULL,
    y = "Contribution to NIG1 (%)"
  ) +
  theme_classic(base_size = 12, base_family="sans") +
  theme(
    axis.text.x = element_text(size = 10, angle = 45, hjust = 1, face = "bold"),
    axis.text.y = element_text(size = 10)
  )

p_contrib_PC1

ggsave(file.path(fig_dir, "p_contrib_PC1.png"), p_contrib_PC1, width = 4, height = 3,  dpi = 300)
ggsave(file.path(fig_dir, "p_contrib_PC1.svg"), p_contrib_PC1, width = 4, height = 3)


p_contrib_PC2 <- ggplot(top_contrib_PC2, aes(x = label, y = contrib_PC2)) +
  geom_col(fill = "grey50") +
  geom_hline( yintercept = expected_contrib,
              linetype = "dashed",
              color = "red" ) +
  scale_x_discrete(limits = rev, expand = expansion(add = c(0.6, 0.5))) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  labs(
    title = NULL,
    x = NULL,
    y = "Contribution to NIG2 (%)"
  ) +
  theme_classic(base_size = 12, base_family="sans") +
  theme(
    axis.text.x = element_text(size = 10, angle = 45, hjust = 1, face = "bold"),
    axis.text.y = element_text(size = 10)
  )

p_contrib_PC2



ggsave(file.path(fig_dir, "p_contrib_PC2.png"), p_contrib_PC2, width = 4, height = 3,  dpi = 300)
ggsave(file.path(fig_dir, "p_contrib_PC2.svg"), p_contrib_PC2, width = 4, height = 3)


## 3.for Nutrient x, the quality of representation of PCx 

## cos2
var <- get_pca_var(res.pca)
var

head(var$coord)
head(var$cor)
head(var$cos2)
head(var$contrib)

as.data.frame(var$contrib) %>%
  tibble::rownames_to_column("variable") %>%
  arrange(desc(Dim.2))

pca_var_summary <- data.frame(
  variable = rownames(var$cor),
  cor_PC2 = var$cor[, "Dim.2"],
  cos2_PC2 = var$cos2[, "Dim.2"],
  contrib_PC2 = var$contrib[, "Dim.2"]
) %>%
  arrange(desc(contrib_PC2))


# variable correlation plot
head(var$coord)
fviz_pca_var(res.pca, col.var = "black")



# check quality of representation, cos2
library(corrplot)

par(mfrow = c(1, 1))
corrplot(t(var$cos2), is.corr=FALSE)  # -> use ggplot to do the same


cos2_mat <- var$cos2 %>%
  as.data.frame() %>%
  rownames_to_column("nutrient") %>%
  slice(rev(row_number())) %>%
  column_to_rownames("nutrient") %>% 
  rename_with(~ str_replace(.x, "^Dim\\.", "PC"), starts_with("Dim."))

ann <- nutrient_annotation %>%
  mutate(col_name = as.character(col_name)) %>%
  filter(col_name %in% rownames(cos2_mat)) %>% 
  mutate(col_name = factor(col_name, levels =  var_order)) 


label_map <- ann %>% 
  mutate(col_name = as.character(col_name)) %>% dplyr::select(col_name, label) %>% deframe()

cos2_df <- cos2_mat %>%
  as.data.frame() %>%
  rownames_to_column("col_name") %>%
  pivot_longer(cols = starts_with("PC"), names_to = "PC", values_to = "cos2") %>%
  left_join(ann %>% dplyr::select(col_name, label), by = "col_name") %>%
  mutate(
    PC = factor(PC, levels = colnames(cos2_mat)),
    col_name = factor(col_name, levels =  var_order)
  )

p_cos2_bubble <- ggplot(cos2_df, aes(x = PC, y = col_name)) +
  geom_tile(fill = "white", color = "grey85", linewidth = 0.3) +
  geom_point(aes(size = cos2, fill = cos2), shape = 21, color = "grey85", alpha = 0.95) +
  scale_size(range = c(0.5, 12), guide = "none") +
  scale_fill_gradient(low = "#ffffcc", high = "#800026", name = "cos2") +
  labs(x = "Principal components", y = NULL) +
  theme_test(base_size = 14, base_family = "sans") +
  scale_x_discrete(expand = c(0, 0)) +
  scale_y_discrete(labels = label_map, expand = c(0, 0)) +
  theme(  text = element_text(color = "black"),
          axis.title.x = element_text(color = "black"),
          axis.text.x = element_text(angle = 45, hjust = 1, color = "black"),
          axis.text.y = element_text(face = "bold", color = "black"),
          legend.text = element_text(color = "black"),
          legend.title = element_text(color = "black"),
          panel.grid = element_blank()
  )
p_cos2_bubble


ggsave(file.path(fig_dir, "p_cos2_bubble.png"), p_cos2_bubble, width = 4, height = 6,  dpi = 300)
ggsave(file.path(fig_dir, "p_cos2_bubble.svg"), p_cos2_bubble, width = 4, height = 6)


# Total cos2 of variables on Dim.1 and Dim.2
fviz_cos2(res.pca, choice = "var", axes = 1:2)


cos2_bar_df <- cos2_mat %>%
  as.data.frame() %>%
  rownames_to_column("col_name") %>%
  mutate(cos2_PC1_PC2 = PC1 + PC2) %>%
  left_join(ann %>% dplyr::select(col_name, label), by = "col_name") %>%
  mutate(label = fct_reorder(label, cos2_PC1_PC2, .desc = TRUE))

p_cos2_bar <- ggplot(cos2_bar_df, aes(x = label, y = cos2_PC1_PC2)) +
  # geom_col(fill = "grey70", color = "grey40", width = 0.75) + #  
  geom_col(fill = "grey70", color = "grey40", width = 0.75, alpha = 1) + 
  scale_x_discrete(expand = expansion(add = c(0.6, 0.5))) +
  labs(x = NULL, y = "Representation quality", title = NULL)+
  theme_classic(base_size=12, base_family = "sans") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05)))+
  theme(text = element_text(color = "black"), 
        axis.text.x = element_text(size = 10, angle = 45, hjust = 1, face = "bold"),
        axis.text.y = element_text(size = 10),
        panel.grid.minor = element_blank())

p_cos2_bar


ggsave(file.path(fig_dir, "p_cos2_bar.png"), p_cos2_bar, width = 4, height = 3,  dpi = 300)
ggsave(file.path(fig_dir, "p_cos2_bar.svg"), p_cos2_bar, width = 4, height = 3)








## . -- PC1 and PC2 ---------------
library(factoextra)

nutr_reps_pca <- prcomp(Nutrient_reps, scale. = TRUE)
summary(nutr_reps_pca)


nutr_reps_pca_loading <- round(nutr_reps_pca$rotation[, 1:2], 2) %>% 
  as.data.frame() %>%
  rownames_to_column("col_name") %>% 
  left_join(nutrient_annotation%>% dplyr::select(-type),by = "col_name") %>% 
  rename(nutrient="col_name", PC1_loading = "PC1", PC2_loading ="PC2") 

dr1tsfa_sign <- ifelse(nutr_reps_pca_loading$PC2_loading[nutr_reps_pca_loading$nutrient == "dr1tsfa"] < 0,
  -1, 1)

nutr_reps_pca_loading2 <- nutr_reps_pca_loading %>%
  mutate(NIG1 = PC1_loading,  NIG2 = PC2_loading * dr1tsfa_sign) %>% 
  select(nutrient, label,NIG1,NIG2,full_label)


nutr_reps_pca_loading2  

write_csv(nutr_reps_pca_loading2, file.path(table_dir, "nutr_reps_pca_loading.csv"))



# Total cos2 of variables on Dim.1 and Dim.2  
fviz_cos2(res.pca, choice = "var", axes = 1:2) # -> save

fviz_pca_var(res.pca, col.var = "cos2",
             gradient.cols = c(low  = "#008DFF",  mid  = "#F4B400", high = "#FF0054" ), 
             repel = TRUE # Avoid text overlapping
)# -> use ggplot for similar effect



### biplot------
## points + arrow

library(factoextra)

nutr_reps_pca <- prcomp(Nutrient_reps, scale. = TRUE)
summary(nutr_reps_pca)

# 1.
# PCA scores to plot the points
scores <- as.data.frame(nutr_reps_pca$x[, 1:2]) %>%
  mutate(Diet = metadata$Diet) %>% 
  rownames_to_column("sample_id")

# 2.
# Explained variance on X/Y axis
var_exp <- round(100 * summary(nutr_reps_pca)$importance[2, 1:2], 1)

# 3.
# PCA variable coordinates and cos2 from FactoMineR
library(FactoMineR)

res.pca <- PCA(Nutrient_reps, graph = FALSE)
print(res.pca)

var <- get_pca_var(res.pca)

cos2_dim12_df <- as.data.frame(var$cos2[, 1:2, drop = FALSE]) %>%
  rownames_to_column("col_name") %>%
  mutate(cos2_dim12 = Dim.1 + Dim.2) %>%
  dplyr::select(col_name, cos2_dim12)

# 4.
# add arrows to show the nutrient vectors
arrow_mult <- 4 
label_size <- 5

# Variable coordinates from FactoMineR PCA coord
# PC2 is flipped to match the score orientation
nutr_coord <- as.data.frame(var$coord[, 1:2, drop = FALSE]) %>%
  rownames_to_column("col_name") %>%
  rename(PC1_raw = Dim.1,PC2_raw = Dim.2) %>%
  mutate(PC1 = PC1_raw, PC2 = -PC2_raw) %>%
  left_join(nutrient_annotation, by = "col_name")

# Add cos2 for arrow/label color
nutr_coord_cos2 <- nutr_coord %>%
  left_join(cos2_dim12_df, by = "col_name") %>%
  mutate(label = if_else(is.na(label) | label == "", col_name, label),
    PC1s = PC1 * arrow_mult, PC2s = PC2 * arrow_mult )

# PCA scores for food-only data
scores_food_raw <- as.data.frame(nutr_reps_pca$x[, 1:2]) %>%
  rownames_to_column("sample_id") %>%
  rename(PC1_raw = PC1, PC2_raw = PC2) %>%
  mutate(Diet = metadata$Diet)

# anchor sample
anchor_id <- "SMPL69"

anchor_row <- scores_food_raw %>%
  filter(sample_id == anchor_id)

# automatically orient PCs
pc1_sign <- ifelse(anchor_row$PC1_raw > 0, 1, -1)
pc2_sign <- ifelse(anchor_row$PC2_raw < 0, 1, -1)

# oriented scores
scores_food <- scores_food_raw %>%
  mutate(
    PC1 = PC1_raw * pc1_sign,
    PC2 = PC2_raw * pc2_sign
  )

# saveRDS(scores_food, file.path(data_tmp_dir, "scores_food.rds"))

# # loadings / variable coordinates
# nutr_coord <- as.data.frame(var$coord[, 1:2, drop = FALSE]) %>%
#   rownames_to_column("col_name") %>%
#   rename(PC1_raw = Dim.1, PC2_raw = Dim.2) %>%
#   mutate(
#     PC1 = PC1_raw * pc1_sign,
#     PC2 = PC2_raw * pc2_sign
#   ) %>%
#   left_join(nutrient_annotation, by = "col_name")
# 
# # Add cos2 for arrow/label color
# nutr_coord_cos2 <- nutr_coord %>%
#   left_join(cos2_dim12_df, by = "col_name") %>%
#   mutate(
#     label = if_else(is.na(label) | label == "", col_name, label),
#     PC1s = PC1 * arrow_mult,
#     PC2s = PC2 * arrow_mult
#   )

# 5.
# plot
library(ggnewscale)
library(ggrepel)

p_biplot_coord_cos2 <- ggplot() +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey60") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey60") +
  
  # sample scores: Diet color/fill
  geom_point(data = scores_food, aes(PC1, PC2, fill = Diet),
    size = 3,  alpha = 0.7,  shape = 21, color = "white", stroke = 0.4) +
  ## add sample id
  # geom_text_repel(data = scores,  aes(PC1, PC2, label = sample_id),
  #                 size = 2.5,  family = "sans",  color = "grey20",
  #                 max.overlaps = 50, box.padding = 0.3,  point.padding = 0.2, segment.size = 0.15,
  #                 show.legend = FALSE ) +
  scale_fill_manual(values = grpcol_diet, 
                    breaks = c("omnivore", "vegetarian", "vegan"),
                    labels = c("Omnivore", "Vegetarian", "Vegan"),
                    name = "Dietary group") +
  
  # start a new color scale for nutrient arrows / labels
  ggnewscale::new_scale_color() +
  
  # nutrient arrows colored by cos2
  geom_segment( data = nutr_coord_cos2 ,
    aes(x = 0, y = 0, xend = PC1s, yend = PC2s, color = cos2_dim12 ),
    linewidth = 0.7, arrow = arrow(length = unit(0.2, "cm")),  inherit.aes = FALSE) +
  
  # nutrient labels: upper half
  geom_text_repel(data = subset(nutr_coord_cos2 , PC2s >= 0),
    aes(PC1s, PC2s, label = label, color = cos2_dim12),
    size = label_size,
    family = "sans",
    max.overlaps = Inf,
    box.padding = 0.35,
    point.padding = 0.25,
    force = 2,
    force_pull = 0.05,
    nudge_x = 1.4,
    nudge_y = 1.2,  # 0.2
    segment.size = 0.15,
    inherit.aes = FALSE
  ) +
  
  # nutrient labels: lower half
  geom_text_repel(data = subset(nutr_coord_cos2 , PC2s < 0),
    aes(PC1s, PC2s, label = label, color = cos2_dim12 ),
    size = label_size,
    family = "sans",
    max.overlaps = Inf,
    box.padding = 0.35,
    point.padding = 0.25,
    force = 2,
    force_pull = 0.05,
    nudge_x = 1.4,
    nudge_y = -1.2, # -0.2
    segment.size = 0.15,
    inherit.aes = FALSE
  ) +
  
  scale_color_gradientn(
    colors = c("#008DFF", "#F4B400", "#FF0054"),
    # name = expression(cos^2~"(PC1 + PC2)")
    name = expression("Cumulative " * cos^2)
  ) +
  
  scale_x_continuous(breaks = c(-4, -2, 0, 2, 4, 6, 8)) +
  scale_y_continuous(breaks = c(-4, -2, 0, 2, 4)) +
  
  labs(
    x = paste0("NIG1 (PC1, ", var_exp[1], "%)"),
    y = paste0("NIG2 (PC2, ", var_exp[2], "%)"),
    title = ""
  ) +
  theme_test(base_size = 14, base_family = "sans") +
  theme(legend.position = "right",
    panel.grid = element_line(color = "grey85") )

p_biplot_coord_cos2

# without sample id
ggsave(file.path(fig_dir, "p_biplot_coord_cos2_mult4.png"), p_biplot_coord_cos2, width = 8, height = 6,  dpi = 300)
ggsave(file.path(fig_dir, "p_biplot_coord_cos2_mult4.svg"), p_biplot_coord_cos2, width = 8, height = 6)

# with sample id
# ggsave(file.path(fig_dir, "p_biplot_coord_cos2_mult4_id.png"), p_biplot_coord_cos2, width = 10, height = 8,  dpi = 300)




### boxplot - PC2----------

metadata_reps_pca <- metadata %>% 
  mutate(Nutr_PC1 = nutr_reps_pca$x[, 1],
         Nutr_PC2 = nutr_reps_pca$x[, 2]) %>% 
  dplyr::select(Nutr_PC1, Nutr_PC2, everything())

saveRDS(metadata_reps_pca, file.path(data_tmp_dir, "metadata_reps_pca.rds"))
metadata_reps_pca <- readRDS(file.path(data_tmp_dir, "metadata_reps_pca.rds"))

## statistics: ANOVA + post hoc 
## 0. Fit ANOVA model
aov_res <- aov(Nutr_PC2 ~ Diet, data = metadata_reps_pca)

## 1. Assumption checks

### 1.1 Independence

### 1.2 Normality of residuals
shapiro.test(residuals(aov_res))
# p-value = 0.1954, no evidence against normality

qqnorm(residuals(aov_res))
qqline(residuals(aov_res))

### 1.3 Homogeneity of variances
library(car)
leveneTest(Nutr_PC2 ~ Diet, data = metadata_reps_pca)
# 0.4578, homoscedasticity assumption satisfied

## 2. ANOVA results
summary(aov_res)
#                Df Sum Sq Mean Sq F value  Pr(>F)    
# Diet          2  118.2   59.09   34.26 4.4e-12 ***
# Residuals   101  174.2    1.73    

## Interpretation:
## - Significant effect of Diet on Nutr_PC2
##   F(2, 101) = 34.26, p = 4.4e-12
## - Between-group variance (Mean Sq = 59.09) is substantially larger
##   than within-group variance (Mean Sq = 1.73),
##   indicating a strong group effect (high signal-to-noise ratio)

## 3. Post hoc analysis (Tukey HSD)
TukeyHSD(aov_res)
#                       diff       lwr        upr     p adj
# vegetarian-omnivore -1.6453882 -2.392225 -0.8985515 0.0000026
# vegan-omnivore      -2.5816987 -3.334007 -1.8293905 0.0000000
# vegan-vegetarian    -0.9363104 -1.688619 -0.1840023 0.0106003

tuk_df <- TukeyHSD(aov_res)$Diet %>% 
  as.data.frame() %>% 
  rownames_to_column("comparison") %>% 
  mutate(
    group1 = str_split_fixed(comparison, "-", 2)[,1],
    group2 = str_split_fixed(comparison, "-", 2)[,2],
    p_adj = `p adj`
  ) %>% 
  dplyr::select(group1, group2, p_adj) %>% 
  mutate(
    y.position = 3.6 + rev(seq(0.2, by = 0.8, length.out = n()))
  )

tuk_df$p.signif <- cut(
  tuk_df$p_adj,
  breaks = c(-Inf, 0.001, 0.01, 0.1, Inf),
  labels = c("***", "**", "*", "ns")
)

# visualize
p_biplot_pc2 <- ggplot(metadata_reps_pca, aes(x = Diet, y = Nutr_PC2, color = Diet)) +
  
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
  scale_y_continuous(
    # breaks = c(-8, -4, 0, 4, 8),
    breaks = c(-4, -2, 0, 2, 4),
    expand = expansion(mult = c(0.02, 0.05))
  ) +
  
  labs(x = NULL, y = "Nutrient PC2") +
  
  theme_classic(base_family = "sans", base_size = 14) +
  theme(
    axis.line = element_line(size = 0.6),
    axis.ticks = element_line(size = 0.5),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    legend.position = "none",
    plot.margin = margin(5, 5, 5, 5)
  )

p_biplot_pc2_sig <- p_biplot_pc2  +
  ggpubr::stat_pvalue_manual(
    tuk_df,
    label = "p.signif",
    tip.length = 0.008,
    size = 4.5,     
    family = "sans"
  )

p_biplot_pc2_sig 


ggsave(file.path(fig_dir, "p_biplot_pc2_sig.png"), p_biplot_pc2_sig, width = 2, height = 8,  dpi = 300)
ggsave(file.path(fig_dir, "p_biplot_pc2_sig.svg"), p_biplot_pc2_sig, width = 2, height = 8)





### boxplot - PC1---------------------

## statistics: ANOVA + post hoc 
## 0. Fit ANOVA model
aov_res <- aov(Nutr_PC1 ~ Diet, data = metadata_reps_pca)

## 1. Assumption checks

### 1.1 Independence

### 1.2 Normality of residuals
shapiro.test(residuals(aov_res))
# W = 0.92899, p-value = 1.569e-05,  against normality

qqnorm(residuals(aov_res))
qqline(residuals(aov_res))

### 1.3 Homogeneity of variances
library(car)
leveneTest(Nutr_PC1 ~ Diet, data = metadata_reps_pca)

## 2. ANOVA results
summary(aov_res)

## No significant differences in PC1 were observed across dietary groups (ANOVA, p = 0.186).

# non-parametric sensitivity
kruskal.test(Nutr_PC1 ~ Diet, data = metadata_reps_pca)
# data:  Nutr_PC1 by Diet
# Kruskal-Wallis chi-squared = 3.0922, df = 2, p-value = 0.2131

# No significant differences in PC1 were observed across dietary groups, 
# and results were consistent using non-parametric testing.

# visualize anyway
p_biplot_pc1 <- ggplot(metadata_reps_pca, aes(x = Diet, y = Nutr_PC1, color = Diet)) +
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
  scale_y_continuous( # breaks = c(-8, -4, 0, 4, 8), 
                     breaks = c(-4, -2, 0, 2, 4, 6, 8),
                     expand = expansion(mult = c(0.02, 0.05))
  ) +
  
  labs(x = NULL,    y = "Nutrient PC1") +
  theme_test(base_family = "sans", base_size = 14) +
  theme(
    axis.line = element_line(size = 0.6),
    axis.ticks = element_line(size = 0.5),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    legend.position = "none",
    plot.margin = margin(5, 5, 5, 5)
  ) 

p_biplot_pc1

ggsave(file.path(fig_dir, "p_biplot_pc1.png"), p_biplot_pc1, width = 2, height = 8,  dpi = 300)
ggsave(file.path(fig_dir, "p_biplot_pc1.svg"), p_biplot_pc1, width = 2, height = 8)

# 4. PC1, PC2 distribution ------------------

p_PC1_dist <- ggplot(metadata_reps_pca, aes(x = Nutr_PC1)) +
  geom_histogram(bins = 30, fill = "grey70",color = "black",alpha = 0.6 ) +
  geom_density(aes(y = after_stat(count)),color = "#377eb8",linewidth = 1 ) +
  geom_vline(xintercept = quantile(metadata_reps_pca$Nutr_PC2,probs = c(0.25, 0.5, 0.75),na.rm = TRUE),
             linetype = "dashed",color = "red") +
  labs(title = "Distribution of Nutrient Intake Gradient 1 (NIG1)",x = "NIG1", y = "Count" ) +
  theme_classic(base_size = 12, base_family = "sans")

p_PC1_dist

p_PC2_dist <- ggplot(metadata_reps_pca, aes(x = Nutr_PC2)) +
  geom_histogram(bins = 30, fill = "grey70",color = "black",alpha = 0.6 ) +
  geom_density(aes(y = after_stat(count)),color = "#377eb8",linewidth = 1 ) +
  geom_vline(xintercept = quantile(metadata_reps_pca$Nutr_PC2,probs = c(0.25, 0.5, 0.75),na.rm = TRUE),
    linetype = "dashed",color = "red") +
  labs(title = "Distribution of Nutrient Intake Gradient 2 (NIG2)",x = "NIG2", y = "Count" ) +
  theme_classic(base_size = 12, base_family = "sans")

p_PC2_dist


## PC1/2 in 3 Diet 

df <- metadata_reps_pca

PC2_median <- median(df$Nutr_PC2, na.rm = TRUE)

df <- df %>%
  mutate( Nutr_PC2_grp_med = case_when(
      is.na(Nutr_PC2) ~ NA_character_,
      Nutr_PC2 <= PC2_median  ~ "Low",
      Nutr_PC2 >  PC2_median  ~ "High")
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

fisher_res <- fisher.test(tab_diet_lean)
print(fisher_res)

wil_res <- wilcox.test(Nutr_PC2 ~ Nutr_PC2_grp_med, data = df)

sig_label <- cut(
  wil_res$p.value,
  breaks = c(-Inf, 0.001, 0.01, 0.05, Inf),
  labels = c("***", "**", "*", "ns")
) %>% as.character()

ymax <- max(df$Nutr_PC2, na.rm = TRUE)
y_pos <- ymax + 0.1 * abs(ymax)

library(ggpubr)

p_NIG2_med_box <- ggplot(df,  aes(x = Nutr_PC2_grp_med, y = Nutr_PC2)) +
  geom_boxplot(aes(color = Nutr_PC2_grp_med), outlier.shape = NA, fill = NA, linewidth = 1.2,width = 0.6 ) +
  geom_quasirandom(aes(fill = Diet),shape = 21, color = "white", 
                   stroke = 0.25, dodge.width = 0.7, width = 0.12, size = 2.8, alpha = 0.7) +
  scale_color_manual(name = "Nutrient leaning group", values = grpcol_lean) +
  # scale_fill_manual(name = "Dietary group", values = grpcol_diet) +
  scale_fill_manual(values = grpcol_diet, 
                    breaks = c("omnivore", "vegetarian", "vegan"),
                    labels = c("Omnivore", "Vegetarian", "Vegan"),
                    name = "Dietary group") +
  scale_y_continuous(breaks = c(-4, -2, 0, 2, 4),
    expand = expansion(mult = c(0.02, 0.05))) +
  labs(title = "",
    x = "", y = "NIG2") +
  theme_classic(base_size = 14, base_family = "sans") +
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
p_NIG2_med_box

ggsave(file.path(fig_dir, "p_NIG2_med_box.png"), p_NIG2_med_box, width = 5, height = 4,  dpi = 300)
ggsave(file.path(fig_dir, "p_NIG2_med_box.svg"), p_NIG2_med_box, width = 5, height = 4)



# 5. PC1, PC2 ~ demography --------------

fmt_p <- function(p) {
  if (p < 1e-3) {
    formatC(p, format = "e", digits = 2)
  } else {
    formatC(p, format = "f", digits = 3)
  }
}
# end -----------

metadata_reps_pca <- readRDS(file.path(data_tmp_dir, "metadata_reps_pca.rds"))
str(metadata_reps_pca)

library(tidyverse)

df <- metadata_reps_pca %>%
  rownames_to_column("sample_id") %>%
  dplyr::select(sample_id, NIG1 = Nutr_PC1, NIG2 = Nutr_PC2,Female, Age_year,Diet_dur_y, BMI) %>%
  drop_na()


## .-- compare Sex ---------
plot_sex_nig <- function(data, yvar, ylab = yvar,
                         y_breaks = c(-4, -2, 0, 2, 4, 6, 8),
                         jitter_width = 0.12,
                         box_width = 0.6,
                         box_alpha = 0.5) {
  stopifnot(all(c("Female", yvar) %in% colnames(data)))
  
  df_plot <- data %>%
    dplyr::mutate(
      Sex = factor(Female, levels = c("0", "1"), labels = c("Male", "Female"))
    )
  
  test_formula <- as.formula(paste0(yvar, " ~ Female"))
  test_res <- wilcox.test(test_formula, data = data)
  p_val <- test_res$p.value
  method <- "Wilcoxon"
  y_max <- max(data[[yvar]], na.rm = TRUE)
  
  ggplot(df_plot, aes(x = Sex, y = !!rlang::sym(yvar), fill = Sex)) +
    geom_boxplot(
      width = box_width,
      alpha = box_alpha,
      outlier.shape = NA,
      color = "grey20",
      linewidth = 0.4
    ) +
    geom_jitter(
      width = jitter_width,
      size = 1.6,
      alpha = 0.7,
      shape = 16,
      color = "grey75"
    ) +
    scale_fill_manual(values = c("Male" = "grey75", "Female" = "grey45")) +
    scale_y_continuous(
      breaks = y_breaks,
      expand = expansion(mult = c(0.02, 0.08))
    ) +
    annotate(
      "text",
      x = 1.5,
      y = y_max * 1.06,
      label = paste0(method, ", p = ",  fmt_p(p_val)),
      size = 3.6
    ) +
    labs(x = NULL, y = ylab, fill = "Sex") +
    theme_classic(base_size = 14, base_family = "sans") +
    theme(
      legend.position = "none",
      axis.title.x = element_blank()
    )
}
# end ----


p_female_NIG1 <- plot_sex_nig(df, "NIG1", "NIG1")
p_female_NIG2 <- plot_sex_nig(df, "NIG2", "NIG2")

ggsave(file.path(fig_dir, "p_female_NIG1.png"), p_female_NIG1, width = 3, height = 3,  dpi = 300)
ggsave(file.path(fig_dir, "p_female_NIG1.svg"), p_female_NIG1, width = 3, height = 3)

ggsave(file.path(fig_dir, "p_female_NIG2.png"), p_female_NIG2, width = 3, height = 3,  dpi = 300)
ggsave(file.path(fig_dir, "p_female_NIG2.svg"), p_female_NIG2, width = 3, height = 3)


## .---- PC1 --------------


### bmi, age -----------

# NIG1
ggplot(df, aes(x = NIG1)) +
  geom_histogram(bins = 20) +
  theme_classic()

# BMI
ggplot(df, aes(x = BMI)) +
  geom_histogram(bins = 20) +
  theme_classic()

# Age
ggplot(df, aes(x = Age_year)) +
  geom_histogram(bins = 20) +
  theme_classic()



# NIG1
qqnorm(df$NIG1); qqline(df$NIG1)
# BMI
qqnorm(df$BMI); qqline(df$BMI)
# Age
qqnorm(df$Age_year); qqline(df$Age_year)

shapiro.test(df$NIG1)
shapiro.test(df$BMI)
shapiro.test(df$Age_year)


cor.test(df$NIG1, df$BMI, method = "spearman")
cor.test(df$NIG1, df$Age_year, method = "spearman")




# ---- statistic 

cor_bmi <- cor.test(df$NIG1, df$BMI, method = "spearman")
rho_bmi <- cor_bmi$estimate
p_bmi   <- cor_bmi$p.value

cor_age <- cor.test(df$NIG1, df$Age_year, method = "spearman")
rho_age <- cor_age$estimate
p_age   <- cor_age$p.value



# ---- annotation 

label_bmi_NIG1 <- paste0(
  "Spearman \u03C1 = ", round(rho_bmi, 2),
  "\n",
  "p = ", fmt_p(p_bmi)
)

label_age_NIG1 <- paste0(
  "Spearman \u03C1 = ", round(rho_age, 2),
  "\n",
  "p = ", fmt_p(p_age)
)


make_nig_plot <- function(data, xvar, yvar, xlab, ylab, label_txt,
                          y_breaks = c(-4, -2, 0, 2, 4, 6, 8)) {
  ggplot(data, aes(x = .data[[xvar]], y = .data[[yvar]])) +
    geom_point(alpha = 0.7, size = 1.6, shape = 16, color = "grey75") +
    geom_smooth(
      method = "lm",
      se = TRUE,
      color = "black",
      fill = "grey70",
      linewidth = 0.6
    ) +
    annotate(
      "text",
      x = Inf, y = Inf,
      label = label_txt,
      hjust = 1.08, vjust = 1.35,
      size = 3.6
    ) +
    scale_y_continuous(
      breaks = y_breaks,
      expand = expansion(mult = c(0.02, 0.06))
    ) +
    labs(x = xlab, y = ylab) +
    theme_classic(base_size = 14, base_family = "sans") +
    theme(
      axis.line = element_line(linewidth = 0.5),
      axis.ticks = element_line(linewidth = 0.5)
    )
}

# end ------------


p_bmi_NIG1 <- make_nig_plot(df, "BMI", "NIG1", "BMI", "NIG1", label_bmi_NIG1)
p_age_NIG1 <- make_nig_plot(df, "Age_year", "NIG1", "Age (years)", "NIG1", label_age_NIG1)


ggsave(file.path(fig_dir, "p_bmi_NIG1.png"), p_bmi_NIG1, width = 3, height = 3,  dpi = 300)
ggsave(file.path(fig_dir, "p_age_NIG1.png"), p_age_NIG1, width = 3, height = 3,  dpi = 300)


ggsave(file.path(fig_dir, "p_bmi_NIG1.svg"), p_bmi_NIG1, width = 3, height = 3)
ggsave(file.path(fig_dir, "p_age_NIG1.svg"), p_age_NIG1, width = 3, height = 3)





## .---- PC2 --------------

library(rstatix)

###  bmi, age  -----------

# NIG2
ggplot(df, aes(x = NIG2)) +
  geom_histogram(bins = 20) +
  theme_classic()

# BMI
ggplot(df, aes(x = BMI)) +
  geom_histogram(bins = 20) +
  theme_classic()

# Age
ggplot(df, aes(x = Age_year)) +
  geom_histogram(bins = 20) +
  theme_classic()

# BMI
qqnorm(df$BMI); qqline(df$BMI)

# NIG2
qqnorm(df$NIG2); qqline(df$NIG2)

# Age
qqnorm(df$Age_year); qqline(df$Age_year)


shapiro.test(df$NIG2)
shapiro.test(df$BMI)
shapiro.test(df$Age_year)


cor.test(df$NIG2, df$BMI, method = "spearman")
cor.test(df$NIG2, df$Age_year, method = "spearman")


# ---- statistic 
cor_bmi <- cor.test(df$NIG2, df$BMI, method = "spearman")
rho_bmi <- cor_bmi$estimate
p_bmi   <- cor_bmi$p.value

cor_age <- cor.test(df$NIG2, df$Age_year, method = "spearman")
rho_age <- cor_age$estimate
p_age   <- cor_age$p.value


# ---- annotation 

label_bmi_NIG2 <- paste0(
  "Spearman \u03C1 = ", round(rho_bmi, 2),
  "\n",
  "p = ", fmt_p(p_bmi)
)

label_age_NIG2 <- paste0(
  "Spearman \u03C1 = ", round(rho_age, 2),
  "\n",
  "p = ", fmt_p(p_age)
)


p_bmi_NIG2 <- make_nig_plot(df, "BMI", "NIG2", "BMI", "NIG2", label_bmi_NIG2)
p_age_NIG2 <- make_nig_plot(df, "Age_year", "NIG2", "Age (years)", "NIG2", label_age_NIG2)

ggsave(file.path(fig_dir, "p_bmi_NIG2.png"), p_bmi_NIG2, width = 3, height = 3,  dpi = 300)
ggsave(file.path(fig_dir, "p_age_NIG2.png"), p_age_NIG2, width = 3, height = 3,  dpi = 300)

ggsave(file.path(fig_dir, "p_bmi_NIG2.svg"), p_bmi_NIG2, width = 3, height = 3)
ggsave(file.path(fig_dir, "p_age_NIG2.svg"), p_age_NIG2, width = 3, height = 3)




# 6. how to use this model on new cohort ------------

# suppose the new nutrient intake feature table is X_new
# X_new: rows = new samples, columns = same 15 nutrients
# columns must match the training nutrient names and order

Nutr_mod_para <- read_csv(file.path(table_dir, "Nutr_mod_para.csv"))

nutrient_order <- Nutr_mod_para$nutrient

X_new_use <- X_new %>%
  dplyr::select(all_of(nutrient_order)) %>%
  as.matrix()

X_new_scaled1 <- sweep(X_new_use, 2, Nutr_mod_para$mean, "-")

X_new_scaled2 <- sweep(X_new_scaled1, 2, Nutr_mod_para$sd,  "/" )

rotation_use <- Nutr_mod_para %>%
  dplyr::select(loading_PC1, loading_PC2) %>%
  as.matrix()

PC_new <- X_new_scaled2 %*% rotation_use

PC_new <- as.data.frame(PC_new)
colnames(PC_new) <- c("Nutr_PC1", "Nutr_PC2")

head(PC_new)
