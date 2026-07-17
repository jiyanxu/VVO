## 03_microbiome_div.R

# Title:        Microbiome composition analyses
# Description:  analyses on diet - gut microbiome level
# Author:       Jiyan Xu
# Date:         2026-05-04
# Project:      VVO
# Input:        
#   - data/input/VVO.rds
#   - data/input/gen_abund.rds
#   - data/tmp/metadata_reps_pca.rds
# Output:  
#   - res/fig/p_Shannon_PC1_coef.svg 
#   - res/fig/p_Shannon_PC2_coef.svg 
#   - res/fig/p_Simpson_PC1_coef.svg 
#   - res/fig/p_Simpson_PC2_coef.svg
#   - res/fig/p_Chao1_PC1_coef.svg
#   - res/fig/p_Chao1_PC2_coef.svg
#   - res/fig/p_beta_Diet_permanova.svg
#   - res/fig/p_beta_NIG1_permanova.svg
#   - res/fig/p_beta_NIG2_permanova.svg
#   - res/fig/p_PCoA1_NIG2.svg
#   - res/fig/p_beta_NIG2_biplot.svg

# NOTE 
# Nutrient level: Nutr_PC1 = PC1 = NIG1, Nutr_PC2 = PC2 = NIG2
# Microbiome level: PCoA1, PCoA2


# 0. Setup -----------
# Clean environment
rm(list = ls())

# Set global options
# Global options
options(stringsAsFactors = FALSE)

# Load libraries
library(tidyverse)
library(ggplot2)
library(phyloseq)
library(vegan)
library(broom)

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

## functions
plot_alpha_vs_nig <- function(meta_alpha,
                              alpha_index = c("Shannon", "Simpson", "Chao1"),
                              pc = c("PC1", "PC2"),
                              fig_dir,
                              covars = c("Female", "Age_year", "BMI"),
                              width = 4,
                              height = 4,
                              dpi = 300,
                              base_family = "sans") {
  alpha_index <- match.arg(alpha_index)
  pc <- match.arg(pc)
  
  # variable names
  nutr_var <- paste0("Nutr_", pc)
  nig_label <- paste0("NIG", sub("^PC", "", pc))
  
  # color palette by PC
  fill_cols <- if (pc == "PC1") {
    list(low = "#67a9cf", mid = "white", high = "#ef8a62")  ## PC1 color
  } else {
    list(low = "#99d594", mid = "white", high = "#fc8d59")  ## PC2 color
  }
  
  # checks
  needed_vars <- c(alpha_index, nutr_var, covars)
  missing_vars <- setdiff(needed_vars, names(meta_alpha))
  if (length(missing_vars) > 0) {
    stop("Missing variables in meta_alpha: ", paste(missing_vars, collapse = ", "))
  }
  
  # drop rows with NA in used variables
  dat <- meta_alpha[, needed_vars, drop = FALSE]
  dat <- dat[complete.cases(dat), , drop = FALSE]
  
  if (nrow(dat) < 3) {
    stop("Too few complete cases after filtering NA.")
  }
  
  # fit model
  form <- as.formula(
    paste(alpha_index, "~", paste(c(nutr_var, covars), collapse = " + "))
  )
  fit <- lm(form, data = dat)
  
  # extract coefficient and p value for Nutr_PC1 / Nutr_PC2
  coef_tab <- coef(summary(fit))
  beta <- coef_tab[nutr_var, "Estimate"]
  pval <- coef_tab[nutr_var, "Pr(>|t|)"]
  
  beta_txt <- sprintf("β = %.3f", beta)
  p_txt <- ifelse(pval < 0.001, "p < 0.001", sprintf("p = %.3f", pval))
  # label_txt <- paste0(beta_txt, ", ", p_txt, "\n(adjusted for sex, age, BMI)")
  label_txt <- paste0(beta_txt, ", ", p_txt)
  
  # annotation coordinates
  x_rng <- range(dat[[nutr_var]], na.rm = TRUE)
  y_rng <- range(dat[[alpha_index]], na.rm = TRUE)
  xpos <- x_rng[1] + 0.05 * diff(x_rng)
  ypos <- y_rng[2] + 0.10 * diff(y_rng)
  
  # pretty breaks for x-axis
  x_breaks <- pretty(x_rng, n = 5)
  
  # plot
  p <- ggplot(dat, aes(x = .data[[nutr_var]], y = .data[[alpha_index]], fill = .data[[nutr_var]])) +
    geom_point(shape = 21, colour = "black", alpha = 0.7, stroke = 0.5, size = 3) +
    geom_smooth(method = "lm", colour = "black", fill = "grey80", linewidth = 0.9, se = TRUE) +
    annotate("text", x = xpos, y = ypos, label = label_txt, hjust = 0, vjust = 1, size = 4, family = base_family) +
    scale_x_continuous(breaks = x_breaks) +
    scale_fill_gradient2(
      low = fill_cols$low,
      mid = fill_cols$mid,
      high = fill_cols$high,
      midpoint = 0,
      breaks = x_breaks,
      name = nig_label
    ) +
    labs(
      x = nig_label,
      y = paste0(alpha_index, "")
    ) +
    theme_classic(base_size = 14, base_family = base_family) +
    theme(
      axis.title = element_text(size = 14),
      axis.text = element_text(size = 11)
    )
  
  # save
  if (!dir.exists(fig_dir)) dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
  
  file_base <- file.path(fig_dir, paste0("p_", alpha_index, "_", pc, "_coef"))
  ggsave(paste0(file_base, ".png"), plot = p, width = width, height = height, dpi = dpi)
  ggsave(paste0(file_base, ".svg"), plot = p, width = width, height = height)
  
  print(p)
  
  invisible(list(
    plot = p,
    model = fit,
    beta = beta,
    p.value = pval,
    file_png = paste0(file_base, ".png"),
    file_svg = paste0(file_base, ".svg")
  ))
}
# end -------------------

get_adonis_stat <- function(df, term, fallback_r2 = NA_real_, fallback_p = NA_real_) {
  if (term %in% rownames(df)) {
    r2 <- df[term, "R2"]
    p  <- df[term, "Pr(>F)"]
  } else {
    r2 <- fallback_r2
    p  <- fallback_p
  }
  list(r2 = r2, p = p)
}
# end -------------------

fmt_p <- function(p) {
  if (p < 1e-3) {
    formatC(p, format = "e", digits = 2)
  } else {
    formatC(p, format = "f", digits = 3)
  }
}

# end -------------------


# 2. Load data ------------
metadata_reps_pca <- readRDS(file.path(data_tmp_dir, "metadata_reps_pca.rds"))
str(metadata_reps_pca)


VVO  <- readRDS(file.path(data_dir, "input/VVO.rds"))
VVO_genus <- tax_glom(VVO, taxrank = "Genus")
VVO_genus
# phyloseq-class experiment-level object
# otu_table()   OTU Table:         [ 191 taxa and 104 samples ]
# sample_data() Sample Data:       [ 104 samples by 84 sample variables ]
# tax_table()   Taxonomy Table:    [ 191 taxa by 7 taxonomic ranks ]



# 3. Alpha div-----------

alpha_genus <- phyloseq::estimate_richness(VVO_genus, measures = c("Shannon", "Simpson", "Chao1"))

identical(rownames(alpha_genus), rownames(metadata_reps_pca))

meta_alpha <- alpha_genus %>%
  rownames_to_column(var = "sample_id") %>%  
  left_join(metadata_reps_pca %>% rownames_to_column(var = "sample_id"), by = "sample_id") %>%
  column_to_rownames(var = "sample_id") 


par(mfrow = c(2,2))

Shannon_PC1_mod <- lm(Shannon ~ Female + Age_year +  BMI + Nutr_PC1, data = meta_alpha)
plot(Shannon_PC1_mod)
summary(Shannon_PC1_mod)

Shannon_PC2_mod <- lm(Shannon ~ Female + Age_year +  BMI + Nutr_PC2, data = meta_alpha)
plot(Shannon_PC2_mod)
summary(Shannon_PC2_mod)


Simpson_PC1_mod <- lm(Simpson ~ Female + Age_year +  BMI + Nutr_PC1, data = meta_alpha)
plot(Simpson_PC1_mod)
summary(Simpson_PC1_mod)

Simpson_PC2_mod <- lm(Simpson ~ Female + Age_year +  BMI + Nutr_PC2, data = meta_alpha)
plot(Simpson_PC2_mod)
summary(Simpson_PC2_mod)


Chao1_PC1_mod <- lm(Chao1 ~ Female + Age_year +  BMI + Nutr_PC1, data = meta_alpha)
plot(Chao1_PC1_mod)
summary(Chao1_PC1_mod)

Chao1_PC2_mod <- lm(Chao1 ~ Female + Age_year +  BMI + Nutr_PC2, data = meta_alpha)
plot(Chao1_PC2_mod)
summary(Chao1_PC2_mod)


plot_alpha_vs_nig(meta_alpha, alpha_index = "Shannon", pc = "PC1", fig_dir = fig_dir)
plot_alpha_vs_nig(meta_alpha, alpha_index = "Shannon", pc = "PC2", fig_dir = fig_dir)

plot_alpha_vs_nig(meta_alpha, alpha_index = "Simpson", pc = "PC1", fig_dir = fig_dir)
plot_alpha_vs_nig(meta_alpha, alpha_index = "Simpson", pc = "PC2", fig_dir = fig_dir)

plot_alpha_vs_nig(meta_alpha, alpha_index = "Chao1",   pc = "PC1", fig_dir = fig_dir)
plot_alpha_vs_nig(meta_alpha, alpha_index = "Chao1",   pc = "PC2", fig_dir = fig_dir)




# 4. Beta div -------------

# Bray–Curtis distance
VVO_genus_bray_dist <- phyloseq::distance(VVO_genus, method = "bray")

beta_genus <- ordinate(VVO_genus, method = "PCoA", distance = VVO_genus_bray_dist)

beta_genus_df <- as.data.frame(beta_genus$vectors[, 1:2])
colnames(beta_genus_df) <- c("PCoA1", "PCoA2")

# merge
meta_beta <- beta_genus_df %>% 
  rownames_to_column("sample_id") %>% 
  left_join(metadata_reps_pca %>% rownames_to_column(var = "sample_id"), by = "sample_id") %>%
  column_to_rownames(var = "sample_id") 

all(rownames(as.matrix(VVO_genus_bray_dist))== rownames(meta_beta))

# meta_beta <- meta_beta[rownames(as.matrix(VVO_genus_bray_dist)),] # if necessary

## PERMANOVA -----------

### Diet
adonis_Diet <- adonis2(
  VVO_genus_bray_dist  ~ Female + Age_year +  BMI  + Diet,
  by = "margin", 
  data = meta_beta,
  permutations = 9999
)

adonis_Diet
# adonis2(formula = VVO_genus_bray_dist ~ Female + Age_year + BMI + Diet, data = meta_beta, permutations = 9999, by = "margin")
#           Df SumOfSqs      R2      F Pr(>F)  
# Female     1   0.1049 0.01465 1.5456 0.1245  
# Age_year   1   0.0853 0.01192 1.2571 0.2357  
# BMI        1   0.1427 0.01992 2.1020 0.0376 *
# Diet       2   0.1689 0.02358 1.2439 0.2122  
# Residual  98   6.6530 0.92889                
# Total    103   7.1623 1.00000                
# ---
#   Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

### PC1 (NIG1) 
adonis_PC1 <- adonis2(
  VVO_genus_bray_dist  ~ Female + Age_year +  BMI  + Nutr_PC1,
  by = "margin", 
  data = meta_beta,
  permutations = 9999
)

adonis_PC1
# adonis2(formula = VVO_genus_bray_dist ~ Female + Age_year + BMI + Nutr_PC1, data = meta_beta, permutations = 9999, by = "margin")
# Df SumOfSqs      R2      F Pr(>F)  
# Female     1   0.0905 0.01264 1.3292 0.2082  
# Age_year   1   0.0994 0.01388 1.4596 0.1524  
# BMI        1   0.1815 0.02533 2.6642 0.0123 *
# Nutr_PC1   1   0.0793 0.01107 1.1640 0.2931  
# Residual  99   6.7426 0.94141                
# Total    103   7.1623 1.00000                
# ---
# Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

### PC2 (NIG2)  
adonis_PC2 <- adonis2(
  VVO_genus_bray_dist  ~ Female + Age_year +  BMI  + Nutr_PC2,
  by = "margin", 
  data = meta_beta,
  permutations = 9999
)

adonis_PC2
# adonis2(formula = VVO_genus_bray_dist ~ Female + Age_year + BMI + Nutr_PC2, data = meta_beta, permutations = 9999, by = "margin")
# Df SumOfSqs      R2      F Pr(>F)   
# Female     1   0.0779 0.01088 1.1750 0.2842   
# Age_year   1   0.1078 0.01506 1.6261 0.1054   
# BMI        1   0.1637 0.02286 2.4685 0.0172 * 
# Nutr_PC2   1   0.2561 0.03576 3.8616 0.0016 **
# Residual  99   6.5658 0.91672                 
# Total    103   7.1623 1.00000



## Diet
# extract R2 and p for Nutr_PC1 and BMI, from  PERMANOVA result  
adon_df <- as.data.frame(adonis_Diet)
Diet_stat <- get_adonis_stat(adon_df, "Diet", fallback_r2 = 0.02358, fallback_p = 0.2122)
bmi_stat  <- get_adonis_stat(adon_df, "BMI", fallback_r2 = 0.01992, fallback_p = 0.0376)


# label with both Diet and BMI
perma_lbl <- sprintf(
  "PERMANOVA\nDietary group: R² = %.3f, p = %s\nBMI: R² = %.3f, p = %s",
  Diet_stat$r2, fmt_p(Diet_stat$p),
  bmi_stat$r2,  fmt_p(bmi_stat$p)
)

# compute sensible annotation coords for PERMANOVA label (top-left)
xpos <- min(meta_beta$PCoA1, na.rm = TRUE) + 0.02 * diff(range(meta_beta$PCoA1, na.rm = TRUE))
ypos <- max(meta_beta$PCoA2, na.rm = TRUE) + 0.04 * diff(range(meta_beta$PCoA2, na.rm = TRUE))

p_beta_Diet_permanova <- ggplot(meta_beta, aes(PCoA1, PCoA2, fill = Diet)) +
  geom_point(shape = 21, colour = "white", stroke = 0.5, alpha = 0.7, size = 3) +
  scale_fill_manual(
    name = "Dietary group",
    values = grpcol_diet,
    labels = c(
      "omnivore" = "Omnivore",
      "vegetarian" = "Vegetarian",
      "vegan" = "Vegan"
    )
  )+
  labs(
    x = paste0("PCoA1 (", round(100 * beta_genus$values$Relative_eig[1], 1), "%)"),
    y = paste0("PCoA2 (", round(100 * beta_genus$values$Relative_eig[2], 1), "%)")
  ) +
  theme_classic(base_size = 12, base_family = "sans") +
  theme(legend.position = "right") +
  annotate(
    "text",
    x = xpos, y = ypos + 0.1,
    label = perma_lbl,
    hjust = 0, vjust = 1,
    size = 3.5, family = "sans"
  )

print(p_beta_Diet_permanova)

ggsave(file.path(fig_dir, "p_beta_Diet_permanova.png"), p_beta_Diet_permanova, width = 5, height = 4,  dpi = 600)
ggsave(file.path(fig_dir, "p_beta_Diet_permanova.svg"), p_beta_Diet_permanova, width = 5, height = 4 )



# PC1 (NIG1)

# extract R2 and p for Nutr_PC1 and BMI, from  PERMANOVA result  
adon_df <- as.data.frame(adonis_PC1)


bmi_stat  <- get_adonis_stat(adon_df, "BMI", fallback_r2 = 0.02533, fallback_p = 0.0123)

# label with both NIG2 and BMI
perma_lbl <- sprintf("BMI: R² = %.3f, p = %s",
  bmi_stat$r2,  fmt_p(bmi_stat$p))

# compute sensible annotation coords for PERMANOVA label (top-left)
xpos <- min(meta_beta$PCoA1, na.rm = TRUE) + 0.02 * diff(range(meta_beta$PCoA1, na.rm = TRUE))
ypos <- max(meta_beta$PCoA2, na.rm = TRUE) + 0.04 * diff(range(meta_beta$PCoA2, na.rm = TRUE))

p_beta_NIG1_permanova <- ggplot(meta_beta, aes(PCoA1, PCoA2, fill = Nutr_PC1)) +
  geom_point(shape = 21, colour = "black", stroke = 0.5, alpha = 0.7, size = 3) +
  scale_fill_gradient2(
    low = "#67a9cf", mid = "white", high = "#ef8a62",
    midpoint = 0, name = "NIG1"
  ) +
  labs(
    x = paste0("PCoA1 (", round(100 * beta_genus$values$Relative_eig[1], 1), "%)"),
    y = paste0("PCoA2 (", round(100 * beta_genus$values$Relative_eig[2], 1), "%)")
  ) +
  theme_classic(base_size = 14, base_family = "sans") +
  theme(legend.position = "right") +
  annotate(
    "text",
    x = xpos, y = ypos,
    label = perma_lbl,
    hjust = 0, vjust = 1,
    size = 4, family = "sans"
  )

print(p_beta_NIG1_permanova)

# ggsave(file.path(fig_dir, "p_beta_NIG1_permanova.png"), p_beta_NIG1_permanova, width = 5, height = 5,  dpi = 300)
# ggsave(file.path(fig_dir, "p_beta_NIG1_permanova.svg"), p_beta_NIG1_permanova, width = 5, height = 5 )



### Fig 2a ------------------

# PC2 (NIG2)

# extract R2 and p for Nutr_PC2 and BMI, from  PERMANOVA result  
adon_df <- as.data.frame(adonis_PC2)

nig2_stat <- get_adonis_stat(adon_df, "Nutr_PC2", fallback_r2 = 0.03576, fallback_p = 0.0016)
bmi_stat  <- get_adonis_stat(adon_df, "BMI",      fallback_r2 = 0.02286, fallback_p = 0.0172)


# label with both NIG2 and BMI
perma_lbl <- sprintf(
  "PERMANOVA\nNIG2: R² = %.3f, p = %s\nBMI: R² = %.3f, p = %s",
  nig2_stat$r2, fmt_p(nig2_stat$p),
  bmi_stat$r2,  fmt_p(bmi_stat$p)
)

# compute sensible annotation coords for PERMANOVA label (top-left)
xpos <- min(meta_beta$PCoA1, na.rm = TRUE) + 0.02 * diff(range(meta_beta$PCoA1, na.rm = TRUE))
ypos <- max(meta_beta$PCoA2, na.rm = TRUE) + 0.04 * diff(range(meta_beta$PCoA2, na.rm = TRUE))

p_beta_NIG2_permanova <- ggplot(meta_beta, aes(PCoA1, PCoA2, fill = Nutr_PC2)) +
  geom_point(shape = 21, colour = "black", stroke = 0.5, alpha = 0.7, size = 3) +
  scale_fill_gradient2(
    low = "#99d594", mid = "white", high = "#fc8d59",
    midpoint = 0,
    breaks = c(-4, -2, 0, 2, 4),
    name = "NIG2"
  ) +
  # scale_x_continuous(breaks = c(-4, -2, 0, 2, 4)) +
  labs(
    x = paste0("PCoA1 (", round(100 * beta_genus$values$Relative_eig[1], 1), "%)"),
    y = paste0("PCoA2 (", round(100 * beta_genus$values$Relative_eig[2], 1), "%)")
  ) +
  theme_classic(base_size = 14, base_family = "sans") +
  theme(legend.position = "right") +
  annotate(
    "text",
    x = xpos, y = ypos,
    label = perma_lbl,
    hjust = 0, vjust = 1,
    size = 4, family = "sans"
  )

print(p_beta_NIG2_permanova)

ggsave(file.path(fig_dir, "p_beta_NIG2_permanova.png"), p_beta_NIG2_permanova, width = 5, height = 5,  dpi = 300)
ggsave(file.path(fig_dir, "p_beta_NIG2_permanova.svg"), p_beta_NIG2_permanova, width = 5, height = 5 )



## On each Aixs --------- 

## PCoA 1 
PCoA1_mod <- lm(PCoA1 ~ Female + Age_year +  BMI + Nutr_PC2, data = meta_beta)
par(mfrow = c(2,2))
plot(PCoA1_mod)

summary(PCoA1_mod)
# Coefficients:
#   Estimate Std. Error t value Pr(>|t|)    
# (Intercept) -0.185868   0.114516  -1.623 0.107754    
# Female1      0.044760   0.028038   1.596 0.113579    
# Age_year    -0.001812   0.001407  -1.288 0.200884    
# BMI          0.009528   0.004789   1.989 0.049422 *  
#   Nutr_PC2     0.027892   0.007928   3.518 0.000658 ***
#   ---
#   Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
# 
# Residual standard error: 0.1309 on 99 degrees of freedom
# Multiple R-squared:  0.1657,	Adjusted R-squared:  0.132 
# F-statistic: 4.916 on 4 and 99 DF,  p-value: 0.001172


## PCoA 2
PCoA2_mod <- lm(PCoA2 ~ Female + Age_year +  BMI + Nutr_PC2, data = meta_beta)
plot(PCoA2_mod)

summary(PCoA2_mod)
# Coefficients:
#   Estimate Std. Error t value Pr(>|t|)
# (Intercept)  0.0148976  0.0945557   0.158    0.875
# Female1     -0.0228063  0.0231506  -0.985    0.327
# Age_year    -0.0017732  0.0011617  -1.526    0.130
# BMI          0.0023483  0.0039547   0.594    0.554
# Nutr_PC2    -0.0002184  0.0065462  -0.033    0.973
# 
# Residual standard error: 0.1081 on 99 degrees of freedom
# Multiple R-squared:  0.0344,	Adjusted R-squared:  -0.004617 
# F-statistic: 0.8817 on 4 and 99 DF,  p-value: 0.4779


## PCoA 1 Visulization 

### Fig 2b ----------


library(broom)

## PCoA1

# model
fit_full <- lm(PCoA1 ~ Nutr_PC2 + Female + Age_year + BMI, data = meta_beta)
tidy(fit_full)

# reduced models for partial R2
fit_red_nutr <- lm(PCoA1 ~ Female + Age_year + BMI, data = meta_beta)
fit_red_bmi  <- lm(PCoA1 ~ Nutr_PC2 + Female + Age_year, data = meta_beta)


# coefficients and p-values
td <- tidy(fit_full)

coef_nutr <- td[td$term == "Nutr_PC2", ]
coef_bmi  <- td[td$term == "BMI", ]

beta_nutr <- coef_nutr$estimate
p_nutr    <- coef_nutr$p.value

beta_bmi <- coef_bmi$estimate
p_bmi    <- coef_bmi$p.value

#  partial R2
rss_full <- deviance(fit_full)

rss_red_nutr <- deviance(fit_red_nutr)
partial_r2_nutr <- (rss_red_nutr - rss_full) / rss_red_nutr

rss_red_bmi <- deviance(fit_red_bmi)
partial_r2_bmi <- (rss_red_bmi - rss_full) / rss_red_bmi


# format label
anno_label <- paste0(
  "NIG2: β = ", formatC(beta_nutr, digits = 3, format = "f"),
  ", partial R² = ", formatC(partial_r2_nutr, digits = 3, format = "f"),
  ", p = ", fmt_p(p_nutr), "\n",
  "BMI: β = ", formatC(beta_bmi, digits = 3, format = "f"),
  ", partial R² = ", formatC(partial_r2_bmi, digits = 3, format = "f"),
  ", p = ", fmt_p(p_bmi)
)

# plot
xpos <- min(meta_beta$PCoA1, na.rm = TRUE) + 0.02 * diff(range(meta_beta$PCoA1, na.rm = TRUE))
ypos <- max(meta_beta$PCoA2, na.rm = TRUE) + 0.14 * diff(range(meta_beta$PCoA2, na.rm = TRUE))

p_PCoA1_NIG2 <- ggplot(meta_beta, aes(x = Nutr_PC2, y = PCoA1, fill = Nutr_PC2)) +
  geom_point(shape = 21, colour = "black", stroke = 0.5, size = 3, alpha = 0.7) +
  geom_smooth(aes(group = 1), method = "lm", se = TRUE, colour = "black", linewidth = 0.8) +
  scale_fill_gradient2(
    low = "#99d594",
    mid = "white",
    high = "#fc8d59",
    midpoint = 0,
    breaks = c(-4, -2, 0, 2, 4),
    name = "NIG2"
  ) +
  scale_x_continuous(breaks = c(-4, -2, 0, 2, 4)) +
  labs(
    x = "NIG2",
    y = "PCoA1 (Microbiome Bray–Curtis)"
  ) +
  theme_classic(base_size = 14, base_family = "sans") +
  theme(legend.position = "right") +
  annotate(
    "text",
    x = min(meta_beta$Nutr_PC2, na.rm = TRUE) * 0.95,
    y = max(meta_beta$PCoA1, na.rm = TRUE) * 1.35,
    label = anno_label,
    hjust = 0,
    vjust = 1,
    size = 4
  )

p_PCoA1_NIG2

ggsave(file.path(fig_dir, "p_PCoA1_NIG2.png"), p_PCoA1_NIG2, width = 6, height = 6,  dpi = 300)
ggsave(file.path(fig_dir, "p_PCoA1_NIG2.svg"), p_PCoA1_NIG2, width = 6, height = 6 )



# 5. Biplot ------------
metadata_reps_pca <- readRDS(file.path(data_tmp_dir, "metadata_reps_pca.rds"))
VVO  <- readRDS(file.path(data_dir, "input/VVO.rds"))

# Bray-Curtis distance
VVO_genus_bray_dist <- phyloseq::distance(VVO_genus, method = "bray")

# PCoA
beta_genus <- ordinate(VVO_genus, method = "PCoA", distance = VVO_genus_bray_dist)

# sample coordinates
pcoa_scores <- as.data.frame(beta_genus$vectors[, 1:2]) %>%
  rownames_to_column("sample_id") %>%
  rename(PCoA1 = Axis.1, PCoA2 = Axis.2)

head(pcoa_scores)

gen_abund <- readRDS(file.path(data_dir, "input/gen_abund.rds"))
str(gen_abund)

genus_abund <- gen_abund %>% 
  rownames_to_column("sample_id")
  
# merge with PCoA scores
df_cor <- pcoa_scores %>%
  left_join(genus_abund, by = "sample_id")

# long format
cor_res <- df_cor %>%
  pivot_longer(
    cols = -c(sample_id, PCoA1, PCoA2),
    names_to = "genus",
    values_to = "abundance"
  ) %>%
  group_by(genus) %>%
  summarise(
    rho_PCoA1 = cor(abundance, PCoA1, method = "spearman", use = "pairwise.complete.obs"),
    p_PCoA1 = cor.test(abundance, PCoA1, method = "spearman")$p.value,
    rho_PCoA2 = cor(abundance, PCoA2, method = "spearman", use = "pairwise.complete.obs"),
    p_PCoA2 = cor.test(abundance, PCoA2, method = "spearman")$p.value,
    .groups = "drop"
  ) %>%
  mutate(
    q_PCoA1 = p.adjust(p_PCoA1, method = "BH"),
    q_PCoA2 = p.adjust(p_PCoA2, method = "BH")
  )

head(cor_res) 
  
cor_res %>%
  arrange(desc(abs(rho_PCoA1))) %>%
  select(genus, rho_PCoA1, p_PCoA1, q_PCoA1) %>%
  head(20)  
  
cor_res %>%
  arrange(desc(abs(rho_PCoA2))) %>%
  select(genus, rho_PCoA2, p_PCoA2, q_PCoA2) %>%
  head(20)  
  

## envfit ----------------
library(vegan)

# PCoA sample coordinates
site_scores <- pcoa_scores %>%
  column_to_rownames("sample_id") %>%
  select(PCoA1, PCoA2)

# genus abundance matrix
genus_mat <- genus_abund %>%
  column_to_rownames("sample_id")

genus_mat <- genus_mat[rownames(site_scores), ]

# fit taxa vectors
fit_taxa <- envfit(site_scores, genus_mat, permutations = 999)

fit_taxa
  

taxa_vec <- as.data.frame(scores(fit_taxa, display = "vectors")) %>%
  rownames_to_column("genus") %>%
  rename(
    PCoA1_vec = PCoA1,
    PCoA2_vec = PCoA2
  )

taxa_p <- as.data.frame(fit_taxa$vectors$pvals) %>%
  rownames_to_column("genus") %>%
  rename(p_value = `fit_taxa$vectors$pvals`)

taxa_r2 <- as.data.frame(fit_taxa$vectors$r) %>%
  rownames_to_column("genus") %>%
  # rename(r2 = `fit_taxa$vectors$r`)
  rename(envfit_r2 = `fit_taxa$vectors$r`)

taxa_envfit <- taxa_vec %>%
  left_join(taxa_p, by = "genus") %>%
  left_join(taxa_r2, by = "genus") %>%
  mutate(q_value = p.adjust(p_value, method = "BH")) %>% 
  arrange(q_value, desc(envfit_r2))

head(taxa_envfit)
  
taxa_envfit_sig <- taxa_envfit %>%
  filter(q_value < 0.1) %>%
  arrange(desc(envfit_r2)) 
# 89

taxa_plot <- taxa_envfit %>%
  filter(q_value < 0.1) %>%
  arrange(desc(envfit_r2)) %>%
  slice_head(n = 10)



# vis

arrow_mult <- 0.5

taxa_plot2 <- taxa_plot %>%
  mutate(PCoA1_arrow = PCoA1_vec*arrow_mult,
    PCoA2_arrow = PCoA2_vec*arrow_mult)

## previously got
# label with both NIG2 and BMI
perma_lbl <- sprintf(
  "PERMANOVA\nNIG2: R² = %.3f, p = %s\nBMI: R² = %.3f, p = %s",
  nig2_stat$r2, fmt_p(nig2_stat$p),
  bmi_stat$r2,  fmt_p(bmi_stat$p)
)

# compute sensible annotation coords for PERMANOVA label (top-left)
xpos <- min(meta_beta$PCoA1, na.rm = TRUE) + 0.02 * diff(range(meta_beta$PCoA1, na.rm = TRUE))
ypos <- max(meta_beta$PCoA2, na.rm = TRUE) + 0.04 * diff(range(meta_beta$PCoA2, na.rm = TRUE))



p_beta_NIG2_biplot <- ggplot(meta_beta, aes(PCoA1, PCoA2, fill = Nutr_PC2)) +
  geom_point(
    shape = 21,
    colour = "black",
    stroke = 0.5,
    alpha = 0.7,
    size = 3
  ) +
  
  # ---- taxa arrows
  geom_segment(
    data = taxa_plot2,
    aes(
      x = 0, y = 0,
      xend = PCoA1_arrow,
      yend = PCoA2_arrow
    ),
    inherit.aes = FALSE,
    arrow = arrow(length = unit(0.22, "cm")),
    linewidth = 0.5,
    colour = "grey25",
    alpha = 0.7
  ) +
  
  # ---- taxa labels
  geom_text_repel(
    data = taxa_plot2,
    aes(
      x = PCoA1_arrow,
      y = PCoA2_arrow,
      label = genus
    ),
    inherit.aes = FALSE,
    size = 3.5,
    family = "sans",
    colour = "black",
    box.padding = 0.35,
    point.padding = 0.25,
    nudge_x = 0.05,
    nudge_y = ifelse(taxa_plot2$PCoA2_arrow < 0, -0.05, -0.05),
    segment.color = "grey50",
    segment.size = 0.15,
    max.overlaps = Inf
  ) +
  
  scale_fill_gradient2(
    low = "#99d594",
    mid = "white",
    high = "#fc8d59",
    midpoint = 0,
    breaks = c(-4, -2, 0, 2, 4),
    name = "NIG2"
  ) +
  scale_x_continuous(breaks = c(-0.4, -0.2, 0, 0.2)) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.05)))+
  labs(
    x = paste0("PCoA1 (", round(100 * beta_genus$values$Relative_eig[1], 1), "%)"),
    y = paste0("PCoA2 (", round(100 * beta_genus$values$Relative_eig[2], 1), "%)")
  ) +
  
  theme_classic(base_size = 14, base_family = "sans") +
  theme(
    legend.position = "right"
  ) +
  
  annotate(
    "text",
    x = xpos - 0.05, y = ypos + 0.10,
    label = perma_lbl,
    hjust = 0, vjust = 1,
    size = 4,
    family = "sans"
  )

print(p_beta_NIG2_biplot)

ggsave(file.path(fig_dir, "p_beta_NIG2_biplot.png"), p_beta_NIG2_biplot, width = 6, height = 6,  dpi = 300)
ggsave(file.path(fig_dir, "p_beta_NIG2_biplot.svg"), p_beta_NIG2_biplot, width = 6, height = 6 )

