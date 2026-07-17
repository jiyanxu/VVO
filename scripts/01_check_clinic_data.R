# 01_check_clinic_data.R

# Title:        check_clinic_data
# Description:  check demographic data, biomarkers
# Author:       Jiyan Xu
# Date:         2026-04-22
# Project:      VVO
# Input:        
#   - data/input/metadata.rds
#   - data/input/legend.rds
# Output: 
#   - res/fig/p_sex.svg
#   - res/fig/p_age.svg
#   - res/fig/p_bmi.svg
#   - res/fig/biomarker_dendrogram.svg
#   - data/tmp/reps_bio.rds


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
library(svglite)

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

# 2. Load data ------------

metadata <- readRDS(file.path(data_dir, "input/metadata.rds"))
str(metadata)

legend <-  readRDS(file.path(data_dir, "input/legend.rds"))
str(legend)

# 3. Demographic data overview-----------

##  Categorical var------------
### sex -------------------
female_df <- metadata %>%
  mutate(Female = factor(Female, levels = c(1, 0), labels = c("Female", "Male"))) %>% 
  count(Diet, Female) %>%
  group_by(Diet) %>%
  mutate(prop = n / sum(n),  pct = 100 * prop ) %>%
  ungroup()

female_df


tab_female <- table(metadata$Diet, metadata$Female)
tab_female

chi_tmp <- chisq.test(tab_female)

if (any(chi_tmp$expected < 5)) {
  female_test <- fisher.test(tab_female)
  female_method <- "Fisher exact"
  female_p <- female_test$p.value
} else {
  female_test <- chi_tmp
  female_method <- "Chi-square"
  female_p <- female_test$p.value
}

female_test
female_method
female_p



sex_df2 <- female_df %>%
  dplyr::mutate(Diet = factor(Diet, levels = c("omnivore", "vegetarian", "vegan")),
                Female = factor(Female, levels = c("Female", "Male")) )

p_sex <- ggplot(sex_df2, aes(x = Diet, y = prop, fill = Diet)) +
  geom_col(width = 0.65, color = "white", linewidth = 0.2, alpha = 1) +
  facet_wrap(~ Female, nrow = 2) +
  scale_fill_manual(
    values = grpcol_diet,
    breaks = c("omnivore", "vegetarian", "vegan"),
    labels = c("Omnivore", "Vegetarian", "Vegan")
  ) +
  scale_x_discrete(expand = expansion(add = c(0.5, 0.05))) +
  scale_y_continuous(
    breaks = c(0, 0.5),
    labels = c( "0",  "50"),
    limits = c(0, 0.7),
    expand = expansion(mult = c(0.01, 0.01))
  ) +
  labs(x = NULL, y = "Sex (%)", fill = "Dietary group") +
  theme_classic(base_size = 14, base_family = "sans") +
  theme(
    legend.position = "right",
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    strip.background = element_blank(),
    strip.text = element_text(face = "plain"),
    plot.margin = margin(2, 2, 4, 2)
  )

p_sex


ggsave(file.path(fig_dir, "p_sex.png"), p_sex, width = 3, height = 3,  dpi = 300)
ggsave(file.path(fig_dir, "p_sex.svg"), p_sex, width = 3, height = 3)


##  Continuous var------------
cont_vars <- c("Age_year", "BMI")

## statistical test
kw_results <- map_dfr(cont_vars, function(v) {
  f <- as.formula(paste(v, "~ Diet"))
  tt <- kruskal.test(f, data = metadata)
  
  tibble(
    variable = v,
    test = "Kruskal-Wallis",
    statistic = unname(tt$statistic),
    df = unname(tt$parameter),
    p_value = tt$p.value
  )
}) %>%
  mutate(p_adj = p.adjust(p_value, method = "BH"))

kw_results

# Pairwise post hoc comparisons if needed
pairwise_results <- map_dfr(cont_vars, function(v) {
  pw <- pairwise.wilcox.test(
    x = metadata[[v]],
    g = metadata$Diet,
    p.adjust.method = "BH",
    exact = FALSE
  )
  
  as.data.frame(as.table(pw$p.value)) %>%
    filter(!is.na(Freq)) %>%
    transmute(
      variable = v,
      group1 = Var1,
      group2 = Var2,
      p_adj = Freq
    )
})

pairwise_results

### BMI ----------------
bmi_pw <- pairwise_results %>%
  filter(variable %in% c("BMI")) %>%
  mutate(
    group1 = factor(group1, levels = c("omnivore", "vegetarian", "vegan")),
    group2 = factor(group2, levels = c("omnivore", "vegetarian", "vegan")),
    x = as.numeric(group1),
    xend = as.numeric(group2),
    label = case_when(
      p_adj < 1e-3 ~ "***",
      p_adj < 1e-2 ~ "**",
      p_adj < 1e-1 ~ "*",
      TRUE ~ "ns"
    )
  ) %>%
  filter(label != "ns")

y_pos_bmi <- metadata %>%
  summarise(
    y_max = max(BMI, na.rm = TRUE),
    y_min = min(BMI, na.rm = TRUE),
    y_rng = y_max - y_min
  )

bmi_pw_anno <- bmi_pw %>%
  cross_join(y_pos_bmi) %>%
  mutate(
    idx = row_number(),
    y = y_max + y_rng * (0.18 + 0.12 * (idx - 1)),
    y_text = y + y_rng * 0.05
  )


## simple
p_bmi <- ggplot(metadata, aes(x = Diet, y = BMI, color = Diet)) +
  geom_boxplot(
    width = 0.45,
    fill = NA,
    outlier.shape = NA,
    linewidth = 0.8
  ) +
  scale_color_manual(
    values = grpcol_diet,
    labels = c(omnivore = "Omnivore", vegetarian = "Vegetarian",
      vegan = "Vegan"
    )
  ) + 
  scale_y_continuous(
    limits = c(17, 31), 
    breaks = c(18, 30),
    expand = expansion(mult = c(0.02, 0.02))
  ) +
  labs(x = NULL, y = "BMI", color = "Dietary group") +
  theme_classic(base_size = 14, base_family = "sans") +
  theme(
    axis.title.x = element_blank(),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    legend.position = "none"
  )

p_bmi

ggsave(file.path(fig_dir, "p_bmi.png"), p_bmi, width = 1.5, height = 1.5, dpi = 300)
ggsave(file.path(fig_dir, "p_bmi.svg"), p_bmi, width = 1.5, height = 1.5)



### Age  -------------------
age_df <- metadata %>%
  dplyr::select(Diet, Age_year) %>%
  mutate(Diet = factor(Diet, levels = c("omnivore", "vegetarian", "vegan")) )

p_age <- ggplot(age_df, aes(x = Diet, y = Age_year, color = Diet)) +
  geom_boxplot( width = 0.45, fill = NA,outlier.shape = NA, linewidth = 0.8 ) +
  scale_color_manual( values = grpcol_diet,
    labels = c(omnivore = "Omnivore", vegetarian = "Vegetarian",vegan = "Vegan" ) ) +
  scale_y_continuous(breaks = c(20, 40),limits = c(18, 42), expand = expansion(mult = c(0, 0.02))  )+
  labs(x = NULL, y = "Age (years)", color = "Dietary group") +
  theme_classic(base_size = 14, base_family = "sans") +
  theme(axis.title.x = element_blank(),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    legend.position = "none")

p_age


ggsave(file.path(fig_dir, "p_age.png"), p_age, width = 1.5, height = 1.5, dpi = 300)
ggsave(file.path(fig_dir, "p_age.svg"), p_age, width = 1.5, height = 1.5)




# 4. Biomarker data----------------------

metadata <- readRDS(file.path(data_dir, "input/metadata.rds"))
str(metadata)

legend <-  readRDS(file.path(data_dir, "input/legend.rds"))
str(legend)




metadata_bio <- metadata %>% 
  select(starts_with("lab")) 

biomarker_annotation <- legend %>% 
  filter(type == "biomarker")



biomarker_modules <- list(
  
  ## 1. Hematology – red blood cells
  hematology_RBC = c(
    "lab_ery",
    "lab_hemoglobin",
    "lab_hematocrit",
    "lab_MCV",
    "lab_MCH",
    "lab_MCHC",
    "lab_RDW"
  ),
  
  ## 2. Hematology – platelets
  hematology_platelet = c(
    "lab_thromb"
  ),
  
  ## 3. Immune cells – white blood cells
  immune_cells = c(
    "lab_leuko",
    "lab_neutroa",
    "lab_lympha",
    "lab_monoa",
    "lab_eosia",
    "lab_basoa"
  ),
  
  ## 4. Glucose metabolism
  glucose_metabolism = c(
    "lab_HBA1Cper"
  ),
  
  ## 5. Vitamin B12 / folate / one-carbon metabolism
  one_carbon_metabolism = c(
    "lab_VITB12",
    "lab_HT2",
    "lab_hcy",
    "lab_mma",
    "lab_cB12",
    "lab_FA"
  ),
  
  ## 6. Water-soluble vitamins
  vitamins_water_soluble = c(
    "lab_VITB1",
    "lab_VITB2",
    "lab_VITB6",
    "lab_niacin"
  ),
  
  ## 7. Fat-soluble vitamins
  vitamins_fat_soluble = c(
    "lab_VITA",
    "lab_VITE",
    "lab_VITK1",
    "lab_VITK2MK4",
    "lab_VITK2MK7",
    "lab_VITD"
  ),
  
  ## 8. Lipid metabolism
  lipid_metabolism = c(
    "lab_hdlchol",
    "lab_ldlchol",
    "lab_TAG"
  ),
  
  ## 9. Iron metabolism
  iron_metabolism = c(
    "lab_iron",
    "lab_FERI",
    "lab_transf",
    "lab_transfsat"
  ),
  
  ## 10. Kidney function / nitrogen metabolism
  kidney_function = c(
    "lab_krea",
    "lab_BUN",
    "lab_ua",
    "lab_CYSC"
  ),
  
  ## 11. Inflammation
  inflammation = c(
    "lab_scrp"
  ),
  
  ## 12. Proteins / nutritional status
  protein_status = c(
    "lab_ALB"
  ),
  
  ## 13. Endocrine / thyroid-related hormones
  endocrine = c(
    "lab_parath",
    "lab_tsh",
    "lab_FT3",
    "lab_FT4"
  ),
  
  ## 14. Trace elements
  trace_elements = c(
    "lab_Selen"
  ),
  
  ## 15. Liver function
  liver_function = c(
    "lab_GOT",
    "lab_GPT"
  )
)

# 15 modules
sapply(biomarker_modules, length)


all_vars_in_modules <- unlist(biomarker_modules)

setdiff(colnames(metadata_bio), all_vars_in_modules)
# should be character(0)

setdiff(all_vars_in_modules, colnames(metadata_bio))
# should be character(0)

any(duplicated(all_vars_in_modules))
# should be FALSE


module_check <- purrr::map_dfr(names(biomarker_modules), function(m) {
  
  vars <- biomarker_modules[[m]]
  vars_exist <- intersect(vars, colnames(metadata_bio))
  
  df_sub <- metadata_bio[, vars_exist, drop = FALSE]
  df_sub <- df_sub[, sapply(df_sub, is.numeric), drop = FALSE]
  
  sds <- sapply(df_sub, sd, na.rm = TRUE)
  n_non_na <- sapply(df_sub, function(x) sum(!is.na(x)))
  
  tibble::tibble(
    module = m,
    n_vars_defined = length(vars),
    n_vars_exist = length(vars_exist),
    n_numeric = ncol(df_sub),
    n_after_sd_filter = sum(is.finite(sds) & sds > 0),
    min_non_na = ifelse(length(n_non_na) == 0, NA_integer_, min(n_non_na)),
    missing_vars = paste(setdiff(vars, colnames(metadata_bio)), collapse = ", ")
  )
})

print(module_check, n = Inf)

module_check %>% 
  filter(n_vars_defined < 3)
# 6

metadata_bio %>%
  select(lab_GOT, lab_GPT) %>%
  cor(use = "pairwise.complete.obs", method = "spearman")

#          lab_GOT   lab_GPT
# lab_GOT 1.0000000 0.7279677
# lab_GPT 0.7279677 1.0000000




format_module_name <- function(x) {
  x <- gsub("_", " ", x)
  tools::toTitleCase(x)
}
# end------

plot_biomarker_dendrogram <- function(df, vars,
                                      method_cor = "spearman",
                                      method_hclust = "average",
                                      h_cut = 0.3,
                                      module_name = NULL) {
  
  vars_exist <- intersect(vars, colnames(df))
  
  if (length(vars_exist) < 3) {
    message("Skip module ", module_name, " (<3 biomarkers)")
    return(NULL)
  }
  
  df_sub <- df[, vars_exist, drop = FALSE]
  
  # keep numeric only
  df_sub <- df_sub[, sapply(df_sub, is.numeric), drop = FALSE]
  
  if (ncol(df_sub) < 3) {
    message("Skip module ", module_name, " after numeric filtering (<3 biomarkers)")
    return(NULL)
  }
  
  # remove zero-variance biomarkers
  sds <- sapply(df_sub, sd, na.rm = TRUE)
  df_sub <- df_sub[, is.finite(sds) & sds > 0, drop = FALSE]
  
  if (ncol(df_sub) < 3) {
    message("Skip module ", module_name, " after variance filtering (<3 biomarkers)")
    return(NULL)
  }
  
  cor_mat <- suppressWarnings(
    cor(
      df_sub,
      use = "pairwise.complete.obs",
      method = method_cor
    )
  )
  
  keep <- colnames(cor_mat)[colSums(is.finite(cor_mat)) == ncol(cor_mat)]
  cor_mat <- cor_mat[keep, keep, drop = FALSE]
  
  if (ncol(cor_mat) < 3) {
    message("Skip module ", module_name, " after correlation filtering (<3 biomarkers)")
    return(NULL)
  }
  
  diag(cor_mat) <- 1
  
  dist_mat <- as.dist(1 - abs(cor_mat))
  
  if (any(!is.finite(dist_mat))) {
    message("Skip module ", module_name, ": non-finite distance matrix")
    return(NULL)
  }
  
  hc <- hclust(dist_mat, method = method_hclust)
  label_map <- biomarker_annotation |>
    dplyr::select(col_name, label)
  
  new_labels <- label_map$label[
    match(hc$labels, label_map$col_name)
  ]
  
  hc$labels <- ifelse(
    is.na(new_labels),
    hc$labels,
    new_labels
  )
  
  plot(hc,
    yaxt = "n",
    ylab = expression("|" * rho * "|"),
    main = "",
    xlab = "",
    sub = "",
    cex.lab = 1.1,
    cex =1.2)
  
  ticks <- axTicks(2)
  
  rho <- 1 - ticks
  
  keep <- rho <= 1
  
  axis(side = 2,
    at = ticks[keep],
    labels =  formatC(rho[keep],  digits = 2, format = "f"),
    las = 1,
    cex.axis = 1.1)
  
  abline(h = h_cut, col = "red", lty = 2, lwd = 1)
  
  return(hc)
}

# end------


png(file.path(fig_dir, "biomarker_dendrogram.png"),
  width = 9,
  height = 9,
  units = "in",
  res = 300)

par( mfrow = c(3,3),
     mar = c(3.5, 5.2, 2.2, 1),
     mgp = c(3.6, 1.0, 0.5))


for (m in names(biomarker_modules)) {
  
  message("Processing module: ", m)
  
  hc <- plot_biomarker_dendrogram(
    df = metadata_bio,
    vars = biomarker_modules[[m]],
    h_cut = 0.3,
    module_name = m)
  
  if (!is.null(hc)) {
    
    title(main = format_module_name(m),
      cex.main = 1.4)
    
    hc_list[[m]] <- hc
  }
}

dev.off()



library(svglite)

svglite::svglite(file.path(fig_dir, "biomarker_dendrogram.svg"), width = 9, height = 9)
 
par( mfrow = c(3,3),
     mar = c(3.5, 5.2, 2.2, 1),
     mgp = c(3.6, 1.0, 0.5))


hc_list <- list()

for (m in names(biomarker_modules)) {
  
  message("Processing module: ", m)
  
  hc <- plot_biomarker_dendrogram(
    df = metadata_bio,
    vars = biomarker_modules[[m]],
    h_cut = 0.3,
    module_name = m
  )

  if (!is.null(hc)) {
    
    title(
      main = format_module_name(m),
      cex.main = 1.4
    )
    
    hc_list[[m]] <- hc
  }
}

dev.off()


## save

# keep the reps 
biomarker_modules_keep <- list(
  
  ## 1. Hematology – red blood cells
  hematology_RBC = c(
    # "lab_ery",        # highly correlated with Hb/Hct cluster; less functional than Hb
    "lab_hemoglobin",   # oxygen-carrying capacity / functional RBC marker
    # "lab_hematocrit", # mathematically and biologically close to RBC mass / Hb
    "lab_MCV",          # RBC size
    # "lab_MCH",        # highly correlated with MCV; MCV is more direct for cell size
    "lab_MCHC",         # hemoglobin concentration within RBCs
    "lab_RDW"           # RBC size variability
  ),
  
  ## 2. Hematology – platelets
  hematology_platelet = c(
    "lab_thromb"
  ),
  
  ## 3. Immune cells – white blood cells
  immune_cells = c(
    "lab_leuko",        # total leukocyte count; representative for leuko/neutrophil cluster
    # "lab_neutroa",    # clustered with total leukocytes
    "lab_lympha",
    "lab_monoa",
    "lab_eosia",
    "lab_basoa"
  ),
  
  ## 4. Glucose metabolism
  glucose_metabolism = c(
    "lab_HBA1Cper"
  ),
  
  ## 5. Vitamin B12 / folate / one-carbon metabolism
  one_carbon_metabolism = c(
    "lab_VITB12",       # direct circulating vitamin B12 marker
    # "lab_HT2",        # highly related to cB12 / B12 status cluster
    "lab_hcy",          # functional one-carbon metabolism marker
    "lab_mma",          # functional B12 deficiency marker
    # "cB12",           # composite marker; avoid redundancy with direct/functional markers
    "lab_FA"            # folate
  ),
  
  ## 6. Water-soluble vitamins
  vitamins_water_soluble = c(
    "lab_VITB1",
    "lab_VITB2",
    "lab_VITB6",
    "lab_niacin"
  ),
  
  ## 7. Fat-soluble vitamins
  vitamins_fat_soluble = c(
    "lab_VITA",
    "lab_VITE",
    "lab_VITK1",
    "lab_VITK2MK4",
    "lab_VITK2MK7",
    "lab_VITD"
  ),
  
  ## 8. Lipid metabolism
  lipid_metabolism = c(
    "lab_hdlchol",
    "lab_ldlchol",
    "lab_TAG"
  ),
  
  ## 9. Iron metabolism
  iron_metabolism = c(
    "lab_iron",
    "lab_FERI",
    "lab_transf"
    # "lab_transfsat"   # clustered with serum iron; keep serum iron as simpler direct marker
  ),
  
  ## 10. Kidney function / nitrogen metabolism
  kidney_function = c(
    "lab_krea",
    "lab_BUN",
    "lab_ua",
    "lab_CYSC"          # cystatin C; complementary kidney function marker
  ),
  
  ## 11. Inflammation
  inflammation = c(
    "lab_scrp"
  ),
  
  ## 12. Proteins / nutritional status
  protein_status = c(
    "lab_ALB"
  ),
  
  ## 13. Endocrine / thyroid-related hormones
  endocrine = c(
    "lab_parath",
    "lab_tsh",
    "lab_FT3",
    "lab_FT4"
  ),
  
  ## 14. Trace elements
  trace_elements = c(
    "lab_Selen"
  ),
  
  ## 15. Liver function
  liver_function = c(
    # "lab_GOT",        # AST/GOT; less liver-specific
    "lab_GPT"           # ALT/GPT; more liver-specific hepatocellular marker
  )
)

reps_bio <- unique(unlist(biomarker_modules_keep))
sapply(biomarker_modules_keep, length)
length(reps_bio )
reps_bio   

saveRDS(reps_bio, file = file.path(data_tmp_dir, "reps_bio.rds"))

