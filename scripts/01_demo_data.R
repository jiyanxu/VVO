# VVO-2/revision_scripts/r1_01_demo_data.R
# 2026.11.06


# Input:        
#   - data_git/raw/metadata_update.rds
#   - data_git/raw/legend_update.rds

# 0. Setup --------------------
rm(list = ls())
options(stringsAsFactors = FALSE)

library(tidyverse)

# 1. Paths and parameters --------------------
data_dir <- "data_git"
fig_dir <- "revision_res/fig"
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

diet_levels <- c("Vegan", "Vegetarian", "Omnivore")
grpcol_diet <- c(Vegan = "#01665e", Vegetarian = "#80cdc1", Omnivore = "#a6611a")

# 2. Load data --------------------
metadata <- readRDS(file.path(data_dir, "raw/metadata_update.rds")) %>%
  mutate(Diet = factor(str_to_title(as.character(Diet)), levels = diet_levels),
         Sex = factor(Female, levels = c(1, 0), labels = c("Female", "Male")))

stopifnot(!anyNA(metadata$Diet))

# 3. Demographic data overview --------------------

# 3.1 Sex distribution --------------------
sex_summary <- metadata %>%
  count(Diet, Sex, .drop = FALSE) %>%
  group_by(Diet) %>%
  mutate(prop = n / sum(n), pct = 100 * prop) %>%
  ungroup()

sex_summary

sex_tab <- table(metadata$Diet, metadata$Sex)
chi_tmp <- suppressWarnings(chisq.test(sex_tab))

if (any(chi_tmp$expected < 5)) {
  female_test <- fisher.test(sex_tab)
  female_method <- "Fisher exact"
} else {
  female_test <- chi_tmp
  female_method <- "Chi-square"
}

female_method
female_test

# 3.2 Continuous variables --------------------
cont_vars <- c("Age_year", "Diet_dur_y", "BMI")

kw_results <- map_dfr(cont_vars, function(v) {
  tt <- kruskal.test(reformulate("Diet", response = v), data = metadata)
  tibble(variable = v, test = "Kruskal-Wallis",
         statistic = unname(tt$statistic), df = unname(tt$parameter),
         p_value = tt$p.value)
}) %>%
  mutate(p_adj = p.adjust(p_value, method = "BH"))

kw_results

pairwise_results <- map_dfr(cont_vars, function(v) {
  pw <- pairwise.wilcox.test(metadata[[v]], metadata$Diet,
                             p.adjust.method = "BH", exact = FALSE)
  as.data.frame(as.table(pw$p.value)) %>%
    filter(!is.na(Freq)) %>%
    transmute(variable = v, group1 = Var1, group2 = Var2, p_adj = Freq)
})

pairwise_results


# 4. Plot settings --------------------

theme_demo <- theme_classic(base_size = 14, base_family = "sans") +
  theme(
    axis.title.x = element_blank(),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    legend.position = "none"
  )

save_plot <- function(plot, name, width, height) {
  for (ext in c("png", "svg")) {
    ggsave(file.path(fig_dir, paste0(name, ".", ext)),
           plot = plot, width = width, height = height, dpi = 300)
  }
}


# 4.1 Sex --------------------
p_sex <- ggplot(sex_summary, aes(x = Diet, y = prop, fill = Diet)) +
  geom_col(width = 0.65, color = "white", linewidth = 0.2) +
  facet_wrap(~ Sex, nrow = 2) +
  scale_fill_manual(values = grpcol_diet) +
  scale_x_discrete(expand = expansion(add = c(0.5, 0.05))) +
  scale_y_continuous(
    breaks = c(0, 0.5),
    labels = c("0", "50"),
    limits = c(0, 0.7),
    expand = expansion(mult = c(0.01, 0.01))
  ) +
  labs(x = NULL, y = "Sex (%)", fill = "Dietary group") +
  theme_demo +
  theme(
    legend.position = "right",
    strip.background = element_blank(),
    strip.text = element_text(face = "plain"),
    plot.margin = margin(2, 2, 4, 2)
  )

p_sex
save_plot(p_sex, "p_sex", width = 3, height = 3)


# 4.2 Age and BMI --------------------
plot_demo_box <- function(variable, y_label) {
  ggplot(metadata, aes(x = Diet, y = .data[[variable]], color = Diet)) +
    geom_point(
      position = position_jitter(width = 0.12, height = 0, seed = 10010),
      shape = 1, size = 1.5, stroke = 0.6, alpha = 0.7
    ) +
    geom_boxplot(
      width = 0.45, fill = NA, outlier.shape = NA, linewidth = 0.7
    ) +
    scale_color_manual(values = grpcol_diet) +
    scale_y_continuous(
      breaks = scales::breaks_pretty(n = 4),
      expand = expansion(mult = c(0.05, 0.05))
    ) +
    labs(x = NULL, y = y_label) +
    theme_demo
}

p_bmi <- plot_demo_box("BMI", "BMI")
p_age <- plot_demo_box("Age_year", "Age (years)")

p_bmi
p_age

save_plot(p_bmi, "p_bmi", width = 1.5, height = 1.5)
save_plot(p_age, "p_age", width = 1.5, height = 1.5)


# 5. Data QC --------------------
demographic_qc <- metadata %>%
  group_by(Diet) %>%
  summarise(
    n = n(),
    n_age = sum(!is.na(Age_year)),
    age_min = min(Age_year, na.rm = TRUE),
    age_max = max(Age_year, na.rm = TRUE),
    n_bmi = sum(!is.na(BMI)),
    bmi_min = min(BMI, na.rm = TRUE),
    bmi_max = max(BMI, na.rm = TRUE),
    .groups = "drop"
  )

demographic_qc
