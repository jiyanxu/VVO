# VVO/scripts/03_microbiome.R
## 2026.10.17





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

grpcol_diet <- c("omnivore" = "#a6611a",
                 "vegetarian" = "#80cdc1",
                 "vegan" = "#01665e")

fmt_p <- function(p) {
  if (is.na(p)) return(NA_character_)
  if (p < 0.001) formatC(p, format = "e", digits = 3)
  else formatC(p, format = "f", digits = 3)
}
## end----



# 2. Load data ------------
metadata <- readRDS(file.path(data_dir, "raw/metadata_update.rds"))
legend <- readRDS(file.path(data_dir, "raw/legend_update.rds"))
NIG_data <- readRDS("data_git/tmp_supp_all/NIG_data.rds")
NIG_food_dens <- NIG_data$food_dens

microbiome_count_data <- readRDS("data_git/tmp/microbiome_count_data.rds")

# 3. Alpha diversity --------------------

# 3.1 Calculate genus-level alpha diversity
genus_rarefied <- microbiome_count_data$genus$rarefied

alpha_genus <- tibble(
  sample_id = rownames(genus_rarefied),
  Shannon = vegan::diversity(genus_rarefied, index = "shannon"),
  Simpson = vegan::diversity(genus_rarefied, index = "simpson"),
  Richness = vegan::specnumber(genus_rarefied)
)

summary(alpha_genus[, -1])

nig_scores <- NIG_food_dens$scores %>% select(sample_id, NIG1, NIG2)

meta_alpha <- alpha_genus %>%
  left_join(metadata %>% rownames_to_column("sample_id"), by = "sample_id") %>%
  left_join(nig_scores, by = "sample_id")

stopifnot(nrow(meta_alpha) == 104)

model_vars <- c("Female", "Age_year", "BMI", "dr1tkcal", "NIG1", "NIG2", "Diet")
colSums(is.na(meta_alpha[, model_vars]))

meta_alpha_mod <- meta_alpha %>%
  column_to_rownames("sample_id") %>%
  mutate(Diet = factor(stringr::str_to_title(as.character(Diet)),
                       levels = c("Vegan", "Vegetarian", "Omnivore"), ordered = FALSE))

stopifnot(!anyNA(meta_alpha_mod[, model_vars]))


# 3.2 Multivariable linear models 

Shannon_mod <- lm(Shannon ~ Female + Age_year + BMI + dr1tkcal + NIG1 + NIG2 + Diet, data = meta_alpha_mod)
Simpson_mod <- lm(Simpson ~ Female + Age_year + BMI + dr1tkcal + NIG1 + NIG2 + Diet, data = meta_alpha_mod)
Richness_mod <- lm(Richness ~ Female + Age_year + BMI + dr1tkcal + NIG1 + NIG2 + Diet, data = meta_alpha_mod)

alpha_models <- list(Shannon = Shannon_mod, Simpson = Simpson_mod, Richness = Richness_mod)

summary(Shannon_mod)
summary(Simpson_mod)
summary(Richness_mod)

# Diagnostics
par(mfrow = c(2, 2))
plot(Shannon_mod)
plot(Simpson_mod)
plot(Richness_mod)
par(mfrow = c(1, 1))


# 3.3 Extract coefficients and FDR correction 

alpha_results <- purrr::imap_dfr(alpha_models, function(fit, metric) {
  broom::tidy(fit) %>% mutate(metric = metric, .before = 1)
})

alpha_nig_all <- alpha_results %>%
  filter(term %in% c("NIG1", "NIG2")) %>%
  mutate(p_adj = p.adjust(p.value, method = "BH"))

alpha_nig_all


# 3.4 Partial R2 and delta R2 

get_nig2_r2 <- function(full_model, term = "NIG2") {
  reduced_formula <- update(formula(full_model), paste(". ~ . -", term))
  reduced_model <- lm(reduced_formula, data = model.frame(full_model))
  
  r2_full <- summary(full_model)$r.squared
  r2_reduced <- summary(reduced_model)$r.squared
  
  tibble(
    R2_full = r2_full,
    R2_reduced = r2_reduced,
    delta_R2 = r2_full - r2_reduced,
    partial_R2 = (deviance(reduced_model) - deviance(full_model)) /
      deviance(reduced_model))
}
# end ----

alpha_nig2_r2 <- purrr::imap_dfr(alpha_models, function(fit, metric) {
  get_nig2_r2(fit) %>% mutate(metric = metric, .before = 1)
})



# 3.5 Compare incremental R2 of NIG2 and dietary group 

alpha_r2_comparison <- purrr::imap_dfr(alpha_models, function(fit, metric) {
  nig2 <- get_nig2_r2(fit, term = "NIG2")
  diet <- get_nig2_r2(fit, term = "Diet")
  
  tibble(
    metric = metric,
    R2_full = nig2$R2_full,
    NIG2_delta_R2 = nig2$delta_R2,
    Diet_delta_R2 = diet$delta_R2,
    NIG2_partial_R2 = nig2$partial_R2,
    Diet_partial_R2 = diet$partial_R2
  )
})

alpha_r2_comparison


# 3.6 Supplementary tables

# Overall term tests, including dietary group
alpha_table_A <- purrr::imap_dfr(alpha_models, function(fit, metric) {
  as.data.frame(drop1(fit, test = "F")) %>%
    rownames_to_column("term") %>%
    filter(term != "<none>") %>%
    mutate(metric = metric, .before = 1)
})

alpha_table_A

# Verify overall dietary-group p values
alpha_table_A %>%
  filter(term == "Diet") %>%
  select(metric, term, `Pr(>F)`)

# NIG1 and NIG2 coefficients, FDR and partial R2
alpha_partial_r2 <- purrr::imap_dfr(alpha_models, function(fit, metric) {
  tibble(
    metric = metric,
    term = c("NIG1", "NIG2"),
    partial_R2 = c(get_partial_r2(fit, "NIG1"), get_partial_r2(fit, "NIG2"))
  )
})

alpha_table_B <- alpha_nig_all %>%
  left_join(alpha_partial_r2, by = c("metric", "term"))

alpha_table_B

write.csv(alpha_table_A, file.path(table_dir, "alpha_table_A.csv"), row.names = FALSE)
write.csv(alpha_table_B, file.path(table_dir, "alpha_table_B.csv"), row.names = FALSE)


##  Alpha-diversity figures --------------------

make_alpha_plot <- function(fit, outcome, y_label, meta_alpha_mod, alpha_nig_all) {
  
  td <- broom::tidy(fit)
  beta_nig2 <- td$estimate[td$term == "NIG2"]
  
  p_adj_nig2 <- alpha_nig_all %>%
    filter(metric == outcome, term == "NIG2") %>%
    pull(p_adj)
  
  # Overall dietary-group p value (partial F-test)
  p_diet <- drop1(fit, test = "F")["Diet", "Pr(>F)"]
  
  partial_r2 <- get_partial_r2(fit, "NIG2")
  
  # Adjusted predictions
  pred_df <- data.frame(
    NIG2 = seq(min(meta_alpha_mod$NIG2), max(meta_alpha_mod$NIG2), length.out = 200),
    Female = meta_alpha_mod$Female[1],
    Age_year = mean(meta_alpha_mod$Age_year),
    BMI = mean(meta_alpha_mod$BMI),
    dr1tkcal = mean(meta_alpha_mod$dr1tkcal),
    NIG1 = mean(meta_alpha_mod$NIG1),
    Diet = factor("Vegan", levels = levels(meta_alpha_mod$Diet))
  )
  
  pred <- predict(fit, newdata = pred_df, interval = "confidence")
  pred_df <- bind_cols(pred_df, as.data.frame(pred))
  
  # Statistical annotation
  label <- paste0(
    "NIG2: β = ", formatC(beta_nig2, digits = 3, format = "f"),
    ", partial R² = ", formatC(partial_r2, digits = 3, format = "f"),
    "\nFDR-adjusted p = ", fmt_p(p_adj_nig2),
    "\nDietary group (overall): p = ", fmt_p(p_diet)
  )
  
  x_range <- range(meta_alpha_mod$NIG2)
  y_range <- range(meta_alpha_mod[[outcome]])
  
  xpos <- min(x_range) + 0.03 * diff(x_range)
  ypos <- max(y_range) + 0.33 * diff(y_range)
  
  ggplot(meta_alpha_mod, aes(x = NIG2, y = .data[[outcome]], fill = NIG2)) +
    geom_point(shape = 21, colour = "black", stroke = 0.45, size = 3, alpha = 0.75) +
    geom_ribbon(
      data = pred_df, aes(x = NIG2, ymin = lwr, ymax = upr),
      inherit.aes = FALSE, fill = "grey70", alpha = 0.35
    ) +
    geom_line(
      data = pred_df, aes(x = NIG2, y = fit),
      inherit.aes = FALSE, colour = "black", linewidth = 0.8
    ) +
    scale_fill_gradient2(
      low = "#99d594", mid = "white", high = "#fc8d59",
      midpoint = 0, breaks = scales::breaks_width(2), name = "NIG2"
    ) +
    scale_x_continuous(
      breaks = scales::breaks_width(2),
      expand = expansion(mult = c(0.03, 0.03))
    ) +
    scale_y_continuous(
      breaks = scales::breaks_pretty(n = 5),
      expand = expansion(mult = c(0.03, 0.03))
    ) +
    labs(x = "NIG2", y = y_label) +
    theme_classic(base_size = 14, base_family = "sans") +
    theme(legend.position = "right") +
    annotate(
      "text", x = xpos, y = ypos, label = label,
      hjust = 0, vjust = 1, size = 3.7, family = "sans"
    )
}
## end----

# 4.1 Shannon diversity 
p_alpha_shannon <- make_alpha_plot(Shannon_mod, "Shannon", "Shannon diversity", meta_alpha_mod, alpha_nig_all)
p_alpha_shannon

# 4.2 Simpson diversity
p_alpha_simpson <- make_alpha_plot(Simpson_mod, "Simpson", "Simpson diversity", meta_alpha_mod, alpha_nig_all)
p_alpha_simpson

# 4.3 Observed genus richness
p_alpha_richness <- make_alpha_plot(Richness_mod, "Richness", "Observed genus richness", meta_alpha_mod, alpha_nig_all)
p_alpha_richness

# 4.4 Export figures 
alpha_plots <- list(
  p_alpha_shannon = p_alpha_shannon,
  p_alpha_simpson = p_alpha_simpson,
  p_alpha_richness = p_alpha_richness)

for (nm in names(alpha_plots)) {
  ggsave(file.path(fig_dir, paste0(nm, ".png")), alpha_plots[[nm]],
         width = 5, height = 5, dpi = 300)
  ggsave(file.path(fig_dir, paste0(nm, ".svg")), alpha_plots[[nm]],
         width = 5, height = 5)}


# 6. Internal robustness checks 

alpha_hc3 <- purrr::imap_dfr(
  alpha_models,
  function(fit, metric) {
    
    ct <- lmtest::coeftest(fit,vcov. = sandwich::vcovHC(fit, type = "HC3"))
    
    tibble(
      metric = metric,
      term = rownames(ct),
      estimate = ct[, 1],
      robust_se = ct[, 2],
      statistic = ct[, 3],
      p_value = ct[, 4] ) %>%
      filter(term %in% c("NIG1", "NIG2")) }
) %>%
  mutate(p_adj = p.adjust(p_value, method = "BH"))

alpha_hc3

alpha_influence <- purrr::imap_dfr(
  alpha_models,
  function(fit, metric) {
    tibble(
      metric = metric,
      sample_id = rownames(model.frame(fit)),
      cooks_d = cooks.distance(fit)
    )
  }
)

alpha_influence_flag <- alpha_influence %>%
  filter(cooks_d > 4 / nrow(meta_alpha_mod)) %>%
  arrange(metric, desc(cooks_d))

alpha_influence_flag



### *OTU level 
otu_rarefied <- microbiome_count_data$otu$rarefied

alpha_otu <- tibble(
  sample_id = rownames(otu_rarefied),
  Shannon = vegan::diversity(otu_rarefied, index = "shannon"),
  Simpson = vegan::diversity(otu_rarefied, index = "simpson"),
  Richness = vegan::specnumber(otu_rarefied)
)

# 4. Beta diversity -------------

# 4.1 Prepare data
nig_scores <- NIG_food_dens$scores %>%
  select(sample_id, NIG1, NIG2)

meta_beta <- metadata %>%
  rownames_to_column("sample_id") %>%
  left_join(nig_scores, by = "sample_id") %>%
  filter(sample_id %in% rownames(microbiome_count_data$genus$rarefied))

model_vars <- c("Female", "Age_year", "BMI", "dr1tkcal", "NIG1", "NIG2", "Diet")

stopifnot(all(model_vars %in% colnames(meta_beta)))

meta_beta <- meta_beta %>%
  filter(if_all(all_of(model_vars), ~ !is.na(.x)))

sample_ids <- meta_beta$sample_id

genus_rarefied <- microbiome_count_data$genus$rarefied[sample_ids, , drop = FALSE]
genus_unrarefied <- microbiome_count_data$genus$unrarefied[sample_ids, , drop = FALSE]
otu_rarefied <- microbiome_count_data$otu$rarefied[sample_ids, , drop = FALSE]

meta_beta <- meta_beta %>%
  column_to_rownames("sample_id")

stopifnot(
  identical(rownames(genus_rarefied), rownames(meta_beta)),
  identical(rownames(genus_unrarefied), rownames(meta_beta)),
  identical(rownames(otu_rarefied), rownames(meta_beta))
)

nrow(meta_beta)
# 104

# 4.2 Distance matrices

# Bray-Curtis：genus rarefied
dist_genus_bray <- vegan::vegdist(genus_rarefied,  method = "bray")

# Jaccard：genus rarefied，presence/absence
dist_genus_jaccard <- vegan::vegdist(genus_rarefied,method = "jaccard", binary = TRUE)

# Aitchison：genus unrarefied
clr_transform <- function(x, pseudocount = 1) {
  x <- as.matrix(x) + pseudocount
  log_x <- log(x)
  sweep(log_x, 1, rowMeans(log_x), FUN = "-")
}
# end ----


genus_clr <- clr_transform(genus_unrarefied,  pseudocount = 1)

dist_genus_aitchison <- stats::dist(genus_clr,  method = "euclidean")


# OTU-level Bray
dist_otu_bray <- vegan::vegdist(otu_rarefied,  method = "bray")


beta_dist <- list(
  genus_bray = dist_genus_bray,
  genus_aitchison = dist_genus_aitchison,
  genus_jaccard = dist_genus_jaccard,
  otu_bray = dist_otu_bray)

# 4.3 PERMANOVA
run_permanova <- function(dist_obj, metadata, seed = 123) {
  set.seed(seed)
  
  vegan::adonis2(
    dist_obj ~ Female + Age_year + BMI + dr1tkcal + NIG1 + NIG2 + Diet,
    data = metadata,
    permutations = 9999,
    by = "margin")
}
# end ----

permanova_results <- lapply(beta_dist,  run_permanova,  metadata = meta_beta)


permanova_results$genus_bray
permanova_results$genus_aitchison
permanova_results$genus_jaccard
permanova_results$otu_bray

tidy_permanova <- function(x, metric) {
  as.data.frame(x) %>%
    rownames_to_column("term") %>%
    filter(term %in% c(
      "Female", "Age_year", "BMI", "dr1tkcal",
      "NIG1", "NIG2", "Diet"
    )) %>%
    transmute(
      metric = metric,
      term = term,
      Df = Df,
      R2 = R2,
      F = .data$F,
      p = .data[["Pr(>F)"]]  )
}
# end ----

permanova_table <- purrr::imap_dfr(permanova_results, tidy_permanova)

permanova_table
write.csv(permanova_table, file.path(table_dir, "permanova_table.csv") )



permanova_table %>%
  filter(term %in% c("dr1tkcal", "NIG1", "NIG2", "Diet"))

permanova_key <- permanova_table %>%
  filter(term %in% c("NIG1", "NIG2", "Diet")) %>%
  select(metric, term, R2, F, p)

permanova_key



# *4.4 Aitchison pseudocount sensitivity
calc_aitchison <- function(x, pseudocount) {
  x <- as.matrix(x) + pseudocount
  log_x <- log(x)
  clr_x <- sweep(log_x, 1, rowMeans(log_x), FUN = "-")
  stats::dist(clr_x, method = "euclidean")
}
# end -------

pseudocounts <- c(1, 0.5, 0.1)

aitchison_sensitivity <- purrr::map_dfr(
  pseudocounts,
  function(pc) {
    dist_pc <- calc_aitchison(genus_unrarefied, pc)
    adonis_pc <- run_permanova(dist_pc, meta_beta)
    
    as.data.frame(adonis_pc) %>%
      rownames_to_column("term") %>%
      filter(term %in% c("dr1tkcal", "NIG1", "NIG2", "Diet")) %>%
      transmute(
        pseudocount = pc,
        term = term,
        R2 = R2,
        F = F,
        p = `Pr(>F)`) }
)

aitchison_sensitivity

dist_genus_robust_aitchison <- vegan::vegdist(genus_unrarefied, method = "robust.aitchison")

permanova_robust_aitchison <- run_permanova(dist_genus_robust_aitchison,meta_beta)
permanova_robust_aitchison

# check: multivariate dispersion od Diet
disp_jaccard <- vegan::betadisper(dist_genus_jaccard, group = meta_beta$Diet)

set.seed(123)
permutest(disp_jaccard, permutations = 9999)

disp_aitchison <- vegan::betadisper(dist_genus_aitchison, group = meta_beta$Diet)

set.seed(123)
permutest(disp_aitchison, permutations = 9999)




# 4.4 PERMDISP for dietary group
run_permdisp <- function(dist_obj, metadata, seed = 123) {
  disp <- vegan::betadisper(dist_obj,  group = metadata$Diet,   type = "median" )
  
  set.seed(seed)
  perm <- vegan::permutest(disp, permutations = 9999)
  
  list(dispersion = disp, permutation = perm)
}
# end ----

permdisp_results <- lapply(beta_dist, run_permdisp, metadata = meta_beta)



permdisp_results$genus_bray$permutation
permdisp_results$genus_aitchison$permutation
permdisp_results$genus_jaccard$permutation
permdisp_results$otu_bray$permutation



tidy_permdisp <- function(x, metric) {
  tab <- as.data.frame(x$permutation$tab)
  
  tibble(
    metric = metric,
    F = tab$F[1],
    p = tab$`Pr(>F)`[1]
  )
}
# end----


permdisp_table <- purrr::imap_dfr(permdisp_results, tidy_permdisp)

permdisp_table




# 4.5 Main Fig. 3a 
## --> Fig. 3a-1  -----
beta_genus_bray <- ape::pcoa(dist_genus_bray)

beta_genus_df <- as.data.frame(beta_genus_bray$vectors[, 1:2])
colnames(beta_genus_df) <- c("PCoA1", "PCoA2")

meta_beta_plot <- beta_genus_df %>%
  rownames_to_column("sample_id") %>%
  left_join(meta_beta %>% rownames_to_column("sample_id"),by = "sample_id") %>%
  column_to_rownames("sample_id")

stopifnot(identical(rownames(as.matrix(dist_genus_bray)), rownames(meta_beta_plot)))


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
## end----


adon_df <- as.data.frame(permanova_results$genus_bray)

nig2_stat <- get_adonis_stat(adon_df, "NIG2")
diet_stat <- get_adonis_stat(adon_df, "Diet")
energy_stat <- get_adonis_stat(adon_df, "dr1tkcal")

perma_lbl <- sprintf(
  "NIG2: R² = %.3f, p = %s\nDietary group: R² = %.3f, p = %s\nEnergy intake: R² = %.3f, p = %s",
  nig2_stat$r2, fmt_p(nig2_stat$p),
  diet_stat$r2, fmt_p(diet_stat$p),
  energy_stat$r2, fmt_p(energy_stat$p)
)

xpos <- min(meta_beta_plot$PCoA1, na.rm = TRUE) + 0.03 * diff(range(meta_beta_plot$PCoA1, na.rm = TRUE))
ypos <- max(meta_beta_plot$PCoA2, na.rm = TRUE) + 0.14 * diff(range(meta_beta_plot$PCoA2, na.rm = TRUE))

p_beta_NIG2_permanova <- ggplot(meta_beta_plot,  aes(x = PCoA1, y = PCoA2, fill = NIG2)) +
  geom_point(shape = 21, colour = "black",  stroke = 0.45, alpha = 0.75,  size = 3) +
  scale_fill_gradient2(low = "#99d594",  mid = "white",  high = "#fc8d59",  midpoint = 0,
                       breaks = scales::breaks_width(2),  name = "NIG2" ) +
  scale_x_continuous(breaks = scales::breaks_width(0.2), expand = expansion(mult = c(0.03, 0.03))) +
  scale_y_continuous(breaks = scales::breaks_width(0.2), expand = expansion(mult = c(0.03, 0.05))) +
  labs(x = paste0("PCoA1 (",round(100 * beta_genus_bray$values$Relative_eig[1], 1), "%)"),
       y = paste0("PCoA2 (",round(100 * beta_genus_bray$values$Relative_eig[2], 1), "%)") ) +
  theme_classic(base_size = 14, base_family = "sans") +
  theme(legend.position = "right") +
  annotate("text",x = xpos, y = ypos,label = perma_lbl,hjust = 0,vjust = 1, size = 4, family = "sans")

print(p_beta_NIG2_permanova)


ggsave(file.path(fig_dir, "p_beta_NIG2_permanova.png"),  p_beta_NIG2_permanova, 
       width = 5,  height = 5,  dpi = 300)

ggsave(file.path(fig_dir, "p_beta_NIG2_permanova.svg"), p_beta_NIG2_permanova,  
       width = 5,  height = 5)


## --> Fig. 3a-2  -----
### envfit ----------------

# 5.1 PCoA scores

beta_genus_bray <- ape::pcoa(dist_genus_bray)

pcoa_scores <- as.data.frame(beta_genus_bray$vectors[, 1:2]) %>%
  rownames_to_column("sample_id")

colnames(pcoa_scores)[2:3] <- c("PCoA1", "PCoA2")

meta_beta_plot <- pcoa_scores %>%
  left_join(meta_beta %>% rownames_to_column("sample_id"),  by = "sample_id") %>%
  column_to_rownames("sample_id")

stopifnot(identical(rownames(as.matrix(dist_genus_bray)), rownames(meta_beta_plot)))

genus_rel <- vegan::decostand(genus_rarefied,  method = "total")

stopifnot(identical(rownames(genus_rel), rownames(meta_beta_plot)))

site_scores <- meta_beta_plot %>%
  select(PCoA1, PCoA2)

set.seed(123)

fit_taxa <- vegan::envfit(site_scores,genus_rel,permutations = 9999)
fit_taxa


taxa_vec <- as.data.frame(vegan::scores(fit_taxa, display = "vectors")) %>%
  rownames_to_column("genus") %>%
  rename(PCoA1_vec = PCoA1, PCoA2_vec = PCoA2)

taxa_envfit <- taxa_vec %>%
  mutate(envfit_r2 = unname(fit_taxa$vectors$r[genus]),
         p_value = unname(fit_taxa$vectors$pvals[genus]),
         q_value = p.adjust(p_value, method = "BH")) %>%
  arrange(q_value, desc(envfit_r2))

head(taxa_envfit)


taxa_envfit_sig <- taxa_envfit %>%
  filter(q_value < 0.1) %>%
  arrange(desc(envfit_r2))

nrow(taxa_envfit_sig)


taxa_plot <- taxa_envfit_sig %>%
  slice_head(n = 10)


ordination_range <- min(diff(range(meta_beta_plot$PCoA1, na.rm = TRUE)),
  diff(range(meta_beta_plot$PCoA2, na.rm = TRUE)))

max_vector <- max(sqrt(taxa_plot$PCoA1_vec^2 + taxa_plot$PCoA2_vec^2))

arrow_mult <- 0.5 * ordination_range / max_vector

taxa_plot2 <- taxa_plot %>%
  mutate(PCoA1_arrow = PCoA1_vec * arrow_mult, PCoA2_arrow = PCoA2_vec * arrow_mult)



p_beta_NIG2_biplot <- p_beta_NIG2_permanova +
  geom_segment(
    data = taxa_plot2,
    aes(x = 0, y = 0, xend = PCoA1_arrow, yend = PCoA2_arrow ),
    inherit.aes = FALSE,
    arrow = arrow(length = unit(0.20, "cm")),
    linewidth = 0.5,
    colour = "grey25",
    alpha = 0.75) +
  ggrepel::geom_text_repel(
    data = taxa_plot2, aes(x = PCoA1_arrow, y = PCoA2_arrow,label = genus),
    inherit.aes = FALSE,
    size = 3,
    family = "sans",
    colour = "black",
    box.padding = 0.35,
    point.padding = 0.20,
    min.segment.length = 0,
    segment.color = "grey50",
    segment.size = 0.15,
    max.overlaps = Inf,
    seed = 123)

print(p_beta_NIG2_biplot)
# genera most strongly associated with the displayed PCoA configuration

ggsave(file.path(fig_dir, "p_beta_NIG2_biplot.png"),  p_beta_NIG2_biplot, 
       width = 5,  height = 5,  dpi = 300)

ggsave(file.path(fig_dir, "p_beta_NIG2_biplot.svg"), p_beta_NIG2_biplot,  
       width = 5,  height = 5)



# 6. NIG2 association with PCoA axes -------------
## --> Fig. 3b  -----


# 6.1 Linear models
PCoA1_mod <- lm(PCoA1 ~ Female + Age_year + BMI + dr1tkcal + NIG1 + NIG2 + Diet,  data = meta_beta_plot)
PCoA2_mod <- lm(PCoA2 ~ Female + Age_year + BMI + dr1tkcal + NIG1 + NIG2 + Diet,  data = meta_beta_plot)

summary(PCoA1_mod)
summary(PCoA2_mod)

library(broom)

fit_full <- PCoA1_mod
fit_red_nig2 <- lm(PCoA1 ~ Female + Age_year + BMI + dr1tkcal + NIG1 + Diet, data = meta_beta_plot)

td <- tidy(fit_full)

coef_nig2 <- td %>% filter(term == "NIG2")
beta_nig2 <- coef_nig2$estimate
p_nig2 <- coef_nig2$p.value

rss_full <- deviance(fit_full)
rss_red_nig2 <- deviance(fit_red_nig2)

partial_r2_nig2 <- (rss_red_nig2 - rss_full) / rss_red_nig2

beta_nig2
p_nig2
partial_r2_nig2


meta_beta_plot$PCoA1_partial <- residuals(fit_full) +
  beta_nig2 * meta_beta_plot$NIG2


anno_label <- paste0(
  "NIG2: β = ", formatC(beta_nig2, digits = 3, format = "f"),
  ", partial R² = ", formatC(partial_r2_nig2, digits = 3, format = "f"),
  ", \np = ", fmt_p(p_nig2))

pred_df <- tibble(
  NIG2 = seq(
    min(meta_beta_plot$NIG2, na.rm = TRUE),
    max(meta_beta_plot$NIG2, na.rm = TRUE),
    length.out = 200),
  Female = factor(
    levels(meta_beta_plot$Female)[1],
    levels = levels(meta_beta_plot$Female)),
  Age_year = mean(meta_beta_plot$Age_year, na.rm = TRUE),
  BMI = mean(meta_beta_plot$BMI, na.rm = TRUE),
  dr1tkcal = mean(meta_beta_plot$dr1tkcal, na.rm = TRUE),
  NIG1 = mean(meta_beta_plot$NIG1, na.rm = TRUE),
  Diet = factor(
    levels(meta_beta_plot$Diet)[1],
    levels = levels(meta_beta_plot$Diet),
    ordered = is.ordered(meta_beta_plot$Diet)))

pred <- predict(PCoA1_mod,  newdata = pred_df,  interval = "confidence")

pred_df <- bind_cols(pred_df,  as.data.frame(pred))


xpos <- min(meta_beta_plot$NIG2, na.rm = TRUE) +
  0.02 * diff(range(meta_beta_plot$NIG2, na.rm = TRUE))

ypos <- max(meta_beta_plot$PCoA1_partial, na.rm = TRUE) +
  0.04 * diff(range(meta_beta_plot$PCoA1_partial, na.rm = TRUE))


p_PCoA1_NIG2 <- ggplot(meta_beta_plot,aes(x = NIG2, y = PCoA1, fill = NIG2)) +
  geom_point(shape = 21,colour = "black",stroke = 0.45,size = 3,alpha = 0.75) +
  geom_ribbon(data = pred_df, aes(x = NIG2, ymin = lwr, ymax = upr),
              inherit.aes = FALSE,fill = "grey70",alpha = 0.35) +
  geom_line(data = pred_df, aes(x = NIG2, y = fit),
            inherit.aes = FALSE,colour = "black",linewidth = 0.8) +
  scale_fill_gradient2(low = "#99d594", mid = "white",high = "#fc8d59",
                       midpoint = 0,breaks = scales::breaks_width(2), name = "NIG2") +
  scale_x_continuous(breaks = scales::breaks_width(2),  expand = expansion(mult = c(0.03, 0.03))) +
  scale_y_continuous(breaks = scales::breaks_width(0.2),  expand = expansion(mult = c(0.03, 0.04))) +
  labs(x = "NIG2",y = "PCoA1 (Bray–Curtis)") +
  theme_classic(base_size = 14, base_family = "sans") +
  theme(legend.position = "right") +
  annotate("text",x = xpos, y = ypos, label = anno_label, hjust = 0, vjust = 1, size = 4, family = "sans")

p_PCoA1_NIG2

ggsave(file.path(fig_dir, "p_beta_PCoA1_NIG2.png"),  p_PCoA1_NIG2,  width = 5, height = 5, dpi = 300)
ggsave(file.path(fig_dir, "p_beta_PCoA1_NIG2.svg"),  p_PCoA1_NIG2,  width = 5, height = 5)

