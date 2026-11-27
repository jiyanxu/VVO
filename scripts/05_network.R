# VVO/scripts/05_network.R
# 2026.10.29

# 0. Setup -----------
# Clean environment
rm(list = ls())

# Set global options
# Global options
options(stringsAsFactors = FALSE)

# Load libraries
library(tidyverse)
library(ggplot2)
library(igraph)
library(tidygraph)
library(ggraph)
library(SPRING)
library(huge)
library(glasso)
library(pulsar)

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

source(file.path(scripts_dir,"network_functions.R"))



# 2. Load data ------------
metadata <- readRDS(file.path(data_dir, "raw/metadata_update.rds"))

NIG_data <- readRDS("data_git/tmp_supp_all/NIG_data.rds")
NIG_food_dens <- NIG_data$food_dens

microbiome_count_data <- readRDS("data_git/tmp/microbiome_count_data.rds")
genus_rarefied <-  microbiome_count_data$genus$rarefied

str(NIG_food_dens)
names(NIG_food_dens)

nig_scores <- NIG_food_dens$scores %>%
  dplyr::select(sample_id,NIG1, NIG2)


## pre filtering 
prev_min <- 0.10
mean_min <- 1e-4

genus_rel <- genus_rarefied / rowSums(genus_rarefied)

genus_filter <- tibble(
  genus = colnames(genus_rarefied),
  prevalence = colMeans(genus_rarefied > 0),
  mean_abund = colMeans(genus_rel)) %>%
  filter(prevalence >= prev_min,mean_abund >= mean_min)

nrow(genus_filter)


network_genera <- genus_filter$genus

## genus abundance table after filtering 
gen_network <- genus_rarefied[  ,  network_genera,  drop = FALSE]

dim(gen_network)



## Prepare metadata 
nig_scores <- NIG_food_dens$scores %>%
  dplyr::select(sample_id,NIG1,NIG2)

network_meta <- metadata %>%
  rownames_to_column("sample_id") %>%
  left_join(nig_scores,  by = "sample_id")

stopifnot(nrow(network_meta) == 104,
          !anyNA(network_meta$NIG1),
          !anyNA(network_meta$NIG2))

setequal(network_meta$sample_id,rownames(gen_network))
# TRUE

network_meta <- network_meta %>%
  slice(match(rownames(gen_network),  sample_id))

identical(network_meta$sample_id, rownames(gen_network))


# Prepare adjustment covariates
network_meta <- network_meta %>%
  mutate(Diet = factor(Diet,  levels = c("omnivore","vegetarian", "vegan"))) %>%
  mutate(
    NIG1_scaled = as.numeric(scale(NIG1)),
    energy_scaled = as.numeric(scale(dr1tkcal)),
    age_scaled = as.numeric(scale(Age_year)),
    BMI_scaled = as.numeric(scale(BMI)),
    sex_female = if_else(Female == "1", 1, 0),
    diet_vegetarian = if_else(Diet == "vegetarian", 1,  0),
    diet_vegan = if_else(Diet == "vegan", 1,  0))
# ref: ominivore

# the metadata df we will use
covar_df <- network_meta %>%
  dplyr::select(sample_id,  NIG1_scaled,energy_scaled,diet_vegetarian,diet_vegan,age_scaled,BMI_scaled, sex_female) %>%
  column_to_rownames("sample_id")

names(covar_df) 

identical(rownames(covar_df ), rownames(gen_network))

anyNA(covar_df )

summary(covar_df )

# Define NIG2 grouping
median_nig2 <- median(network_meta$NIG2)
median_nig2


network_meta <- network_meta %>%
  mutate(group_median = if_else(NIG2 >= median_nig2, "high",  "low"))

table(network_meta$group_median)

network_meta <- network_meta %>%
  mutate(group_mean = if_else(NIG2 >= 0,"high","low"))

table(network_meta$group_mean)


table(Median = network_meta$group_median,  Mean = network_meta$group_mean)

table(network_meta$group_median,network_meta$Diet)

prop.table(table(network_meta$group_median, network_meta$Diet), margin = 1)

table(network_meta$group_mean,network_meta$Diet)

make_split_data <- function(genus_data, meta_data, grouping_data, group_var) {
  
  group_vec <- grouping_data[[group_var]]
  names(group_vec) <- grouping_data$sample_id
  
  id_high <- names(group_vec)[group_vec == "high"]
  id_low  <- names(group_vec)[group_vec == "low"]
  
  list(high = list(genus = genus_data[id_high, , drop = FALSE], meta  = meta_data[id_high, , drop = FALSE]),
       low = list(genus = genus_data[id_low, , drop = FALSE],meta  = meta_data[id_low, , drop = FALSE]))
}
## end ----

network_split <- list()

network_split$median <- make_split_data(
  genus_data = gen_network,   meta_data =  covar_df,
  grouping_data = network_meta,  group_var = "group_median")


network_split$mean <- make_split_data(
  genus_data = gen_network,  meta_data = covar_df,
  grouping_data = network_meta,  group_var = "group_mean")


#  Check split datasets 
dim(network_split$median$high$genus)
dim(network_split$median$low$genus)

dim(network_split$mean$high$genus)
dim(network_split$mean$low$genus)

stopifnot(
  nrow(network_split$median$high$genus) == 52,
  nrow(network_split$median$low$genus) == 52,
  nrow(network_split$mean$high$genus) == 44,
  nrow(network_split$mean$low$genus) == 60,
  
  identical(rownames(network_split$median$high$genus),  rownames(network_split$median$high$meta)),
  identical(rownames(network_split$median$low$genus),  rownames(network_split$median$low$meta)),
  identical(rownames(network_split$mean$high$genus), rownames(network_split$mean$high$meta)),
  identical(rownames(network_split$mean$low$genus), rownames(network_split$mean$low$meta)))

# Check that all covariates retain variation within each subset
apply(network_split$median$high$meta, 2, sd)
apply(network_split$median$low$meta, 2, sd)

apply(network_split$mean$high$meta, 2, sd)
apply(network_split$mean$low$meta, 2, sd)


# 3. Lambda selection ------------------------
X_all <- prepare_network_matrix(
  genus_data = gen_network,  
  metadata = covar_df)

dim(X_all)
# expected: 104 x 115

stopifnot(nrow(X_all) == 104, !anyNA(X_all))

# Make sure pulsar_mod has access to pulsar internal functions
environment(pulsar_mod) <- asNamespace("pulsar")



## Test run
tp0 <- proc.time()

stars_test <- select_lambda_stars(
  X = X_all,
  lambda.min.ratio = 0.05,
  nlambda = 30,
  rep.num = 5,
  subsample.ratio = 0.8,
  thresh = 0.05,
  seed = 10010,
  ncores = 1,
  edge_cutoff = 0,
  edge_mode ="all")

tp1 <- proc.time()
tp1 - tp0


stars_test$lambda
stars_test$opt.index
stars_test$stars_summary[stars_test$opt.index]



## Formal run
tp0 <- proc.time()

stars_all <- select_lambda_stars(
  X = X_all,
  lambda.min.ratio = 0.05,
  nlambda = 30,
  rep.num = 50,
  subsample.ratio = 0.8,
  thresh = 0.05,
  seed = 10010,
  ncores = 1,
  edge_cutoff = 0,
  edge_mode ="all")

tp1 <- proc.time()
tp1 - tp0
# user  system elapsed 
# 502.869   3.063 503.166 

stars_all$lambda
stars_all$opt.index
stars_all$stars_summary[stars_all$opt.index]


lambda_all <- stars_all$lambda
lambda_all

saveRDS(stars_all, file.path(data_tmp_dir, "network_stars_all.rds"))

stars_all <- readRDS(file.path(data_tmp_dir, "network_stars_all.rds"))

stars_all_df <- tibble(lambda = stars_all$lambdaseq,
                   index = seq_along(stars_all$lambdaseq),
                   instability = stars_all$stars_summary) %>%
  mutate(selected = index == stars_all$opt.index,
         below_threshold = instability <= 0.05)

p_stars_all <- ggplot(stars_all_df, aes(x = lambda, y = instability)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2.2) +
  geom_hline(yintercept = 0.05, linetype = "dashed") +
  geom_vline(xintercept = stars_all$lambda, linetype = "dashed") +
  scale_x_reverse() +
  theme_classic(base_size = 14, base_family = "sans") +
  labs(x = expression(lambda),  y = "Instability",  title = NULL)

p_stars_all

ggsave(file.path(fig_dir, "p_stars_all.png"), p_stars_all, width = 4, height = 4,  dpi = 300,  bg = "white")
ggsave(file.path(fig_dir, "p_stars_all.svg"), p_stars_all, width = 4, height = 4)




# 4. Median-split network fit------------------

network_fit <- list()

#  sensitivity: topology including negative edges
network_fit$all$median$high <- run_network(
  genus_data = network_split$median$high$genus,
  metadata = network_split$median$high$meta,
  lambda = stars_all$lambda,
  edge_mode = "all",
  edge_cutoff = 0,
  n_subsamples = 50,
  subsample_ratio = 0.8,
  seed = 10010)

network_fit$all$median$low <- run_network(
  genus_data = network_split$median$low$genus,
  metadata = network_split$median$low$meta,
  lambda = stars_all$lambda,
  edge_mode = "all",
  edge_cutoff = 0,
  n_subsamples = 50,
  subsample_ratio = 0.8,
  seed = 10010)

saveRDS(network_fit, file.path(data_tmp_dir, "network_fit.rds"))

network_fit <- readRDS(file.path(data_tmp_dir, "network_fit.rds"))


# 5. Topology---------------

## 5.1 --- Characterize all-edge median-split networks----

network_char <- list()
network_char$all <- list()
network_char$all$median <- list()


network_char$all$median$high <- network_characterization_microbe(network_fit$all$median$high)

network_char$all$median$low <- network_characterization_microbe(network_fit$all$median$low)

topology_all <- bind_rows(
  high = network_char$all$median$high$topology_summary,
  low = network_char$all$median$low$topology_summary,
  .id = "group")

topology_all

## Observed high-NIG2 minus low-NIG2 differences
topology_metrics <- c(
  "n_edges",
  "n_positive_edges",
  "n_negative_edges",
  "density",
  "modularity_abs"
)

observed_delta <- topology_all %>%
  select(group, all_of(topology_metrics)) %>%
  tidyr::pivot_longer(cols = -group,names_to = "metric",values_to = "value") %>%
  tidyr::pivot_wider(names_from = group,values_from = value) %>%
  mutate(observed = high - low) %>%
  select(metric, high, low, observed)

observed_delta


## 5.2 --- Validate lightweight topology function----

topology_once_high <- network_topology_once(
  genus_data = network_split$median$high$genus,
  metadata = network_split$median$high$meta,
  lambda = stars_all$lambda,
  edge_cutoff = 0,
  edge_mode = "all",
  seed = 10010)

topology_once_low <- network_topology_once(
  genus_data = network_split$median$low$genus,
  metadata = network_split$median$low$meta,
  lambda = stars_all$lambda,
  edge_cutoff = 0,
  edge_mode = "all",
  seed = 10010)

topology_once_high
topology_once_low

topology_qc_vars <- c("n_nodes","n_edges","n_positive_edges", "n_negative_edges",
  "mean_degree","density","modularity_abs", "modularity_unweighted","lcc_size",
  "n_components", "total_abs_weight", "mean_abs_weight")

all.equal(
  topology_once_high %>% select(all_of(topology_qc_vars)),
  network_char$all$median$high$topology_summary %>%
    select(all_of(topology_qc_vars)),
  tolerance = 1e-12)

all.equal(
  topology_once_low %>% select(all_of(topology_qc_vars)),
  network_char$all$median$low$topology_summary %>%
    select(all_of(topology_qc_vars)),
  tolerance = 1e-12)


## 5.3 --- Test random-split null----

## function sanity check
null_test <- run_random_split_null(
  genus_data = gen_network,
  metadata = covar_df,
  lambda = stars_all$lambda,
  n_iter = 10,
  group_size = 52,
  edge_cutoff = 0,
  edge_mode = "all",
  seed = 10010,
  ncores = 1)

null_test
dim(null_test)

summary(null_test$delta_edges)
summary(null_test$delta_positive_edges)
summary(null_test$delta_negative_edges)
summary(null_test$delta_density)
summary(null_test$delta_modularity_abs)


## reproducibility check
null_test_1core <- run_random_split_null(
  genus_data = gen_network,
  metadata = covar_df,
  lambda = stars_all$lambda,
  n_iter = 20,
  group_size = 52,
  edge_cutoff = 0,
  edge_mode = "all",
  seed = 10010,
  ncores = 1)

null_test_4core <- run_random_split_null(
  genus_data = gen_network,
  metadata = covar_df,
  lambda = stars_all$lambda,
  n_iter = 20,
  group_size = 52,
  edge_cutoff = 0,
  edge_mode = "all",
  seed = 10010,
  ncores = 4)

all.equal(null_test_1core, null_test_4core, check.attributes = FALSE)


## 5.4 --- Formal random-split null --------

parallel::detectCores()
# 16

## formal null distribution, multi-core
tp0 <- proc.time()

null_all <- run_random_split_null(
  genus_data = gen_network,
  metadata = covar_df,
  lambda = stars_all$lambda,
  n_iter = 1000,
  group_size = 52,
  edge_cutoff = 0,
  edge_mode = "all",
  seed = 10010,
  ncores = 15)

tp1 <- proc.time()
tp1 - tp0

saveRDS(null_all, file.path(data_tmp_dir,"network_null_median_all_1000.rds"))

null_all <- readRDS(file.path(data_tmp_dir,"network_null_median_all_1000.rds"))
dim(null_all)


summary(null_all$delta_edges)
summary(null_all$delta_positive_edges)
summary(null_all$delta_negative_edges)
summary(null_all$delta_density)
summary(null_all$delta_modularity_abs)

colSums(is.na(null_all))

null_summary <- c(mean_delta_edges = mean(null_all$delta_edges,  na.rm = TRUE ),
  median_delta_edges = median(null_all$delta_edges, na.rm = TRUE),
  mean_delta_positive_edges = mean(null_all$delta_positive_edges, na.rm = TRUE),
  median_delta_positive_edges = median(null_all$delta_positive_edges, na.rm = TRUE),
  mean_delta_negative_edges = mean(null_all$delta_negative_edges, na.rm = TRUE),
  median_delta_negative_edges = median(null_all$delta_negative_edges, na.rm = TRUE),
  mean_delta_density = mean(null_all$delta_density, na.rm = TRUE),
  median_delta_density = median(null_all$delta_density, na.rm = TRUE),
  mean_delta_modularity_abs = mean(null_all$delta_modularity_abs, na.rm = TRUE),
  median_delta_modularity_abs = median(null_all$delta_modularity_abs, na.rm = TRUE))

null_summary

null_all%>%
  summarise(
    edge_null_mean = mean(delta_edges, na.rm = TRUE),
    edge_null_sd = sd(delta_edges, na.rm = TRUE),
    density_null_mean = mean(delta_density, na.rm = TRUE),
    density_null_sd = sd(delta_density, na.rm = TRUE),
    modularity_null_mean = mean(delta_modularity, na.rm = TRUE),
    modularity_null_sd = sd(delta_modularity, na.rm = TRUE)
  )

## 5.5 --- Empirical p-values --------
observed_delta <- tibble(
  metric = c("n_edges", "n_positive_edges", "n_negative_edges", "density","modularity_abs"),
  observed = c(
    topology_once_high$n_edges - topology_once_low$n_edges,
    topology_once_high$n_positive_edges - topology_once_low$n_positive_edges,
    topology_once_high$n_negative_edges - topology_once_low$n_negative_edges,
    topology_once_high$density - topology_once_low$density,
    topology_once_high$modularity_abs - topology_once_low$modularity_abs))

observed_delta

empirical_p_two_sided <- function(null_values, observed) {
  null_values <- null_values[is.finite(null_values)]
  
  (1 + sum(abs(null_values) >= abs(observed))) /
    (length(null_values) + 1)
}
## end ----

null_variable_map <- c(
  n_edges = "delta_edges",
  n_positive_edges = "delta_positive_edges",
  n_negative_edges = "delta_negative_edges",
  density = "delta_density",
  modularity_abs = "delta_modularity_abs"
)

empirical_p <- observed_delta %>%
  mutate(null_variable = unname(null_variable_map[metric]),
    p_empirical = mapply(function(null_var, obs) {
        empirical_p_two_sided(null_all[[null_var]], obs)
      },
      null_variable, observed),
    analysis_role = if_else(
      metric %in% c("n_edges", "density", "modularity_abs"),
      "topology", "edge-sign characterization"))

empirical_p

empirical_p_topology <- empirical_p %>%
  filter(analysis_role == "topology")

empirical_p_topology

## SFig.: topology, Random-split null distributions ----------
fig_c_null <- null_all %>%
  select(delta_edges,  delta_modularity_abs) %>%
  pivot_longer(cols = everything(), names_to = "metric", values_to = "null_delta") %>%
  mutate(metric = recode(metric, delta_edges = "n_edges", delta_modularity_abs = "modularity_abs"),
    panel = factor(metric, levels = c("n_edges", "modularity_abs"), labels = c("Edge count", "Modularity")))

fig_c_obs <- empirical_p %>%
  filter( metric %in% c("n_edges", "modularity_abs")) %>%
  mutate(label = case_when(
    metric == "n_edges" ~ paste0("Observed = ", sprintf("%.0f", observed),
                                 "\nEmpirical p = ", sprintf("%.3f", p_empirical)),
    metric == "modularity_abs" ~ paste0("Observed = ", sprintf("%.4f", observed),
                                        "\nEmpirical p = ", sprintf("%.3f", p_empirical))),
    panel = factor(metric,levels = c("n_edges", "modularity_abs"),
                           labels = c("Edge count", "Modularity"))) 

fig_c <- ggplot(fig_c_null, aes(x = null_delta)) +
  geom_histogram(bins = 30, fill = "grey75",color = "white",  linewidth = 0.25) +
  geom_vline(xintercept = 0,linetype = "dotted",linewidth = 0.5,color = "grey35") +
  geom_vline(data = fig_c_obs, aes(xintercept = observed),
    color = "#0072B2", linewidth = 0.9, inherit.aes = FALSE ) +
  geom_text(data = fig_c_obs,  aes(x = Inf, y = Inf, label = label),
    hjust = 1.08, vjust = 1, size = 3.5, inherit.aes = FALSE) +
  facet_wrap( ~ panel,  scales = "free_x",  nrow = 1) +
  scale_y_continuous( expand = expansion(mult = c(0, 0.25))) +
  labs( x = "Difference between two subgroup networks",
        y = "Number of random splits" ) +
  theme_classic(base_size = 14, base_family = "sans") +
  theme(strip.background = element_blank(),
    strip.text = element_text(face = "bold", size = 12),
    axis.title = element_text(size = 12),
    axis.text = element_text(size = 10),
    panel.spacing = unit(1, "lines"))

fig_c

## incl: pos + neg , supp
ggsave(file.path(fig_dir, "p_network_topology.png"),  fig_c,  width = 6,  height = 4,  dpi = 300)
ggsave(file.path(fig_dir, "p_network_topology.svg"),  fig_c,  width = 6,  height = 4)




# 6. Edge rewiring numbers （lambda_all）-----------

## 6.1 --- Signed-aware random-split rewiring null ----

source(file.path(scripts_dir, "network_functions.R"))

### Signed-aware edge stability -----

# High-NIG2 subgroup
edge_stability_high_signed <- network_edge_stability(
  genus_data = network_split$median$high$genus,
  metadata = network_split$median$high$meta,
  lambda = stars_all$lambda,
  n_subsamples = 50,
  subsample_ratio = 0.8,
  edge_cutoff = 0,
  edge_mode = "all",
  seed = 10010)

# Low-NIG2 subgroup
edge_stability_low_signed <- network_edge_stability(
  genus_data = network_split$median$low$genus,
  metadata = network_split$median$low$meta,
  lambda = stars_all$lambda,
  n_subsamples = 50,
  subsample_ratio = 0.8,
  edge_cutoff = 0,
  edge_mode = "all",
  seed = 10010)

# Check parameters
edge_stability_high_signed$parameters
edge_stability_low_signed$parameters

# Check edge selection frequencies
summary(edge_stability_high_signed$stability$positive_stability)
summary(edge_stability_low_signed$stability$positive_stability)

summary(edge_stability_high_signed$stability$negative_stability)
summary(edge_stability_low_signed$stability$negative_stability)

summary(edge_stability_high_signed$stability$all_stability)
summary(edge_stability_low_signed$stability$all_stability)

saveRDS(edge_stability_high_signed, file.path(data_tmp_dir, "network_edge_stability_high_signed.rds"))
saveRDS(edge_stability_low_signed, file.path(data_tmp_dir, "network_edge_stability_low_signed.rds"))

edge_stability_high_signed <- readRDS(file.path(data_tmp_dir, "network_edge_stability_high_signed.rds"))
edge_stability_low_signed <- readRDS(file.path(data_tmp_dir, "network_edge_stability_low_signed.rds"))


## QC
stopifnot(
  isTRUE(all.equal(edge_stability_high_signed$parameters$lambda, stars_all$lambda)),
  isTRUE(all.equal(edge_stability_low_signed$parameters$lambda, stars_all$lambda)),
  edge_stability_high_signed$parameters$edge_mode == "all",
  edge_stability_low_signed$parameters$edge_mode == "all",
  nrow(edge_stability_high_signed$stability) == 5778,
  nrow(edge_stability_low_signed$stability) == 5778
)

# Positive + negative stability should equal all-edge stability
stopifnot(
  isTRUE(all.equal(
    edge_stability_high_signed$stability$positive_stability +
      edge_stability_high_signed$stability$negative_stability,
    edge_stability_high_signed$stability$all_stability
  )),
  isTRUE(all.equal(
    edge_stability_low_signed$stability$positive_stability +
      edge_stability_low_signed$stability$negative_stability,
    edge_stability_low_signed$stability$all_stability
  ))
)


### Signed-aware edge comparison -----

# QC: confirm identical edge universes
high_edges <- edge_stability_high_signed$stability
low_edges <- edge_stability_low_signed$stability

stopifnot(
  nrow(high_edges) == 5778,
  nrow(low_edges) == 5778,
  !anyDuplicated(high_edges$edge_id),
  !anyDuplicated(low_edges$edge_id),
  setequal(high_edges$edge_id, low_edges$edge_id)
)

# Compare positive, negative and all-edge stability between NIG2 subgroups
edge_compare_signed <- high_edges %>%
  select(edge_id, node1, node2,
         positive_stability_high = positive_stability,
         negative_stability_high = negative_stability,
         all_stability_high = all_stability) %>%
  inner_join(
    low_edges %>%
      select(edge_id,
             positive_stability_low = positive_stability,
             negative_stability_low = negative_stability,
             all_stability_low = all_stability),
    by = "edge_id"
  ) %>%
  mutate(
    delta_positive_stability = positive_stability_high - positive_stability_low,
    delta_negative_stability = negative_stability_high - negative_stability_low,
    delta_all_stability = all_stability_high - all_stability_low,
    
    edge_class_signed = case_when(
      positive_stability_high >= 0.90 & all_stability_low <= 0.10 ~ "high_positive_specific",
      positive_stability_low >= 0.90 & all_stability_high <= 0.10 ~ "low_positive_specific",
      negative_stability_high >= 0.90 & all_stability_low <= 0.10 ~ "high_negative_specific",
      negative_stability_low >= 0.90 & all_stability_high <= 0.10 ~ "low_negative_specific",
      
      positive_stability_high >= 0.90 & negative_stability_low >= 0.90 ~ "positive_high_negative_low",
      negative_stability_high >= 0.90 & positive_stability_low >= 0.90 ~ "negative_high_positive_low",
      
      positive_stability_high >= 0.90 & positive_stability_low >= 0.90 ~ "shared_positive",
      negative_stability_high >= 0.90 & negative_stability_low >= 0.90 ~ "shared_negative",
      
      TRUE ~ "intermediate" ))

# Classification summary
edge_compare_signed %>%
  count(edge_class_signed, sort = TRUE)


saveRDS(edge_compare_signed, file.path(data_tmp_dir, "edge_compare_signed.rds"))
edge_compare_signed <- readRDS(file.path(data_tmp_dir, "edge_compare_signed.rds"))

# Extract signed-aware positive-specific candidate edges
edge_candidates_positive_signed <- edge_compare_signed %>%
  filter(edge_class_signed %in% c("high_positive_specific", "low_positive_specific")) %>%
  mutate(edge_class = case_when(
    edge_class_signed == "high_positive_specific" ~ "high_specific",
    edge_class_signed == "low_positive_specific" ~ "low_specific"
  )) %>%
  select(edge_id, node1, node2, edge_class, edge_class_signed,
         positive_stability_high, positive_stability_low, delta_positive_stability,
         negative_stability_high, negative_stability_low,
         all_stability_high, all_stability_low)

edge_candidates_positive_signed %>%
  count(edge_class)

stopifnot(
  nrow(edge_candidates_positive_signed) == 73,
  n_distinct(edge_candidates_positive_signed$edge_id) == 73
)


## 6.2 --- null distribution ------------

RhpcBLASctl::blas_set_num_threads(1)
RhpcBLASctl::omp_set_num_threads(1)

tp0 <- proc.time()

rewiring_null_signed_pilot <- run_random_split_rewiring_null_signed(
  genus_data = gen_network,
  metadata = covar_df,
  observed_high = edge_stability_high_signed$stability,
  observed_low = edge_stability_low_signed$stability,
  lambda = stars_all$lambda,
  n_iter = 20,
  group_size = 52,
  n_subsamples = 50,
  subsample_ratio = 0.8,
  edge_cutoff = 0,
  stable_cutoff = 0.90,
  absent_cutoff = 0.10,
  seed = 10010,
  stability_seed = 10010,
  ncores = 15
)

tp1 <- proc.time()
tp1 - tp0
# user   system  elapsed 
# 4441.915   81.729  910.358 

rewiring_null_signed_pilot$observed

rewiring_null_signed_pilot$p_empirical

summary(rewiring_null_signed_pilot$null$n_positive_total)



tp0 <- proc.time()

rewiring_null_signed <- run_random_split_rewiring_null_signed(
  genus_data = gen_network,
  metadata = covar_df,
  observed_high = edge_stability_high_signed$stability,
  observed_low = edge_stability_low_signed$stability,
  lambda = stars_all$lambda,
  n_iter = 500,
  group_size = 52,
  n_subsamples = 50,
  subsample_ratio = 0.8,
  edge_cutoff = 0,
  stable_cutoff = 0.90,
  absent_cutoff = 0.10,
  seed = 10010,
  stability_seed = 10010,
  ncores = 15)

tp1 <- proc.time()
tp1 - tp0
# user    system   elapsed 
# 63477.047   113.332  6615.921 

saveRDS(rewiring_null_signed, file.path(data_tmp_dir, "network_rewiring_signed_random_split_500.rds"))
rewiring_null_signed <- readRDS(file.path(data_tmp_dir, "network_rewiring_signed_random_split_500.rds"))

rewiring_null_signed$observed

rewiring_null_signed$p_empirical

rewiring_null_signed$null %>%
  summarise(
    mean_positive = mean(n_positive_total),
    median_positive = median(n_positive_total),
    sd_positive = sd(n_positive_total),
    q025_positive = quantile(n_positive_total, 0.025),
    q975_positive = quantile(n_positive_total, 0.975),
    mean_negative = mean(n_negative_total),
    median_negative = median(n_negative_total))


## 6.3 --- Visualize rewiring null distribution -----
### SFig.: rewiring, Random-split null distributions ----------
fig_rewiring_signed_obs <- tibble(
  observed = rewiring_null_signed$observed$n_positive_total,
  label = sprintf(
    "Observed = %d\nEmpirical p = %.3f",
    rewiring_null_signed$observed$n_positive_total,
    rewiring_null_signed$p_empirical$p_empirical[1] ))

fig_rewiring_signed_null <- ggplot(rewiring_null_signed$null, aes(x = n_positive_total)) +
  geom_histogram(binwidth = 1, boundary = -0.5, fill = "grey75", color = "white", linewidth = 0.25) +
  geom_vline(data = fig_rewiring_signed_obs, aes(xintercept = observed),
             color = "#0072B2", linewidth = 0.9, inherit.aes = FALSE) +
  geom_text(data = fig_rewiring_signed_obs, aes(x = Inf, y = Inf, label = label),
            hjust = 1.08, vjust = 1.25, size = 3.5, inherit.aes = FALSE) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.25))) +
  labs(x = "Subgroup-specific positive edges", y = "Number of random splits") +
  theme_classic(base_size = 14, base_family = "sans") +
  theme(axis.title = element_text(size = 12),
        axis.text = element_text(size = 10))

fig_rewiring_signed_null

ggsave(file.path(fig_dir, "fig_rewiring_signed_null.png"), fig_rewiring_signed_null, width = 4, height = 4, dpi = 300)
ggsave(file.path(fig_dir, "fig_rewiring_signed_null.svg"), fig_rewiring_signed_null, width = 4, height = 4)




# 7. Edge specific stability -----------


## 7.1 --- Candidates -----

# Select signed-aware positive-specific edges from the primary network analysis
edge_candidates <- edge_candidates_positive_signed %>%
  transmute(edge_id, node1, node2, edge_class,
            stability_high = positive_stability_high,
            stability_low = positive_stability_low,
            delta_stability = delta_positive_stability,
            all_stability_high, all_stability_low)

edge_candidates %>%
  count(edge_class)


# Verify consistency with the primary signed-aware edge classification
stopifnot(setequal(
  edge_candidates$edge_id,
  edge_compare_signed %>%
    filter(edge_class_signed %in% c("high_positive_specific", "low_positive_specific")) %>%
    pull(edge_id)
))

# Align sample metadata with network data
stopifnot(identical(rownames(gen_network), rownames(covar_df)))
stopifnot(all(rownames(gen_network) %in% network_meta$sample_id))

network_meta_moving <- network_meta[
  match(rownames(gen_network), network_meta$sample_id), ,
  drop = FALSE
]

stopifnot(
  identical(rownames(gen_network), network_meta_moving$sample_id),
  !anyNA(network_meta_moving$NIG2)
)


## 7.2 --- Moving windows -----

# Rank samples by NIG2 and construct overlapping 52-sample windows
moving_windows <- make_nig2_moving_windows(
  sample_ids = rownames(gen_network),
  nig2 = network_meta_moving$NIG2,
  window_size = 52,
  window_step = 4
)

moving_windows$parameters

window_info <- moving_windows$info
window_info

nrow(window_info)
# expected: 14

# Verify window size and endpoint group membership
stopifnot(
  nrow(window_info) == 14,
  length(moving_windows$members) == 14,
  all(vapply(moving_windows$members, length, integer(1)) == 52),
  setequal(moving_windows$members[[1]], rownames(network_split$median$low$genus)),
  setequal(moving_windows$members[[14]], rownames(network_split$median$high$genus))
)


## 7.3 --- Stability within windows -----

# Estimate signed-edge stability using the primary network specification
RhpcBLASctl::blas_set_num_threads(1)
RhpcBLASctl::omp_set_num_threads(1)

tp0 <- proc.time()

moving_fit_signed <- run_moving_window_stability(
  genus_data = gen_network,
  metadata = covar_df,
  moving_windows = moving_windows,
  lambda = stars_all$lambda,
  n_subsamples = 50,
  subsample_ratio = 0.8,
  edge_cutoff = 0,
  edge_mode = "all",
  seed = 10010,
  ncores = 14
)

tp1 <- proc.time()
tp1 - tp0
# user   system  elapsed 
# 1539.057   89.613  155.188

saveRDS(moving_fit_signed, file.path(data_tmp_dir, "network_moving_window_stability_signed_all.rds"))
moving_fit_signed <- readRDS(file.path(data_tmp_dir, "network_moving_window_stability_signed_all.rds"))

# Confirm the primary signed-network specification
moving_fit_signed$parameters

stopifnot(
  isTRUE(all.equal(moving_fit_signed$parameters$lambda, stars_all$lambda)),
  moving_fit_signed$parameters$edge_mode == "all",
  moving_fit_signed$parameters$n_subsamples == 50,
  moving_fit_signed$parameters$subsample_ratio == 0.8
)

# Collect all edges across all moving windows
all_edge_moving_stability <- moving_fit_signed$stability %>%
  mutate(edge_id = paste(pmin(node1, node2), pmax(node1, node2), sep = "|||"))

if (!"NIG2_median" %in% names(all_edge_moving_stability)) {
  all_edge_moving_stability <- all_edge_moving_stability %>%
    left_join(window_info %>% select(window_id, NIG2_median), by = "window_id")
}

dim(all_edge_moving_stability)

stopifnot(
  nrow(all_edge_moving_stability) == nrow(window_info) * choose(ncol(gen_network), 2),
  all(c("positive_stability", "negative_stability", "all_stability", "NIG2_median") %in%
        names(all_edge_moving_stability)),
  !anyNA(all_edge_moving_stability$positive_stability),
  !anyNA(all_edge_moving_stability$NIG2_median)
)

# Retain the 73 signed-aware positive-specific candidate edges
candidate_moving_stability <- all_edge_moving_stability %>%
  inner_join(edge_candidates, by = "edge_id", suffix = c("_window", "_observed")) %>%
  mutate(
    edge_label = paste(node1_observed, node2_observed, sep = " — "),
    edge_class = factor(edge_class, levels = c("high_specific", "low_specific"))
  )

dim(candidate_moving_stability)

stopifnot(
  nrow(candidate_moving_stability) == nrow(window_info) * nrow(edge_candidates),
  n_distinct(candidate_moving_stability$edge_id) == 73,
  all(candidate_moving_stability %>% count(edge_id) %>% pull(n) == 14)
)

# Verify that moving-window endpoints reproduce observed positive-edge stability
moving_endpoint_qc <- candidate_moving_stability %>%
  filter(window_id %in% c(1, nrow(window_info))) %>%
  select(edge_id, window_id, positive_stability) %>%
  mutate(endpoint = if_else(window_id == 1, "moving_low", "moving_high")) %>%
  select(-window_id) %>%
  pivot_wider(names_from = endpoint, values_from = positive_stability) %>%
  left_join(edge_candidates %>% select(edge_id, stability_low, stability_high), by = "edge_id") %>%
  mutate(diff_low = moving_low - stability_low,
         diff_high = moving_high - stability_high)

summary(moving_endpoint_qc$diff_low)
summary(moving_endpoint_qc$diff_high)

max(abs(moving_endpoint_qc$diff_low))
max(abs(moving_endpoint_qc$diff_high))

stopifnot(
  nrow(moving_endpoint_qc) == 73,
  !anyNA(moving_endpoint_qc$diff_low),
  !anyNA(moving_endpoint_qc$diff_high),
  max(abs(moving_endpoint_qc$diff_low)) < 1e-12,
  max(abs(moving_endpoint_qc$diff_high)) < 1e-12
)

# Describe positive-edge stability across all 14 windows
moving_gradient_all <- candidate_moving_stability %>%
  arrange(edge_id, window_id) %>%
  group_by(edge_id, node1_observed, node2_observed, edge_label, edge_class) %>%
  summarise(
    rho_all = suppressWarnings(cor(NIG2_median, positive_stability, method = "spearman")),
    stability_low_end = positive_stability[which.min(window_id)],
    stability_high_end = positive_stability[which.max(window_id)],
    delta_end = stability_high_end - stability_low_end,
    stability_min = min(positive_stability),
    stability_max = max(positive_stability),
    n_unique_stability = n_distinct(positive_stability),
    .groups = "drop"
  ) %>%
  mutate(direction_consistent_all = case_when(
    is.na(rho_all) ~ NA,
    edge_class == "high_specific" & rho_all > 0 ~ TRUE,
    edge_class == "low_specific" & rho_all < 0 ~ TRUE,
    TRUE ~ FALSE
  ))

moving_all_summary <- moving_gradient_all %>%
  group_by(edge_class) %>%
  summarise(
    n_edges = n(),
    n_direction_consistent = sum(direction_consistent_all, na.rm = TRUE),
    proportion_direction_consistent = mean(direction_consistent_all, na.rm = TRUE),
    median_rho_all = median(rho_all, na.rm = TRUE),
    .groups = "drop"
  )

moving_all_summary


# Exclude the two endpoint windows used for candidate selection
moving_gradient_internal <- candidate_moving_stability %>%
  filter(window_id > 1, window_id < nrow(window_info)) %>%
  arrange(edge_id, window_id) %>%
  group_by(edge_id, node1_observed, node2_observed, edge_label, edge_class) %>%
  summarise(
    rho_internal = suppressWarnings(cor(NIG2_median, positive_stability, method = "spearman")),
    .groups = "drop"
  ) %>%
  mutate(direction_consistent_internal = case_when(
    is.na(rho_internal) ~ NA,
    edge_class == "high_specific" & rho_internal > 0 ~ TRUE,
    edge_class == "low_specific" & rho_internal < 0 ~ TRUE,
    TRUE ~ FALSE
  ))

moving_internal_summary <- moving_gradient_internal %>%
  group_by(edge_class) %>%
  summarise(
    n_edges = n(),
    n_direction_consistent = sum(direction_consistent_internal, na.rm = TRUE),
    proportion_direction_consistent = mean(direction_consistent_internal, na.rm = TRUE),
    median_rho_internal = median(rho_internal, na.rm = TRUE),
    .groups = "drop"
  )

moving_internal_summary

moving_gradient_internal %>%
  arrange(edge_class, desc(abs(rho_internal))) %>%
  select(node1_observed, node2_observed, edge_class, rho_internal, direction_consistent_internal) %>%
  print(n = nrow(edge_candidates))

# Combine full-window and internal-window gradient summaries
moving_gradient_summary <- moving_gradient_all %>%
  left_join(moving_gradient_internal %>%
              select(edge_id, rho_internal, direction_consistent_internal), by = "edge_id")

# Preserve object naming used in downstream heatmaps
candidate_moving_positive <- candidate_moving_stability

stopifnot(
  nrow(moving_gradient_summary) == 73,
  nrow(candidate_moving_positive) == 14 * 73
)


## 7.4 --- heatmap -----------

# Cluster positive-edge stability profiles separately within high- and low-NIG2-specific edges
get_moving_cluster_order <- function(dat) {
  mat <- dat %>%
    select(edge_id, window_id, positive_stability) %>%
    distinct() %>%
    pivot_wider(names_from = window_id, values_from = positive_stability)
  
  edge_ids <- mat$edge_id
  x <- mat %>% select(-edge_id) %>% as.matrix()
  rownames(x) <- edge_ids
  
  if (anyNA(x)) stop("Missing positive-edge stability values in heatmap matrix.")
  if (nrow(x) <= 1) return(edge_ids)
  
  hc <- hclust(dist(x, method = "euclidean"), method = "average")
  hc$labels[hc$order]
}
## end----

# Cluster edges within each subgroup-specific class
order_high <- candidate_moving_stability %>%
  filter(edge_class == "high_specific") %>%
  get_moving_cluster_order()

order_low <- candidate_moving_stability %>%
  filter(edge_class == "low_specific") %>%
  get_moving_cluster_order()

edge_label_map <- candidate_moving_stability %>%
  distinct(edge_id, edge_label, edge_class)

edge_order_high <- edge_label_map %>%
  filter(edge_id %in% order_high) %>%
  slice(match(order_high, edge_id)) %>%
  pull(edge_label)

edge_order_low <- edge_label_map %>%
  filter(edge_id %in% order_low) %>%
  slice(match(order_low, edge_id)) %>%
  pull(edge_label)

edge_order <- c(edge_order_high, edge_order_low)

# QC
stopifnot(
  length(order_high) == 45,
  length(order_low) == 28,
  length(edge_order) == 73,
  n_distinct(candidate_moving_stability$edge_id) == 73,
  nrow(candidate_moving_stability) == 14 * 73,
  !anyNA(candidate_moving_stability$positive_stability)
)


## 7.5 --- Positive-edge random reference -----


# Use the 73 signed-aware positive-specific candidates from Section 7.1
edge_candidates_positive <- edge_candidates %>%
  select(edge_id, node1, node2, edge_class, stability_high, stability_low, delta_stability)

stopifnot(
  nrow(edge_candidates_positive) == 73,
  n_distinct(edge_candidates_positive$edge_id) == 73,
  setequal(edge_candidates_positive$edge_id, candidate_moving_stability$edge_id)
)

RhpcBLASctl::blas_set_num_threads(1)
RhpcBLASctl::omp_set_num_threads(1)

tp0 <- proc.time()

random_window_null_positive <- run_random_window_stability_null(
  genus_data = gen_network,
  metadata = covar_df,
  candidate_edges = edge_candidates_positive,
  lambda = stars_all$lambda,
  n_iter = 500,
  window_size = 52,
  n_subsamples = 50,
  subsample_ratio = 0.8,
  edge_cutoff = 0,
  edge_mode = "positive",
  seed = 10010,
  stability_seed = 10010,
  ncores = 15)

tp1 <- proc.time()
tp1 - tp0
# user    system   elapsed
# 41257.206   376.141  4435.455

saveRDS(random_window_null_positive,
        file.path(data_tmp_dir,"network_random_window_positive_stability_null_lambda_all_500.rds"))

random_window_null_positive <- readRDS(
  file.path(data_tmp_dir,"network_random_window_positive_stability_null_lambda_all_500.rds"))


# Load previously computed random pseudo-window reference
random_window_null_positive <- readRDS(file.path(
  data_tmp_dir, "network_random_window_positive_stability_null_lambda_all_500.rds"))

random_window_null_positive$parameters

stopifnot(
  isTRUE(all.equal(random_window_null_positive$parameters$lambda, stars_all$lambda)),
  random_window_null_positive$parameters$edge_mode == "positive",
  nrow(random_window_null_positive$null_stability) == 500 * 73,
  n_distinct(random_window_null_positive$null_stability$iteration) == 500,
  nrow(random_window_null_positive$null_summary) == 73,
  !anyDuplicated(random_window_null_positive$null_summary$edge_id),
  setequal(edge_candidates_positive$edge_id, random_window_null_positive$null_summary$edge_id),
  !anyNA(random_window_null_positive$null_summary$null_mean)
)

# Verify candidate classifications against the saved random-reference analysis
candidate_class_qc <- edge_candidates_positive %>%
  select(edge_id, edge_class) %>%
  left_join(random_window_null_positive$null_summary %>%
              select(edge_id, edge_class_null = edge_class), by = "edge_id")

stopifnot(
  !anyNA(candidate_class_qc$edge_class_null),
  all(as.character(candidate_class_qc$edge_class) == as.character(candidate_class_qc$edge_class_null))
)

# Edge-specific random reference
candidate_null_reference <- edge_candidates_positive %>%
  left_join(random_window_null_positive$null_summary %>%
              select(edge_id, null_mean, null_median, null_sd, null_q025, null_q975),
            by = "edge_id") %>%
  mutate(high_minus_null = stability_high - null_mean,
         low_minus_null = stability_low - null_mean)

candidate_null_reference %>%
  group_by(edge_class) %>%
  summarise(n_edges = n(), median_null = median(null_mean),
            median_high_minus_null = median(high_minus_null),
            median_low_minus_null = median(low_minus_null), .groups = "drop")

# Add random reference to the 73 positive-edge moving-window profiles
candidate_moving_positive <- candidate_moving_stability %>%
  left_join(random_window_null_positive$null_summary %>%
              select(edge_id, null_mean, null_median, null_sd, null_q025, null_q975),
            by = "edge_id") %>%
  mutate(positive_stability_relative = positive_stability - null_mean)

stopifnot(
  nrow(candidate_moving_positive) == 14 * 73,
  !anyNA(candidate_moving_positive$positive_stability),
  !anyNA(candidate_moving_positive$null_mean),
  !anyNA(candidate_moving_positive$positive_stability_relative)
)

summary(candidate_moving_positive$positive_stability)
summary(candidate_moving_positive$null_mean)
summary(candidate_moving_positive$positive_stability_relative)


## 7.5.1 --- Moving-window gradient summary

moving_gradient_summary <- candidate_moving_positive %>%
  group_by(edge_id, node1_observed, node2_observed, edge_class) %>%
  summarise(
    rho_all = suppressWarnings(cor(NIG2_median, positive_stability, method = "spearman")),
    rho_internal = suppressWarnings(cor(
      NIG2_median[window_id %in% 2:13],
      positive_stability[window_id %in% 2:13], method = "spearman"
    )),
    mean_relative = mean(positive_stability_relative),
    .groups = "drop")

moving_gradient_summary %>%
  group_by(edge_class) %>%
  summarise(
    n = n(), median_rho_all = median(rho_all, na.rm = TRUE),
    median_rho_internal = median(rho_internal, na.rm = TRUE),
    q25_rho_internal = quantile(rho_internal, 0.25, na.rm = TRUE),
    q75_rho_internal = quantile(rho_internal, 0.75, na.rm = TRUE),
    .groups = "drop"
  )

moving_gradient_summary %>%
  group_by(edge_class) %>%
  summarise(
    n = n(),
    n_expected_direction = if (first(edge_class) == "high_specific") {
      sum(rho_internal > 0, na.rm = TRUE)
    } else {
      sum(rho_internal < 0, na.rm = TRUE)
    },
    prop_expected_direction = n_expected_direction / n,
    .groups = "drop"
  )

# Inspect edges with gradients opposite to the expected direction
discordant_edges <- moving_gradient_summary %>%
  filter((edge_class == "high_specific" & rho_internal <= 0) |
           (edge_class == "low_specific" & rho_internal >= 0)) %>%
  pull(edge_id)

discordant_trajectory <- candidate_moving_positive %>%
  filter(edge_id %in% discordant_edges) %>%
  select(edge_id, edge_class, window_id, positive_stability,
         null_mean, positive_stability_relative) %>%
  arrange(edge_id, window_id)

discordant_trajectory


## 7.5.2 --- Prepare heatmap ordering

# Order edges by internal-window Spearman correlation
edge_order <- moving_gradient_summary %>%
  mutate(class_order = if_else(edge_class == "high_specific", 1L, 2L),
         rho_order = if_else(edge_class == "high_specific", -rho_internal, rho_internal)) %>%
  arrange(class_order, rho_order) %>%
  pull(edge_id)

# Create consistent genus-pair labels
edge_label_map <- candidate_moving_positive %>%
  distinct(edge_id, node1_observed, node2_observed) %>%
  mutate(edge_label = paste(node1_observed, node2_observed, sep = " – "))

edge_label_order <- edge_label_map %>%
  slice(match(edge_order, edge_id)) %>%
  pull(edge_label)

stopifnot(length(edge_label_order) == 73, n_distinct(edge_label_order) == 73)

# Prepare plotting data for both raw and relative heatmaps
candidate_moving_positive_plot <- candidate_moving_positive %>%
  mutate(
    edge_class_plot = factor(edge_class, levels = c("high_specific", "low_specific"),
                             labels = c("High-NIG2-specific", "Low-NIG2-specific")),
    edge_label = factor(paste(node1_observed, node2_observed, sep = " – "),
                        levels = rev(edge_label_order))
  )

window_labels <- moving_windows$info %>%
  transmute(window_id, NIG2_label = sprintf("%.1f", NIG2_median))


## 7.5.3 --- Raw moving-window heatmap with random reference

# Moving-window stability
moving_raw_plot <- candidate_moving_positive_plot %>%
  transmute(edge_id, edge_label, edge_class_plot,
            x_pos = match(window_id, window_labels$window_id),
            selection_frequency = positive_stability)

# Edge-specific random reference
random_reference_plot <- candidate_moving_positive_plot %>%
  distinct(edge_id, edge_label, edge_class_plot, null_mean) %>%
  transmute(edge_id, edge_label, edge_class_plot,
            x_pos = 15.35, selection_frequency = null_mean)

# Combine moving windows and random reference
heatmap_raw_ref_data <- bind_rows(moving_raw_plot, random_reference_plot)

stopifnot(
  nrow(moving_raw_plot) == 14 * 73,
  nrow(random_reference_plot) == 73,
  nrow(heatmap_raw_ref_data) == 15 * 73,
  !anyNA(heatmap_raw_ref_data$selection_frequency)
)

fig_moving_raw_ref <- ggplot(heatmap_raw_ref_data,
                             aes(x = x_pos, y = edge_label, fill = selection_frequency)) +
  geom_tile(width = 0.97, height = 0.97, color = "grey90", linewidth = 0.25) +
  facet_grid(edge_class_plot ~ ., scales = "free_y", space = "free_y", switch = "y") +
  scale_x_continuous(
    breaks = c(1:14, 15.35),
    labels = c(window_labels$NIG2_label, "Random ref."),
    limits = c(0.5, 15.85),
    expand = expansion(mult = c(0, 0))
  ) +
  scale_y_discrete(expand = expansion(mult = c(0, 0))) +
  scale_fill_gradient(
    low = "#FAFAFA", high = "#5B6F8A",
    limits = c(0, 1), breaks = c(0, 0.25, 0.50, 0.75, 1),
    name = "Selection\nfrequency"
  ) +
  labs(x = "Median NIG2 of moving window", y = NULL) +
  theme_classic(base_size = 10, base_family = "sans") +
  theme(
    strip.background = element_blank(),
    strip.placement = "outside",
    strip.text.y.left = element_text(face = "bold", angle = 90, size = 9),
    axis.title.x = element_text(size = 10, margin = margin(t = 8)),
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 8),
    axis.text.y = element_text(size = 7.2, margin = margin(r = 1.5)),
    axis.ticks.y = element_blank(),
    axis.line.y = element_blank(),
    panel.grid = element_blank(),
    panel.spacing = unit(0.8, "lines"),
    legend.title = element_text(size = 9),
    legend.text = element_text(size = 8),
    legend.key.height = unit(1.5, "cm")
  )

fig_moving_raw_ref

ggsave(file.path(fig_dir, "fig_moving_raw_ref.png"), fig_moving_raw_ref, width = 8, height = 8, dpi = 300)
ggsave(file.path(fig_dir, "fig_moving_raw_ref.svg"), fig_moving_raw_ref, width = 8, height = 8)



## 7.5.4 --- Relative moving-window heatmap 

# relative_lim <- max(abs(candidate_moving_positive_plot$positive_stability_relative), na.rm = TRUE)

fig_moving_relative_left <- ggplot(candidate_moving_positive_plot,
                              aes(x = factor(window_id, levels = window_labels$window_id),
                                  y = edge_label, fill = positive_stability_relative)) +
  geom_tile(color = "grey90", linewidth = 0.25) +
  facet_grid(edge_class_plot ~ ., scales = "free_y", space = "free_y", switch = "y") +
  scale_x_discrete(
    labels = setNames(window_labels$NIG2_label, window_labels$window_id),
    expand = expansion(mult = c(0, 0))
  ) +
  scale_y_discrete(expand = expansion(mult = c(0, 0))) +
  scale_fill_gradient2(
    low = "#5B8DB8", mid = "#FAFAFA", high = "#D96B5F",
    midpoint = 0, # limits = c(-relative_lim, relative_lim),
    limits = c(-1, 1),
    breaks = seq(-1, 1, length.out = 5),
    # name = expression(Delta*" selection\nfrequency")
    name = "Δ selection frequency\nvs. random windows"
  ) +
  labs(x = "Median NIG2 of moving window", y = NULL) +
  theme_classic(base_size = 10, base_family = "sans") +
  theme(
    strip.background = element_blank(),
    strip.placement = "outside",
    strip.text.y.left = element_text(face = "bold", angle = 90, size = 9),
    axis.title.x = element_text(size = 10, margin = margin(t = 8)),
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 8),
    axis.text.y = element_text(size = 7.2, margin = margin(r = 1.5)),
    axis.ticks.y = element_blank(),
    axis.line.y = element_blank(),
    panel.spacing = unit(0.8, "lines"),
    panel.grid = element_blank(),
    legend.title = element_text(size = 9),
    legend.text = element_text(size = 8),
    legend.key.height = unit(1.5, "cm")
  )

fig_moving_relative_left

ggsave(file.path(fig_dir, "fig_moving_relative.png"), fig_moving_relative_left, width = 8, height = 9, dpi = 300)
ggsave(file.path(fig_dir, "fig_moving_relative.svg"), fig_moving_relative_left, width = 8, height = 9)


## 7.5.5 --- Final consistency QC
stopifnot(
  nrow(edge_candidates) == 73,
  nrow(candidate_null_reference) == 73,
  nrow(candidate_moving_positive) == 14 * 73,
  nrow(candidate_moving_positive_plot) == 14 * 73,
  nrow(moving_gradient_summary) == 73,
  nrow(random_reference_plot) == 73,
  nrow(heatmap_raw_ref_data) == 15 * 73,
  setequal(edge_candidates$edge_id, candidate_null_reference$edge_id),
  setequal(edge_candidates$edge_id, candidate_moving_positive$edge_id),
  setequal(edge_candidates$edge_id, random_reference_plot$edge_id)
)

# Verify relative stability calculations
stopifnot(
  isTRUE(all.equal(
    candidate_moving_positive$positive_stability_relative,
    candidate_moving_positive$positive_stability - candidate_moving_positive$null_mean
  ))
)



###  B：relative-to-random summary ----------

edge_order <- moving_gradient_summary %>%
  mutate(class_order = if_else(edge_class == "high_specific", 1L, 2L),
    rho_order = if_else(edge_class == "high_specific",-rho_internal,rho_internal)) %>%
  arrange(class_order, rho_order) %>%
  pull(edge_id)

candidate_moving_positive <- candidate_moving_positive %>%
  mutate(edge_id_plot = factor(edge_id, levels = rev(edge_order)) )


relative_lim <- max(abs(candidate_moving_positive$positive_stability_relative),  na.rm = TRUE)


moving_relative_summary <- candidate_moving_positive %>%
  group_by(edge_class, window_id) %>%
  summarise(
    median_relative = median(positive_stability_relative),
    q25_relative = quantile(positive_stability_relative, 0.25),
    q75_relative = quantile(positive_stability_relative, 0.75),
    .groups = "drop"
  )


fig_moving_relative_summary <- ggplot(moving_relative_summary,
    aes(x = window_id,y = median_relative,group = edge_class,color = edge_class)) +
  geom_hline(yintercept = 0,linetype = "dotted",color = "grey55") +
  geom_ribbon(aes(ymin = q25_relative,  ymax = q75_relative,fill = edge_class), alpha = 0.15, color = NA) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 1.5) +
  labs(x = "NIG2 moving window",y = expression(Delta*" stability vs random reference"),
    color = NULL, fill = NULL) +
  theme_classic()

fig_moving_relative_summary

moving_windows$info$NIG2_median

window_axis <- moving_windows$info %>%
  select(window_id, NIG2_median)

moving_relative_summary <- candidate_moving_positive %>%
  group_by(edge_class, window_id) %>%
  summarise(
    median_relative = median(positive_stability_relative),
    q25_relative = quantile(positive_stability_relative, 0.25),
    q75_relative = quantile(positive_stability_relative, 0.75),
    .groups = "drop") %>%
  left_join(window_axis,by = "window_id")

fig_moving_relative_summary <- ggplot(moving_relative_summary,aes(
    x = NIG2_median,y = median_relative,group = edge_class, color = edge_class)) +
  geom_hline(yintercept = 0, linetype = "dotted",color = "grey55",linewidth = 0.5) +
  geom_ribbon(aes(ymin = q25_relative, ymax = q75_relative,fill = edge_class),alpha = 0.15,color = NA) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2) +
  scale_x_continuous(breaks = window_axis$NIG2_median,
                     labels = scales::label_number(accuracy = 0.1)) +
  labs(x = "Median NIG2 of moving window",y = expression(Delta*" positive-edge selection frequency"),
    color = NULL, fill = NULL) +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 90,hjust = 1))

fig_moving_relative_summary

ggsave(file.path(fig_dir, "fig_moving_relative_summary.png"), width = 5, height = 3.5, dpi = 300)
ggsave(file.path(fig_dir, "fig_moving_relative_summary.svg"), width = 5, height = 3.5)

moving_relative_summary2 <- candidate_moving_positive %>%
  group_by(edge_class, window_id) %>%
  summarise(
    median_relative = median(positive_stability_relative),
    q25_relative = quantile(positive_stability_relative, 0.25),
    q75_relative = quantile(positive_stability_relative, 0.75),
    
    n_edges = n(),
    n_above_null = sum(positive_stability_relative > 0),
    prop_above_null = mean(positive_stability_relative > 0),
    
    n_below_null = sum(positive_stability_relative < 0),
    prop_below_null = mean(positive_stability_relative < 0),
    
    .groups = "drop") %>%
  left_join(window_axis,by = "window_id")

moving_relative_summary2 %>%
  select(edge_class,window_id,NIG2_median,median_relative,prop_above_null,prop_below_null)



## 7.7 Diet-specific stability of NIG2 candidate edges ----

stopifnot(identical(rownames(gen_network), rownames(covar_df)),
          "edge_mode" %in% names(formals(network_edge_stability)))

# Covariates: original model excluding Diet indicators
covars_diet <- c("energy_scaled", "age_scaled", "BMI_scaled", "sex_female")
stopifnot(all(covars_diet %in% colnames(covar_df)))

# Reconstruct Diet groups from the original dummy variables
diet_flags <- as.matrix(covar_df[, c("diet_vegetarian", "diet_vegan"), drop = FALSE])

stopifnot(
  !anyNA(diet_flags),
  all(diet_flags %in% c(0, 1)),
  all(rowSums(diet_flags) <= 1))

diet_label <- ifelse(diet_flags[, "diet_vegan"] == 1, "Vegan",
                     ifelse(diet_flags[, "diet_vegetarian"] == 1, "Vegetarian", "Omnivore"))
names(diet_label) <- rownames(covar_df)

diet_levels <- c("Omnivore", "Vegetarian", "Vegan")
diet_ids <- setNames(lapply(diet_levels, function(g) {
  rownames(gen_network)[diet_label[rownames(gen_network)] == g]
}), diet_levels)

# Sample-size QC
diet_sample_qc <- tibble(Diet = diet_levels,n = vapply(diet_ids, length, integer(1))) %>%
  mutate(n_subsample = floor(n * 0.8))

diet_sample_qc
stopifnot(all(diet_sample_qc$n > 0))

# Covariate variability QC
diet_covariate_qc <- bind_rows(lapply(diet_levels, function(g) {
  tibble(Diet = g,
         covariate = covars_diet,
         n_unique = vapply(covars_diet, function(v) {
           length(unique(na.omit(covar_df[diet_ids[[g]], v])))
    }, integer(1)))}))

diet_covariate_qc

stopifnot(all(diet_covariate_qc$n_unique > 1))

# Fixed candidate set selected from the original NIG2 analysis
edge_candidates_diet <- candidate_moving_positive %>%
  distinct(edge_id, edge_class)

stopifnot(
  nrow(edge_candidates_diet) == 73,
  !anyDuplicated(edge_candidates_diet$edge_id),
  setequal(edge_candidates_diet$edge_class, c("high_specific", "low_specific"))
)

edge_candidates_diet %>%
  count(edge_class)
# Expected: high_specific = 45, low_specific = 28


RhpcBLASctl::blas_set_num_threads(1)
RhpcBLASctl::omp_set_num_threads(1)

tp0 <- proc.time()

diet_stability_fits <- parallel::mclapply(diet_ids, function(ids) {
  network_edge_stability(
    genus_data = gen_network[ids, , drop = FALSE],
    metadata = covar_df[ids, covars_diet, drop = FALSE],
    lambda = stars_all$lambda,
    n_subsamples = 50,
    subsample_ratio = 0.8,
    edge_cutoff = 0,
    edge_mode = "all",
    seed = 10010)
}, mc.cores = 3, mc.set.seed = FALSE)

tp1 <- proc.time()
tp1 - tp0
# user   system  elapsed 
# 1001.134   26.213  773.889

saveRDS(diet_stability_fits, file.path(data_tmp_dir, "diet_stability_fits.rds"))
diet_stability_fits <- readRDS(file.path(data_tmp_dir, "diet_stability_fits.rds"))

stopifnot(
  !any(vapply(diet_stability_fits, inherits, logical(1), "try-error")),
  all(vapply(diet_stability_fits, function(x) {
    nrow(x$stability) == choose(ncol(gen_network), 2)
  }, logical(1)))
)

diet_stability_73 <- bind_rows(lapply(diet_levels, function(g) {
  
  diet_stability_fits[[g]]$stability %>%
    inner_join(edge_candidates_diet, by = "edge_id") %>%
    mutate(Diet = g, n_group = length(diet_ids[[g]])) %>%
    select(
      Diet, n_group, edge_id, node1, node2, edge_class,
      positive_stability, negative_stability, all_stability
    )
  
}))

diet_stability_73$Diet <- factor(diet_stability_73$Diet, levels = diet_levels)

stopifnot(
  nrow(diet_stability_73) == 73 * 3,
  all(table(diet_stability_73$Diet) == 73),
  !anyNA(diet_stability_73[, c(
    "positive_stability", "negative_stability", "all_stability"
  )]),
  all(abs(diet_stability_73$all_stability -
            diet_stability_73$positive_stability -
            diet_stability_73$negative_stability) < 1e-12)
)

diet_stability_73

diet_stability_wide <- diet_stability_73 %>%
  select(edge_id, edge_class, Diet, positive_stability) %>%
  pivot_wider(names_from = Diet,
              values_from = positive_stability,
              names_prefix = "S_" )

diet_stability_wide
# Expected: 73 rows

diet_stability_summary <- diet_stability_73 %>%
  group_by(Diet, edge_class) %>%
  summarise(
    n_edges = n(),
    mean_positive = mean(positive_stability),
    median_positive = median(positive_stability),
    n_positive_50 = sum(positive_stability >= 0.50),
    n_positive_90 = sum(positive_stability >= 0.90),
    n_negative_50 = sum(negative_stability >= 0.50),
    .groups = "drop")

diet_stability_summary


diet_stability_results <- list(
  sample_qc = diet_sample_qc,
  covariate_qc = diet_covariate_qc,
  covariates = covars_diet,
  fits = diet_stability_fits,
  stability_73 = diet_stability_73,
  stability_wide = diet_stability_wide,
  summary = diet_stability_summary,
  parameters = list(
    lambda = stars_all$lambda,
    n_subsamples = 50,
    subsample_ratio = 0.8,
    edge_mode = "all",
    seed = 10010))

saveRDS(diet_stability_results,
        file.path(data_tmp_dir, "network_diet_stability_73.rds"))

# # Load previous results
# diet_stability_results_old <- readRDS(
#   file.path(data_tmp_dir, "network_diet_stability_73.rds")
# )
# 
# # Exact comparison
# identical(diet_stability_results, diet_stability_results_old)
# 
# # Comparison allowing minor numerical differences
# all.equal(diet_stability_results, diet_stability_results_old)
# 
# # Component-wise comparison
# sapply(names(diet_stability_results), function(x) {
#   identical(diet_stability_results[[x]],
#             diet_stability_results_old[[x]])
# })
# 
# lapply(names(diet_stability_results), function(x) {
#   all.equal(diet_stability_results[[x]],
#             diet_stability_results_old[[x]])
# }) %>%
#   setNames(names(diet_stability_results))


### Diet-centered positive-edge stability ----

diet_stability_relative <- diet_stability_73 %>%
  group_by(edge_id) %>%
  mutate(mean_diet_stability = mean(positive_stability),
    relative_stability = positive_stability - mean_diet_stability) %>%
  ungroup()

# QC
diet_stability_relative %>%
  group_by(edge_id) %>%
  summarise(mean_relative = mean(relative_stability), .groups = "drop") %>%
  summarise(max_abs_mean = max(abs(mean_relative)))
# Expected: approximately 0


### Diet-centered stability heatmap ----

# Reuse the exact edge ordering from the moving-window figure
moving_plot_data <- fig_moving_relative_left$data
y_var <- rlang::as_name(rlang::get_expr(fig_moving_relative_left$mapping$y))

edge_plot_ref <- moving_plot_data %>%
  dplyr::transmute(edge_id, edge_label_plot = .data[[y_var]], edge_class_plot) %>%
  distinct()
# object 'edge_class_plot' not found

stopifnot(
  nrow(edge_plot_ref) == 73,
  is.factor(edge_plot_ref$edge_label_plot),
  !anyDuplicated(edge_plot_ref$edge_id)
)

diet_relative_plot <- diet_stability_relative %>%
  left_join(edge_plot_ref, by = "edge_id") %>%
  mutate(Diet = factor(Diet, levels = c("Omnivore", "Vegetarian", "Vegan")))

stopifnot(
  nrow(diet_relative_plot) == 219,
  !anyNA(diet_relative_plot$edge_label_plot),
  !anyNA(diet_relative_plot$edge_class_plot),
  all(table(diet_relative_plot$edge_id) == 3)
)

# Symmetric color limits around zero
diet_fill_lim <- max(abs(diet_relative_plot$relative_stability))

common_fill_lim <- max(
  abs(candidate_moving_positive$positive_stability_relative),
  abs(diet_stability_relative$relative_stability),
  na.rm = TRUE
)

common_fill_lim <- ceiling(common_fill_lim * 10) / 10
common_fill_lim

fig_diet_relative <- ggplot(diet_relative_plot, aes(x = Diet, y = edge_label_plot, fill = relative_stability)) +
  geom_tile(color = "grey90", linewidth = 0.25) +
  facet_grid(edge_class_plot ~ ., scales = "free_y",space = "free_y", switch = "y") +
  scale_fill_gradient2(low = "#4055A4", mid = "#FAFAFA",high = "#C13D72",  midpoint = 0,
    limits = c(-1, 1), breaks = seq(-1, 1, length.out = 5), 
    labels = scales::label_number(accuracy = 0.1),
    # name = "Δ selection\nfrequency"
    name = "Δ selection frequency\nvs. Diet-group mean") +
  scale_y_discrete(expand = expansion(add = 0)) +
  labs(x = "Diet group", y = NULL) +
  scale_x_discrete(limits = c("Vegan", "Vegetarian", "Omnivore"))+
  theme_classic(base_size = 10, base_family = "sans") +
  theme(
    strip.background = element_blank(),
    strip.placement = "outside",
    strip.text.y.left = element_text(face = "bold", angle = 90, size = 9),
    axis.title.x = element_text(size = 10, margin = margin(t = 8)),
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 8),
    axis.text.y = element_text(size = 7, margin = margin(r = 3)),
    axis.ticks.y = element_blank(),
    axis.line.y = element_blank(),
    panel.spacing = unit(0.8, "lines"),
    legend.title = element_text(size = 9),
    legend.text = element_text(size = 8),
    legend.key.height = unit(1.5, "cm") )

fig_diet_relative

ggsave(file.path(fig_dir, "fig_diet_relative.png"), fig_diet_relative, width = 6.6, height = 9, dpi = 300)
ggsave(file.path(fig_dir, "fig_diet_relative.svg"), fig_diet_relative, width = 6.6, height = 9)

diet_pattern_summary <- diet_stability_relative %>%
  group_by(edge_class, Diet) %>%
  summarise(
    n_edges = n(),
    median_delta = median(relative_stability),
    mean_delta = mean(relative_stability),
    prop_positive = mean(relative_stability > 0),
    .groups = "drop")

diet_pattern_summary



# 8. Supp table: Candidate microbial associations ------------

library(dplyr)
library(tidyr)

# 8.1 Signed-aware candidate edge stability 
edge_table_base <- edge_compare_signed %>%
  filter(edge_class_signed %in% c("high_positive_specific", "low_positive_specific")) %>%
  transmute(
    edge_id,
    Edge_class = recode(edge_class_signed,
                        high_positive_specific = "High-NIG2-specific",
                        low_positive_specific = "Low-NIG2-specific"),
    Positive_high = positive_stability_high,
    Positive_low = positive_stability_low,
    Negative_high = negative_stability_high,
    Negative_low = negative_stability_low,
    All_high = all_stability_high,
    All_low = all_stability_low )

stopifnot(nrow(edge_table_base) == 73, n_distinct(edge_table_base$edge_id) == 73)


# 8.2 Genus pair information and random reference 
edge_table_info <- candidate_moving_positive %>%
  distinct(edge_id, node1_observed, node2_observed) %>%
  rename(Genus_1 = node1_observed, Genus_2 = node2_observed)

edge_table_reference <- candidate_moving_positive %>%
  group_by(edge_id) %>%
  summarise(Random_reference_mean = first(null_mean), .groups = "drop")


# 8.3 Moving-window positive selection frequencies 
edge_table_moving <- candidate_moving_positive %>%
  select(edge_id, window_id, positive_stability) %>%
  mutate(Window = sprintf("W%02d", window_id)) %>%
  select(edge_id, Window, positive_stability) %>%
  pivot_wider(names_from = Window, values_from = positive_stability)

window_cols <- sprintf("W%02d", 1:14)

window_metadata <- candidate_moving_positive %>%
  distinct(window_id, NIG2_median) %>%
  arrange(window_id) %>%
  mutate(Window = sprintf("W%02d", window_id)) %>%
  select(Window, NIG2_median)

stopifnot(nrow(window_metadata) == 14)


# 8.4 Diet-specific positive selection frequencies
edge_table_diet <- diet_stability_73 %>%
  transmute(edge_id, Diet = as.character(Diet), positive_stability) %>%
  pivot_wider(names_from = Diet, values_from = positive_stability,
              names_prefix = "Diet_")

diet_cols <- c("Diet_Vegan", "Diet_Vegetarian", "Diet_Omnivore")


# 8.5 Internal-window Spearman gradients 
edge_table_gradient <- moving_gradient_internal %>%
  distinct(edge_id, rho_internal, direction_consistent_internal) %>%
  rename(Spearman_rho_internal = rho_internal,
         Expected_direction = direction_consistent_internal)


# 8.6 Combine all information
supp_network_edges <- edge_table_base %>%
  left_join(edge_table_info, by = "edge_id") %>%
  left_join(edge_table_reference, by = "edge_id") %>%
  left_join(edge_table_moving, by = "edge_id") %>%
  left_join(edge_table_diet, by = "edge_id") %>%
  left_join(edge_table_gradient, by = "edge_id") %>%
  mutate(Edge_class = factor(Edge_class,
                             levels = c("High-NIG2-specific", "Low-NIG2-specific"))) %>%
  arrange(Edge_class, Genus_1, Genus_2) %>%
  select(
    Genus_1, Genus_2, Edge_class,
    Positive_high, Positive_low,
    Negative_high, Negative_low,
    All_high, All_low,
    Random_reference_mean,
    all_of(window_cols),
    all_of(diet_cols),
    Spearman_rho_internal, Expected_direction,
    edge_id  )


# 8.7 Quality control 
stopifnot(
  nrow(supp_network_edges) == 73,
  n_distinct(supp_network_edges$edge_id) == 73,
  sum(supp_network_edges$Edge_class == "High-NIG2-specific") == 45,
  sum(supp_network_edges$Edge_class == "Low-NIG2-specific") == 28,
  all(!is.na(supp_network_edges$Spearman_rho_internal)),
  all(!is.na(supp_network_edges$Random_reference_mean)),
  all(!is.na(as.matrix(supp_network_edges[, window_cols]))),
  all(!is.na(as.matrix(supp_network_edges[, diet_cols]))))

# Verify the signed-aware 90/10 classification
stopifnot(all(with(filter(supp_network_edges, Edge_class == "High-NIG2-specific"),
    Positive_high >= 0.90 & All_low <= 0.10 )),
  all(with(filter(supp_network_edges, Edge_class == "Low-NIG2-specific"),
    Positive_low >= 0.90 & All_high <= 0.10 )))

supp_network_edges %>%
  group_by(Edge_class) %>%
  summarise(n_edges = n(),
    n_expected_direction = sum(Expected_direction),
    median_rho = median(Spearman_rho_internal),
    .groups = "drop")


# 8.8 Export supplementary table
output_xlsx <- file.path(table_dir, "Supplementary_Table_Network_Edges.xlsx")

writexl::write_xlsx(list(
    Candidate_edges = supp_network_edges %>% mutate(Edge_class = as.character(Edge_class)),
    Moving_windows = window_metadata),
  path = output_xlsx)

write.csv(supp_network_edges,
          file.path(table_dir, "Supplementary_Table_Network_Edges.csv"),
          row.names = FALSE)

message("Supplementary table saved: ", output_xlsx)
 
# 8.9 Inspect direction-inconsistent candidate associations
gradient_exceptions <- supp_network_edges %>%
  filter(!Expected_direction) %>%
  select(Genus_1, Genus_2, Edge_class,
         Spearman_rho_internal, Expected_direction)

gradient_exceptions

stopifnot(nrow(gradient_exceptions) == 3)


# 9. Tile vs random -------------

## 9.1 -- windows ---------
library(dplyr)
library(tidyr)
library(purrr)
library(writexl)

# step 1. Load existing results
random_window_null_positive <- readRDS(file.path(data_tmp_dir, "network_random_window_positive_stability_null_lambda_all_500.rds"))

supp_network_edges <- read.csv(file.path(table_dir, "Supplementary_Table_Network_Edges.csv"), check.names = FALSE)

# 2. Random reference: 73 edges × 500 random subsets
null_long <- random_window_null_positive$null_stability %>%
  transmute(edge_id = as.character(edge_id),
            iteration = iteration,
            f_null = as.numeric(stability_null))

# 3. Observed frequencies: 73 edges × 14 sliding windows
obs_long <- supp_network_edges %>%
  mutate(edge_id = as.character(edge_id)) %>%
  select(any_of(c("edge_id", "Genus_1", "Genus_2", "Edge_class")),
         matches("^W(0[1-9]|1[0-4])$")) %>%
  pivot_longer(cols = matches("^W(0[1-9]|1[0-4])$"),names_to = "window",values_to = "f_obs") %>%
  mutate(window_id = as.integer(sub("W", "", window)),
         internal_window = window_id %in% 2:13)

# 4. Validate matching and frequency ranges
stopifnot(
  nrow(obs_long) == 73 * 14,
  nrow(null_long) == 73 * 500,
  setequal(obs_long$edge_id, null_long$edge_id),
  all(dplyr::between(obs_long$f_obs, 0, 1)),
  all(dplyr::between(null_long$f_null, 0, 1)))

null_by_edge <- split(null_long$f_null, null_long$edge_id)

## step 2. empirical and logistic tests
# Compare one observed edge-window frequency with its random reference
compare_edge_window <- function(f_obs, f_null, n_subsamples = 50) {
  
  B <- length(f_null)
  null_mean <- mean(f_null)
  
  # A. Empirical two-sided comparison
  p_empirical <- (1 + sum(abs(f_null - null_mean) >= abs(f_obs - null_mean) - 1e-12)) / (B + 1)
  
  # B. Grouped quasibinomial logistic regression
  log_OR <- NA_real_
  p_logistic <- NA_real_
  
  if (length(unique(f_null)) > 1 && f_obs > 0 && f_obs < 1) {
    
    dat <- tibble(selected = round(c(f_null, f_obs) * n_subsamples),
      group = factor(c(rep("Random", B), "Observed"),levels = c("Random", "Observed"))) %>%
      mutate(not_selected = n_subsamples - selected)
    
    fit <- tryCatch(suppressWarnings(glm(cbind(selected, not_selected) ~ group,
            family = quasibinomial(link = "logit"), data = dat)),
      error = function(e) NULL)
    
    if (!is.null(fit) && fit$converged) {
      cf <- summary(fit)$coefficients
      
      if ("groupObserved" %in% rownames(cf)) {
        estimate <- unname(coef(fit)["groupObserved"])
        p_value <- cf["groupObserved", ncol(cf)]
        
        if (is.finite(estimate) && abs(estimate) < 12 && is.finite(p_value)) {
          log_OR <- estimate
          p_logistic <- p_value 
          } }}}
  
  tibble(
    null_mean = null_mean,
    null_sd = sd(f_null),
    null_q025 = unname(quantile(f_null, 0.025)),
    null_q975 = unname(quantile(f_null, 0.975)),
    delta_frequency = f_obs - null_mean,
    p_empirical = p_empirical,
    log_OR = log_OR,
    OR_logistic = exp(log_OR),
    p_logistic = p_logistic )}
# end ----



## step 3. 1022 edge-window combinations
# Run both tests
edge_window_tests <- obs_long %>%
  mutate(test_results = map2(f_obs, edge_id,~ compare_edge_window(.x, null_by_edge[[.y]]) ) ) %>%
  unnest(test_results) %>%
  mutate(
    FDR_empirical = p.adjust(p_empirical, method = "BH"),
    FDR_logistic = p.adjust(p_logistic, method = "BH"),
    empirical_nominal = p_empirical < 0.05,
    logistic_nominal = p_logistic < 0.05,
    empirical_FDR = FDR_empirical < 0.1,
    logistic_FDR = FDR_logistic < 0.1 )

# Focus on the 12 internal sliding windows
internal_tests <- edge_window_tests %>%
  filter(internal_window)


# 1. Within-edge BH correction across 12 internal sliding windows
edge_window_tests_new <- edge_window_tests %>%
  filter(internal_window) %>%
  group_by(edge_id) %>%
  mutate(FDR_empirical_edge = p.adjust(p_empirical, method = "BH")) %>%
  ungroup() %>%
  mutate(window_idx = as.integer(sub("^W", "", as.character(window_id))),
         sig_marker = case_when(
           FDR_empirical_edge < 0.10 ~ "FDR < 0.10",
           p_empirical < 0.05 ~ "Nominal p < 0.05",
           TRUE ~ NA_character_  ) )

# 2. Summary
sig_summary <- edge_window_tests_new %>%
  summarise(
    n_comparisons = n(),
    nominal_p05 = sum(p_empirical < 0.05, na.rm = TRUE),
    FDR_010 = sum(FDR_empirical_edge < 0.10, na.rm = TRUE),
    n_edges_FDR_010 = n_distinct(edge_id[which(FDR_empirical_edge < 0.10)])  )

print(sig_summary)

# 3. Prepare significance annotations
sig_data <- edge_window_tests_new %>%
  select(edge_id, window_idx, p_empirical,
         FDR_empirical_edge, sig_marker)

# 4. Prepare plot data
moving_plot_sig <- candidate_moving_positive_plot

# Recover edge_id if it is not present
if (!"edge_id" %in% names(moving_plot_sig)) {
  
  if (!all(c("edge_id", "edge_label") %in% names(supp_network_edges))) {
    stop("Cannot match edges: an edge_id-to-edge_label mapping is required.")
  }
  
  edge_lookup <- supp_network_edges %>%
    distinct(edge_id, edge_label)
  
  if (anyDuplicated(edge_lookup$edge_label)) {
    stop("edge_label is not unique. Match using the original edge_id instead.")
  }
  
  moving_plot_sig <- moving_plot_sig %>%
    left_join(edge_lookup, by = "edge_label")
}

# Match using edge_id and window index
moving_plot_sig <- moving_plot_sig %>%
  mutate(edge_id = as.character(edge_id),
         window_idx = as.integer(sub("^W", "", as.character(window_id)))) %>%
  left_join(sig_data, by = c("edge_id", "window_idx"))

# Check matching
cat("Matched comparisons:", sum(!is.na(moving_plot_sig$p_empirical)), "\n")
cat("Significance markers:", sum(!is.na(moving_plot_sig$sig_marker)), "\n")

# Extract cells requiring annotations
sig_plot_data <- moving_plot_sig %>%
  filter(!is.na(sig_marker)) %>%
  mutate(sig_marker = factor(sig_marker,levels = c("Nominal p < 0.05", "FDR < 0.10")))


# 5. Add significance markers to the existing heatmap
fig_moving_relative_sig <- fig_moving_relative +
  geom_point(data = sig_plot_data, aes(
    x = factor(window_id, levels = window_labels$window_id),y = edge_label,shape = sig_marker),
    inherit.aes = FALSE,color = "black",size = 2.0, stroke = 0.65) +
  scale_shape_manual(values = c("Nominal p < 0.05" = 1, "FDR < 0.10" = 8),
    name = "Empirical comparison",drop = FALSE) +
  labs(x = "Median NIG2 of sliding window") +
  theme(legend.title = element_text(size = 9),
        legend.text = element_text(size = 8))

fig_moving_relative_sig

# 6. Export
ggsave(file.path(fig_dir, "fig_moving_relative_empirical_sig.png"), fig_moving_relative_sig,width = 8, height = 9, dpi = 300)
ggsave(file.path(fig_dir, "fig_moving_relative_empirical_sig.svg"), fig_moving_relative_sig,width = 8, height = 9)

### test----------
library(dplyr)
library(ggplot2)

# 1. Multiple-testing correction within each edge
window_tests_sig <- edge_window_tests %>%
  filter(internal_window) %>%
  mutate(edge_id = as.character(edge_id),
         window_idx = as.integer(gsub("[^0-9]", "", as.character(window_id)))) %>%
  group_by(edge_id) %>%
  mutate(FDR_empirical_edge = p.adjust(p_empirical, method = "BH"),
         FDR_logistic_edge = p.adjust(p_logistic, method = "BH", n = 12)) %>%
  ungroup() %>%
  mutate(empirical_marker = case_when(
    FDR_empirical_edge < 0.10 ~ "FDR < 0.10",
    p_empirical < 0.05 ~ "Nominal p < 0.05",
    TRUE ~ NA_character_),
    logistic_marker = case_when(
      FDR_logistic_edge < 0.10 ~ "FDR < 0.10",
      p_logistic < 0.05 ~ "Nominal p < 0.05",
      TRUE ~ NA_character_))

# 2. Summary
window_tests_sig %>%
  summarise(
    empirical_nominal = sum(p_empirical < 0.05, na.rm = TRUE),
    empirical_FDR010 = sum(FDR_empirical_edge < 0.10, na.rm = TRUE),
    logistic_nominal = sum(p_logistic < 0.05, na.rm = TRUE),
    logistic_FDR010 = sum(FDR_logistic_edge < 0.10, na.rm = TRUE),
    logistic_unavailable = sum(is.na(p_logistic)) )

# 3. Define x positions with small gaps around endpoint windows
window_positions <- window_labels %>%
  mutate(window_idx = as.integer(gsub("[^0-9]", "", as.character(window_id))),
         x_plot = window_idx + case_when(window_idx == 1 ~ 0, window_idx == 14 ~ 0.8, TRUE ~ 0.4)) %>%
  arrange(window_idx)

# 4. Join annotations with existing heatmap data
moving_plot_tests <- moving_plot_sig %>%
  select(-any_of(c("p_empirical", "FDR_empirical_edge", "sig_marker",
                   "p_logistic", "FDR_logistic_edge"))) %>%
  mutate(edge_id = as.character(edge_id),
    window_idx = as.integer(gsub("[^0-9]", "", as.character(window_id)))) %>%
  left_join(window_positions %>% select(window_idx, x_plot), by = "window_idx") %>%
  left_join(window_tests_sig %>% select(edge_id, window_idx, empirical_marker, logistic_marker, p_logistic),
    by = c("edge_id", "window_idx"))

# Check data matching
stopifnot(
  nrow(moving_plot_tests) == nrow(moving_plot_sig),
  !anyNA(moving_plot_tests$x_plot),
  sum(!is.na(moving_plot_tests$p_logistic)) ==
    sum(!is.na(window_tests_sig$p_logistic)))


# 5. Function for empirical / logistic significance heatmaps
plot_sliding_window_sig <- function(plot_data, method = c("empirical", "logistic")) {
  
  method <- match.arg(method)
  marker_col <- paste0(method, "_marker")
  
  dat <- plot_data %>%
    mutate(sig_marker = factor(.data[[marker_col]],
        levels = c("Nominal p < 0.05", "FDR < 0.10")))
  
  ggplot(dat, aes(x = x_plot,y = edge_label,fill = positive_stability_relative)) +
    geom_tile(width = 0.98, height = 0.98, color = "grey90", linewidth = 0.25) +
    geom_point(data = filter(dat, !is.na(sig_marker)),
      aes(x = x_plot, y = edge_label, shape = sig_marker),
      inherit.aes = FALSE, color = "black", size = 1.8, stroke = 0.6) +
    facet_grid(edge_class_plot ~ ., scales = "free_y", space = "free_y", switch = "y") +
    scale_x_continuous(
      breaks = window_positions$x_plot,
      labels = window_positions$NIG2_label,
      expand = expansion(add = c(0.5, 0.5))) +
    scale_y_discrete(expand = expansion(mult = c(0, 0))) +
    scale_fill_gradient2(low = "#5B8DB8", mid = "#FAFAFA", high = "#D96B5F",
      midpoint = 0, limits = c(-1, 1), breaks = seq(-1, 1, length.out = 5),
      name = "Δ selection frequency\nvs. random windows") +
    scale_shape_manual(values = c("Nominal p < 0.05" = 1, "FDR < 0.10" = 8),
      name = paste0(ifelse(method == "empirical", "Empirical", "Logistic"),"comparison")) +
    labs(x = "Median NIG2 of sliding window", y = NULL) +
    guides(shape = guide_legend(order = 1, override.aes = list(size = 2.5)),
           fill = guide_colorbar(order = 2)) +
    theme_classic(base_size = 10, base_family = "sans") +
    theme(
      strip.background = element_blank(),
      strip.placement = "outside",
      strip.text.y.left = element_text(face = "bold", angle = 90, size = 9),
      axis.title.x = element_text(size = 10, margin = margin(t = 8)),
      axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 8),
      axis.text.y = element_text(size = 7.2, margin = margin(r = 1.5)),
      axis.ticks.y = element_blank(),
      axis.line.y = element_blank(),
      panel.spacing = unit(0.8, "lines"),
      panel.grid = element_blank(),
      legend.title = element_text(size = 9),
      legend.text = element_text(size = 8),
      legend.key.height = unit(1.5, "cm"))
}
## end ----

# 6. Empirical comparison
fig_sliding_empirical <- plot_sliding_window_sig(moving_plot_tests, method = "empirical")

# 7. Logistic comparison
fig_sliding_logistic <- plot_sliding_window_sig(moving_plot_tests, method = "logistic")

fig_sliding_empirical
fig_sliding_logistic

# 8. Export
ggsave(file.path(fig_dir, "fig_sliding_empirical_gap.png"), fig_sliding_empirical, width = 8.5, height = 9, dpi = 300)
ggsave(file.path(fig_dir, "fig_sliding_empirical_gap.svg"), fig_sliding_empirical, width = 8.5, height = 9)

ggsave(file.path(fig_dir, "fig_sliding_logistic_gap.png"), fig_sliding_logistic, width = 8.5, height = 9, dpi = 300)
ggsave(file.path(fig_dir, "fig_sliding_logistic_gap.svg"), fig_sliding_logistic, width = 8.5, height = 9)



fig_sliding_logistic_NA <- fig_sliding_logistic +
  geom_point(data = moving_plot_tests %>%
      filter(window_idx %in% 2:13, is.na(p_logistic)),
    aes(x = x_plot, y = edge_label),
    inherit.aes = FALSE,shape = 4,size = 0.9, stroke = 0.35,color = "grey45")

fig_sliding_logistic_NA

ggsave(file.path(fig_dir, "fig_sliding_logistic_NA.png"), fig_sliding_logistic_NA, width = 8.5, height = 9, dpi =300)

fig_delta_p <- edge_window_tests_new %>%
  mutate(abs_delta = abs(delta_frequency), neglog10_p = -log10(p_empirical)) %>%
  ggplot(aes(x = abs_delta, y = neglog10_p)) +
  geom_point(alpha = 0.5, size = 1.5) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  labs(x = "Absolute selection-frequency deviation",
       y = expression(-log[10]("Empirical p"))) +
  theme_classic(base_size = 11)

fig_delta_p
ggsave(file.path(fig_dir, "fig_delta_p.png"),fig_delta_p, width = 5, height = 5, dpi =300)

library(dplyr)
library(purrr)

# Refit exploratory logistic comparison with continuity correction
logistic_corrected <- function(f_obs, f_null, n_subsamples = 50) {
  
  if (length(f_null) < 2 || anyNA(f_null) ||
      !is.finite(sd(f_null)) || sd(f_null) == 0) return(NA_real_)
  
  frequencies <- c(f_null, f_obs)
  selected <- round(frequencies * n_subsamples)
  
  dat <- tibble(group = factor(c(rep("Random", length(f_null)), "Observed"), levels = c("Random", "Observed")),
    f_adjusted = (selected + 0.5) / (n_subsamples + 1),
    n_adjusted = n_subsamples + 1)
  
  fit <- tryCatch(suppressWarnings(
      glm(f_adjusted ~ group, weights = n_adjusted, family = quasibinomial(link = "logit"), data = dat)),
    error = function(e) NULL)
  
  if (is.null(fit) || !fit$converged) return(NA_real_)
  
  cf <- summary(fit)$coefficients
  if (!"groupObserved" %in% rownames(cf)) return(NA_real_)
  
  p <- cf["groupObserved", ncol(cf)]
  if (is.finite(p)) p else NA_real_
}

# Recalculate across 12 internal sliding windows
logistic_corrected_results <- edge_window_tests_new %>%
  mutate(p_logistic_corrected = map2_dbl(f_obs, edge_id,~ logistic_corrected(.x, null_by_edge[[as.character(.y)]]))) %>%
  group_by(edge_id) %>%
  mutate(FDR_logistic_corrected = p.adjust(p_logistic_corrected, method = "BH", n = 12)) %>%
  ungroup()

# Summary
logistic_corrected_results %>%
  summarise(
    n_comparisons = n(),
    n_tested = sum(!is.na(p_logistic_corrected)),
    n_unavailable = sum(is.na(p_logistic_corrected)),
    nominal_p05 = sum(p_logistic_corrected < 0.05, na.rm = TRUE),
    FDR_010 = sum(FDR_logistic_corrected < 0.10, na.rm = TRUE),
    n_edges_FDR010 = n_distinct(edge_id[which(FDR_logistic_corrected < 0.10)]  ))

# Updated logistic markers: nominal p < 0.05 and within-edge FDR < 0.10
logistic_sig_data <- logistic_corrected_results %>%
  mutate(logistic_marker = case_when(
    FDR_logistic_corrected < 0.10 ~ "FDR < 0.10",
    p_logistic_corrected < 0.05 ~ "Nominal p < 0.05",
    TRUE ~ NA_character_)) %>%
  select(edge_id, window_idx, p_logistic_corrected,FDR_logistic_corrected, logistic_marker)

moving_plot_logistic <- moving_plot_tests %>%
  select(-any_of(c("logistic_marker", "p_logistic_corrected",
                   "FDR_logistic_corrected"))) %>%
  left_join(logistic_sig_data, by = c("edge_id", "window_idx"))

# Check matching
stopifnot(sum(!is.na(moving_plot_logistic$p_logistic_corrected)) == 876)

# Updated logistic heatmap
fig_sliding_logistic_corrected <- plot_sliding_window_sig(moving_plot_logistic, method = "logistic")

fig_sliding_logistic_corrected

ggsave(file.path(fig_dir, "fig_sliding_logistic_corrected.png"), fig_sliding_logistic_corrected, width = 8.5, height = 9, dpi =300)

ggsave(file.path(fig_dir, "fig_sliding_logistic_corrected.svg"), fig_sliding_logistic_corrected, width = 8.5, height = 9)

test_agreement <- logistic_corrected_results %>%
  mutate(empirical_sig = p_empirical < 0.05,  
         logistic_sig = p_logistic_corrected < 0.05)

# Overlap of nominal results
test_agreement %>%
  count(empirical_sig, logistic_sig)

# Examine logistic-significant comparisons
test_agreement %>%
  filter(logistic_sig) %>%
  select(edge_id, window, f_obs, null_mean, delta_frequency,
         p_empirical, p_logistic_corrected,
         FDR_empirical_edge, FDR_logistic_corrected) %>%
  arrange(p_logistic_corrected)



## 9.2 --- diet -----------

# Random dietary-group reference
diet_sizes <- c(Vegan = 34L, Vegetarian = 35L, Omnivore = 35L)
candidate_ids <- unique(as.character(diet_stability_73$edge_id))

stopifnot(
  sum(diet_sizes) == nrow(gen_network),
  nrow(gen_network) == nrow(covar_df),
  length(candidate_ids) == 73
)

# Generate one random three-group partition
random_diet_ids <- function() {
  labels <- sample(rep(names(diet_sizes), times = diet_sizes))
  split(seq_along(labels), factor(labels, levels = names(diet_sizes)))
}
## end ----


# Test the grouping procedure
set.seed(10010)
test_ids <- random_diet_ids()
vapply(test_ids, length, integer(1))


# One random split
ids_random <- random_diet_ids()

random_diet_fits <- lapply(ids_random, function(ids) {
  network_edge_stability(
    genus_data = gen_network[ids, , drop = FALSE],
    metadata = covar_df[ids, covars_diet, drop = FALSE],
    lambda = stars_all$lambda,
    n_subsamples = 50,
    subsample_ratio = 0.8,
    edge_cutoff = 0,
    edge_mode = "all",
    seed = 10010)
})

saveRDS(random_diet_fits, file.path(data_tmp_dir, "random_diet_fits.rds"))
random_diet_fits <- readRDS(file.path(data_tmp_dir, "random_diet_fits.rds"))



# 2026.11.23

# with Function 14

## null distribution
RhpcBLASctl::blas_set_num_threads(1)
RhpcBLASctl::omp_set_num_threads(1)

diet_subset_test <- run_random_diet_subset_null(
  genus_data = gen_network,
  metadata = covar_df,
  covariates = covars_diet,
  candidate_edges = candidate_ids,
  lambda = stars_all$lambda,
  subset_sizes = c(34L, 35L),
  n_iter = 2,
  n_subsamples = 2,
  seed_subset = 10020,
  seed_stability = 10010,
  ncores = 4
)

dim(diet_subset_test$null_stability)

## FORMAL RUN
RhpcBLASctl::blas_set_num_threads(1)
RhpcBLASctl::omp_set_num_threads(1)

tp0 <- proc.time()

random_diet_subset_null <- run_random_diet_subset_null(
  genus_data = gen_network,
  metadata = covar_df,
  covariates = covars_diet,
  candidate_edges = candidate_ids,
  lambda = stars_all$lambda,
  subset_sizes = c(34L, 35L),
  n_iter = 500,
  n_subsamples = 50,
  subsample_ratio = 0.8,
  edge_cutoff = 0,
  seed_subset = 10020,
  seed_stability = 10010,
  ncores = 15
)

tp1 <- proc.time()
tp1 - tp0
# user    system   elapsed 
# 99423.460   404.207  8983.156 

diet_null_stability <- random_diet_subset_null$null_stability

dim(diet_null_stability)

diet_null_stability %>%
  count(subset_size)

saveRDS(random_diet_subset_null, file.path(data_tmp_dir, "network_random_diet_subsets_n34_n35_500.rds"))
random_diet_subset_null <- readRDS(file.path(data_tmp_dir, "network_random_diet_subsets_n34_n35_500.rds"))


# calculation of empirical p
library(dplyr)
library(purrr)

# 1. Summarize sample-size-matched null distributions
diet_null_summary <- diet_null_stability %>%
  group_by(edge_id, subset_size) %>%
  summarise(
    null_mean = mean(positive_stability),
    null_sd = sd(positive_stability),
    null_dist = list(positive_stability),
    .groups = "drop"
  )

# 2. Prepare observed dietary-group frequencies
diet_sizes <- c(Vegan = 34L, Vegetarian = 35L, Omnivore = 35L)

obs_diet <- diet_stability_73 %>%
  transmute(
    edge_id = as.character(edge_id),
    Diet = as.character(Diet),
    subset_size = unname(diet_sizes[Diet]), # 根据 Diet 取 样本量
    f_obs = positive_stability
  )

# 3. Match observed frequencies to null distributions
diet_random_tests <- obs_diet %>%
  left_join(diet_null_summary, by = c("edge_id", "subset_size"))

diet_random_tests %>%
  count(Diet, subset_size)

diet_null_stability %>%
  group_by(subset_size) %>%
  summarise(
    n_iterations = n_distinct(iteration),
    n_edges = n_distinct(edge_id),
    n_records = n(),
    .groups = "drop")

diet_random_tests %>%
  filter(Diet %in% c("Vegetarian", "Omnivore")) %>%
  group_by(edge_id) %>%
  summarise(
    n_null_means = n_distinct(null_mean),
    .groups = "drop"
  ) %>%
  count(n_null_means)



stopifnot(
  nrow(diet_random_tests) == 219,
  !anyNA(diet_random_tests$null_mean),
  all(lengths(diet_random_tests$null_dist) == 500)
)

# 4. Empirical comparisons
diet_random_tests <- diet_random_tests %>%
  mutate(
    delta_random = f_obs - null_mean,
    p_empirical = map2_dbl(f_obs, null_dist, ~ {
      mu <- mean(.y)
      (1 + sum(abs(.y - mu) >= abs(.x - mu) - 1e-12)) /
        (length(.y) + 1)
    })
  ) %>%
  group_by(edge_id) %>%
  mutate(FDR_within_edge = p.adjust(p_empirical, method = "BH")) %>%
  ungroup() %>%
  mutate(
    FDR_global = p.adjust(p_empirical, method = "BH"),
    sig_marker = case_when(
      FDR_within_edge < 0.10 ~ "FDR < 0.10",
      p_empirical < 0.05 ~ "Nominal p < 0.05",
      TRUE ~ NA_character_
    )
  ) %>%
  select(-null_dist)

diet_random_tests %>%
  summarise(
    n_comparisons = n(),
    nominal_p05 = sum(p_empirical < 0.05),
    within_edge_FDR010 = sum(FDR_within_edge < 0.10),
    global_FDR010 = sum(FDR_global < 0.10),
    n_edges_FDR010 = n_distinct(
      edge_id[which(FDR_within_edge < 0.10)]
    )
  )

diet_random_tests %>%
  group_by(Diet) %>%
  summarise(
    nominal_p05 = sum(p_empirical < 0.05),
    FDR_010 = sum(FDR_within_edge < 0.10),
    mean_delta = mean(delta_random),
    .groups = "drop"
  )

library(dplyr)
library(ggplot2)

# 1. Prepare statistical annotations
diet_sig_data <- diet_random_tests %>%
  mutate(
    edge_id = as.character(edge_id),
    Diet = as.character(Diet),
    sig_marker = case_when(
      FDR_within_edge < 0.10 ~ "Within-edge FDR < 0.10",
      p_empirical < 0.05 ~ "Nominal p < 0.05",
      TRUE ~ NA_character_
    )
  ) %>%
  select(edge_id, Diet, f_obs, null_mean, delta_random,
         p_empirical, FDR_within_edge, FDR_global, sig_marker)

# 2. Join with the fixed edge-ordering reference
diet_random_plot <- diet_sig_data %>%
  left_join(
    edge_plot_ref %>%
      mutate(edge_id = as.character(edge_id)),
    by = "edge_id"
  ) %>%
  mutate(Diet = factor(Diet, levels = c("Vegan", "Vegetarian", "Omnivore")))

# 3. QC
stopifnot(
  nrow(diet_random_plot) == 219,
  n_distinct(diet_random_plot$edge_id) == 73,
  !anyNA(diet_random_plot$edge_label_plot),
  !anyNA(diet_random_plot$edge_class_plot),
  !anyNA(diet_random_plot$delta_random),
  all(table(diet_random_plot$edge_id) == 3),
  is.factor(diet_random_plot$edge_label_plot),
  isTRUE(all.equal(diet_random_plot$delta_random,
                   diet_random_plot$f_obs - diet_random_plot$null_mean))
)

table(diet_random_plot$Diet, diet_random_plot$sig_marker, useNA = "ifany")



library(dplyr)
library(ggplot2)

# 1. Recalculate observed diet-centered stability
diet_stability_relative <- diet_stability_73 %>%
  mutate(
    edge_id = as.character(edge_id),
    Diet = as.character(Diet),
    edge_class = as.character(edge_class)
  ) %>%
  group_by(edge_id) %>%
  mutate(
    mean_diet_stability = mean(positive_stability),
    relative_stability = positive_stability - mean_diet_stability
  ) %>%
  ungroup()

# 2. Construct plotting categories directly from observed data
diet_plot_base <- diet_stability_relative %>%
  mutate(
    edge_class_plot = case_when(
      grepl("^high", edge_class, ignore.case = TRUE) ~ "High-NIG2-specific",
      grepl("^low", edge_class, ignore.case = TRUE) ~ "Low-NIG2-specific",
      TRUE ~ NA_character_
    ),
    edge_class_plot = factor(
      edge_class_plot,
      levels = c("High-NIG2-specific", "Low-NIG2-specific")
    ),
    Diet = factor(Diet, levels = c("Vegan", "Vegetarian", "Omnivore"))
  )

# 3. Define a deterministic edge ordering
edge_order <- diet_plot_base %>%
  distinct(edge_id, edge_class_plot) %>%
  arrange(edge_class_plot, edge_id) %>%
  pull(edge_id)

diet_plot_base <- diet_plot_base %>%
  mutate(edge_label_plot = factor(edge_id, levels = rev(edge_order)))

# 4. QC
stopifnot(
  nrow(diet_plot_base) == 219,
  n_distinct(diet_plot_base$edge_id) == 73,
  length(edge_order) == 73,
  !anyNA(diet_plot_base$edge_class_plot),
  !anyNA(diet_plot_base$edge_label_plot),
  all(table(diet_plot_base$edge_id) == 3)
)

table(diet_plot_base$edge_class_plot)


## use the same edge order as sliding windows

# 1. Build a fixed edge reference from sliding-window plotting data
stopifnot(
  all(c("edge_id", "edge_label", "edge_class_plot") %in%
        colnames(candidate_moving_positive_plot))
)

edge_plot_ref <- candidate_moving_positive_plot %>%
  dplyr::select(edge_id, edge_label, edge_class_plot) %>%
  distinct()

# 2. Recover the order used by ggplot2
# Character labels are displayed in sorted order by default
edge_levels <- if (is.factor(edge_plot_ref$edge_label)) {
  levels(edge_plot_ref$edge_label)
} else {
  sort(unique(edge_plot_ref$edge_label))
}

class_levels <- if (is.factor(edge_plot_ref$edge_class_plot)) {
  levels(edge_plot_ref$edge_class_plot)
} else {
  sort(unique(edge_plot_ref$edge_class_plot))
}

# 3. Explicitly define factor levels
edge_plot_ref <- edge_plot_ref %>%
  mutate(
    edge_label_plot = factor(edge_label, levels = edge_levels),
    edge_class_plot = factor(edge_class_plot, levels = class_levels)
  ) %>%
  select(edge_id, edge_label_plot, edge_class_plot)


saveRDS(edge_plot_ref,file.path(data_tmp_dir, "network_73_edge_plot_reference.rds"))

# 4. QC
stopifnot(
  nrow(edge_plot_ref) == 73,
  !anyDuplicated(edge_plot_ref$edge_id),
  !anyNA(edge_plot_ref$edge_label_plot),
  !anyNA(edge_plot_ref$edge_class_plot),
  is.factor(edge_plot_ref$edge_label_plot)
)

table(edge_plot_ref$edge_class_plot)

# 5. Join empirical results with the fixed edge reference
diet_random_plot <- diet_random_tests %>%
  mutate(edge_id = as.character(edge_id),  Diet = as.character(Diet)) %>%
  left_join(edge_plot_ref, by = "edge_id") %>%
  mutate(Diet = factor(Diet, levels = c("Vegan", "Vegetarian", "Omnivore")),
         sig_marker = case_when(FDR_within_edge < 0.10 ~ "FDR < 0.10",  
                                p_empirical < 0.05 ~ "Nominal p < 0.05",
                                TRUE ~ NA_character_  ))

# 6. QC
stopifnot(
  nrow(diet_random_plot) == 219,
  n_distinct(diet_random_plot$edge_id) == 73,
  !anyNA(diet_random_plot$edge_label_plot),
  !anyNA(diet_random_plot$edge_class_plot),
  !anyNA(diet_random_plot$delta_random),
  identical(levels(diet_random_plot$edge_label_plot),
            levels(edge_plot_ref$edge_label_plot)),
  sum(diet_random_plot$p_empirical < 0.05) == 11,
  sum(diet_random_plot$FDR_within_edge < 0.10) == 7
)

# 7. Dietary-group empirical heatmap
fig_diet_random_sig <- ggplot(diet_random_plot, aes(x = Diet, y = edge_label_plot, fill = delta_random)) +
  geom_tile(color = "grey90", linewidth = 0.25) +
  geom_point(data = filter(diet_random_plot, !is.na(sig_marker)),
             aes(shape = sig_marker),color = "black", size = 1.9, stroke = 0.65) +
  facet_grid(edge_class_plot ~ ., scales = "free_y",space = "free_y", switch = "y") +
  scale_fill_gradient2(low = "#4055A4", mid = "#FAFAFA",high = "#C13D72", midpoint = 0,
    limits = c(-1, 1),breaks = seq(-1, 1, length.out = 5),
    labels = scales::label_number(accuracy = 0.1),
    name = "Δ selection frequency\nvs. random subsets") +
  scale_shape_manual(values = c("Nominal p < 0.05" = 1, "FDR < 0.10" = 8),
                     name = "Empirical comparison") +
  scale_x_discrete(limits = c("Vegan", "Vegetarian", "Omnivore")) +
  scale_y_discrete(labels = function(x) gsub("|||", " – ", x, fixed = TRUE),
                   expand = expansion(add = 0)) +
  labs(x = "Dietary group", y = NULL) +
  guides(shape = guide_legend(order = 1, override.aes = list(size = 2.5)),
         fill = guide_colorbar(order = 2)) +
  theme_classic(base_size = 10, base_family = "sans") +
  theme(
    strip.background = element_blank(),
    strip.placement = "outside",
    strip.text.y.left = element_text(face = "bold", angle = 90, size = 9),
    axis.title.x = element_text(size = 10, margin = margin(t = 8)),
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 8),
    axis.text.y = element_text(size = 7, margin = margin(r = 3)),
    axis.ticks.y = element_blank(),
    axis.line.y = element_blank(),
    panel.spacing = unit(0.8, "lines"),
    legend.title = element_text(size = 9),
    legend.text = element_text(size = 8),
    legend.key.height = unit(1.5, "cm") )

fig_diet_random_sig

ggsave(file.path(fig_dir, "fig_diet_random_sig.png"),fig_diet_random_sig, width = 6.6, height = 9, dpi = 300)

ggsave(file.path(fig_dir, "fig_diet_random_sig.svg"),fig_diet_random_sig, width = 6.6, height = 9)



## 9.2.--- clean----
## 9.2 Dietary-group edge stability: random-subset comparisons --------

library(dplyr)
library(purrr)
library(ggplot2)


### 9.2.1 Parameters and candidate edges ---------------------------------

diet_sizes <- c(Vegan = 34L, Vegetarian = 35L, Omnivore = 35L)
candidate_ids <- unique(as.character(diet_stability_73$edge_id))

stopifnot(
  sum(diet_sizes) == nrow(gen_network),
  identical(rownames(gen_network), rownames(covar_df)),
  length(candidate_ids) == 73
)


### 9.2.2 Sample-size-matched random-subset null --------------------------
# Vegan: n = 34; vegetarian and omnivore: n = 35.
# Each subset: 50 × 80% subsampling, pooled StARS lambda.
# Function 14: run_random_diet_subset_null().
# Reuse saved results; compute only if the RDS file is absent.

diet_null_file <- file.path(data_tmp_dir, "network_random_diet_subsets_n34_n35_500.rds")

if (!file.exists(diet_null_file)) {
  RhpcBLASctl::blas_set_num_threads(1)
  RhpcBLASctl::omp_set_num_threads(1)
  
  random_diet_subset_null <- run_random_diet_subset_null(
    genus_data = gen_network, metadata = covar_df,
    covariates = covars_diet, candidate_edges = candidate_ids,
    lambda = stars_all$lambda, subset_sizes = c(34L, 35L),
    n_iter = 500, n_subsamples = 50, subsample_ratio = 0.8,
    edge_cutoff = 0, seed_subset = 10020,
    seed_stability = 10010, ncores = 15
  )
  
  saveRDS(random_diet_subset_null, diet_null_file)
}

random_diet_subset_null <- readRDS(diet_null_file)

diet_null_stability <- random_diet_subset_null$null_stability %>%
  mutate(edge_id = as.character(edge_id))

# QC: 500 random subsets × 73 candidate edges for each sample size
stopifnot(
  nrow(diet_null_stability) == 500 * 2 * 73,
  setequal(unique(diet_null_stability$subset_size), c(34L, 35L)),
  setequal(unique(diet_null_stability$edge_id), candidate_ids),
  all(table(diet_null_stability$subset_size,
            diet_null_stability$edge_id) == 500),
  isTRUE(all.equal(random_diet_subset_null$parameters$lambda,
                   stars_all$lambda)),
  random_diet_subset_null$parameters$n_subsamples == 50
)


### 9.2.3 Empirical comparisons and multiple testing ---------------------
# Compare observed positive-edge selection frequencies with random
# subsets of matching size, using two-sided null-centered empirical p.
# BH correction: within each edge (3 tests) and globally (219 tests).

diet_null_summary <- diet_null_stability %>%
  group_by(edge_id, subset_size) %>%
  summarise(
    null_mean = mean(positive_stability),
    null_dist = list(positive_stability),
    .groups = "drop"
  )

diet_random_tests <- diet_stability_73 %>%
  transmute(
    edge_id = as.character(edge_id),
    Diet = as.character(Diet),
    subset_size = unname(diet_sizes[Diet]),
    f_obs = positive_stability
  ) %>%
  left_join(diet_null_summary, by = c("edge_id", "subset_size"))

# QC: 73 edges × 3 dietary groups, correctly matched null distributions
stopifnot(
  nrow(diet_random_tests) == 219,
  all(table(diet_random_tests$edge_id) == 3),
  all(diet_random_tests$subset_size ==
        unname(diet_sizes[diet_random_tests$Diet])),
  !anyNA(diet_random_tests$null_mean),
  all(lengths(diet_random_tests$null_dist) == 500)
)

diet_random_tests <- diet_random_tests %>%
  mutate(
    delta_random = f_obs - null_mean,
    p_empirical = map2_dbl(f_obs, null_dist, ~ {
      mu <- mean(.y)
      (1 + sum(abs(.y - mu) >= abs(.x - mu) - 1e-12)) /
        (length(.y) + 1)
    })
  ) %>%
  group_by(edge_id) %>%
  mutate(FDR_within_edge = p.adjust(p_empirical, method = "BH")) %>%
  ungroup() %>%
  mutate(
    FDR_global = p.adjust(p_empirical, method = "BH"),
    sig_marker = case_when(
      FDR_within_edge < 0.10 ~ "FDR < 0.10",
      p_empirical < 0.05 ~ "Nominal p < 0.05",
      TRUE ~ NA_character_
    )
  ) %>%
  select(-null_dist)

# Overall and group-specific summaries
diet_random_tests %>%
  summarise(
    n_comparisons = n(),
    nominal_p05 = sum(p_empirical < 0.05),
    within_edge_FDR010 = sum(FDR_within_edge < 0.10),
    global_FDR010 = sum(FDR_global < 0.10),
    n_edges_FDR010 = n_distinct(edge_id[FDR_within_edge < 0.10])
  )

diet_random_tests %>%
  group_by(Diet) %>%
  summarise(
    nominal_p05 = sum(p_empirical < 0.05),
    FDR_010 = sum(FDR_within_edge < 0.10),
    mean_delta = mean(delta_random),
    .groups = "drop"
  )

saveRDS(diet_random_tests,
        file.path(data_tmp_dir, "network_diet_empirical_tests_219.rds"))


### 9.2.4 Shared edge ordering and plotting data -------------------------
# Reuse edge labels, ordering and classes from the sliding-window data.
# Do not extract data from ggplot objects or reorder by edge_id.

stopifnot(
  all(c("edge_id", "edge_label", "edge_class_plot") %in%
        names(candidate_moving_positive_plot))
)

edge_levels <- if (is.factor(candidate_moving_positive_plot$edge_label)) {
  levels(candidate_moving_positive_plot$edge_label)
} else {
  sort(unique(as.character(candidate_moving_positive_plot$edge_label)))
}

class_levels <- if (is.factor(candidate_moving_positive_plot$edge_class_plot)) {
  levels(candidate_moving_positive_plot$edge_class_plot)
} else {
  sort(unique(as.character(candidate_moving_positive_plot$edge_class_plot)))
}

edge_plot_ref <- candidate_moving_positive_plot %>%
  transmute(
    edge_id = as.character(edge_id),
    edge_label_plot = factor(as.character(edge_label), levels = edge_levels),
    edge_class_plot = factor(as.character(edge_class_plot), levels = class_levels)
  ) %>%
  distinct()

stopifnot(
  nrow(edge_plot_ref) == 73,
  !anyDuplicated(edge_plot_ref$edge_id),
  !anyNA(edge_plot_ref$edge_label_plot),
  !anyNA(edge_plot_ref$edge_class_plot),
  setequal(edge_plot_ref$edge_id, candidate_ids)
)

diet_random_plot <- diet_random_tests %>%
  left_join(edge_plot_ref, by = "edge_id") %>%
  mutate(
    Diet = factor(Diet, levels = c("Vegan", "Vegetarian", "Omnivore")),
    sig_marker = factor(sig_marker,
                        levels = c("Nominal p < 0.05", "FDR < 0.10"))
  )

stopifnot(
  nrow(diet_random_plot) == 219,
  !anyNA(diet_random_plot$edge_label_plot),
  !anyNA(diet_random_plot$edge_class_plot),
  !anyNA(diet_random_plot$delta_random)
)

table(diet_random_plot$Diet, diet_random_plot$sig_marker, useNA = "ifany")


### 9.2.5 Dietary-group empirical heatmap --------------------------------
# Fill: observed frequency minus the matched random-subset mean.
# ○ Nominal empirical p < 0.05; * within-edge BH-FDR < 0.10.
# Neither annotation implies global FDR significance.

fig_diet_random_sig <- ggplot(
  diet_random_plot,
  aes(x = Diet, y = edge_label_plot, fill = delta_random)
) +
  geom_tile(color = "grey90", linewidth = 0.25) +
  geom_point(
    data = filter(diet_random_plot, !is.na(sig_marker)),
    aes(shape = sig_marker),
    color = "black", size = 1.9, stroke = 0.65
  ) +
  facet_grid(
    edge_class_plot ~ ., scales = "free_y",
    space = "free_y", switch = "y"
  ) +
  scale_fill_gradient2(
    low = "#4055A4", mid = "#FAFAFA", high = "#C13D72",
    midpoint = 0, limits = c(-1, 1),
    breaks = seq(-1, 1, length.out = 5),
    labels = scales::label_number(accuracy = 0.1),
    name = "Δ selection frequency\nvs. random subsets"
  ) +
  scale_shape_manual(
    values = c("Nominal p < 0.05" = 1, "FDR < 0.10" = 8),
    name = "Empirical comparison"
  ) +
  scale_x_discrete(limits = c("Vegan", "Vegetarian", "Omnivore")) +
  scale_y_discrete(
    labels = function(x) gsub("|||", " – ", x, fixed = TRUE),
    expand = expansion(mult = c(0, 0))
  ) +
  labs(x = "Dietary group", y = NULL) +
  guides(
    shape = guide_legend(order = 1, override.aes = list(size = 2.5)),
    fill = guide_colorbar(order = 2)
  ) +
  theme_classic(base_size = 10, base_family = "sans") +
  theme(
    strip.background = element_blank(),
    strip.placement = "outside",
    strip.text.y.left = element_text(face = "bold", angle = 90, size = 9),
    axis.title.x = element_text(size = 10, margin = margin(t = 8)),
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 8),
    axis.text.y = element_text(size = 7, margin = margin(r = 3)),
    axis.ticks.y = element_blank(),
    axis.line.y = element_blank(),
    panel.spacing = grid::unit(0.8, "lines"),
    legend.title = element_text(size = 9),
    legend.text = element_text(size = 8),
    legend.key.height = grid::unit(1.5, "cm")
  )

fig_diet_random_sig

ggsave(file.path(fig_dir, "fig_diet_random_sig.png"),
       fig_diet_random_sig, width = 6.6, height = 9, dpi = 300)
ggsave(file.path(fig_dir, "fig_diet_random_sig.svg"),
       fig_diet_random_sig, width = 6.6, height = 9)






