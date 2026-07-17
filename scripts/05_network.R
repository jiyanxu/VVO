# 05_network.R

# Title:        Network inference and comparison
# Description:  metadata-adjusted Gaussian graphical model framework, 
#               with the sparsity parameter λ selected by StARS-based stability selection,
#               topology and stability of edges based on subsampling
# Author:       Jiyan Xu
# Date:         2026-06-04
# Project:      VVO
# Input:      
#   - data/input/gen_abund.rds
#   - data/tmp/metadata_reps_pca.rds
# Output:  
#   - data/tmp/stars_all.rds
#   - res/fig/p_stars.svg
#   - res/fig/topology.svg
#   - res/fig/p_rewire_linear_th005.svg
#   - res/fig/p_eigen_th005.svg
#   - res/fig/p_prev.svg
#   - res/fig/p_abund.svg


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
library(huge)
library(glasso)
library(pulsar)
library(SPRING)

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
set.seed(10010)

## functions

## Function 1-------------

prepare_network_matrix <- function(genus_data, metadata = NULL){
  library(dplyr)
  genus_mclr <- mclr(genus_data)
  if(!is.null(metadata)){metadata <- metadata %>% mutate(across(everything(), as.numeric))
  X <- cbind(genus_mclr, metadata)
  } else {
    X <- genus_mclr
  }
  X <- as.matrix(X)
  storage.mode(X) <- "numeric"
  
  keep_var <- apply(X, 2, sd, na.rm = TRUE) > 0
  X <- X[, keep_var, drop = FALSE]
  
  return(X)
}

## end--------------------

## Function 2----------------------
# from Maya
pulsar_mod <- function(data, fun = huge::huge, fargs = list(), criterion = c("stars"),
                       thresh = 0.1, subsample.ratio = NULL, rep.num = 20,seed = NULL,
                       lb.stars = FALSE, ub.stars = FALSE, ncores = 1, refit = TRUE){
  library(pulsar)
  library(huge)
  
  gcinfo(FALSE)
  
  n <- nrow(data)
  p <- ncol(data)
  
  pulsar:::.lamcheck(fargs$lambda)
  
  nlams <- length(fargs$lambda)
  
  knowncrits <- c("stars", "diss", "estrada", "gcd", "nc", "sufficiency")
  pulsar:::.critcheck0(criterion, knowncrits)
  
  subsample.ratio <- pulsar:::.ratcheck(subsample.ratio, n)
  
  if(!is.null(seed)) set.seed(seed)
  
  ind.sample <- replicate(
    rep.num,
    sample(
      c(1L:n),
      floor(n * subsample.ratio),
      replace = FALSE
    ),
    simplify = FALSE
  )
  
  if(refit){
    tmp <- 1L:n
    attr(tmp, "full") <- TRUE
    ind.sample <- c(list(tmp), ind.sample)
  }
  
  if(!is.null(seed)) set.seed(NULL)
  
  estFun <- function(ind.sample, fargs){
    tmp <- do.call(
      fun,
      c(fargs, list(data = data[ind.sample, , drop = FALSE]))
    )
    
    if(!("path" %in% names(tmp))){
      stop("Error: expected data structure with 'path' member")
    }
    
    if(isTRUE(attr(ind.sample, "full"))){
      return(tmp)
    } else {
      return(tmp$path)
    }
  }
  
  if(lb.stars){
    if(!("stars" %in% criterion)){
      stop("Lower/Upper bound method must be used with StARS")
    }
    minN <- 2L + refit
  } else {
    minN <- rep.num + refit
  }
  
  isamp <- ind.sample[1L:minN]
  
  premerge <- pulsar:::.try_mclapply(
    isamp,
    estFun,
    fargs = fargs,
    mc.cores = ncores,
    mc.preschedule = FALSE,
    pass.errors = !lb.stars
  )
  
  errors <- attr(premerge, "errors")
  
  rep.num <- rep.num - ifelse(
    refit,
    sum(errors[-1]),
    sum(errors)
  )
  
  if(refit){
    fullmodel <- premerge[[1]]
    premerge <- premerge[-1]
    minN <- minN - 1
  } else {
    fullmodel <- NULL
  }
  
  if(lb.stars){
    
    lb.premerge <- premerge
    
    lb.premerge.reord <- lapply(
      1L:nlams,
      function(i){
        lapply(
          1L:minN,
          function(j){
            lb.premerge[[j]][[i]]
          }
        )
      }
    )
    
    lb.est <- pulsar:::stars.stability(
      lb.premerge.reord,
      thresh,
      minN,
      p
    )
    
    if(lb.est$opt.index == 1){
      warning("Accurate lower bound could not be determined with the first 2 subsamples")
    }
    
    if(ub.stars){
      pmean <- sapply(
        lb.est$merge,
        function(x){
          sum(x) / (p * (p - 1))
        }
      )
      
      ub.summary <- cummax(4 * pmean * (1 - pmean))
      tmpub <- pulsar:::.starsind(ub.summary, thresh, 1)
      
      if(any(ub.summary == 0)){
        ub.index <- max(tmpub, max(which(ub.summary == 0)) + 1)
      } else {
        ub.index <- max(tmpub, 1)
      }
      
    } else {
      ub.index <- 1
    }
    
    fargs$lambda <- fargs$lambda[ub.index:lb.est$opt.index]
    nlams <- length(fargs$lambda)
    
    lb.premerge <- lapply(
      lb.premerge,
      function(ppm){
        ppm[ub.index:lb.est$opt.index]
      }
    )
    
    isamp <- ind.sample[-(1L:(minN + refit))]
    
    tmp <- pulsar:::.try_mclapply(
      isamp,
      estFun,
      fargs = fargs,
      mc.cores = ncores,
      mc.preschedule = FALSE
    )
    
    rep.num <- rep.num - sum(attr(tmp, "errors"))
    
    premerge <- c(lb.premerge, tmp)
  }
  
  premerge.reord <- pulsar:::.tlist(
    premerge,
    nlams,
    rep.num
  )
  
  rm(premerge)
  gc()
  
  est <- list()
  
  for(i in seq_along(criterion)){
    
    crit <- criterion[i]
    
    if(crit == "stars"){
      
      est$stars <- pulsar:::stars.stability(
        premerge.reord,
        thresh,
        rep.num,
        p
      )
      
    } else if(crit == "diss"){
      
      est$diss <- pulsar:::diss.stability(
        premerge.reord,
        thresh,
        rep.num,
        p,
        nlams
      )
      
    } else if(crit == "estrada"){
      
      if(!("stars" %in% criterion)){
        warning("Need StARS for computing Estrada classes... not run")
      } else {
        est$estrada <- pulsar:::estrada.stability(
          est$stars$merge,
          thresh,
          rep.num,
          p,
          nlams
        )
      }
      
    } else if(crit == "sufficiency"){
      
      if(!("stars" %in% criterion)){
        warning("Need StARS for computing sufficiency... not run")
      } else {
        est$sufficiency <- pulsar:::sufficiency(
          est$stars$merge,
          rep.num,
          p,
          nlams
        )
      }
      
    } else if(crit == "gcd"){
      
      est$gcd <- pulsar:::gcd.stability(
        premerge.reord,
        thresh,
        rep.num,
        p,
        nlams
      )
      
    } else if(crit == "nc"){
      
      est$nc <- pulsar:::nc.stability(
        premerge.reord,
        thresh,
        rep.num,
        p,
        nlams
      )
    }
  }
  
  if(lb.stars){
    
    find <- seq_along(lb.est$summary)
    pind <- ub.index:lb.est$opt.index
    pinv <- setdiff(find, pind)
    
    tmpsumm <- vector("numeric", length(lb.est$summary))
    tmpsumm[pinv] <- lb.est$summary[pinv]
    tmpsumm[pind] <- est$stars$summary
    est$stars$summary <- tmpsumm
    
    tmpmerg <- vector("list", length(lb.est$summary))
    tmpmerg[pinv] <- lb.est$merge[pinv]
    tmpmerg[pind] <- est$stars$merge
    est$stars$merge <- tmpmerg
    
    est$stars$lb.index <- lb.est$opt.index
    est$stars$ub.index <- ub.index
    est$stars$opt.index <- est$stars$opt.index + ub.index - 1L
  }
  
  if("stars" %in% criterion){
    
    if(est$stars$opt.index == 1){
      
      direction <- if(any(est$stars$summary >= 0.1)){
        "larger"
      } else {
        "smaller"
      }
      
      warning(
        paste(
          "Optimal lambda may be",
          direction,
          "than the supplied values"
        )
      )
    }
  }
  
  est$call <- match.call()
  est$envir <- parent.frame()
  est$est <- fullmodel
  est$subsamples <- list(
    ind.sample = ind.sample,
    used_samples = isamp
  )
  
  structure(est, class = "pulsar")
}

## end--------------------------------

## Function 3-------------------------
select_lambda_stars <- function(X,lambda.min.ratio = 0.05, nlambda = 30, rep.num = 50,
                                subsample.ratio = 0.8, thresh = 0.1,  seed = 10010,
                                ncores = 1, edge_cutoff = 0){
  
  library(huge)
  library(glasso)
  library(pulsar)
  
  ## estimator used by pulsar/StARS
  glasso_skeptic_path_local <- function(data, lambda, edge_cutoff = 0, verbose = FALSE){
    # precision matrix -> partial correlation matrix
    precision_to_pcor <- function(precision_mat){
      d <- sqrt(diag(precision_mat))
      pcor <- -precision_mat / outer(d, d)
      diag(pcor) <- 0
      pcor
    }
    
    S <- huge::huge.npn(data, npn.func = "skeptic", verbose = FALSE)
    S <- as.matrix(S)
    diag(S) <- 1
    path <- vector("list", length(lambda))
    
    for(k in seq_along(lambda)){
      fit <- glasso::glasso(s = S,  rho = lambda[k] )
      pcor <- precision_to_pcor(fit$wi)
      adj <- matrix(0,nrow = ncol(data),ncol = ncol(data))
      
      adj[pcor > edge_cutoff] <- 1
      diag(adj) <- 0
      
      rownames(adj) <- colnames(data)
      colnames(adj) <- colnames(data)
      
      path[[k]] <- adj
    }
    
    list(path = path,
      lambda = lambda )
  }
  
  p <- ncol(X)
  
  S0 <- huge::huge.npn(X, npn.func = "skeptic", verbose = FALSE )
  
  S0 <- as.matrix(S0)
  diag(S0) <- 1
  
  lambda.max <- max(abs(S0 - diag(p)), na.rm = TRUE)
  lambda.min <- lambda.min.ratio * lambda.max
  
  lambdaseq <- exp(seq(log(lambda.max),log(lambda.min),length.out = nlambda) )
  
  out_stars <- pulsar_mod(data = X, fun = glasso_skeptic_path_local,
    fargs = list(lambda = lambdaseq, edge_cutoff = edge_cutoff, verbose = FALSE),
    criterion = "stars", thresh = thresh, subsample.ratio = subsample.ratio,
    rep.num = rep.num, seed = seed, ncores = ncores,refit = TRUE)
  
  lambda_stars <- lambdaseq[out_stars$stars$opt.index]
  subsample_indices <- out_stars$subsamples[[1]]
  
  return(
    list(
      lambda = lambda_stars,
      lambdaseq = lambdaseq,
      stars = out_stars,
      stars_summary = out_stars$stars$summary,
      opt.index = out_stars$stars$opt.index,
      subsample_indices = subsample_indices,
      parameters = list(
        lambda.min.ratio = lambda.min.ratio,
        nlambda = nlambda,
        rep.num = rep.num,
        subsample.ratio = subsample.ratio,
        thresh = thresh,
        seed = seed,
        edge_cutoff = edge_cutoff
      )
    )
  )
}

## end--------------------------------

## Function 4-------------------------------

run_network <- function(genus_data, metadata = NULL,
                        lambda, edge_cutoff = 0,
                        n_subsamples = 50, subsample_ratio = 0.8,
                        seed = 10010){
  
  library(dplyr)
  library(tibble)
  library(igraph)
  library(glasso)
  library(huge)
  
  if(missing(lambda) || is.null(lambda)){
    stop("lambda must be provided. Use select_lambda_stars() first, then pass the selected lambda here.")
  }
  
  set.seed(seed)
  
  ## helper: precision matrix -> partial correlation matrix
  precision_to_pcor <- function(precision_mat){
    d <- sqrt(diag(precision_mat))
    pcor <- -precision_mat / outer(d, d)
    diag(pcor) <- 0
    pcor
  }
  
  ## helper: partial correlation matrix -> weighted graph
  pcor_to_graph <- function(pcor_mat, positive_only = TRUE, edge_cutoff = 0){
    
    adj <- pcor_mat
    diag(adj) <- 0
    
    if(positive_only){
      adj[adj <= edge_cutoff] <- 0
    } else {
      adj[abs(adj) <= edge_cutoff] <- 0
    }
    
    graph_from_adjacency_matrix(
      adj,
      mode = "undirected",
      weighted = TRUE,
      diag = FALSE
    )
  }
  
  cat("========== NETWORK ANALYSIS: FIXED StARS LAMBDA ==========\n")
  cat("Using fixed lambda:", lambda, "\n")
  cat("Edge definition: positive partial correlation\n")
  
  ## prepare data matrix
  genus_filt <- genus_data
  cat(ncol(genus_filt), "taxa retained\n")
  
  cat("Applying mclr transformation...\n")
  genus_mclr <- mclr(genus_filt)
  
  if(!is.null(metadata)){
    metadata <- metadata %>%
      mutate(across(everything(), as.numeric))
    
    X <- cbind(genus_mclr, metadata)
  } else {
    X <- genus_mclr
  }
  
  X <- as.matrix(X)
  storage.mode(X) <- "numeric"
  
  keep_var <- apply(X, 2, sd, na.rm = TRUE) > 0
  X <- X[, keep_var, drop = FALSE]
  
  cat(nrow(X), "samples\n")
  cat(ncol(X), "variables\n")
  
  ## final full-data network
  cat("Estimating nonparanormal skeptic correlation matrix on full data...\n")
  
  S_final <- huge::huge.npn(X, npn.func = "skeptic", verbose = FALSE)
  
  S_final <- as.matrix(S_final)
  diag(S_final) <- 1
  rownames(S_final) <- colnames(X)
  colnames(S_final) <- colnames(X)
  
  cat("Running graphical lasso on full data...\n")
  
  glasso_final <- glasso::glasso(s = S_final, rho = lambda)
  
  precision_final <- glasso_final$wi
  rownames(precision_final) <- colnames(X)
  colnames(precision_final) <- colnames(X)
  
  pcor_final <- precision_to_pcor(precision_final)
  rownames(pcor_final) <- colnames(X)
  colnames(pcor_final) <- colnames(X)
  
  g_final <- pcor_to_graph(pcor_final,positive_only = TRUE,edge_cutoff = edge_cutoff)
  
  cat("Final positive partial-correlation network:\n")
  cat("Edges:", ecount(g_final), "\n")
  cat("Mean degree:", round(mean(degree(g_final)), 2), "\n")
  cat("Largest component:", ifelse(ecount(g_final) > 0, max(components(g_final)$csize), 0), "\n")
  
  ## repeated subsampling
  cat("Running repeated subsampling...\n")
  
  sample_ids <- rownames(X)
  
  graph_list <- vector("list", n_subsamples)
  subsample_ids_list <- vector("list", n_subsamples)
  
  for(i in seq_len(n_subsamples)){
    cat("Subsample:", i, "\n")
    subsamp_ids <- sample(
      sample_ids,
      size = floor(length(sample_ids) * subsample_ratio),
      replace = FALSE
    )
    
    subsample_ids_list[[i]] <- subsamp_ids
    
    X_sub <- X[subsamp_ids, , drop = FALSE]
    
    S_sub <- huge::huge.npn(X_sub,npn.func = "skeptic", verbose = FALSE)
    
    S_sub <- as.matrix(S_sub)
    diag(S_sub) <- 1
    rownames(S_sub) <- colnames(X)
    colnames(S_sub) <- colnames(X)
    
    glasso_sub <- glasso::glasso(s = S_sub, rho = lambda)
    
    precision_sub <- glasso_sub$wi
    
    pcor_sub <- precision_to_pcor(precision_sub)
    rownames(pcor_sub) <- colnames(X)
    colnames(pcor_sub) <- colnames(X)
    
    g_sub <- pcor_to_graph(pcor_sub,positive_only = TRUE, edge_cutoff = edge_cutoff)
    
    graph_list[[i]] <- g_sub
  }
  
  cat("Analysis complete.\n")
  
  return(
    list(
      graph_final = g_final,
      graph_subsamples = graph_list,
      subsample_ids = subsample_ids_list,
      
      partial_cor_final = pcor_final,
      precision_final = precision_final,
      correlation_final = S_final,
      
      lambda = lambda,
      
      taxa_kept = colnames(genus_filt),
      variables_kept = colnames(X),
      
      X = X,
      
      parameters = list(
        lambda = lambda,
        edge_cutoff = edge_cutoff,
        n_subsamples = n_subsamples,
        subsample_ratio = subsample_ratio,
        seed = seed,
        edge_definition = "positive partial correlation from graphical lasso",
        npn_func = "skeptic",
        lambda_selection = "StARS / fixed lambda"
      )
    )
  )
}


## end ---------------


## Function 5.-----------
network_characterization_microbe <- function(fit){
  
  library(dplyr)
  library(tibble)
  library(igraph)
  
  cat("========== MICROBE-ONLY NETWORK CHARACTERIZATION ==========\n")
  
  microbe_nodes <- intersect(fit$taxa_kept, V(fit$graph_final)$name)
  
  cat(length(microbe_nodes), "microbial nodes retained in graph\n")
  
  ## helpers
  extract_microbe_graph <- function(g, microbe_nodes){
    induced_subgraph(
      g,
      vids = V(g)[name %in% microbe_nodes]
    )
  }
  
  safe_modularity <- function(g){
    if(ecount(g) == 0){
      return(NA_real_)
    }
    
    modularity(
      cluster_louvain(
        g,
        weights = E(g)$weight
      )
    )
  }
  
  safe_lcc <- function(g){
    comp <- components(g)
    
    if(length(comp$csize) == 0){
      return(0)
    }
    
    max(comp$csize)
  }
  
  standardize_edge_df <- function(edge_df){
    if(nrow(edge_df) == 0){
      return(
        tibble(
          from = character(),
          to = character(),
          weight = numeric()
        )
      )
    }
    
    edge_df %>%
      mutate(
        node1 = pmin(from, to),
        node2 = pmax(from, to)
      ) %>%
      dplyr::select(-from, -to) %>%
      rename(
        from = node1,
        to = node2
      ) %>%
      relocate(from, to)
  }
  
  ## microbe-only final network
  g_final_microbe <- extract_microbe_graph(
    fit$graph_final,
    microbe_nodes
  )
  
  topology_summary <- tibble(
    n_nodes = vcount(g_final_microbe),
    n_edges = ecount(g_final_microbe),
    mean_degree = mean(degree(g_final_microbe)),
    density = edge_density(g_final_microbe),
    modularity = safe_modularity(g_final_microbe),
    lcc_size = safe_lcc(g_final_microbe)
  )
  
  ## microbe-only subsample graphs
  graph_microbe_subsamples <- lapply(
    fit$graph_subsamples,
    extract_microbe_graph,
    microbe_nodes = microbe_nodes
  )
  
  n_subsamples <- length(graph_microbe_subsamples)
  
  centrality_list <- vector("list", n_subsamples)
  edge_list <- vector("list", n_subsamples)
  topology_subsample_list <- vector("list", n_subsamples)
  
  for(i in seq_len(n_subsamples)){
    
    g_sub <- graph_microbe_subsamples[[i]]
    
    ## topology
    topology_subsample_list[[i]] <- tibble(
      subsample = i,
      n_nodes = vcount(g_sub),
      n_edges = ecount(g_sub),
      mean_degree = mean(degree(g_sub)),
      density = edge_density(g_sub),
      modularity = safe_modularity(g_sub),
      lcc_size = safe_lcc(g_sub)
    )
    
    ## centrality
    eigen_tmp <- eigen_centrality(
      g_sub,
      weights = E(g_sub)$weight
    )$vector
    
    cent_df <- tibble(
      node = V(g_sub)$name,
      degree = degree(g_sub),
      
      betweenness = betweenness(
        g_sub,
        weights = NA,
        normalized = FALSE
      ),
      
      closeness = suppressWarnings(
        closeness(
          g_sub,
          weights = NA,
          normalized = FALSE
        )
      ),
      
      eigenvector = eigen_tmp,
      subsample = i
    )
    
    centrality_list[[i]] <- cent_df
    
    ## edge table
    edge_df <- as_data_frame(
      g_sub,
      what = "edges"
    ) %>%
      standardize_edge_df() %>%
      mutate(subsample = i)
    
    edge_list[[i]] <- edge_df
  }
  
  ## combine topology
  topology_subsample <- bind_rows(topology_subsample_list)
  
  ## combine centrality
  centrality_all <- bind_rows(centrality_list)
  
  centrality_summary <- centrality_all %>%
    group_by(node) %>%
    summarise(
      mean_degree = mean(degree, na.rm = TRUE),
      sd_degree = sd(degree, na.rm = TRUE),
      
      mean_betweenness = mean(betweenness, na.rm = TRUE),
      sd_betweenness = sd(betweenness, na.rm = TRUE),
      
      mean_closeness = mean(closeness, na.rm = TRUE),
      sd_closeness = sd(closeness, na.rm = TRUE),
      
      mean_eigenvector = mean(eigenvector, na.rm = TRUE),
      sd_eigenvector = sd(eigenvector, na.rm = TRUE),
      
      presence_frequency = mean(degree > 0, na.rm = TRUE),
      
      .groups = "drop"
    ) %>%
    arrange(desc(mean_eigenvector))
  
  ## microbe-microbe edge stability
  edge_all <- bind_rows(edge_list)
  
  edge_stability <- edge_all %>%
    group_by(from, to) %>%
    summarise(
      freq = n(),
      stability = freq / n_subsamples,
      mean_weight = mean(weight, na.rm = TRUE),
      sd_weight = sd(weight, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    arrange(
      desc(stability),
      desc(mean_weight)
    )
  ## stable keystone-like microbial taxa
  stable_keystone <- centrality_summary %>%
    filter(
      mean_eigenvector >= quantile(
        mean_eigenvector,
        0.90,
        na.rm = TRUE
      ),
      presence_frequency >= 0.75
    )
  
  cat("Microbe-only characterization complete.\n")
  
  return(
    list(
      graph_microbe_final = g_final_microbe,
      graph_microbe_subsamples = graph_microbe_subsamples,
      
      topology_summary = topology_summary,
      topology_subsample = topology_subsample,
      
      centrality_all = centrality_all,
      centrality_summary = centrality_summary,
      
      edge_all = edge_all,
      edge_stability = edge_stability,
      
      stable_keystone = stable_keystone,
      
      microbe_nodes = microbe_nodes,
      parameters = list(
        characterization = "microbe-only induced subgraph from metadata-adjusted full network",
        n_subsamples = n_subsamples,
        lambda = fit$lambda,
        edge_cutoff = fit$parameters$edge_cutoff
      )
    )
  )
}

## end ---------------------------

# 2. Load data ----------
## 01. genus data
gen_abund <- readRDS(file.path(data_dir,"input/gen_abund.rds"))
str(gen_abund)


colSums(gen_abund)
rowSums(gen_abund)


prev_min  <- 0.10
mean_min  <- 1e-4

gen_abund_rel <- gen_abund %>%
  sweep(1, rowSums(.), "/")

gen_minst <- gen_abund_rel %>%
  summarise(across( everything(),  list(prevalence = ~ mean(. > 0),  mean_abund = ~ mean(.)))) %>%
  pivot_longer(everything(),names_to = c("genus", ".value"),names_pattern = "(.*)_(prevalence|mean_abund)") %>%
  filter(prevalence >= prev_min, mean_abund >= mean_min)
dim(gen_minst)
# 108

gen_minst_names <- gen_minst$genus
# 108

gen_at_minst <- gen_abund %>% dplyr::select(all_of(gen_minst_names))


## 02. metadata
metadata_reps_pca <- readRDS(file.path(data_tmp_dir, "metadata_reps_pca.rds"))

str(metadata_reps_pca)

meta_scale <- metadata_reps_pca %>%
  rownames_to_column("sample_id") %>%
  dplyr::select(sample_id, Nutr_PC2, Female, Age_year, BMI) %>% 
  mutate(Nutr_PC2_scaled = as.numeric(scale(Nutr_PC2)),
         age_scaled = as.numeric(scale(Age_year)),
         BMI_scaled = as.numeric(scale(BMI)),
         sex_female = if_else(Female == "1", 1, 0)) %>% 
  column_to_rownames("sample_id") %>% 
  dplyr::select(Nutr_PC2_scaled,age_scaled,BMI_scaled,sex_female )


## 03. grouping
meta_group <- metadata_reps_pca %>%
  mutate(Nutr_PC2_grp = if_else(Nutr_PC2 >= median(Nutr_PC2), "high",  "low") ) %>% 
  dplyr::select(Nutr_PC2_grp, everything())

id_high <- meta_group %>%
  rownames_to_column("sample_id") %>% 
  filter(Nutr_PC2_grp == "high") %>%
  pull(sample_id)

id_low <- meta_group %>%
  rownames_to_column("sample_id") %>% 
  filter(Nutr_PC2_grp == "low") %>%
  pull(sample_id)

gen_all <- gen_at_minst
meta_all <- meta_scale

gen_high <- gen_at_minst[id_high, ]
meta_high <- meta_scale[id_high, ]

gen_low <- gen_at_minst[id_low, ]
meta_low <- meta_scale[id_low, ]



# 3. lambda selection ---------------

X_all <- prepare_network_matrix(genus_data = gen_all, metadata = meta_all)

exists("pulsar_mod")

## make sure pulsar_mod has access to pulsar internal functions
environment(pulsar_mod) <- asNamespace("pulsar")


## the test run
tp0 <- proc.time()

stars_all_test <- select_lambda_stars(
  X = X_all,lambda.min.ratio = 0.05,  nlambda = 30,
 rep.num = 5,  subsample.ratio = 0.8,  thresh = 0.05,  seed = 10010,  ncores = 1,  edge_cutoff = 0)

tp1 <- proc.time()
tp1 - tp0
# user  system elapsed 
# 95.822   2.689  95.087 

stars_all_test$lambda
# [1] 0.2074165
stars_all_test$opt.index
# [1] 14


## the formal run
tp0 <- proc.time()

stars_all <- select_lambda_stars(
  X = X_all,lambda.min.ratio = 0.05, nlambda = 30,
  rep.num = 50, subsample.ratio = 0.8, thresh = 0.05, seed = 10010, ncores = 1, edge_cutoff = 0)

tp1 <- proc.time()
tp1 - tp0
# user  system elapsed 
# 563.760  12.518 555.826

stars_all$lambda
# [1] 0.3476632
stars_all$opt.index
# [1] 9
stars_all$stars_summary
# stars_summary[9] = 0.0461269 < 0.05



saveRDS(stars_all, file.path(data_tmp_dir, "stars_all.rds"))
stars_all <- readRDS(file.path(data_tmp_dir, "stars_all.rds"))

stars_df <- tibble(lambda = stars_all$lambdaseq,
                   index = seq_along(lambda),
                   instability = stars_all$stars_summary) %>% 
  mutate(selected = index == stars_all$opt.index,
    below_threshold = instability <= 0.05)

stars_df

p_stars <- ggplot(stars_df, aes(x = lambda, y = instability)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2.2) +
  geom_hline(yintercept = 0.05, linetype = "dashed") +
  geom_vline(xintercept = stars_all$lambda, linetype = "dashed") +
  scale_x_reverse() +
  theme_classic(base_size = 14, base_family = "sans") +
  labs(
    x = expression(lambda),
    y ="Instability",
    # title = "StARS lambda selection"
    title = NULL
  )

p_stars


ggsave(file.path(fig_dir, "p_stars.png"), p_stars, width = 4, height = 4,  dpi = 300,  bg = "white")
ggsave(file.path(fig_dir, "p_stars.svg"), p_stars, width = 4, height = 4)




# 4. Run network -------------------

idx_th005 <- max(which(stars_all$stars_summary <= 0.05))
lambda_th005 <- stars_all$lambdaseq[idx_th005]

idx_th005
lambda_th005
# [1] 0.3476632
stars_all$stars_summary[idx_th005]
# [1] 0.0461269


res_all_th005 <- run_network(
  genus_data = gen_all,
  metadata = meta_all,
  lambda = lambda_th005,
  edge_cutoff = 0,
  n_subsamples = 50,
  subsample_ratio = 0.8,
  seed = 10010
)

res_high_th005 <- run_network(
  genus_data = gen_high,
  metadata = meta_high,
  lambda = lambda_th005,
  edge_cutoff = 0,
  n_subsamples = 50,
  subsample_ratio = 0.8,
  seed = 10010
)

res_low_th005 <- run_network(
  genus_data = gen_low,
  metadata = meta_low,
  lambda = lambda_th005,
  edge_cutoff = 0,
  n_subsamples = 50,
  subsample_ratio = 0.8,
  seed = 10010
)

saveRDS(res_all_th005, file.path(data_tmp_dir, "res_all_th005.rds"))
saveRDS(res_high_th005,file.path(data_tmp_dir, "res_high_th005.rds"))
saveRDS(res_low_th005, file.path(data_tmp_dir, "res_low_th005.rds"))

res_all_th005 <- readRDS(file.path(data_tmp_dir, "res_all_th005.rds"))
res_high_th005 <- readRDS(file.path(data_tmp_dir, "res_high_th005.rds"))
res_low_th005 <- readRDS(file.path(data_tmp_dir, "res_low_th005.rds"))

char_all_microbe_th005 <- network_characterization_microbe(res_all_th005)
char_high_microbe_th005 <- network_characterization_microbe(res_high_th005)
char_low_microbe_th005 <- network_characterization_microbe(res_low_th005)



# 5. Visualization-----------------

## .---- functions -------------
## color setting

grp_cols_named <- c("Animal-leaning" = "#fc8d59", "Overall" = "grey65", "Plant-leaning" = "#99d594")
grp_cols_short <- c(high = "#fc8d59",  overall = "grey65",low = "#99d594")
edge_cols = c(high_specific = "#993404",low_specific = "#006d2c", shared_stable = "grey65")

##  functions for visualization 

# 0. Load packages and shared settings

library(dplyr)
library(tidyr)
library(ggplot2)
library(igraph)
library(ggraph)



# 1. Topology plot function

# outline violin = subsampling distribution
# points = individual subsampling networks
# white square = full-data network estimate

plot_topology_summary <- function(char_high, char_low, char_overall,
                                  fig_dir = NULL,
                                  file_prefix = "topology",
                                  group_levels = c("Animal-leaning", "Overall", "Plant-leaning"),
                                  group_cols = grp_cols_named,
                                  save_plot = TRUE,
                                  width = 7,
                                  height = 6,
                                  show_median = FALSE){
  
  metric_labels <- c(density = "Density",
    mean_degree = "Mean degree",
    modularity = "Modularity",
    lcc_size = "LCC size")
  
  topo_sub <- bind_rows(high = char_high$topology_subsample,
    overall = char_overall$topology_subsample,
    low = char_low$topology_subsample,
    .id = "group"
  ) %>%
    mutate(group = dplyr::recode(group, high = "Animal-leaning", overall = "Overall", low = "Plant-leaning"),
      group = factor(group, levels = group_levels))
  
  topo_final <- bind_rows(high = char_high$topology_summary,
    overall = char_overall$topology_summary,
    low = char_low$topology_summary,
    .id = "group" ) %>%
    mutate(group = dplyr::recode(group, high = "Animal-leaning", overall = "Overall", low = "Plant-leaning"),
      group = factor(group, levels = group_levels))
  
  topo_sub_long <- topo_sub %>%
    pivot_longer(cols = c(density, mean_degree, modularity, lcc_size), names_to = "metric", values_to = "value") %>%
    mutate(metric = factor(metric, levels = c("density", "lcc_size", "mean_degree", "modularity")))
  
  topo_final_long <- topo_final %>%
    pivot_longer(cols = c(density, mean_degree, modularity, lcc_size), names_to = "metric", values_to = "value") %>%
    mutate(metric = factor(metric, levels = c("density", "lcc_size", "mean_degree", "modularity")))
  
  p <- ggplot(topo_sub_long, aes(x = group, y = value, color = group)) +
    geom_violin(width = 0.82, fill = NA, linewidth = 0.75, trim = FALSE) +
    geom_jitter(width = 0.08, height = 0, size = 2, alpha = 0.6, stroke = 0) +
    geom_point(data = topo_final_long, aes(x = group, y = value),
               inherit.aes = FALSE, shape = 22, fill = "white", color = "black",
               stroke = 0.9, size = 3.2) +
    facet_wrap(~ metric, scales = "free_y", labeller = labeller(metric = metric_labels)) +
    scale_color_manual(values = group_cols) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.08))) +
    labs(x = NULL, y = NULL, color = "Group") +
    theme_classic(base_size = 14, base_family = "sans") +
    theme(
      legend.position = "right",
      strip.background = element_blank(),
      strip.text = element_text(face = "plain", size = 13),
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      axis.line.x = element_line(color = "black", linewidth = 0.45),
      axis.line.y = element_line(color = "black", linewidth = 0.45),
      axis.ticks.y = element_line(color = "black", linewidth = 0.35),
      legend.title = element_text(size = 13),
      legend.text = element_text(size = 12),
      panel.spacing = unit(1.0, "lines"),
      plot.margin = margin(8, 8, 8, 8)
    )
  
  if(show_median){
    p <- p + stat_summary(fun = median, geom = "crossbar", width = 0.28, linewidth = 0.35, color = "black")
  }
  
  if(save_plot && !is.null(fig_dir)){
    ggsave(file.path(fig_dir, paste0(file_prefix, ".png")), p, width = width, height = height, dpi = 300, bg = "white")
    ggsave(file.path(fig_dir, paste0(file_prefix, ".svg")), p, width = width, height = height)
  }
  
  if (interactive()) print(p)
  
  return(list(plot = p, topo_sub = topo_sub, topo_final = topo_final,
              topo_sub_long = topo_sub_long, topo_final_long = topo_final_long))

}


# end ----------------------------


plot_rewiring_linear <- function(char_high, char_low,  fig_dir = NULL, file_prefix = "rewiring_linear",
                                 stable_cutoff = 0.90,  absent_cutoff = 0.10,  keep_lcc = TRUE,
                                 node_size = 2.8,  x_spacing = 0.12, 
                                 arc_height = 0.30, arc_points = 80,
                                 y_upper = 0.75, edge_alpha = 0.45, edge_linewidth = 0.50, 
                                 label_size = 2.8, label_angle = 60, label_x_nudge = 0, label_y = -0.04,
                                 node_y = 0, label_hjust = 1,  label_vjust = 0.5, bold_nodes = NULL,
                                 edge_cols = c(high_specific = "#d95f02", low_specific = "#1b9e77", shared_stable = "grey75"),
                                 # node_role_cols = c(rewiring_involved = "#4D4D4D", shared_only = "#D9D9D9"),
                                 node_role_cols = c(rewiring_involved = "white", shared_only = "grey50"),
                                 save_plot = TRUE, width = 12, height = 5){
  
  library(dplyr)
  library(tidyr)
  library(igraph)
  library(ggplot2)
  
  ## check color vectors
  required_edge_cols <- c("high_specific", "low_specific", "shared_stable")
  required_node_cols <- c("rewiring_involved", "shared_only")
  
  if(length(edge_cols) == 0 || !all(required_edge_cols %in% names(edge_cols))){
    stop("edge_cols must be a named vector with names: high_specific, low_specific, shared_stable")
  }
  
  if(length(node_role_cols) == 0 || !all(required_node_cols %in% names(node_role_cols))){
    stop("node_role_cols must be a named vector with names: rewiring_involved, shared_only")
  }
  
  ## helper: create semicircle arcs
  make_semicircle_edges <- function(edge_df, layout_df, arc_height = 0.30, n_points = 80){
    
    node_xy <- layout_df %>%
      dplyr::select(name, x, y)
    
    edge_df %>%
      left_join(node_xy, by = c("from" = "name")) %>%
      rename(x_from = x, y_from = y) %>%
      left_join(node_xy, by = c("to" = "name")) %>%
      rename(x_to = x, y_to = y) %>%
      mutate(edge_id = row_number()) %>%
      group_by(edge_id) %>%
      group_modify(~ {
        x1 <- .x$x_from[1]
        x2 <- .x$x_to[1]
        
        center <- (x1 + x2) / 2
        radius <- abs(x2 - x1) / 2
        
        theta <- seq(pi, 0, length.out = n_points)
        
        arc_xy <- tibble(
          x = center + radius * cos(theta),
          y = radius * arc_height * sin(theta)
        )
        
        arc_meta <- .x[rep(1, n_points), c(
          "edge_class",
          "stability_max",
          "mean_weight_max"
        )]
        
        bind_cols(arc_xy, arc_meta)
      }) %>%
      ungroup()
  }
  
  ## merge edge stability tables
  edge_high <- char_high$edge_stability %>%
    rename(freq_high = freq,
           stability_high = stability,
           mean_weight_high = mean_weight,
           sd_weight_high = sd_weight)
  
  edge_low <- char_low$edge_stability %>%
    rename(freq_low = freq,
           stability_low = stability,
           mean_weight_low = mean_weight,
           sd_weight_low = sd_weight )
  
  edge_compare <- full_join(edge_high, edge_low, by = c("from", "to")) %>%
    mutate(across(starts_with("freq"), ~ replace_na(., 0)),
           across(starts_with("stability"), ~ replace_na(., 0)),
           across(starts_with("mean_weight"), ~ replace_na(., 0)),
           across(starts_with("sd_weight"), ~ replace_na(., 0))
    ) %>%
    mutate(edge_class = case_when(
      stability_high >= stable_cutoff & stability_low <= absent_cutoff ~ "high_specific",
      stability_low >= stable_cutoff & stability_high <= absent_cutoff ~ "low_specific",
      stability_high >= stable_cutoff & stability_low >= stable_cutoff ~ "shared_stable",
      TRUE ~ "intermediate" ),
      stability_max = pmax(stability_high, stability_low),
      mean_weight_max = pmax(mean_weight_high, mean_weight_low)
    ) %>%
    relocate(from, to)
  
  ## keep displayed core edges
  edge_core <- edge_compare %>%
    filter(edge_class != "intermediate") %>%
    relocate(from, to) %>%
    mutate(edge_class = factor(
      edge_class,
      levels = c("high_specific","shared_stable", "low_specific"))   )
  
  if(nrow(edge_core) == 0){
    stop("No core rewiring edges found. Try lowering stable_cutoff or increasing absent_cutoff.")
  }
  
  ## build graph and optionally keep LCC
  g_rewire <- graph_from_data_frame(
    edge_core %>% dplyr::select(from, to, everything()),
    directed = FALSE
  )
  
  if(keep_lcc){
    comp <- components(g_rewire)
    largest_comp <- which.max(comp$csize)
    
    g_plot <- induced_subgraph(
      g_rewire,
      vids = V(g_rewire)[comp$membership == largest_comp]
    )
  } else {
    g_plot <- g_rewire
  }
  
  displayed_nodes <- V(g_plot)$name
  
  edge_core_plot <- edge_core %>%
    filter(from %in% displayed_nodes, to %in% displayed_nodes)
  
  ## node role in displayed core edges
  node_role <- edge_core_plot %>%
    pivot_longer(
      cols = c(from, to),
      names_to = "edge_end",
      values_to = "node"
    ) %>%
    group_by(node) %>%
    summarise(
      n_rewiring_edges = sum(edge_class %in% c("high_specific", "low_specific")),
      n_shared_edges = sum(edge_class == "shared_stable"),
      stable_edge_degree = n(),
      .groups = "drop"
    ) %>%
    mutate(
      node_role = case_when(
        n_rewiring_edges > 0 ~ "rewiring_involved",
        n_shared_edges > 0 ~ "shared_only",
        TRUE ~ "other"
      )
    )
  
  ## dominant edge class is used only for ordering
  node_class <- edge_core_plot %>%
    pivot_longer( cols = c(from, to),  names_to = "edge_end",  values_to = "node" ) %>%
    count(node, edge_class) %>%
    group_by(node) %>%
    slice_max(n, n = 1, with_ties = FALSE) %>%
    ungroup()
  
  ## node eigenvector centrality, used for ordering only
  node_high <- char_high$centrality_summary %>%
    dplyr::select(node, mean_eigenvector) %>%
    rename(eigen_high = mean_eigenvector)
  
  node_low <- char_low$centrality_summary %>%
    dplyr::select(node, mean_eigenvector) %>%
    rename(eigen_low = mean_eigenvector)
  
  node_plot <- full_join(node_high, node_low, by = "node") %>%
    mutate(
      eigen_mean = case_when(
        !is.na(eigen_high) & !is.na(eigen_low) ~ (eigen_high + eigen_low) / 2,
        !is.na(eigen_high) ~ eigen_high,
        !is.na(eigen_low) ~ eigen_low,
        TRUE ~ NA_real_
      )
    )
  
  ## node metadata
  node_meta <- node_class %>%
    left_join(node_role, by = "node") %>%
    left_join(node_plot, by = "node") %>%
    filter(node %in% displayed_nodes) %>%
    mutate(
      edge_priority = case_when(
        edge_class == "high_specific" ~ 3,
        edge_class == "low_specific" ~ 2,
        edge_class == "shared_stable" ~ 1,
        TRUE ~ 0
      ),
      edge_class = factor(
        edge_class,
        # levels = c("low_specific", "shared_stable", "high_specific")
        levels = c("high_specific", "shared_stable","low_specific")
      ),
      node_role = factor(
        node_role,
        levels = c("rewiring_involved", "shared_only")
      )
    ) %>%
    group_by(node) %>%
    slice_max(edge_priority, n = 1, with_ties = FALSE) %>%
    ungroup()
  
  
  ## linear node ordering
  ## Order:
  ## 1. Animal-leaning stable-associated nodes 
  ## 2. Shared stable-associated nodes
  ## 3. Plant-leaning stable-associated nodes
  
  node_order <- node_meta %>%
    arrange(edge_class, desc(stable_edge_degree), desc(eigen_mean)) %>%
    pull(node)
  
  layout_nodes <- node_meta %>%
    slice(match(node_order, node)) %>%
    mutate(
      x = (seq_along(node) - 1) * x_spacing,
      y = node_y,
      name = node
    )
  
  ## reorder to graph vertex order
  layout_nodes_graph_order <- layout_nodes %>%
    slice(match(V(g_plot)$name, node))
  
  
  ## layout table
  layout_linear <- tibble(
    name = layout_nodes_graph_order$node,
    x = layout_nodes_graph_order$x,
    y = layout_nodes_graph_order$y
  ) %>%
    left_join(node_meta, by = c("name" = "node"))
  
  ## create semicircle edge coordinates
  edge_arc_df <- make_semicircle_edges(
    edge_df = edge_core_plot,
    layout_df = layout_linear,
    arc_height = arc_height,
    n_points = arc_points
  )
  
  ## taxa label positions
  label_plot <- layout_linear %>%
    mutate(x_lab = x + label_x_nudge,  y_lab = label_y,
           fontface = if_else(name %in% bold_nodes, "bold", "plain"))
  
  ## colors and labels
  edge_cols_use <- edge_cols[
    names(edge_cols) %in% unique(as.character(edge_core_plot$edge_class))
  ]
  
  # edge_labs_use <- c(
  #   high_specific = "Animal-leaning stable",
  #   low_specific = "Plant-leaning stable",
  #   shared_stable = "Shared stable"
  # )[names(edge_cols_use)]
  edge_counts <- edge_core_plot %>%
    count(edge_class) %>%
    mutate(edge_class = as.character(edge_class))
  
  get_n <- function(x){
    val <- edge_counts$n[edge_counts$edge_class == x]
    if(length(val) == 0) 0 else val
  }
  
  edge_labs_all <- c(
    high_specific = paste0("Animal-leaning stable (n = ", get_n("high_specific"), ")"),
    low_specific = paste0("Plant-leaning stable (n = ", get_n("low_specific"), ")"),
    shared_stable = paste0("Shared stable (n = ", get_n("shared_stable"), ")")
  )
  
  edge_labs_use <- edge_labs_all[names(edge_cols_use)]
  # edge_lans_use end
  
  node_cols_use <- node_role_cols[
    names(node_role_cols) %in% unique(as.character(node_meta$node_role))
  ]
  
  node_labs_use <- c(
    rewiring_involved = "Subgroup-differential",
    shared_only = "Shared-only"
  )[names(node_cols_use)]
  
  
  ## plot
  p <- ggplot() +
    geom_path(data = edge_arc_df,  aes(x = x, y = y, group = edge_id, color = edge_class),
              alpha = edge_alpha, linewidth = edge_linewidth, lineend = "round" ) +
    scale_color_manual(values = edge_cols_use, labels = edge_labs_use,name = "Edge class" ) +
    geom_point(data = layout_linear,aes(x = x,y = y, fill = node_role ),
               shape = 21,   size = node_size,    stroke = 0.75,   color = "black"  ) +
    scale_fill_manual(values = node_cols_use,   labels = node_labs_use,  name = "Node class" ) +
    geom_text(data = label_plot,  aes(x = x_lab, y = y_lab, label = name,  fontface = fontface),
              angle = label_angle, hjust = label_hjust, vjust = label_vjust,   color = "grey10",
              size = label_size, family = "sans",  lineheight = 0.9)+
    coord_cartesian( ylim = c(label_y - 0.12, y_upper), clip = "off"  ) +
    theme_void(base_size = 12, base_family = "sans") +
    theme(legend.position = "right",
          legend.title = element_text(size = 12),
          legend.text = element_text(size = 10.5),
          plot.margin = margin(10, 25, 200, 25)   )
  
  
  ## save
  if(save_plot && !is.null(fig_dir)){
    ggsave( file.path(fig_dir, paste0(file_prefix, ".png")), p,  
            width = width,  height = height,  dpi = 300, bg = "white"   )
    
    ggsave( file.path(fig_dir, paste0(file_prefix, ".svg")),  p,
            width = width,  height = height  )}
  
  ## return useful outputs
  return(list( plot = p,
               edge_compare = edge_compare,
               edge_core = edge_core,
               edge_core_plot = edge_core_plot,
               edge_arc_df = edge_arc_df,
               graph = g_plot,
               node_meta = node_meta,
               node_role = node_role,
               layout_linear = layout_linear
  )
  )
}
# end---------------------------------------------

# 3. Eigenvector forest plot function

plot_eigenvector_forest <- function(char_high, char_low, char_overall,
                                    edge_core,
                                    fig_dir = NULL,
                                    file_prefix = "eigenvector_forest",
                                    n_top_nodes = 15,
                                    group_cols = grp_cols_short,
                                    save_plot = TRUE,
                                    width = 7,
                                    height = 7){
  
  centrality_compare <- bind_rows(
    char_high$centrality_all %>% mutate(group = "high"),
    char_low$centrality_all %>% mutate(group = "low"),
    char_overall$centrality_all %>% mutate(group = "overall")
  )
  
  top_nodes_tbl <- edge_core %>%
    dplyr::select(from, to) %>%
    pivot_longer(cols = c(from, to), names_to = "edge_end", values_to = "node") %>%
    count(node, name = "rewire_degree", sort = TRUE) %>%
    slice_head(n = n_top_nodes)
  
  top_nodes <- top_nodes_tbl %>% pull(node)
  
  node_order_tbl <- centrality_compare %>%
    filter(node %in% top_nodes) %>%
    group_by(node) %>%
    summarise(mean_eigen_across_groups = mean(eigenvector, na.rm = TRUE), .groups = "drop") %>%
    right_join(top_nodes_tbl, by = "node") %>%
    mutate(mean_eigen_across_groups = ifelse(is.nan(mean_eigen_across_groups), NA_real_, mean_eigen_across_groups)) %>%
    arrange(mean_eigen_across_groups, rewire_degree)
  
  node_order <- node_order_tbl %>% pull(node)
  
  centrality_plot_df <- centrality_compare %>%
    filter(node %in% top_nodes) %>%
    mutate(
      group = factor(group, levels = c("low", "overall", "high")),
      node = factor(node, levels = node_order)
    )
  
  p <- centrality_plot_df %>%
    ggplot(aes(x = eigenvector, y = node, color = group)) +
    geom_hline(yintercept = seq_along(node_order), color = "grey92", linewidth = 0.4) +
    stat_summary(fun.data = mean_sdl, fun.args = list(mult = 1), geom = "linerange",
                 linewidth = 1.1, position = position_dodge(width = 0.55), alpha = 0.7) +
    stat_summary(fun = mean, geom = "point", size = 3, position = position_dodge(width = 0.55)) +
    scale_color_manual(
      values = group_cols,
      labels = c(low = "Plant-leaning", overall = "Overall", high = "Animal-leaning"),
      name = "Group"
    ) +
    scale_x_continuous(breaks = seq(0, 1, by = 0.2), labels = scales::number_format(accuracy = 0.1)) +
    coord_cartesian(xlim = c(-0.05, 1.05)) +
    labs(x = "Eigenvector centrality", y = NULL) +
    theme_classic(base_size = 12, base_family = "sans") +
    theme(
      legend.position = "right",
      panel.grid.major.y = element_blank(),
      panel.grid.minor = element_blank(),
      axis.text.y = element_text(color = "black", face = "bold"),
      axis.text.x = element_text(color = "black"),
      axis.title.x = element_text(color = "black")
    )
  
  if(save_plot && !is.null(fig_dir)){
    ggsave(file.path(fig_dir, paste0(file_prefix, ".png")), p, width = width, height = height, dpi = 300, bg = "white")
    ggsave(file.path(fig_dir, paste0(file_prefix, ".svg")), p, width = width, height = height)
  }
  
  return(list(plot = p, top_nodes = top_nodes, node_order = node_order, centrality_plot_df = centrality_plot_df))
}
# end ----------------


## .---- visulization---------------


### topology -------------
vis_th005_topology <- plot_topology_summary(
  char_high = char_high_microbe_th005,
  char_low = char_low_microbe_th005,
  char_overall = char_all_microbe_th005,
  fig_dir = fig_dir,
  width = 6,
  height = 4,
  save_plot = TRUE)

print(vis_th005_topology$plot)

### edge stability -------------
centrality_compare_th005 <- bind_rows(char_high_microbe_th005$centrality_all %>%   mutate(group = "high"),
                                      char_low_microbe_th005$centrality_all %>% mutate(group = "low"),
                                      char_all_microbe_th005$centrality_all %>% mutate(group = "overall"))

## group colors
grp_cols <- c(low = "#99d594",overall = "grey65", high = "#fc8d59")


## edge stability tables
edge_high_th005 <- char_high_microbe_th005$edge_stability %>%
  rename(freq_high = freq,
    stability_high = stability,
    mean_weight_high = mean_weight,
    sd_weight_high = sd_weight)

edge_low_th005 <- char_low_microbe_th005$edge_stability %>%
  rename(freq_low = freq,
    stability_low = stability,
    mean_weight_low = mean_weight,
    sd_weight_low = sd_weight )

## merge edge tables
edge_compare_th005 <- full_join(edge_high_th005,  edge_low_th005,  by = c("from", "to")) %>%
  mutate(across(starts_with("freq"), ~ replace_na(., 0)),
    across(starts_with("stability"), ~ replace_na(., 0)),
    across(starts_with("mean_weight"), ~ replace_na(., 0)),
    across(starts_with("sd_weight"), ~ replace_na(., 0))) %>%
  mutate( edge_class = case_when(
      stability_high >= 0.90 & stability_low <= 0.10 ~ "high_specific",
      stability_low >= 0.90 & stability_high <= 0.10 ~ "low_specific",
      stability_high >= 0.90 & stability_low >= 0.90 ~ "shared_stable",
      TRUE ~ "intermediate"),
    stability_max = pmax(stability_high, stability_low),
    mean_weight_max = pmax(mean_weight_high, mean_weight_low) ) %>%
  relocate(from, to)

table(edge_compare_th005$edge_class)
# high_specific  intermediate  low_specific shared_stable 
# 49          1794            35            32 

## keep only core rewiring edges
edge_core_th005 <- edge_compare_th005 %>%
  filter(edge_class != "intermediate") %>%
  relocate(from, to)

table(edge_core_th005$edge_class)
# high_specific  low_specific shared_stable 
# 49            35            32 

## top rewired taxa based on both edge endpoints
## 2026.6.5 remove the shared-stable 
# Taxa labels indicate the 15 taxa most frequently involved in subgroup-differential stable edges.
top_nodes_tbl_th005 <- edge_core_th005 %>%
  filter(edge_class %in% c("high_specific", "low_specific")) %>%
  dplyr::select(from, to) %>%
  pivot_longer(cols = c(from, to), names_to = "edge_end", values_to = "node") %>%
  count(node, name = "rewire_degree", sort = TRUE) %>%
  slice_head(n = 15)


top_nodes_th005 <- top_nodes_tbl_th005 %>%
  pull(node)
top_nodes_th005
# [1] "Alistipes"                                 "Anaerovoracaceae_Family_XIII_UCG-001"      "Christensenellaceae_R-7_group"            
# [4] "Colidextribacter"                          "Ruminococcaceae_g_un"                      "Oscillospiraceae_NK4A214_group"           
# [7] "Anaerostipes"                              "Anaerovoracaceae_Family_XIII_AD3011_group" "Gastranaerophilales_f_un"                 
# [10] "Intestinimonas"                            "Oscillospira"                              "Oscillospiraceae_UCG-002"                 
# [13] "Akkermansia"                               "Bacilli_RF39_f_un"                         "Clostridium_sensu_stricto_1" 


rewire_linear_th005 <- plot_rewiring_linear(
  char_high = char_high_microbe_th005,
  char_low = char_low_microbe_th005,
  bold_nodes = top_nodes_th005,
  fig_dir = fig_dir,
  file_prefix = "p_rewire_linear_th005",
  stable_cutoff = 0.90,
  absent_cutoff = 0.10,
  keep_lcc = TRUE,
  node_size = 2.8,
  x_spacing = 0.12,
  arc_height = 0.12,
  y_upper = 0.75,
  edge_alpha = 0.45,
  edge_linewidth = 0.50,
  label_angle = 90,
  label_hjust = 1,
  label_vjust = 0.5,
  label_y = -0.03,
  width = 12,
  height = 6,
  save_plot = TRUE
)

rewire_linear_th005$plot


### eigenvector -------------
## order nodes by mean eigenvector across all three groups
node_order_tbl_th005 <- centrality_compare_th005 %>%
  filter(node %in% top_nodes_th005) %>%
  group_by(node) %>%
  summarise(mean_eigen_across_groups = mean(eigenvector, na.rm = TRUE),
    .groups = "drop") %>%
  right_join(top_nodes_tbl_th005, by = "node") %>%
  mutate( mean_eigen_across_groups = ifelse(
      is.nan(mean_eigen_across_groups),
      NA_real_,
      mean_eigen_across_groups) ) %>%
  arrange(mean_eigen_across_groups, rewire_degree)

node_order_th005 <- node_order_tbl_th005 %>%
  pull(node)

## checks
length(top_nodes_th005)
length(node_order_th005)
setdiff(top_nodes_th005, node_order_th005)

## prepare plotting data
centrality_plot_df_th005 <- centrality_compare_th005 %>%
  filter(node %in% top_nodes_th005) %>%
  mutate(group = factor(group,
      levels = c( "high", "overall", "low") # legend
      # levels = c( "low", "overall", "high")
    ),
    node = factor(node, levels = node_order_th005 ))

## group colors
grp_cols <- c(high = "#fc8d59", overall = "grey65", low = "#99d594")

## mean ± SD across subsampling
p_eigen_th005 <- centrality_plot_df_th005 %>%
  ggplot( aes(x = eigenvector,  y = node,  color = group  )  ) +
  ## horizontal guide lines
  geom_hline(    yintercept = seq_along(node_order_th005),
    color = "grey92",
    linewidth = 0.4 ) +
  ## SD horizontal bar
  stat_summary( fun.data = mean_sdl, fun.args = list(mult = 1), geom = "linerange",
    linewidth = 1.1, position = position_dodge(width = 0.55), alpha = 0.7 ) +
  ## mean point
  stat_summary( fun = mean,  geom = "point",size = 3,  
                position = position_dodge(width = 0.55) ) +
  scale_color_manual( values = grp_cols,
    labels = c(high = "Animal-leaning", overall = "Overall",low = "Plant-leaning"),
    name = "NIG2 subset") +
  scale_x_continuous( breaks = seq(0, 1, by = 0.5),
    labels = scales::number_format(accuracy = 0.1)) +
  coord_cartesian(xlim = c(-0.05, 1.05)) +
  labs(x = "Eigenvector centrality",
    y = NULL) +
  theme_classic(base_size = 12, base_family = "sans") +
  theme(
    legend.position = "right",
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    axis.text.y = element_text(color = "black", face = "bold"),
    axis.text.x = element_text(color = "black"),
    axis.title.x = element_text(color = "black")
  )

p_eigen_th005

ggsave(file.path(fig_dir, "p_eigen_th005.png"), p_eigen_th005, width = 7, height = 4.5,  dpi = 300)
ggsave(file.path(fig_dir, "p_eigen_th005.svg"), p_eigen_th005, width = 7, height = 4.5)

ggsave(file.path(fig_dir, "p_eigen_th005_legend.svg"), p_eigen_th005, width = 7, height = 7)



### prev and abund-------------

library(tidyverse)
library(rstatix)


# input 
gen_abund <- readRDS(file.path(data_dir, "input/gen_abund.rds"))

gen_abund_rel <- gen_abund %>% 
  sweep(1, rowSums(.), "/")

grp_cols_named <- c("Animal-leaning" = "#fc8d59", "Overall" = "grey65",  "Plant-leaning" = "#99d594")

# high Nutr_PC2 = Animal-leaning
meta_group <- metadata_reps_pca %>%
  mutate(Nutr_PC2_grp = if_else(Nutr_PC2 >= median(Nutr_PC2, na.rm = TRUE), "high", "low")) %>%
  dplyr::select(Nutr_PC2_grp, everything())

id_high <- meta_group %>%
  rownames_to_column("sample_id") %>% 
  filter(Nutr_PC2_grp == "high") %>%
  pull(sample_id)

id_low <- meta_group %>%
  rownames_to_column("sample_id") %>% 
  filter(Nutr_PC2_grp == "low") %>%
  pull(sample_id)


# rarefied count table for prevalence
count_df <- gen_abund %>%
  as.data.frame() %>%
  rownames_to_column("sample_id") %>%
  as_tibble()

# relative abundance table for abundance 
rel_df <- gen_abund_rel %>%
  as.data.frame() %>%
  rownames_to_column("sample_id") %>%
  as_tibble()

count_long <- count_df %>%
  select(sample_id, any_of(top_nodes_th005)) %>%
  pivot_longer(cols = -sample_id, names_to = "taxon", values_to = "count") %>%
  mutate( Nutr_PC2_grp = case_when(
      sample_id %in% id_high ~ "Animal-leaning",
      sample_id %in% id_low ~ "Plant-leaning",
      TRUE ~ NA_character_),
    present = count > 0 ) %>%
  filter(!is.na(Nutr_PC2_grp)) %>%
  mutate(Nutr_PC2_grp = factor(Nutr_PC2_grp, levels = c("Animal-leaning", "Plant-leaning")),
    taxon = factor(taxon, levels = node_order_th005))

rel_long <- rel_df %>%
  select(sample_id, any_of(top_nodes_th005)) %>%
  pivot_longer(cols = -sample_id, names_to = "taxon", values_to = "rel_abundance") %>%
  mutate( Nutr_PC2_grp = case_when(
      sample_id %in% id_high ~ "Animal-leaning",
      sample_id %in% id_low ~ "Plant-leaning",
      TRUE ~ NA_character_)) %>%
  filter(!is.na(Nutr_PC2_grp)) %>%
  mutate(Nutr_PC2_grp = factor(Nutr_PC2_grp, levels = c("Animal-leaning", "Plant-leaning")),
    taxon = factor(taxon, levels = node_order_th005))



count_long_plot <- count_long %>%
  bind_rows(count_long %>% mutate(Nutr_PC2_grp = "Overall")) %>%
  mutate(Nutr_PC2_grp = factor(Nutr_PC2_grp, 
         levels = c("Plant-leaning", "Overall","Animal-leaning") # use this for barplot
          # levels = c("Animal-leaning", "Overall","Plant-leaning")   # use this for legend
          ), 
    taxon = factor(taxon, levels = node_order_th005))

rel_long_plot <- rel_long %>%
  bind_rows(rel_long %>% mutate(Nutr_PC2_grp = "Overall") ) %>%
  mutate( Nutr_PC2_grp = factor(Nutr_PC2_grp, levels = c("Plant-leaning", "Overall","Animal-leaning")),
    taxon = factor(taxon, levels = node_order_th005))


prev_summary <- count_long_plot %>%
  group_by(Nutr_PC2_grp, taxon) %>%
  summarise(prevalence = mean(present, na.rm = TRUE),
    n_present = sum(present, na.rm = TRUE),
    n_total = n(),
    .groups = "drop")


prev_check <- count_long %>%
  group_by(taxon, Nutr_PC2_grp) %>%
  summarise(n_present = sum(present, na.rm = TRUE),
    n_total = n(),
    prevalence = n_present / n_total,
    .groups = "drop")

prev_check %>%
  arrange(taxon, Nutr_PC2_grp)

prev_stat <- count_long %>%
  mutate(Nutr_PC2_grp = factor(Nutr_PC2_grp, levels = c("Animal-leaning", "Plant-leaning")),
    present = factor(present, levels = c(FALSE, TRUE))  ) %>%
  group_by(taxon) %>%
  summarise(p = fisher.test(table(Nutr_PC2_grp, present))$p.value,
    .groups = "drop") %>%
  mutate(p.adj = p.adjust(p, method = "BH"),
    p_label = case_when(
      p.adj < 0.001 ~ "***",
      p.adj < 0.01 ~ "**",
      p.adj < 0.1 ~ "*",
      TRUE ~ "" ) )

prev_stat



p_prev <- ggplot(prev_summary, aes(x = prevalence, y = taxon, fill = Nutr_PC2_grp)) +
  geom_col( position = position_dodge(width = 0.75),
    width = 0.65, alpha = 0.7 ) +
  scale_fill_manual(values = grp_cols_named, name = "NIG2 subset") +
  scale_x_continuous( breaks = c(0, 0.5, 1),
    labels  = c("0", "0.5", "1"),
    limits = c(0, 1),
    expand = expansion(mult = c(0, 0.02)) ) +
  labs(x = "Prevalence",y = NULL, fill = NULL) +
  theme_test(base_size = 12, base_family = "sans") +
  theme(legend.position = "right",
        axis.text.y = element_text(size = 10, color = "black", face = "bold"),
        axis.text.x = element_text(size = 10, color = "black")  )

p_prev



ggsave(file.path(fig_dir, "p_prev.png"), p_prev, width = 6, height = 4.5,  dpi = 300)
ggsave(file.path(fig_dir, "p_prev.svg"), p_prev, width = 6, height = 4.5)

ggsave(file.path(fig_dir, "p_prev_legend.svg"), p_prev, width = 6, height = 4.5)


pseudo_count <- min(rel_long$rel_abundance[rel_long$rel_abundance > 0], na.rm = TRUE) / 2

abund_stat_adj <- rel_long %>%
  left_join(meta_group %>% rownames_to_column("sample_id") %>%
      select(sample_id, Female, Age_year, BMI),   by = "sample_id"  ) %>%
  mutate( log10_rel_abundance = log10(rel_abundance + pseudo_count),
    Nutr_PC2_grp = relevel(factor(Nutr_PC2_grp), ref = "Plant-leaning")) %>%
  group_by(taxon) %>%
  group_modify(~ {
    fit <- lm(log10_rel_abundance ~ Nutr_PC2_grp + Female + Age_year + BMI, data = .x)
    broom::tidy(fit)
  }) %>%
  ungroup() %>%
  filter(term == "Nutr_PC2_grpAnimal-leaning") %>%
  mutate(p.adj = p.adjust(p.value, method = "BH"),
    p_label = case_when(
      p.adj < 0.001 ~ "***",
      p.adj < 0.01 ~ "**",
      p.adj < 0.1 ~ "*",
      TRUE ~ "" ) )

rel_long_plot_log <- rel_long_plot %>%
  mutate(rel_abundance_pct = (rel_abundance + pseudo_count) * 100,
    log10_rel_abundance_pct = log10(rel_abundance_pct),
    Nutr_PC2_grp = factor(Nutr_PC2_grp,
      levels = c("Plant-leaning", "Overall","Animal-leaning") ),
    taxon = factor(taxon, levels = node_order_th005))

x_breaks_pct <- c(0.01, 0.1, 1, 10)
x_min_pct <- min(rel_long_plot_log$rel_abundance_pct, na.rm = TRUE)
x_max_pct <- max(rel_long_plot_log$rel_abundance_pct, na.rm = TRUE)

x_limits_log <- range(log10(c(x_min_pct, x_max_pct)), na.rm = TRUE)

abund_label_df <- rel_long_plot_log %>%
  group_by(taxon) %>%
  summarise(x_pos = max(log10_rel_abundance_pct, na.rm = TRUE), .groups = "drop") %>%
  left_join(abund_stat_adj %>% select(taxon, p.adj, p_label),   by = "taxon") %>%
  filter(p_label != "") %>%
  mutate(x_pos = x_pos + 0.25,taxon = factor(taxon, levels = node_order_th005))

p_abund <- ggplot(rel_long_plot_log, 
                  aes(x = log10_rel_abundance_pct, y = taxon,
                     color = Nutr_PC2_grp,  fill = Nutr_PC2_grp)) +
  geom_hline( yintercept = seq_along(node_order_th005), color = "grey92", linewidth = 0.4) +
  geom_boxplot(position = position_dodge(width = 0.75),
    width = 0.6, outlier.shape = NA, linewidth = 0.35, alpha = 0.3) +
  geom_text(
    data = abund_label_df,
    aes(x = x_pos, y = taxon, label = p_label),
    inherit.aes = FALSE,
    size = 4,
    color = "black"
  ) +
  scale_color_manual(values = grp_cols_named) +
  scale_fill_manual(values = grp_cols_named) +
  scale_x_continuous( breaks = log10(x_breaks_pct),
    labels = x_breaks_pct,
    limits = c(min(log10(x_breaks_pct)),
      max(log10(x_breaks_pct)) + 0.4),
    expand = expansion(mult = c(0.02, 0.02))) +
  labs( x = "RA (%)", y = NULL, color = NULL,fill = NULL) +
  theme_test(base_size = 12, base_family = "sans") +
  theme(legend.position = "right",
    axis.text.y = element_text(size = 10, color = "black", face = "bold"),
    axis.ticks.y = element_blank(),
    axis.text.x = element_text(size = 10,  color = "black") )

p_abund



ggsave(file.path(fig_dir, "p_abund.png"), p_abund, width = 6, height = 4.5,  dpi = 300)
ggsave(file.path(fig_dir, "p_abund.svg"), p_abund, width = 6, height = 4.5)

# ggsave(file.path(fig_dir, "p_prev_legend.svg"), p_prev, width = 6, height = 4.5)



