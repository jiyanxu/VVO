# VVO-2/revision_scripts/network_functions.R


# Function 1-------------
prepare_network_matrix <- function(genus_data, metadata = NULL) {
  
  genus_mclr <- SPRING::mclr(genus_data)
  
  if (!is.null(metadata)) {
    stopifnot(identical(rownames(genus_mclr), rownames(metadata)))
    if (anyNA(metadata)) {stop("metadata contains missing values")}
    metadata <- metadata %>%
      mutate(across(everything(), as.numeric))
    X <- cbind(genus_mclr, metadata)
  } else {
    X <- genus_mclr}
  
  X <- as.matrix(X)
  storage.mode(X) <- "numeric"
  
  keep_var <- apply(X, 2, sd, na.rm = TRUE) > 0
  
  X <- X[  , keep_var,  drop = FALSE]
  
  return(X)
}

# end-----







# Function 2----------------------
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
  
  ind.sample <- replicate(rep.num,  sample(c(1L:n), floor(n * subsample.ratio), replace = FALSE), simplify = FALSE)
  
  if(refit){tmp <- 1L:n
    attr(tmp, "full") <- TRUE
    ind.sample <- c(list(tmp), ind.sample)
  }
  
  if(!is.null(seed)) set.seed(NULL)
  
  estFun <- function(ind.sample, fargs){
    tmp <- do.call(fun, c(fargs, list(data = data[ind.sample, , drop = FALSE])) )
  
    if(!("path" %in% names(tmp))){stop("Error: expected data structure with 'path' member")}
    if(isTRUE(attr(ind.sample, "full"))){return(tmp)} else {return(tmp$path)}
  }
  
  if(lb.stars){
    if(!("stars" %in% criterion)){stop("Lower/Upper bound method must be used with StARS")}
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
    lb.premerge.reord <- lapply(1L:nlams,  function(i){lapply(1L:minN, function(j){lb.premerge[[j]][[i]]} ) } )
    
    lb.est <- pulsar:::stars.stability(lb.premerge.reord, thresh, minN, p)
    
    if(lb.est$opt.index == 1){warning("Accurate lower bound could not be determined with the first 2 subsamples")}
    
    if(ub.stars){
      pmean <- sapply(lb.est$merge, function(x){sum(x) / (p * (p - 1))} )
      
      ub.summary <- cummax(4 * pmean * (1 - pmean))
      tmpub <- pulsar:::.starsind(ub.summary, thresh, 1)
      
      if(any(ub.summary == 0)){ub.index <- max(tmpub, max(which(ub.summary == 0)) + 1)} else {
        ub.index <- max(tmpub, 1) }
    } else {ub.index <- 1}
    
    fargs$lambda <- fargs$lambda[ub.index:lb.est$opt.index]
    nlams <- length(fargs$lambda)
    
    lb.premerge <- lapply(lb.premerge,function(ppm){ppm[ub.index:lb.est$opt.index]})
    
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
      direction <- if(any(est$stars$summary >= 0.1)){"larger"} else {"smaller"}
      warning(paste("Optimal lambda may be",direction,"than the supplied values"))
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

# end--------------------------------




# Function 3 -----------

select_lambda_stars <- function(
    X,
    lambda.min.ratio = 0.05,
    nlambda = 30,
    rep.num = 50,
    subsample.ratio = 0.8,
    thresh = 0.1,
    seed = 10010,
    ncores = 1,
    edge_cutoff = 0,
    edge_mode = c("positive", "all")
) {
  
  library(huge)
  library(glasso)
  library(pulsar)
  
  edge_mode <- match.arg(edge_mode)
  
  
  ## Estimator used by pulsar/StARS
  glasso_skeptic_path_local <- function(
    data,
    lambda,
    edge_cutoff = 0,
    edge_mode = c("positive", "all"),
    verbose = FALSE
  ) {
    
    edge_mode <- match.arg(edge_mode)
    
    
    # Precision matrix -> partial correlation matrix
    precision_to_pcor <- function(precision_mat) {
      
      d <- sqrt(diag(precision_mat))
      
      pcor <- -precision_mat / outer(d, d)
      
      diag(pcor) <- 0
      
      return(pcor)
    }
    
    
    # Skeptic correlation matrix
    S <- huge::huge.npn(
      data,
      npn.func = "skeptic",
      verbose = FALSE
    )
    
    S <- as.matrix(S)
    diag(S) <- 1
    
    
    # Store adjacency matrices across lambda values
    path <- vector(
      "list",
      length(lambda)
    )
    
    
    for (k in seq_along(lambda)) {
      
      fit <- glasso::glasso(
        s = S,
        rho = lambda[k]
      )
      
      
      pcor <- precision_to_pcor(
        fit$wi
      )
      
      
      adj <- matrix(
        0,
        nrow = ncol(data),
        ncol = ncol(data)
      )
      
      
      ## Define edge presence
      if (edge_mode == "positive") {
        
        adj[
          pcor > edge_cutoff
        ] <- 1
        
      } else if (edge_mode == "all") {
        
        adj[
          abs(pcor) > edge_cutoff
        ] <- 1
      }
      
      
      diag(adj) <- 0
      
      rownames(adj) <- colnames(data)
      colnames(adj) <- colnames(data)
      
      
      path[[k]] <- adj
    }
    
    
    return(
      list(
        path = path,
        lambda = lambda
      )
    )
  }
  
  
  ## Number of variables
  p <- ncol(X)
  
  
  ## Initial skeptic correlation matrix
  S0 <- huge::huge.npn(
    X,
    npn.func = "skeptic",
    verbose = FALSE
  )
  
  S0 <- as.matrix(S0)
  diag(S0) <- 1
  
  
  ## Lambda sequence
  lambda.max <- max(
    abs(
      S0 - diag(p)
    ),
    na.rm = TRUE
  )
  
  lambda.min <- lambda.min.ratio * lambda.max
  
  lambdaseq <- exp(
    seq(
      log(lambda.max),
      log(lambda.min),
      length.out = nlambda
    )
  )
  
  
  ## StARS
  out_stars <- pulsar_mod(
    data = X,
    fun = glasso_skeptic_path_local,
    fargs = list(
      lambda = lambdaseq,
      edge_cutoff = edge_cutoff,
      edge_mode = edge_mode,
      verbose = FALSE
    ),
    criterion = "stars",
    thresh = thresh,
    subsample.ratio = subsample.ratio,
    rep.num = rep.num,
    seed = seed,
    ncores = ncores,
    refit = TRUE
  )
  
  
  ## Selected lambda
  lambda_stars <- lambdaseq[
    out_stars$stars$opt.index
  ]
  
  
  ## Subsample indices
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
        edge_cutoff = edge_cutoff,
        edge_mode = edge_mode
      )
    )
  )
}
# end ----




# Function 4 -------

run_network <- function(
    genus_data,
    metadata = NULL,
    lambda,
    edge_cutoff = 0,
    edge_mode = c("positive", "all"),
    n_subsamples = 50,
    subsample_ratio = 0.8,
    seed = 10010
) {
  
  library(igraph)
  library(glasso)
  library(huge)
  
  edge_mode <- match.arg(edge_mode)
  
  
  if (missing(lambda) || is.null(lambda)) {
    stop(
      "lambda must be provided. ",
      "Use select_lambda_stars() first, then pass the selected lambda here."
    )
  }
  
  
  set.seed(seed)
  
  
  ## Labels
  edge_definition <- switch(
    edge_mode,
    positive = "positive partial correlations from graphical lasso",
    all = "positive and negative partial correlations from graphical lasso"
  )
  
  
  ## Helper:
  ## precision matrix -> partial correlation matrix
  precision_to_pcor <- function(precision_mat) {
    
    d <- sqrt(diag(precision_mat))
    
    pcor <- -precision_mat / outer(
      d,
      d
    )
    
    diag(pcor) <- 0
    
    ## Enforce exact symmetry
    pcor <- (
      pcor + t(pcor)
    ) / 2
    
    return(pcor)
  }
  
  
  ## Helper:
  ## partial correlation matrix -> weighted graph
  pcor_to_graph <- function(
    pcor_mat,
    edge_mode = c("positive", "all"),
    edge_cutoff = 0
  ) {
    
    edge_mode <- match.arg(edge_mode)
    
    adj <- pcor_mat
    
    diag(adj) <- 0
    
    
    if (edge_mode == "positive") {
      
      adj[
        adj <= edge_cutoff
      ] <- 0
      
    } else if (edge_mode == "all") {
      
      adj[
        abs(adj) <= edge_cutoff
      ] <- 0
    }
    
    
    g <- igraph::graph_from_adjacency_matrix(
      adj,
      mode = "undirected",
      weighted = TRUE,
      diag = FALSE
    )
    
    
    ## Store edge attributes explicitly
    if (ecount(g) > 0) {
      
      E(g)$rho <- E(g)$weight
      
      E(g)$abs_rho <- abs(
        E(g)$rho
      )
      
      E(g)$sign <- ifelse(
        E(g)$rho > 0,
        "positive",
        "negative"
      )
    }
    
    
    return(g)
  }
  
  
  ## Helper:
  ## add missing vertices back as isolated vertices
  restore_vertices <- function(
    g,
    all_variables
  ) {
    
    missing_vertices <- setdiff(
      all_variables,
      V(g)$name
    )
    
    if (length(missing_vertices) > 0) {
      
      g <- add_vertices(
        g,
        nv = length(missing_vertices),
        name = missing_vertices
      )
    }
    
    
    ## Keep consistent vertex order
    g <- permute(
      g,
      match(
        all_variables,
        V(g)$name
      )
    )
    
    
    return(g)
  }
  
  
  ## Helper:
  ## fit one network from a prepared matrix
  fit_graph <- function(
    X,
    all_variables = colnames(X)
  ) {
    
    ## Remove variables that become constant
    keep_var <- apply(
      X,
      2,
      sd,
      na.rm = TRUE
    ) > 0
    
    
    removed_vars <- colnames(X)[
      !keep_var
    ]
    
    
    X_fit <- X[
      ,
      keep_var,
      drop = FALSE
    ]
    
    
    if (ncol(X_fit) < 2) {
      stop(
        "Fewer than two non-zero-variance variables remain."
      )
    }
    
    
    ## Skeptic correlation
    S <- huge::huge.npn(
      X_fit,
      npn.func = "skeptic",
      verbose = FALSE
    )
    
    S <- as.matrix(S)
    
    diag(S) <- 1
    
    rownames(S) <- colnames(X_fit)
    colnames(S) <- colnames(X_fit)
    
    
    ## Graphical lasso
    glasso_fit <- glasso::glasso(
      s = S,
      rho = lambda
    )
    
    
    precision <- glasso_fit$wi
    
    rownames(precision) <- colnames(X_fit)
    colnames(precision) <- colnames(X_fit)
    
    
    ## Partial correlations
    pcor <- precision_to_pcor(
      precision
    )
    
    rownames(pcor) <- colnames(X_fit)
    colnames(pcor) <- colnames(X_fit)
    
    
    ## Graph
    graph <- pcor_to_graph(
      pcor_mat = pcor,
      edge_mode = edge_mode,
      edge_cutoff = edge_cutoff
    )
    
    
    ## Restore variables absent because of zero variance
    graph <- restore_vertices(
      graph,
      all_variables = all_variables
    )
    
    
    return(
      list(
        graph = graph,
        correlation = S,
        precision = precision,
        partial_cor = pcor,
        variables_kept = colnames(X_fit),
        variables_removed = removed_vars
      )
    )
  }
  
  
  cat(
    "========== NETWORK ANALYSIS: FIXED StARS LAMBDA ==========\n"
  )
  
  cat(
    "Using fixed lambda:",
    lambda,
    "\n"
  )
  
  cat(
    "Edge mode:",
    edge_mode,
    "\n"
  )
  
  cat(
    "Edge definition:",
    edge_definition,
    "\n"
  )
  
  
  ## Prepare full data matrix
  X <- prepare_network_matrix(
    genus_data = genus_data,
    metadata = metadata
  )
  
  
  all_variables <- colnames(X)
  
  
  cat(
    nrow(X),
    "samples\n"
  )
  
  cat(
    ncol(X),
    "variables\n"
  )
  
  
  ## Final full-data network
  cat(
    "Estimating full-data network...\n"
  )
  
  
  fit_final <- fit_graph(
    X,
    all_variables = all_variables
  )
  
  
  g_final <- fit_final$graph
  
  
  n_positive <- if (
    ecount(g_final) > 0
  ) {
    sum(
      E(g_final)$sign == "positive"
    )
  } else {
    0
  }
  
  
  n_negative <- if (
    ecount(g_final) > 0
  ) {
    sum(
      E(g_final)$sign == "negative"
    )
  } else {
    0
  }
  
  
  cat(
    "Final network:\n"
  )
  
  cat(
    "Edges:",
    ecount(g_final),
    "\n"
  )
  
  cat(
    "Positive edges:",
    n_positive,
    "\n"
  )
  
  cat(
    "Negative edges:",
    n_negative,
    "\n"
  )
  
  cat(
    "Mean degree:",
    round(
      mean(
        degree(g_final)
      ),
      2
    ),
    "\n"
  )
  
  cat(
    "Largest component:",
    ifelse(
      ecount(g_final) > 0,
      max(
        components(g_final)$csize
      ),
      1
    ),
    "\n"
  )
  
  
  ## Repeated subsampling
  cat(
    "Running repeated subsampling...\n"
  )
  
  
  sample_ids <- rownames(X)
  
  
  graph_list <- vector(
    "list",
    n_subsamples
  )
  
  
  subsample_ids_list <- vector(
    "list",
    n_subsamples
  )
  
  
  fit_info_list <- vector(
    "list",
    n_subsamples
  )
  
  
  for (i in seq_len(n_subsamples)) {
    
    subsamp_ids <- sample(
      sample_ids,
      size = floor(
        length(sample_ids) *
          subsample_ratio
      ),
      replace = FALSE
    )
    
    
    subsample_ids_list[[i]] <- subsamp_ids
    
    
    X_sub <- X[
      subsamp_ids,
      ,
      drop = FALSE
    ]
    
    
    fit_sub <- fit_graph(
      X_sub,
      all_variables = all_variables
    )
    
    
    graph_list[[i]] <- fit_sub$graph
    
    
    fit_info_list[[i]] <- list(
      variables_kept = fit_sub$variables_kept,
      variables_removed = fit_sub$variables_removed
    )
  }
  
  
  cat(
    "Analysis complete.\n"
  )
  
  
  ## Final taxa retained
  taxa_final <- intersect(
    colnames(genus_data),
    fit_final$variables_kept
  )
  
  
  return(
    list(
      
      graph_final = g_final,
      
      graph_subsamples = graph_list,
      
      subsample_ids = subsample_ids_list,
      
      subsample_fit_info = fit_info_list,
      
      partial_cor_final = fit_final$partial_cor,
      
      precision_final = fit_final$precision,
      
      correlation_final = fit_final$correlation,
      
      lambda = lambda,
      
      taxa_kept = taxa_final,
      
      variables_kept = fit_final$variables_kept,
      
      variables_removed = fit_final$variables_removed,
      
      X = X,
      
      edge_counts = list(
        total = ecount(g_final),
        positive = n_positive,
        negative = n_negative
      ),
      
      parameters = list(
        lambda = lambda,
        edge_cutoff = edge_cutoff,
        edge_mode = edge_mode,
        n_subsamples = n_subsamples,
        subsample_ratio = subsample_ratio,
        seed = seed,
        edge_definition = edge_definition,
        npn_func = "skeptic",
        lambda_selection = "StARS / fixed lambda"
      )
    )
  )
}

# end -----


# Function 5 ------------
network_characterization_microbe <- function(fit, seed = 10010) {
  
  library(dplyr)
  library(tibble)
  library(igraph)
  
  cat("========== MICROBE-ONLY NETWORK CHARACTERIZATION ==========\n")
  
  microbe_nodes <- intersect(
    fit$taxa_kept,
    V(fit$graph_final)$name
  )
  
  cat(length(microbe_nodes), "microbial nodes retained in graph\n")
  
  ## Extract microbe-only induced graph
  extract_microbe_graph <- function(g, microbe_nodes) {
    induced_subgraph(
      g,
      vids = V(g)[name %in% microbe_nodes]
    )
  }
  
  ## Ensure standardized edge attributes
  standardize_graph_edges <- function(g) {
    
    if (ecount(g) == 0) {
      return(g)
    }
    
    if (is.null(E(g)$rho)) {
      E(g)$rho <- E(g)$weight
    }
    
    if (is.null(E(g)$abs_rho)) {
      E(g)$abs_rho <- abs(E(g)$rho)
    }
    
    if (is.null(E(g)$sign)) {
      E(g)$sign <- ifelse(
        E(g)$rho > 0,
        "positive",
        "negative"
      )
    }
    
    g
  }
  
  # ## Louvain modularity using absolute edge weights
  # safe_modularity_abs <- function(g, seed = 10010) {
  #   
  #   if (ecount(g) == 0) {
  #     return(NA_real_)
  #   }
  #   
  #   g <- standardize_graph_edges(g)
  #   
  #   withr::with_seed(
  #     seed,
  #     {
  #       cl <- cluster_louvain(
  #         g,
  #         weights = E(g)$abs_rho
  #       )
  #       
  #       modularity(
  #         cl,
  #         weights = E(g)$abs_rho
  #       )
  #     }
  #   )
  # }
  # 
  # ## Unweighted Louvain modularity
  # safe_modularity_unweighted <- function(g, seed = 10010) {
  #   
  #   if (ecount(g) == 0) {
  #     return(NA_real_)
  #   }
  #   
  #   withr::with_seed(
  #     seed,
  #     {
  #       cl <- cluster_louvain(
  #         g,
  #         weights = NA
  #       )
  #       
  #       modularity(
  #         cl,
  #         weights = NA
  #       )
  #     }
  #   )
  # }
  ## Louvain modularity using absolute edge weights
  safe_modularity_abs <- function(g, seed = 10010) {
    
    if (ecount(g) == 0) {
      return(NA_real_)
    }
    
    ## Explicitly construct non-negative weights
    if (!is.null(E(g)$rho)) {
      w <- abs(E(g)$rho)
    } else {
      w <- abs(E(g)$weight)
    }
    
    if (anyNA(w) || any(!is.finite(w))) {
      stop("Non-finite edge weights detected in modularity calculation.")
    }
    
    if (any(w < 0)) {
      stop("Negative weights remain after absolute-value transformation.")
    }
    
    withr::with_seed(
      seed,
      {
        cl <- cluster_louvain(
          g,
          weights = w
        )
        
        modularity(
          g,
          membership = membership(cl),
          weights = w
        )
      }
    )
  }
  
  ## Unweighted Louvain modularity
  safe_modularity_unweighted <- function(g, seed = 10010) {
    
    if (ecount(g) == 0) {
      return(NA_real_)
    }
    
    ## Explicit unit weights prevent igraph from falling back
    ## to the signed "weight" edge attribute
    w <- rep(1, ecount(g))
    
    withr::with_seed(
      seed,
      {
        cl <- cluster_louvain(
          g,
          weights = w
        )
        
        modularity(
          g,
          membership = membership(cl),
          weights = w
        )
      }
    )
  }
  
  # ## Absolute-weight eigenvector centrality
  # safe_eigenvector_abs <- function(g) {
  #   
  #   if (vcount(g) == 0) {
  #     return(numeric())
  #   }
  #   
  #   if (ecount(g) == 0) {
  #     return(
  #       setNames(
  #         rep(0, vcount(g)),
  #         V(g)$name
  #       )
  #     )
  #   }
  #   
  #   g <- standardize_graph_edges(g)
  #   
  #   eigen_centrality(
  #     g,
  #     weights = E(g)$abs_rho,
  #     directed = FALSE,
  #     scale = TRUE
  #   )$vector
  # }
  safe_eigenvector_abs <- function(g) {
    
    if (vcount(g) == 0) {
      return(numeric())
    }
    
    if (ecount(g) == 0) {
      return(
        setNames(
          rep(0, vcount(g)),
          V(g)$name
        )
      )
    }
    
    if (!is.null(E(g)$rho)) {
      w <- abs(E(g)$rho)
    } else {
      w <- abs(E(g)$weight)
    }
    
    eigen_centrality(
      g,
      weights = w,
      directed = FALSE,
      scale = TRUE
    )$vector
  }
  ## Largest connected component
  safe_lcc <- function(g) {
    
    if (vcount(g) == 0) {
      return(0)
    }
    
    comp <- components(g)
    
    if (length(comp$csize) == 0) {
      return(0)
    }
    
    max(comp$csize)
  }
  
  ## Number of connected components
  safe_n_components <- function(g) {
    
    if (vcount(g) == 0) {
      return(0)
    }
    
    components(g)$no
  }
  
  ## Standardized edge table
  standardize_edge_df <- function(edge_df) {
    
    if (nrow(edge_df) == 0) {
      return(
        tibble(
          from = character(),
          to = character(),
          weight = numeric(),
          rho = numeric(),
          abs_rho = numeric(),
          sign = character()
        )
      )
    }
    
    if (!"weight" %in% names(edge_df) &&
        "rho" %in% names(edge_df)) {
      edge_df$weight <- edge_df$rho
    }
    
    if (!"rho" %in% names(edge_df)) {
      edge_df$rho <- edge_df$weight
    }
    
    if (!"abs_rho" %in% names(edge_df)) {
      edge_df$abs_rho <- abs(edge_df$rho)
    }
    
    if (!"sign" %in% names(edge_df)) {
      edge_df$sign <- ifelse(
        edge_df$rho > 0,
        "positive",
        "negative"
      )
    }
    
    edge_df %>%
      mutate(
        node1 = pmin(from, to),
        node2 = pmax(from, to)
      ) %>%
      select(-from, -to) %>%
      rename(
        from = node1,
        to = node2
      ) %>%
      relocate(
        from,
        to,
        weight,
        rho,
        abs_rho,
        sign
      )
  }
  
  ## Summarize topology of one graph
  summarize_topology <- function(g) {
    
    g <- standardize_graph_edges(g)
    
    if (ecount(g) > 0) {
      n_positive <- sum(E(g)$sign == "positive")
      n_negative <- sum(E(g)$sign == "negative")
      total_abs_weight <- sum(E(g)$abs_rho)
      mean_abs_weight <- mean(E(g)$abs_rho)
    } else {
      n_positive <- 0
      n_negative <- 0
      total_abs_weight <- 0
      mean_abs_weight <- NA_real_
    }
    
    tibble(
      n_nodes = vcount(g),
      n_edges = ecount(g),
      n_positive_edges = n_positive,
      n_negative_edges = n_negative,
      mean_degree = ifelse(
        vcount(g) > 0,
        mean(degree(g)),
        NA_real_
      ),
      density = ifelse(
        vcount(g) > 1,
        edge_density(g),
        NA_real_
      ),
      modularity_abs = safe_modularity_abs(
        g,
        seed = seed
      ),
      modularity_unweighted = safe_modularity_unweighted(
        g,
        seed = seed
      ),
      lcc_size = safe_lcc(g),
      n_components = safe_n_components(g),
      total_abs_weight = total_abs_weight,
      mean_abs_weight = mean_abs_weight
    )
  }
  
  ## Final microbe-only network
  g_final_microbe <- extract_microbe_graph(
    fit$graph_final,
    microbe_nodes
  )
  
  g_final_microbe <- standardize_graph_edges(
    g_final_microbe
  )
  
  topology_summary <- summarize_topology(
    g_final_microbe
  )
  
  ## Microbe-only subsample graphs
  graph_microbe_subsamples <- lapply(
    fit$graph_subsamples,
    function(g) {
      g_microbe <- extract_microbe_graph(
        g,
        microbe_nodes
      )
      
      standardize_graph_edges(
        g_microbe
      )
    }
  )
  
  n_subsamples <- length(
    graph_microbe_subsamples
  )
  
  centrality_list <- vector(
    "list",
    n_subsamples
  )
  
  edge_list <- vector(
    "list",
    n_subsamples
  )
  
  topology_subsample_list <- vector(
    "list",
    n_subsamples
  )
  
  for (i in seq_len(n_subsamples)) {
    
    g_sub <- graph_microbe_subsamples[[i]]
    
    ## Topology
    topology_subsample_list[[i]] <- summarize_topology(
      g_sub
    ) %>%
      mutate(
        subsample = i,
        .before = 1
      )
    
    ## Centrality
    eigen_tmp <- safe_eigenvector_abs(
      g_sub
    )
    
    if (ecount(g_sub) > 0) {
      
      signed_strength <- strength(
        g_sub,
        weights = E(g_sub)$rho
      )
      
      abs_strength <- strength(
        g_sub,
        weights = E(g_sub)$abs_rho
      )
      
    } else {
      
      signed_strength <- rep(
        0,
        vcount(g_sub)
      )
      
      abs_strength <- rep(
        0,
        vcount(g_sub)
      )
    }
    
    cent_df <- tibble(
      node = V(g_sub)$name,
      degree = degree(g_sub),
      signed_strength = signed_strength,
      abs_strength = abs_strength,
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
      harmonic = harmonic_centrality(
        g_sub,
        weights = NA,
        normalized = FALSE
      ),
      eigenvector = as.numeric(
        eigen_tmp[V(g_sub)$name]
      ),
      subsample = i
    )
    
    centrality_list[[i]] <- cent_df
    
    ## Edge table
    edge_df <- as_data_frame(
      g_sub,
      what = "edges"
    ) %>%
      standardize_edge_df() %>%
      mutate(
        subsample = i
      )
    
    edge_list[[i]] <- edge_df
  }
  
  topology_subsample <- bind_rows(
    topology_subsample_list
  )
  
  centrality_all <- bind_rows(
    centrality_list
  )
  
  centrality_summary <- centrality_all %>%
    group_by(node) %>%
    summarise(
      mean_degree = mean(
        degree,
        na.rm = TRUE
      ),
      sd_degree = sd(
        degree,
        na.rm = TRUE
      ),
      mean_signed_strength = mean(
        signed_strength,
        na.rm = TRUE
      ),
      sd_signed_strength = sd(
        signed_strength,
        na.rm = TRUE
      ),
      mean_abs_strength = mean(
        abs_strength,
        na.rm = TRUE
      ),
      sd_abs_strength = sd(
        abs_strength,
        na.rm = TRUE
      ),
      mean_betweenness = mean(
        betweenness,
        na.rm = TRUE
      ),
      sd_betweenness = sd(
        betweenness,
        na.rm = TRUE
      ),
      mean_closeness = mean(
        closeness,
        na.rm = TRUE
      ),
      sd_closeness = sd(
        closeness,
        na.rm = TRUE
      ),
      mean_harmonic = mean(
        harmonic,
        na.rm = TRUE
      ),
      sd_harmonic = sd(
        harmonic,
        na.rm = TRUE
      ),
      mean_eigenvector = mean(
        eigenvector,
        na.rm = TRUE
      ),
      sd_eigenvector = sd(
        eigenvector,
        na.rm = TRUE
      ),
      presence_frequency = mean(
        degree > 0,
        na.rm = TRUE
      ),
      .groups = "drop"
    ) %>%
    arrange(
      desc(mean_eigenvector)
    )
  
  ## Edge stability
  edge_all <- bind_rows(
    edge_list
  )
  
  if (nrow(edge_all) > 0) {
    
    edge_stability <- edge_all %>%
      group_by(from, to) %>%
      summarise(
        freq = n(),
        stability = freq / n_subsamples,
        positive_freq = sum(
          sign == "positive"
        ),
        negative_freq = sum(
          sign == "negative"
        ),
        positive_stability = positive_freq / n_subsamples,
        negative_stability = negative_freq / n_subsamples,
        dominant_sign = case_when(
          positive_freq > negative_freq ~ "positive",
          negative_freq > positive_freq ~ "negative",
          TRUE ~ "mixed"
        ),
        sign_consistency = max(
          positive_freq,
          negative_freq
        ) / freq,
        mean_rho = mean(
          rho,
          na.rm = TRUE
        ),
        sd_rho = sd(
          rho,
          na.rm = TRUE
        ),
        mean_abs_rho = mean(
          abs_rho,
          na.rm = TRUE
        ),
        sd_abs_rho = sd(
          abs_rho,
          na.rm = TRUE
        ),
        .groups = "drop"
      ) %>%
      arrange(
        desc(stability),
        desc(mean_abs_rho)
      )
    
  } else {
    
    edge_stability <- tibble(
      from = character(),
      to = character(),
      freq = integer(),
      stability = numeric(),
      positive_freq = integer(),
      negative_freq = integer(),
      positive_stability = numeric(),
      negative_stability = numeric(),
      dominant_sign = character(),
      sign_consistency = numeric(),
      mean_rho = numeric(),
      sd_rho = numeric(),
      mean_abs_rho = numeric(),
      sd_abs_rho = numeric()
    )
  }
  
  ## Stable keystone-like taxa
  if (
    nrow(centrality_summary) > 0 &&
    any(
      is.finite(
        centrality_summary$mean_eigenvector
      )
    )
  ) {
    
    eigen_cutoff <- quantile(
      centrality_summary$mean_eigenvector,
      0.90,
      na.rm = TRUE
    )
    
    stable_keystone <- centrality_summary %>%
      filter(
        mean_eigenvector >= eigen_cutoff,
        presence_frequency >= 0.75
      )
    
  } else {
    
    stable_keystone <- centrality_summary[
      0,
      ,
      drop = FALSE
    ]
  }
  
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
        characterization = paste(
          "microbe-only induced subgraph from",
          "metadata-adjusted full network"
        ),
        n_subsamples = n_subsamples,
        lambda = fit$lambda,
        edge_cutoff = fit$parameters$edge_cutoff,
        edge_mode = fit$parameters$edge_mode,
        modularity = paste(
          "Louvain using absolute edge weights;",
          "unweighted modularity also reported"
        ),
        eigenvector = "absolute-edge-weight eigenvector centrality",
        betweenness = "unweighted",
        closeness = "unweighted",
        harmonic = "unweighted"
      )
    )
  )
}
# end----



# Function 6 ----------

network_topology_once <- function(
    genus_data,
    metadata = NULL,
    lambda,
    edge_cutoff = 0,
    edge_mode = c("positive", "all"),
    seed = 10010
) {
  
  edge_mode <- match.arg(edge_mode)
  
  if (missing(lambda) || is.null(lambda)) {
    stop("lambda must be provided.")
  }
  
  if (edge_cutoff < 0) {
    stop("edge_cutoff must be >= 0.")
  }
  
  ## Keep the original microbial node set for topology comparability
  microbe_nodes_all <- colnames(genus_data)
  
  ## Prepare matrix
  X <- prepare_network_matrix(
    genus_data = genus_data,
    metadata = metadata
  )
  
  if (ncol(X) < 2) {
    stop("Fewer than two non-zero-variance variables remain.")
  }
  
  ## Skeptic correlation
  S <- huge::huge.npn(
    X,
    npn.func = "skeptic",
    verbose = FALSE
  )
  
  S <- as.matrix(S)
  diag(S) <- 1
  
  ## Graphical lasso
  glasso_fit <- glasso::glasso(
    s = S,
    rho = lambda
  )
  
  precision <- glasso_fit$wi
  
  ## Precision matrix -> partial correlation matrix
  d <- sqrt(diag(precision))
  pcor <- -precision / outer(d, d)
  diag(pcor) <- 0
  
  ## Enforce exact symmetry
  pcor <- (pcor + t(pcor)) / 2
  
  rownames(pcor) <- colnames(X)
  colnames(pcor) <- colnames(X)
  
  ## Define edges
  adj <- pcor
  
  if (edge_mode == "positive") {
    adj[adj <= edge_cutoff] <- 0
  } else {
    adj[abs(adj) <= edge_cutoff] <- 0
  }
  
  ## Full graph
  g <- igraph::graph_from_adjacency_matrix(
    adj,
    mode = "undirected",
    weighted = TRUE,
    diag = FALSE
  )
  
  if (igraph::ecount(g) > 0) {
    igraph::E(g)$rho <- igraph::E(g)$weight
    igraph::E(g)$abs_rho <- abs(igraph::E(g)$rho)
    igraph::E(g)$sign <- ifelse(
      igraph::E(g)$rho > 0,
      "positive",
      "negative"
    )
  }
  
  ## Extract microbial subgraph
  microbe_nodes_present <- intersect(
    microbe_nodes_all,
    igraph::V(g)$name
  )
  
  g_microbe <- igraph::induced_subgraph(
    g,
    vids = igraph::V(g)[name %in% microbe_nodes_present]
  )
  
  ## Restore microbial variables removed because of zero variance
  missing_microbe_nodes <- setdiff(
    microbe_nodes_all,
    igraph::V(g_microbe)$name
  )
  
  if (length(missing_microbe_nodes) > 0) {
    g_microbe <- igraph::add_vertices(
      g_microbe,
      nv = length(missing_microbe_nodes),
      name = missing_microbe_nodes
    )
  }
  
  ## Edge counts
  if (igraph::ecount(g_microbe) > 0) {
    n_positive <- sum(
      igraph::E(g_microbe)$sign == "positive"
    )
    
    n_negative <- sum(
      igraph::E(g_microbe)$sign == "negative"
    )
    
    total_abs_weight <- sum(
      igraph::E(g_microbe)$abs_rho
    )
    
    mean_abs_weight <- mean(
      igraph::E(g_microbe)$abs_rho
    )
    
  } else {
    n_positive <- 0
    n_negative <- 0
    total_abs_weight <- 0
    mean_abs_weight <- NA_real_
  }
  
  # ## Absolute-weight Louvain modularity
  # if (igraph::ecount(g_microbe) == 0) {
  #   
  #   modularity_abs <- NA_real_
  #   modularity_unweighted <- NA_real_
  #   
  # } else {
  #   
  #   modularity_abs <- withr::with_seed(
  #     seed,
  #     {
  #       cl <- igraph::cluster_louvain(
  #         g_microbe,
  #         weights = igraph::E(g_microbe)$abs_rho
  #       )
  #       
  #       igraph::modularity(
  #         cl,
  #         weights = igraph::E(g_microbe)$abs_rho
  #       )
  #     }
  #   )
  #   
  #   modularity_unweighted <- withr::with_seed(
  #     seed,
  #     {
  #       cl <- igraph::cluster_louvain(
  #         g_microbe,
  #         weights = NA
  #       )
  #       
  #       igraph::modularity(
  #         cl,
  #         weights = NA
  #       )
  #     }
  #   )
  # }
  ## Modularity
  if (igraph::ecount(g_microbe) == 0) {
    
    modularity_abs <- NA_real_
    modularity_unweighted <- NA_real_
    
  } else {
    
    ## Explicit non-negative weights for signed networks
    if (!is.null(igraph::E(g_microbe)$rho)) {
      w_abs <- abs(igraph::E(g_microbe)$rho)
    } else {
      w_abs <- abs(igraph::E(g_microbe)$weight)
    }
    
    if (anyNA(w_abs) || any(!is.finite(w_abs))) {
      stop("Non-finite edge weights detected in modularity calculation.")
    }
    
    if (any(w_abs < 0)) {
      stop("Negative weights remain after absolute-value transformation.")
    }
    
    modularity_abs <- withr::with_seed(
      seed,
      {
        cl <- igraph::cluster_louvain(
          g_microbe,
          weights = w_abs
        )
        
        igraph::modularity(
          g_microbe,
          membership = igraph::membership(cl),
          weights = w_abs
        )
      }
    )
    
    ## Explicit unit weights for unweighted modularity
    w_unweighted <- rep(
      1,
      igraph::ecount(g_microbe)
    )
    
    modularity_unweighted <- withr::with_seed(
      seed,
      {
        cl <- igraph::cluster_louvain(
          g_microbe,
          weights = w_unweighted
        )
        
        igraph::modularity(
          g_microbe,
          membership = igraph::membership(cl),
          weights = w_unweighted
        )
      }
    )
  }
  
  ## Largest connected component
  lcc_size <- if (igraph::vcount(g_microbe) == 0) {
    0
  } else {
    max(
      igraph::components(g_microbe)$csize
    )
  }
  
  n_components <- if (igraph::vcount(g_microbe) == 0) {
    0
  } else {
    igraph::components(g_microbe)$no
  }
  
  ## Topology summary
  tibble::tibble(
    n_nodes = igraph::vcount(g_microbe),
    n_edges = igraph::ecount(g_microbe),
    n_positive_edges = n_positive,
    n_negative_edges = n_negative,
    mean_degree = ifelse(
      igraph::vcount(g_microbe) > 0,
      mean(igraph::degree(g_microbe)),
      NA_real_
    ),
    density = ifelse(
      igraph::vcount(g_microbe) > 1,
      igraph::edge_density(g_microbe),
      NA_real_
    ),
    modularity = modularity_abs,
    modularity_abs = modularity_abs,
    modularity_unweighted = modularity_unweighted,
    lcc_size = lcc_size,
    n_components = n_components,
    total_abs_weight = total_abs_weight,
    mean_abs_weight = mean_abs_weight
  )
}
# end -----



# Function 7 -------------
run_random_split_null <- function(
    genus_data,
    metadata = NULL,
    lambda,
    n_iter = 1000,
    group_size = NULL,
    edge_cutoff = 0,
    edge_mode = c("positive", "all"),
    seed = 10010,
    ncores = 1
) {
  
  edge_mode <- match.arg(edge_mode)
  
  if (missing(lambda) || is.null(lambda)) {
    stop("lambda must be provided.")
  }
  
  if (n_iter < 1) {
    stop("n_iter must be >= 1.")
  }
  
  if (edge_cutoff < 0) {
    stop("edge_cutoff must be >= 0.")
  }
  
  sample_ids <- rownames(genus_data)
  
  if (is.null(sample_ids)) {
    stop("genus_data must have sample IDs as row names.")
  }
  
  if (anyDuplicated(sample_ids)) {
    stop("Duplicated sample IDs found in genus_data.")
  }
  
  if (!is.null(metadata)) {
    if (is.null(rownames(metadata))) {
      stop("metadata must have sample IDs as row names.")
    }
    
    if (!identical(rownames(metadata), sample_ids)) {
      stop(
        "Row names and order of metadata must be identical to genus_data."
      )
    }
  }
  
  n_samples <- length(sample_ids)
  
  if (is.null(group_size)) {
    if (n_samples %% 2 != 0) {
      stop(
        "An even number of samples is required when group_size is not specified."
      )
    }
    
    group_size <- n_samples / 2
  }
  
  if (n_samples != 2 * group_size) {
    stop(
      "For equal random splits, sample size must equal 2 * group_size."
    )
  }
  
  cat("========== RANDOM-SPLIT NULL ANALYSIS ==========\n")
  cat("Samples:", n_samples, "\n")
  cat("Group size:", group_size, "\n")
  cat("Iterations:", n_iter, "\n")
  cat("Lambda:", lambda, "\n")
  cat("Edge mode:", edge_mode, "\n")
  cat("Cores:", ncores, "\n")
  
  ## Generate all random partitions before network inference
  set.seed(seed)
  
  split_A_list <- replicate(
    n_iter,
    sample(
      sample_ids,
      size = group_size,
      replace = FALSE
    ),
    simplify = FALSE
  )
  
  ## Fit one random partition
  run_one_split <- function(i) {
    
    tryCatch(
      {
        id_A <- split_A_list[[i]]
        id_B <- setdiff(sample_ids, id_A)
        
        genus_A <- genus_data[
          id_A,
          ,
          drop = FALSE
        ]
        
        genus_B <- genus_data[
          id_B,
          ,
          drop = FALSE
        ]
        
        if (is.null(metadata)) {
          metadata_A <- NULL
          metadata_B <- NULL
        } else {
          metadata_A <- metadata[
            id_A,
            ,
            drop = FALSE
          ]
          
          metadata_B <- metadata[
            id_B,
            ,
            drop = FALSE
          ]
        }
        
        topo_A <- network_topology_once(
          genus_data = genus_A,
          metadata = metadata_A,
          lambda = lambda,
          edge_cutoff = edge_cutoff,
          edge_mode = edge_mode,
          seed = seed
        )
        
        topo_B <- network_topology_once(
          genus_data = genus_B,
          metadata = metadata_B,
          lambda = lambda,
          edge_cutoff = edge_cutoff,
          edge_mode = edge_mode,
          seed = seed
        )
        
        tibble::tibble(
          iteration = i,
          
          edges_A = topo_A$n_edges,
          edges_B = topo_B$n_edges,
          delta_edges = topo_A$n_edges - topo_B$n_edges,
          
          positive_edges_A = topo_A$n_positive_edges,
          positive_edges_B = topo_B$n_positive_edges,
          delta_positive_edges =
            topo_A$n_positive_edges -
            topo_B$n_positive_edges,
          
          negative_edges_A = topo_A$n_negative_edges,
          negative_edges_B = topo_B$n_negative_edges,
          delta_negative_edges =
            topo_A$n_negative_edges -
            topo_B$n_negative_edges,
          
          density_A = topo_A$density,
          density_B = topo_B$density,
          delta_density =
            topo_A$density -
            topo_B$density,
          
          modularity_A = topo_A$modularity,
          modularity_B = topo_B$modularity,
          delta_modularity =
            topo_A$modularity -
            topo_B$modularity,
          
          modularity_abs_A = topo_A$modularity_abs,
          modularity_abs_B = topo_B$modularity_abs,
          delta_modularity_abs =
            topo_A$modularity_abs -
            topo_B$modularity_abs,
          
          modularity_unweighted_A =
            topo_A$modularity_unweighted,
          modularity_unweighted_B =
            topo_B$modularity_unweighted,
          delta_modularity_unweighted =
            topo_A$modularity_unweighted -
            topo_B$modularity_unweighted,
          
          mean_degree_A = topo_A$mean_degree,
          mean_degree_B = topo_B$mean_degree,
          delta_mean_degree =
            topo_A$mean_degree -
            topo_B$mean_degree,
          
          lcc_A = topo_A$lcc_size,
          lcc_B = topo_B$lcc_size,
          delta_lcc =
            topo_A$lcc_size -
            topo_B$lcc_size,
          
          components_A = topo_A$n_components,
          components_B = topo_B$n_components,
          delta_components =
            topo_A$n_components -
            topo_B$n_components,
          
          total_abs_weight_A = topo_A$total_abs_weight,
          total_abs_weight_B = topo_B$total_abs_weight,
          delta_total_abs_weight =
            topo_A$total_abs_weight -
            topo_B$total_abs_weight
        )
        
      },
      error = function(e) {
        stop(
          paste0(
            "Random split iteration ",
            i,
            " failed: ",
            conditionMessage(e)
          ),
          call. = FALSE
        )
      }
    )
  }
  
  ## Parallel execution
  if (ncores > 1) {
    null_list <- parallel::mclapply(
      seq_len(n_iter),
      run_one_split,
      mc.cores = ncores,
      mc.set.seed = FALSE
    )
  } else {
    null_list <- lapply(
      seq_len(n_iter),
      run_one_split
    )
  }
  
  null_result <- dplyr::bind_rows(
    null_list
  )
  
  attr(null_result, "parameters") <- list(
    n_iter = n_iter,
    group_size = group_size,
    lambda = lambda,
    edge_cutoff = edge_cutoff,
    edge_mode = edge_mode,
    seed = seed,
    ncores = ncores
  )
  
  cat("Random-split null analysis complete.\n")
  
  null_result
}
# end-----------


# # Function 8 ---------
# 
# network_edge_stability <- function(
#     genus_data,
#     metadata = NULL,
#     lambda,
#     n_subsamples = 50,
#     subsample_ratio = 0.8,
#     edge_cutoff = 0,
#     edge_mode = c("positive", "all"),
#     seed = 10010
# ) {
#   
#   edge_mode <- match.arg(edge_mode)
#   
#   if (missing(lambda) || is.null(lambda)) {
#     stop("lambda must be provided.")
#   }
#   
#   if (is.null(rownames(genus_data))) {
#     stop("genus_data must have row names.")
#   }
#   
#   if (!is.null(metadata)) {
#     if (is.null(rownames(metadata))) {
#       stop("metadata must have row names.")
#     }
#     
#     if (!identical(rownames(genus_data), rownames(metadata))) {
#       stop("genus_data and metadata row names/order must be identical.")
#     }
#   }
#   
#   ## Fixed microbial edge universe
#   taxa <- colnames(genus_data)
#   n_taxa <- length(taxa)
#   
#   edge_universe <- t(combn(taxa, 2)) %>%
#     as.data.frame(stringsAsFactors = FALSE)
#   
#   colnames(edge_universe) <- c("node1_raw", "node2_raw")
#   
#   edge_universe <- edge_universe %>%
#     transmute(
#       node1 = pmin(node1_raw, node2_raw),
#       node2 = pmax(node1_raw, node2_raw)
#     ) %>%
#     mutate(
#       edge_id = paste(node1, node2, sep = "|||")
#     )
#   
#   n_edges_possible <- nrow(edge_universe)
#   
#   stopifnot(
#     dplyr::n_distinct(edge_universe$edge_id) == n_edges_possible
#   )
#   
#   ## Prepare subgroup matrix once
#   X <- prepare_network_matrix(
#     genus_data = genus_data,
#     metadata = metadata
#   )
#   
#   sample_ids <- rownames(X)
#   subsample_size <- floor(length(sample_ids) * subsample_ratio)
#   
#   ## Generate all subsamples before network inference
#   set.seed(seed)
#   
#   subsample_ids <- replicate(
#     n_subsamples,
#     sample(
#       sample_ids,
#       size = subsample_size,
#       replace = FALSE
#     ),
#     simplify = FALSE
#   )
#   
#   edge_counts <- integer(n_edges_possible)
#   positive_counts <- integer(n_edges_possible)
#   negative_counts <- integer(n_edges_possible)
#   
#   ## Precision matrix -> partial correlations
#   precision_to_pcor <- function(precision_mat) {
#     d <- sqrt(diag(precision_mat))
#     pcor <- -precision_mat / outer(d, d)
#     diag(pcor) <- 0
#     pcor <- (pcor + t(pcor)) / 2
#     pcor
#   }
#   
#   ## Repeated subsampling
#   for (i in seq_len(n_subsamples)) {
#     
#     X_sub <- X[
#       subsample_ids[[i]],
#       ,
#       drop = FALSE
#     ]
#     
#     ## Remove variables that become constant within this subsample
#     keep_var <- apply(
#       X_sub,
#       2,
#       sd,
#       na.rm = TRUE
#     ) > 0
#     
#     X_sub <- X_sub[
#       ,
#       keep_var,
#       drop = FALSE
#     ]
#     
#     if (ncol(X_sub) < 2) {
#       next
#     }
#     
#     ## Skeptic correlation
#     S_sub <- huge::huge.npn(
#       X_sub,
#       npn.func = "skeptic",
#       verbose = FALSE
#     )
#     
#     S_sub <- as.matrix(S_sub)
#     diag(S_sub) <- 1
#     rownames(S_sub) <- colnames(X_sub)
#     colnames(S_sub) <- colnames(X_sub)
#     
#     ## Graphical lasso with fixed lambda
#     glasso_sub <- glasso::glasso(
#       s = S_sub,
#       rho = lambda
#     )
#     
#     precision_sub <- glasso_sub$wi
#     rownames(precision_sub) <- colnames(X_sub)
#     colnames(precision_sub) <- colnames(X_sub)
#     
#     pcor_sub <- precision_to_pcor(
#       precision_sub
#     )
#     
#     rownames(pcor_sub) <- colnames(X_sub)
#     colnames(pcor_sub) <- colnames(X_sub)
#     
#     ## Microbial variables only
#     microbial_nodes <- intersect(
#       taxa,
#       colnames(pcor_sub)
#     )
#     
#     if (length(microbial_nodes) < 2) {
#       next
#     }
#     
#     pcor_microbe <- pcor_sub[
#       microbial_nodes,
#       microbial_nodes,
#       drop = FALSE
#     ]
#     
#     ## Define edge presence
#     if (edge_mode == "positive") {
#       edge_present <- pcor_microbe > edge_cutoff
#     } else {
#       edge_present <- abs(pcor_microbe) > edge_cutoff
#     }
#     
#     diag(edge_present) <- FALSE
#     
#     ## Upper triangle only
#     idx <- which(
#       edge_present & upper.tri(edge_present),
#       arr.ind = TRUE
#     )
#     
#     if (nrow(idx) == 0) {
#       next
#     }
#     
#     node1 <- rownames(edge_present)[idx[, 1]]
#     node2 <- colnames(edge_present)[idx[, 2]]
#     
#     edge_ids <- paste(
#       pmin(node1, node2),
#       pmax(node1, node2),
#       sep = "|||"
#     )
#     
#     edge_idx <- match(
#       edge_ids,
#       edge_universe$edge_id
#     )
#     
#     if (anyNA(edge_idx)) {
#       stop("Detected edge not found in fixed edge universe.")
#     }
#     
#     edge_counts[edge_idx] <- edge_counts[edge_idx] + 1L
#     
#     ## Track sign separately
#     edge_rho <- pcor_microbe[idx]
#     
#     positive_idx <- edge_idx[edge_rho > 0]
#     negative_idx <- edge_idx[edge_rho < 0]
#     
#     if (length(positive_idx) > 0) {
#       positive_counts[positive_idx] <-
#         positive_counts[positive_idx] + 1L
#     }
#     
#     if (length(negative_idx) > 0) {
#       negative_counts[negative_idx] <-
#         negative_counts[negative_idx] + 1L
#     }
#   }
#   
#   ## Stability across all subsamples
#   stability_df <- edge_universe %>%
#     transmute(
#       node1,
#       node2,
#       edge_id,
#       n_present = edge_counts,
#       stability = n_present / n_subsamples,
#       n_positive = positive_counts,
#       n_negative = negative_counts,
#       positive_stability = n_positive / n_subsamples,
#       negative_stability = n_negative / n_subsamples,
#       dominant_sign = case_when(
#         n_positive > n_negative ~ "positive",
#         n_negative > n_positive ~ "negative",
#         n_present > 0 ~ "mixed",
#         TRUE ~ NA_character_
#       ),
#       sign_consistency = ifelse(
#         n_present > 0,
#         pmax(n_positive, n_negative) / n_present,
#         NA_real_
#       )
#     )
#   
#   return(
#     list(
#       stability = stability_df,
#       subsample_ids = subsample_ids,
#       parameters = list(
#         n_samples = nrow(genus_data),
#         n_taxa = n_taxa,
#         n_possible_edges = n_edges_possible,
#         lambda = lambda,
#         n_subsamples = n_subsamples,
#         subsample_ratio = subsample_ratio,
#         subsample_size = subsample_size,
#         edge_cutoff = edge_cutoff,
#         edge_mode = edge_mode,
#         seed = seed
#       )
#     )
#   )
# }
# # end ----

# Function 8 ---------

network_edge_stability <- function(
    genus_data,
    metadata = NULL,
    lambda,
    n_subsamples = 50,
    subsample_ratio = 0.8,
    edge_cutoff = 0,
    edge_mode = c("positive", "negative", "all"),
    seed = 10010
) {
  edge_mode <- match.arg(edge_mode)
  
  if (missing(lambda) || is.null(lambda)) {
    stop("lambda must be provided.")
  }
  
  if (is.null(rownames(genus_data)) || is.null(colnames(genus_data))) {
    stop("genus_data must have row and column names.")
  }
  
  if (anyDuplicated(colnames(genus_data))) {
    stop("genus_data contains duplicated taxon names.")
  }
  
  if (!is.null(metadata)) {
    if (is.null(rownames(metadata))) {
      stop("metadata must have row names.")
    }
    
    if (!identical(rownames(genus_data), rownames(metadata))) {
      stop("genus_data and metadata row names/order must be identical.")
    }
  }
  
  if (
    n_subsamples < 1 ||
    subsample_ratio <= 0 ||
    subsample_ratio > 1 ||
    edge_cutoff < 0
  ) {
    stop("Invalid subsampling or edge_cutoff parameters.")
  }
  
  # Fixed undirected microbial edge universe with canonical A-B ordering
  taxa <- colnames(genus_data)
  n_taxa <- length(taxa)
  
  if (n_taxa < 2) {
    stop("At least two microbial taxa are required.")
  }
  
  edge_universe <- t(combn(taxa, 2)) %>%
    as.data.frame(stringsAsFactors = FALSE)
  
  colnames(edge_universe) <- c("node1_raw", "node2_raw")
  
  edge_universe <- edge_universe %>%
    transmute(
      node1 = pmin(node1_raw, node2_raw),
      node2 = pmax(node1_raw, node2_raw),
      edge_id = paste(node1, node2, sep = "|||")
    )
  
  n_edges_possible <- nrow(edge_universe)
  
  stopifnot(
    dplyr::n_distinct(edge_universe$edge_id) == n_edges_possible
  )
  
  # Prepare mCLR microbial data and conditioning covariates once
  X <- prepare_network_matrix(
    genus_data = genus_data,
    metadata = metadata
  )
  
  sample_ids <- rownames(X)
  subsample_size <- floor(length(sample_ids) * subsample_ratio)
  
  if (subsample_size < 2) {
    stop("Subsample size is too small.")
  }
  
  # Generate all subsamples before network inference
  set.seed(seed)
  
  subsample_ids <- replicate(
    n_subsamples,
    sample(
      sample_ids,
      size = subsample_size,
      replace = FALSE
    ),
    simplify = FALSE
  )
  
  positive_counts <- integer(n_edges_possible)
  negative_counts <- integer(n_edges_possible)
  
  precision_to_pcor <- function(precision_mat) {
    d <- sqrt(diag(precision_mat))
    pcor <- -precision_mat / outer(d, d)
    diag(pcor) <- 0
    (pcor + t(pcor)) / 2
  }
  
  # Repeated network estimation
  for (i in seq_len(n_subsamples)) {
    X_sub <- X[
      subsample_ids[[i]],
      ,
      drop = FALSE
    ]
    
    # Remove variables that become constant within this subsample
    var_sd <- apply(
      X_sub,
      2,
      sd,
      na.rm = TRUE
    )
    
    keep_var <- is.finite(var_sd) & var_sd > 0
    
    X_sub <- X_sub[
      ,
      keep_var,
      drop = FALSE
    ]
    
    if (ncol(X_sub) < 2) {
      next
    }
    
    # Nonparanormal skeptic correlation
    S_sub <- huge::huge.npn(
      X_sub,
      npn.func = "skeptic",
      verbose = FALSE
    )
    
    S_sub <- as.matrix(S_sub)
    diag(S_sub) <- 1
    rownames(S_sub) <- colnames(X_sub)
    colnames(S_sub) <- colnames(X_sub)
    
    # Graphical lasso using the fixed lambda
    glasso_sub <- glasso::glasso(
      s = S_sub,
      rho = lambda
    )
    
    precision_sub <- glasso_sub$wi
    rownames(precision_sub) <- colnames(X_sub)
    colnames(precision_sub) <- colnames(X_sub)
    
    pcor_sub <- precision_to_pcor(precision_sub)
    rownames(pcor_sub) <- colnames(X_sub)
    colnames(pcor_sub) <- colnames(X_sub)
    
    # Retain microbial variables only
    microbial_nodes <- intersect(
      taxa,
      colnames(pcor_sub)
    )
    
    if (length(microbial_nodes) < 2) {
      next
    }
    
    pcor_microbe <- pcor_sub[
      microbial_nodes,
      microbial_nodes,
      drop = FALSE
    ]
    
    # Detect positive and negative edges independently of edge_mode
    signed_present <- (
      pcor_microbe > edge_cutoff |
        pcor_microbe < -edge_cutoff
    )
    
    diag(signed_present) <- FALSE
    
    idx <- which(
      signed_present & upper.tri(signed_present),
      arr.ind = TRUE
    )
    
    if (nrow(idx) == 0) {
      next
    }
    
    node_a <- rownames(pcor_microbe)[idx[, 1]]
    node_b <- colnames(pcor_microbe)[idx[, 2]]
    
    # Canonical edge ID prevents A-B and B-A from being treated separately
    edge_ids <- paste(
      pmin(node_a, node_b),
      pmax(node_a, node_b),
      sep = "|||"
    )
    
    edge_idx <- match(
      edge_ids,
      edge_universe$edge_id
    )
    
    if (anyNA(edge_idx)) {
      stop("Detected edge not found in fixed edge universe.")
    }
    
    edge_rho <- pcor_microbe[idx]
    
    # tabulate() also protects against accidental duplicate indices
    positive_counts <- positive_counts +
      tabulate(
        edge_idx[edge_rho > edge_cutoff],
        nbins = n_edges_possible
      )
    
    negative_counts <- negative_counts +
      tabulate(
        edge_idx[edge_rho < -edge_cutoff],
        nbins = n_edges_possible
      )
  }
  
  n_signed_present <- positive_counts + negative_counts
  
  if (edge_mode == "positive") {
    edge_counts <- positive_counts
  } else if (edge_mode == "negative") {
    edge_counts <- negative_counts
  } else {
    edge_counts <- n_signed_present
  }
  
  # Sign-specific stability is always returned, regardless of edge_mode
  stability_df <- edge_universe %>%
    transmute(
      node1,
      node2,
      edge_id,
      n_present = edge_counts,
      stability = n_present / n_subsamples,
      n_positive = positive_counts,
      n_negative = negative_counts,
      positive_stability = n_positive / n_subsamples,
      negative_stability = n_negative / n_subsamples,
      all_stability = (n_positive + n_negative) / n_subsamples,
      dominant_sign = case_when(
        n_positive > n_negative ~ "positive",
        n_negative > n_positive ~ "negative",
        n_positive + n_negative > 0 ~ "mixed",
        TRUE ~ NA_character_
      ),
      sign_consistency = if_else(
        n_positive + n_negative > 0,
        pmax(n_positive, n_negative) /
          (n_positive + n_negative),
        NA_real_
      )
    )
  
  # Internal consistency checks
  stopifnot(
    all(stability_df$positive_stability >= 0),
    all(stability_df$positive_stability <= 1),
    all(stability_df$negative_stability >= 0),
    all(stability_df$negative_stability <= 1),
    all(stability_df$all_stability >= 0),
    all(stability_df$all_stability <= 1),
    all(
      stability_df$n_positive +
        stability_df$n_negative <=
        n_subsamples
    ),
    !anyDuplicated(stability_df$edge_id)
  )
  
  list(
    stability = stability_df,
    subsample_ids = subsample_ids,
    parameters = list(
      n_samples = nrow(genus_data),
      n_taxa = n_taxa,
      n_possible_edges = n_edges_possible,
      lambda = lambda,
      n_subsamples = n_subsamples,
      subsample_ratio = subsample_ratio,
      subsample_size = subsample_size,
      edge_cutoff = edge_cutoff,
      edge_mode = edge_mode,
      seed = seed
    )
  )
}

# end ----

# Function 9----------
run_random_split_rewiring_null_signed <- function(
    genus_data,
    metadata,
    observed_high,
    observed_low,
    lambda,
    n_iter = 500,
    group_size = 52,
    n_subsamples = 50,
    subsample_ratio = 0.8,
    edge_cutoff = 0,
    stable_cutoff = 0.90,
    absent_cutoff = 0.10,
    seed = 10010,
    stability_seed = 10010,
    ncores = 15
) {
  
  # 1. Input checks
  ids <- rownames(genus_data)
  n <- nrow(genus_data)
  n_edges <- choose(ncol(genus_data), 2)
  
  stopifnot(
    !is.null(ids),
    !anyDuplicated(ids),
    identical(ids, rownames(metadata)),
    n == 2 * group_size,
    n_iter >= 1,
    ncores >= 1,
    lambda > 0,
    stable_cutoff > absent_cutoff
  )
  
  # 2. Signed-aware edge classification
  count_specific_edges <- function(high, low) {
    
    required_cols <- c(
      "edge_id",
      "positive_stability",
      "negative_stability",
      "all_stability"
    )
    
    stopifnot(
      all(required_cols %in% names(high)),
      all(required_cols %in% names(low)),
      nrow(high) == n_edges,
      nrow(low) == n_edges,
      !anyDuplicated(high$edge_id),
      !anyDuplicated(low$edge_id)
    )
    
    idx <- match(high$edge_id, low$edge_id)
    
    if (anyNA(idx)) {
      stop("High/low edge universes do not match.")
    }
    
    low <- low[idx, , drop = FALSE]
    
    stopifnot(
      !anyNA(high[, required_cols]),
      !anyNA(low[, required_cols]),
      max(abs(
        high$all_stability -
          high$positive_stability -
          high$negative_stability
      )) < 1e-12,
      max(abs(
        low$all_stability -
          low$positive_stability -
          low$negative_stability
      )) < 1e-12
    )
    
    high_positive <- (
      high$positive_stability >= stable_cutoff &
        low$all_stability <= absent_cutoff
    )
    
    low_positive <- (
      low$positive_stability >= stable_cutoff &
        high$all_stability <= absent_cutoff
    )
    
    high_negative <- (
      high$negative_stability >= stable_cutoff &
        low$all_stability <= absent_cutoff
    )
    
    low_negative <- (
      low$negative_stability >= stable_cutoff &
        high$all_stability <= absent_cutoff
    )
    
    shared_positive <- (
      high$positive_stability >= stable_cutoff &
        low$positive_stability >= stable_cutoff
    )
    
    shared_negative <- (
      high$negative_stability >= stable_cutoff &
        low$negative_stability >= stable_cutoff
    )
    
    sign_reversal <- (
      high$positive_stability >= stable_cutoff &
        low$negative_stability >= stable_cutoff
    ) | (
      high$negative_stability >= stable_cutoff &
        low$positive_stability >= stable_cutoff
    )
    
    data.frame(
      n_high_positive = sum(high_positive),
      n_low_positive = sum(low_positive),
      n_positive_total = sum(high_positive | low_positive),
      n_high_negative = sum(high_negative),
      n_low_negative = sum(low_negative),
      n_negative_total = sum(high_negative | low_negative),
      n_shared_positive = sum(shared_positive),
      n_shared_negative = sum(shared_negative),
      n_sign_reversal = sum(sign_reversal)
    )
  }
  
  # 3. Observed counts from the original median split
  observed <- count_specific_edges(
    observed_high,
    observed_low
  )
  
  # 4. Generate random 52/52 splits
  set.seed(seed)
  
  random_splits <- lapply(seq_len(n_iter), function(i) {
    sample.int(n)
  })
  
  # 5. Run one random split
  run_one_split <- function(b) {
    
    perm <- random_splits[[b]]
    
    # Preserve original genus_data row ordering
    high_idx <- sort(perm[seq_len(group_size)])
    low_idx <- sort(perm[(group_size + 1):n])
    
    fit_high <- network_edge_stability(
      genus_data = genus_data[high_idx, , drop = FALSE],
      metadata = metadata[high_idx, , drop = FALSE],
      lambda = lambda,
      n_subsamples = n_subsamples,
      subsample_ratio = subsample_ratio,
      edge_cutoff = edge_cutoff,
      edge_mode = "all",
      seed = stability_seed
    )
    
    fit_low <- network_edge_stability(
      genus_data = genus_data[low_idx, , drop = FALSE],
      metadata = metadata[low_idx, , drop = FALSE],
      lambda = lambda,
      n_subsamples = n_subsamples,
      subsample_ratio = subsample_ratio,
      edge_cutoff = edge_cutoff,
      edge_mode = "all",
      seed = stability_seed
    )
    
    counts <- count_specific_edges(
      fit_high$stability,
      fit_low$stability
    )
    
    counts$iteration <- b
    counts
  }
  
  # 6. Parallel permutations
  if (ncores == 1) {
    
    results <- lapply(
      seq_len(n_iter),
      run_one_split
    )
    
  } else {
    
    results <- parallel::mclapply(
      seq_len(n_iter),
      run_one_split,
      mc.cores = ncores,
      mc.preschedule = TRUE,
      mc.set.seed = FALSE
    )
  }
  
  if (any(vapply(
    results,
    inherits,
    logical(1),
    "try-error"
  ))) {
    stop("At least one random split failed.")
  }
  
  null <- dplyr::bind_rows(results) %>%
    dplyr::select(iteration, dplyr::everything()) %>%
    dplyr::arrange(iteration)
  
  stopifnot(
    nrow(null) == n_iter,
    !anyNA(null)
  )
  
  # 7. Primary empirical p-value
  obs_n <- observed$n_positive_total
  
  p_empirical <- data.frame(
    metric = "positive_specific_edge_count",
    observed = obs_n,
    null_mean = mean(null$n_positive_total),
    null_median = median(null$n_positive_total),
    null_sd = sd(null$n_positive_total),
    null_q025 = unname(quantile(
      null$n_positive_total, 0.025
    )),
    null_q975 = unname(quantile(
      null$n_positive_total, 0.975
    )),
    p_empirical = (
      1 + sum(null$n_positive_total >= obs_n)
    ) / (n_iter + 1)
  )
  
  list(
    observed = observed,
    null = null,
    p_empirical = p_empirical,
    parameters = list(
      n_iter = n_iter,
      n_subjects = n,
      group_size = group_size,
      n_subsamples = n_subsamples,
      subsample_ratio = subsample_ratio,
      lambda = lambda,
      edge_cutoff = edge_cutoff,
      stable_cutoff = stable_cutoff,
      absent_cutoff = absent_cutoff,
      edge_mode = "all",
      seed = seed,
      stability_seed = stability_seed
    )
  )
}
# end ----
















# Function 10 -----
make_nig2_moving_windows <- function(
    sample_ids,
    nig2,
    window_size = 52,
    window_step = 4
) {
  if (length(sample_ids) != length(nig2)) {
    stop("sample_ids and nig2 must have the same length.")
  }
  if (anyDuplicated(sample_ids)) {
    stop("sample_ids must be unique.")
  }
  if (anyNA(nig2) || any(!is.finite(nig2))) {
    stop("nig2 contains missing or non-finite values.")
  }
  if (window_size < 2 || window_size > length(sample_ids)) {
    stop("Invalid window_size.")
  }
  if (window_step < 1) {
    stop("window_step must be >= 1.")
  }
  
  sample_order <- tibble(
    sample_id = sample_ids,
    NIG2 = as.numeric(nig2)
  ) %>%
    arrange(NIG2, sample_id) %>%
    mutate(NIG2_rank = row_number())
  
  last_start <- nrow(sample_order) - window_size + 1
  window_starts <- seq(1, last_start, by = window_step)
  
  if (tail(window_starts, 1) != last_start) {
    window_starts <- c(window_starts, last_start)
  }
  
  window_members <- lapply(window_starts, function(start_rank) {
    selected_ids <- sample_order$sample_id[
      start_rank:(start_rank + window_size - 1)
    ]
    
    # Preserve original data order for exact reproducibility
    sample_ids[sample_ids %in% selected_ids]
  })
  
  window_info <- bind_rows(lapply(seq_along(window_members), function(i) {
    ids <- window_members[[i]]
    x <- sample_order$NIG2[
      match(ids, sample_order$sample_id)
    ]
    
    tibble(
      window_id = i,
      start_rank = window_starts[i],
      end_rank = window_starts[i] + window_size - 1,
      n = length(ids),
      NIG2_min = min(x),
      NIG2_q25 = quantile(x, 0.25, names = FALSE),
      NIG2_median = median(x),
      NIG2_mean = mean(x),
      NIG2_q75 = quantile(x, 0.75, names = FALSE),
      NIG2_max = max(x)
    )
  }))
  
  stopifnot(all(window_info$n == window_size))
  
  list(
    sample_order = sample_order,
    members = window_members,
    info = window_info,
    parameters = list(
      n_samples = length(sample_ids),
      window_size = window_size,
      window_step = window_step,
      n_windows = length(window_members)
    )
  )
}
# end----




# Function 11 ------
run_moving_window_stability <- function(
    genus_data,
    metadata,
    moving_windows,
    lambda,
    n_subsamples = 50,
    subsample_ratio = 0.8,
    edge_cutoff = 0,
    edge_mode = c("positive", "all"),
    seed = 10010,
    ncores = 1
) {
  edge_mode <- match.arg(edge_mode)
  
  if (!identical(rownames(genus_data), rownames(metadata))) {
    stop("genus_data and metadata row names/order must be identical.")
  }
  
  window_members <- moving_windows$members
  window_info <- moving_windows$info
  n_windows <- length(window_members)
  
  run_one_window <- function(i) {
    ids <- window_members[[i]]
    
    if (!all(ids %in% rownames(genus_data))) {
      stop("Window contains sample IDs absent from genus_data.")
    }
    
    fit <- network_edge_stability(
      genus_data = genus_data[ids, , drop = FALSE],
      metadata = metadata[ids, , drop = FALSE],
      lambda = lambda,
      n_subsamples = n_subsamples,
      subsample_ratio = subsample_ratio,
      edge_cutoff = edge_cutoff,
      edge_mode = edge_mode,
      seed = seed
    )
    
    fit
  }
  
  if (ncores > 1) {
    fits <- parallel::mclapply(
      seq_len(n_windows),
      run_one_window,
      mc.cores = min(ncores, n_windows),
      mc.set.seed = FALSE
    )
  } else {
    fits <- lapply(seq_len(n_windows), run_one_window)
  }
  
  failed <- vapply(fits, inherits, logical(1), "try-error")
  
  if (any(failed)) {
    failed_window <- which(failed)
    stop(
      paste0(
        "Failed windows: ",
        paste(failed_window, collapse = ", "),
        "\nFirst error:\n",
        as.character(fits[[failed_window[1]]])
      )
    )
  }
  
  stability <- bind_rows(lapply(seq_len(n_windows), function(i) {
    fits[[i]]$stability %>%
      mutate(window_id = i)
  })) %>%
    left_join(window_info, by = "window_id")
  
  list(
    stability = stability,
    fits = fits,
    window_info = window_info,
    parameters = list(
      n_windows = n_windows,
      lambda = lambda,
      n_subsamples = n_subsamples,
      subsample_ratio = subsample_ratio,
      edge_cutoff = edge_cutoff,
      edge_mode = edge_mode,
      seed = seed,
      ncores = ncores
    )
  )
}
#end----


# Function 12 -----

run_random_window_stability_null <- function(
    genus_data,
    metadata,
    candidate_edges,
    lambda,
    n_iter = 500,
    window_size = 52,
    n_subsamples = 50,
    subsample_ratio = 0.8,
    edge_cutoff = 0,
    edge_mode = c("positive", "all"),
    seed = 10010,
    stability_seed = 10010,
    ncores = 1
) {
  edge_mode <- match.arg(edge_mode)
  
  if (!identical(rownames(genus_data), rownames(metadata))) {
    stop("genus_data and metadata row names/order must be identical.")
  }
  
  if (!"edge_id" %in% names(candidate_edges)) {
    stop("candidate_edges must contain edge_id.")
  }
  
  if (anyDuplicated(candidate_edges$edge_id)) {
    stop("candidate_edges contains duplicated edge_id values.")
  }
  
  sample_ids <- rownames(genus_data)
  
  if (window_size > length(sample_ids)) {
    stop("window_size exceeds the number of samples.")
  }
  
  # Generate all random 52-sample pseudo-windows before parallel inference
  set.seed(seed)
  
  random_windows <- replicate(
    n_iter,
    {
      selected_ids <- sample(sample_ids, size = window_size, replace = FALSE)
      sample_ids[sample_ids %in% selected_ids]
    },
    simplify = FALSE
  )
  
  # For each random pseudo-window, estimate edge stability exactly as in the NIG2 moving windows
  run_one_window <- function(i) {
    ids <- random_windows[[i]]
    
    fit <- network_edge_stability(
      genus_data = genus_data[ids, , drop = FALSE],
      metadata = metadata[ids, , drop = FALSE],
      lambda = lambda,
      n_subsamples = n_subsamples,
      subsample_ratio = subsample_ratio,
      edge_cutoff = edge_cutoff,
      edge_mode = edge_mode,
      seed = stability_seed
    )
    
    fit$stability %>%
      mutate(
        edge_id = paste(pmin(node1, node2), pmax(node1, node2), sep = "|||")
      ) %>%
      semi_join(
        candidate_edges %>% select(edge_id),
        by = "edge_id"
      ) %>%
      transmute(
        iteration = i,
        edge_id,
        stability_null = stability
      )
  }
  
  if (ncores > 1) {
    null_list <- parallel::mclapply(
      seq_len(n_iter),
      function(i) {
        tryCatch(
          run_one_window(i),
          error = function(e) structure(conditionMessage(e), class = "try-error")
        )
      },
      mc.cores = min(ncores, n_iter),
      mc.set.seed = FALSE
    )
  } else {
    null_list <- lapply(
      seq_len(n_iter),
      function(i) {
        tryCatch(
          run_one_window(i),
          error = function(e) structure(conditionMessage(e), class = "try-error")
        )
      }
    )
  }
  
  failed <- vapply(null_list, inherits, logical(1), "try-error")
  
  if (any(failed)) {
    failed_iter <- which(failed)
    
    stop(
      paste0(
        "Failed iterations: ",
        paste(failed_iter, collapse = ", "),
        "\nFirst error:\n",
        as.character(null_list[[failed_iter[1]]])
      )
    )
  }
  
  null_stability <- bind_rows(null_list)
  
  # Summarize the random-window stability distribution separately for each candidate edge
  null_summary <- null_stability %>%
    group_by(edge_id) %>%
    summarise(
      null_mean = mean(stability_null),
      null_median = median(stability_null),
      null_sd = sd(stability_null),
      null_q025 = quantile(stability_null, 0.025, names = FALSE),
      null_q05 = quantile(stability_null, 0.05, names = FALSE),
      null_q25 = quantile(stability_null, 0.25, names = FALSE),
      null_q75 = quantile(stability_null, 0.75, names = FALSE),
      null_q95 = quantile(stability_null, 0.95, names = FALSE),
      null_q975 = quantile(stability_null, 0.975, names = FALSE),
      .groups = "drop"
    ) %>%
    left_join(
      candidate_edges %>%
        select(
          edge_id,
          node1,
          node2,
          edge_class,
          stability_high,
          stability_low
        ),
      by = "edge_id"
    )
  
  list(
    null_stability = null_stability,
    null_summary = null_summary,
    random_windows = random_windows,
    parameters = list(
      n_samples = nrow(genus_data),
      n_candidates = nrow(candidate_edges),
      n_iter = n_iter,
      window_size = window_size,
      n_subsamples = n_subsamples,
      subsample_ratio = subsample_ratio,
      subsample_size = floor(window_size * subsample_ratio),
      lambda = lambda,
      edge_cutoff = edge_cutoff,
      edge_mode = edge_mode,
      seed = seed,
      stability_seed = stability_seed,
      ncores = ncores
    )
  )
}
# end ----


# Function 13 --------
run_within_group_gradient_permutation <- function(
    genus_data,
    metadata,
    nig2,
    moving_windows,
    candidate_edges,
    observed_gradient,
    lambda,
    n_iter = 199,
    n_subsamples = 50,
    subsample_ratio = 0.8,
    edge_cutoff = 0,
    seed = 10010,
    stability_seed = 10010,
    ncores = 15
) {
  
  # 1. Input checks
  ids <- rownames(genus_data)
  info <- moving_windows$info
  
  stopifnot(
    !is.null(ids),
    !anyDuplicated(ids),
    identical(ids, rownames(metadata)),
    !anyDuplicated(names(nig2)),
    all(ids %in% names(nig2)),
    all(c("edge_id", "edge_class") %in% names(candidate_edges)),
    all(c("edge_id", "rho_internal") %in% names(observed_gradient)),
    !anyDuplicated(candidate_edges$edge_id),
    n_iter >= 1,
    ncores >= 1
  )
  
  nig2 <- nig2[ids]
  
  stopifnot(
    !anyNA(nig2),
    nrow(info) == 14,
    all(info$n == 52),
    nrow(genus_data) == 104
  )
  
  candidates <- candidate_edges[, c("edge_id", "edge_class")]
  candidates$edge_class <- as.character(candidates$edge_class)
  
  stopifnot(
    all(candidates$edge_class %in% c("high_specific", "low_specific"))
  )
  
  edge_ids <- candidates$edge_id
  is_high <- candidates$edge_class == "high_specific"
  internal_windows <- 2:13
  
  # Reconstruct original NIG2 ordering
  ranked_ids <- ids[order(nig2, ids)]
  
  for (w in seq_len(nrow(info))) {
    expected_members <- ranked_ids[
      info$start_rank[w]:info$end_rank[w]
    ]
    
    stopifnot(
      setequal(expected_members, moving_windows$members[[w]])
    )
  }
  
  low_ids <- ranked_ids[1:52]
  high_ids <- ranked_ids[53:104]
  
  # 2. Observed gradient statistic
  observed_idx <- match(edge_ids, observed_gradient$edge_id)
  
  stopifnot(!anyNA(observed_idx))
  
  rho_observed <- observed_gradient$rho_internal[observed_idx]
  
  stopifnot(all(is.finite(rho_observed)))
  
  rho_directional_observed <- ifelse(
    is_high,
    rho_observed,
    -rho_observed
  )
  
  observed <- data.frame(
    T_median_directional = median(rho_directional_observed),
    prop_expected_direction = mean(rho_directional_observed > 0),
    n_expected_direction = sum(rho_directional_observed > 0),
    median_rho_high = median(rho_observed[is_high]),
    median_rho_low = median(rho_observed[!is_high])
  )
  
  # 3. Generate permutations before parallel processing
  set.seed(seed)
  
  permuted_orders <- lapply(seq_len(n_iter), function(i) {
    c(
      sample(low_ids),
      sample(high_ids)
    )
  })
  
  # 4. Single permutation
  run_one_permutation <- function(b) {
    
    permuted_ids <- permuted_orders[[b]]
    
    stability_mat <- matrix(
      NA_real_,
      nrow = length(edge_ids),
      ncol = length(internal_windows)
    )
    
    for (j in seq_along(internal_windows)) {
      
      w <- internal_windows[j]
      
      selected_ids <- permuted_ids[
        info$start_rank[w]:info$end_rank[w]
      ]
      
      # Preserve original row ordering
      idx <- which(ids %in% selected_ids)
      
      fit <- network_edge_stability(
        genus_data = genus_data[idx, , drop = FALSE],
        metadata = metadata[idx, , drop = FALSE],
        lambda = lambda,
        n_subsamples = n_subsamples,
        subsample_ratio = subsample_ratio,
        edge_cutoff = edge_cutoff,
        edge_mode = "positive",
        seed = stability_seed
      )
      
      fit_stability <- fit$stability
      edge_idx <- match(edge_ids, fit_stability$edge_id)
      
      if (anyNA(edge_idx)) {
        stop("Candidate edges missing from network stability output.")
      }
      
      stability_mat[, j] <- fit_stability$positive_stability[edge_idx]
    }
    
    # 5. Spearman rho across internal windows
    rho <- apply(stability_mat, 1, function(x) {
      
      if (all(x == x[1])) {
        return(0)
      }
      
      cor(
        seq_along(x),
        x,
        method = "spearman"
      )
    })
    
    rho_directional <- ifelse(
      is_high,
      rho,
      -rho
    )
    
    data.frame(
      iteration = b,
      T_median_directional = median(rho_directional),
      prop_expected_direction = mean(rho_directional > 0),
      n_expected_direction = sum(rho_directional > 0),
      median_rho_high = median(rho[is_high]),
      median_rho_low = median(rho[!is_high])
    )
  }
  
  # 6. Parallel permutations
  if (ncores == 1) {
    results <- lapply(
      seq_len(n_iter),
      run_one_permutation
    )
  } else {
    results <- parallel::mclapply(
      seq_len(n_iter),
      run_one_permutation,
      mc.cores = ncores,
      mc.preschedule = TRUE,
      mc.set.seed = FALSE
    )
  }
  
  if (any(vapply(results, inherits, logical(1), "try-error"))) {
    stop("At least one permutation failed. Inspect worker errors.")
  }
  
  null <- dplyr::bind_rows(results)
  
  # 7. Empirical permutation p-values
  p_empirical <- data.frame(
    metric = c(
      "median_directional_rho",
      "proportion_expected_direction"
    ),
    observed = c(
      observed$T_median_directional,
      observed$prop_expected_direction
    ),
    null_mean = c(
      mean(null$T_median_directional),
      mean(null$prop_expected_direction)
    ),
    null_median = c(
      median(null$T_median_directional),
      median(null$prop_expected_direction)
    ),
    p_empirical = c(
      (1 + sum(
        null$T_median_directional >=
          observed$T_median_directional
      )) / (n_iter + 1),
      
      (1 + sum(
        null$prop_expected_direction >=
          observed$prop_expected_direction
      )) / (n_iter + 1)
    )
  )
  
  list(
    observed = observed,
    null = null,
    p_empirical = p_empirical,
    parameters = list(
      n_iter = n_iter,
      n_candidates = length(edge_ids),
      n_high_specific = sum(is_high),
      n_low_specific = sum(!is_high),
      window_size = 52,
      internal_windows = internal_windows,
      n_subsamples = n_subsamples,
      subsample_ratio = subsample_ratio,
      lambda = lambda,
      edge_mode = "positive",
      seed = seed,
      stability_seed = stability_seed
    )
  )
}
# end ----



# Function 14----
run_random_diet_subset_null <- function(
    genus_data,
    metadata,
    covariates,
    candidate_edges,
    lambda,
    subset_sizes = c(34L, 35L),
    n_iter = 500,
    n_subsamples = 50,
    subsample_ratio = 0.8,
    edge_cutoff = 0,
    seed_subset = 10020,
    seed_stability = 10010,
    ncores = 15
) {
  
  # 1. Input checks
  candidate_edges <- unique(as.character(candidate_edges))
  subset_sizes <- unique(as.integer(subset_sizes))
  
  stopifnot(
    identical(rownames(genus_data), rownames(metadata)),
    all(covariates %in% colnames(metadata)),
    !("Diet" %in% covariates),
    length(candidate_edges) == 73,
    all(subset_sizes >= 2 & subset_sizes <= nrow(genus_data)),
    n_iter >= 1, n_subsamples >= 1, ncores >= 1
  )
  
  # 2. Pre-generate random subsets before network inference
  jobs <- expand.grid(
    iteration = seq_len(n_iter),
    subset_size = subset_sizes,
    KEEP.OUT.ATTRS = FALSE
  )
  
  set.seed(seed_subset)
  jobs$ids <- lapply(jobs$subset_size, function(n) {
    sample.int(nrow(genus_data), size = n, replace = FALSE)
  })
  
  # 3. Network stability for one random subset
  run_one_subset <- function(i) {
    
    tryCatch({
      
      ids <- jobs$ids[[i]]
      
      fit <- network_edge_stability(
        genus_data = genus_data[ids, , drop = FALSE],
        metadata = metadata[ids, covariates, drop = FALSE],
        lambda = lambda,
        n_subsamples = n_subsamples,
        subsample_ratio = subsample_ratio,
        edge_cutoff = edge_cutoff,
        edge_mode = "all",
        seed = seed_stability
      )
      
      idx <- match(candidate_edges, fit$stability$edge_id)
      
      if (anyNA(idx)) {
        stop("Candidate edges missing from network stability output.")
      }
      
      tibble::tibble(
        iteration = jobs$iteration[i],
        subset_size = jobs$subset_size[i],
        edge_id = candidate_edges,
        positive_stability = fit$stability$positive_stability[idx]
      )
      
    }, error = function(e) {
      list(job = i, error = conditionMessage(e))
    })
  }
  
  # 4. Parallel random-subset analysis
  n_workers <- min(as.integer(ncores), nrow(jobs))
  
  null_list <- if (n_workers == 1L) {
    lapply(seq_len(nrow(jobs)), run_one_subset)
  } else {
    parallel::mclapply(
      seq_len(nrow(jobs)),
      run_one_subset,
      mc.cores = n_workers,
      mc.set.seed = FALSE,
      mc.preschedule = TRUE
    )
  }
  
  # 5. Detect worker errors
  failed <- which(!vapply(null_list, is.data.frame, logical(1)))
  
  if (length(failed) > 0) {
    i <- failed[1]
    stop(sprintf(
      "Random-subset job %d failed: %s",
      i, paste(unlist(null_list[[i]]), collapse = " | ")
    ))
  }
  
  null_stability <- dplyr::bind_rows(null_list)
  
  # 6. Quality control
  stopifnot(
    nrow(null_stability) == n_iter * length(subset_sizes) * length(candidate_edges),
    all(table(null_stability$subset_size) == n_iter * length(candidate_edges)),
    all(table(null_stability$iteration, null_stability$subset_size) == length(candidate_edges)),
    !anyDuplicated(null_stability[c("iteration", "subset_size", "edge_id")]),
    all(is.finite(null_stability$positive_stability)),
    all(null_stability$positive_stability >= 0 &
          null_stability$positive_stability <= 1)
  )
  
  # 7. Return
  list(
    null_stability = null_stability,
    parameters = list(
      subset_sizes = subset_sizes,
      n_iter = n_iter,
      n_edges = length(candidate_edges),
      lambda = lambda,
      covariates = covariates,
      n_subsamples = n_subsamples,
      subsample_ratio = subsample_ratio,
      edge_cutoff = edge_cutoff,
      edge_mode = "all",
      seed_subset = seed_subset,
      seed_stability = seed_stability,
      ncores = ncores
    )
  )
}

