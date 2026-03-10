# -------------------------------
# Survey-calibrated DRF
# -------------------------------

##  main function: 
##  build_forest(), take_subsample(), build_tree(), find_best_split()

suppressMessages({
  library(testthat)
  library(checkmate)
})


# 0. Weighted quantile =========================================================

weighted_quantile <- function(x, w, probs) {

  assert_numeric(x, any.missing = FALSE, min.len = 1)
  assert_numeric(w, any.missing = FALSE, min.len = 1)
  assert_true(length(x) == length(w))
  assert_numeric(probs, any.missing = FALSE, lower = 0, upper = 1)
  assert_true(sum(w) > 0)

  # Order the data
  ord <- order(x)
  x_sorted <- x[ord]
  w_sorted <- w[ord]
  
  # Compute cumulative weights
  cum_w <- cumsum(w_sorted)
  total_w <- sum(w_sorted)
  
  # Normalize cumulative weights
  cum_w_normalized <- cum_w / total_w
  
  # Calculate quantiles
  quantiles <- numeric(length(probs))
  for(i in seq_along(probs)) {
    p <- probs[i]
    quantiles[i] <- x_sorted[which(cum_w_normalized >= p)[1]]
  }
  
  return(quantiles)
}


# 0. Get median heuristic for sigma ============================================
get_median_heuristic <- function(Y, verbose_level = 0) {

  if (nrow(Y) < 2) {
    stop("Error: < 2 subjects. Not enough data points to compute distances.")
  } 

  dists <- as.vector(dist(Y))
  if(verbose_level >= 2){
    cat("Euclidean distances between all pairs of points:\n")
    print(dists)
  }
  return(median(dists))
}


# 1. Define the Gaussian (RBF) Kernel Function =================================
rbf_kernel <- function(x, y, gamma = 0.1) {

  ok_matrix <- function(obj)
    is.matrix(obj) ||
    inherits(obj, "Matrix")

  assert_true(ok_matrix(x))
  assert_true(ok_matrix(y))
  assert_number(gamma, finite = TRUE, lower = 0)
  assert_true(gamma > 0)

  # ensure two‐dimensional (n × d) matrices
  x <- as.matrix(x);  y <- as.matrix(y)
  n_x <- nrow(x);  n_y <- nrow(y)
  
  # row‐wise squared norms
  sx <- rowSums(x * x)      # length n_x
  sy <- rowSums(y * y)      # length n_y
  
  # cross‐term
  D_xy <- outer(sx, sy, "+") - 2 * tcrossprod(x, y)
  D_xx <- outer(sx, sx, "+") - 2 * tcrossprod(x)
  D_yy <- outer(sy, sy, "+") - 2 * tcrossprod(y)
  
  # RBF transform
  factor <- 1 / (gamma^2)
  K_xx <- exp(-factor * D_xx)
  K_xy <- exp(-factor * D_xy)
  K_yy <- exp(-factor * D_yy)
  
  list(K_xx = K_xx, K_xy = K_xy, K_yy = K_yy)
}


# 2. Compute Quadratic Distance Between KMEs with Weights ======================
quadratic_kme_distance <- function(
    x_left, x_right, w_left, w_right, gamma,
    use_imbalance_factor = FALSE) {
  
  assert_numeric(w_left, any.missing = FALSE, lower = 0)
  assert_numeric(w_right, any.missing = FALSE, lower = 0)
  assert_true(length(w_left) == nrow(x_left))
  assert_true(length(w_right) == nrow(x_right))
  assert_number(gamma, finite = TRUE, lower = 0)
  assert_true(gamma > 0)
  
  n_left <- sum(w_left); n_right <- sum(w_right)
  
  if (n_left == 0 || n_right == 0) {
    cat("Error: One of the subsets has zero total weight. n_left:", n_left, "n_right:", n_right, "\n")
    return(Inf)
  }
  
  Ks <- rbf_kernel(x_left, x_right, gamma = gamma)
  Kxx <- Ks$K_xx;  Kxy <- Ks$K_xy;  Kyy <- Ks$K_yy
  
  # Compute weighted sums
  term1 <- crossprod(w_left, Kxx %*% w_left) / (n_left^2)
  term2 <- 2 * crossprod(w_left, Kxy %*% w_right) / (n_left * n_right)
  term3 <- crossprod(w_right, Kyy %*% w_right) / (n_right^2)
  
  # calculate squared MMD, cliped for numerical stability
  mmd2 <- max(term1 - term2 + term3, 0) 

  distance <- mmd2
  if(use_imbalance_factor) {
    imbalance_factor <- (n_left * n_right) / ((n_left + n_right)^2) * 10
    distance <- mmd2 * imbalance_factor
  } 
  
  return(distance)
}


# 3. Find Best Split Based on Quadratic KME Distance and Weights ===============
find_best_split <- function(
    data, target, weights, features, 
    gamma = "median_heuristic", 
    mtry = 5,
    prop_value_sampled_for_split = 1,
    min_child_size = 5, 
    imbalance_penalty = 0, 
    use_imbalance_factor = FALSE,
    seed = 42, 
    verbose_level = 0) {
  
  # Set up mtry
  if(mtry > length(features)) {
    mtry <- min(mtry, length(features))
    cat("mtry > the number of features. 
    Setting mtry to the number of features.\n")
  }

  # Set up Gamma for Gaussian Kernel
  if(gamma == "median_heuristic") {
    gamma_val <- get_median_heuristic(target, verbose_level = verbose_level)
  } else if(is.numeric(gamma)) {
    gamma_val <- gamma
  } else {
    stop('Error: gamma parameter must be either "median_heuristic" or a numerical value \n')
  }

  if(verbose_level >= 1) {
    cat("Gamma value used for Gaussian kernel: ", gamma_val, "\n")
  }
  
  set.seed(seed)
  features_sampled <- sample(features, mtry, replace = FALSE)

  best_loss <- Inf
  best_feature <- NULL
  best_split <- NULL

  for (feature in features_sampled) {
    x <- data[[feature]]
    
    # If feature is character or factor, treat as discrete
    if (is.character(x) || is.factor(x)) {
      lvls <- unique(x)
      if (length(lvls) <= 1) next

      subsets <- unlist(
        lapply(1:floor(length(lvls)/2), function(k) combn(lvls, k, simplify = FALSE)),
        recursive = FALSE
      )

      for (s in subsets) {
        left_idx <- x %in% s
        right_idx <- !left_idx

        if (sum(left_idx) < min_child_size || sum(right_idx) < min_child_size) next

        loss <- -quadratic_kme_distance(
          target[left_idx, , drop = FALSE],
          target[right_idx, , drop = FALSE],
          weights[left_idx],
          weights[right_idx],
          gamma = gamma_val,
          use_imbalance_factor = use_imbalance_factor
        ) +
        imbalance_penalty * (1/sum(weights[left_idx]) + 1/sum(weights[right_idx]))

        if (loss < best_loss) {
          best_loss <- loss
          best_feature <- feature
          best_split <- s
        }
      }
    
    # If feature is numeric, treat as continuous
    } else {
      # pre-sort indices
      ord <- order(x)
      x_s   <- x[ord]
      y_s   <- target[ord, , drop=FALSE]
      w_s   <- weights[ord]
      
      # Pre‐compute totals
      total_w  <- sum(w_s)
      total_yw <- colSums(y_s * w_s)

      # Initialize accumulators
      left_w  <- 0
      left_yw <- rep(0, ncol(target))

      # Walk i from 1 to n-1 so that each i defines a split between x_s[i] and x_s[i+1]
      for (i in seq_len(length(x_s)-1L)) {
        # Update left sums with the i-th observation
        left_w  <- left_w  + w_s[i]
        left_yw <- left_yw + w_s[i] * y_s[i, ]
        
        # Check child‐size in counts
        left_n  <- i
        right_n <- length(x_s) - i
        if (left_n < min_child_size || right_n < min_child_size) next
        
        # Define the split point as the midpoint
        if (x_s[i] == x_s[i+1]) next
        split_pt <- (x_s[i] + x_s[i+1]) / 2
        if(verbose_level >= 2){cat("i =", i, "x_s[i]=",x_s[i], 
          "x_s[i+1]=",x_s[i+1], "→ midpoint =", split_pt, "\n")
        }
        
        # Compute weighted KME loss
        rw   <- total_w  - left_w
        ryw  <- total_yw - left_yw
        loss <- -quadratic_kme_distance(
              y_s[1:left_n, , drop=FALSE],
              y_s[(left_n+1):nrow(y_s), , drop=FALSE],
              w_s[1:left_n],
              w_s[(left_n+1):nrow(y_s)],
              gamma = gamma_val,
              use_imbalance_factor = use_imbalance_factor
          ) +
          imbalance_penalty * (1/left_w + 1/rw)
        
        if(verbose_level >= 2) {
          cat("Feature: ", feature, "\n",
              " Split: ", split_pt, "\n",
              " Loss: ", loss, "\n")
        }
        
        if (loss < best_loss) {
          best_feature  <- feature
          best_split    <- split_pt
          best_loss     <- loss
        }
      }
    }
  }

  if(verbose_level >= 1) {
    message("Best feature: ", best_feature, "\n",
            "Best split: ", best_split, "\n",
            "Best Loss: ", best_loss, "\n")
  }

  list(feature=best_feature, split=best_split, loss=best_loss)
}


# 4. Compute Weighted Median (for displaying node prediction) ==================
weighted_median <- function(x, w) {
  # x is a matrix with rows as observations and columns as target dimensions
  # w is a vector of weights
  
  apply(x, 2, function(column) {
    # Order the data
    ord <- order(column)
    x_sorted <- column[ord]
    w_sorted <- w[ord]
    
    # Compute cumulative weights
    cum_w <- cumsum(w_sorted)
    total_w <- sum(w_sorted)
    
    # Find the weighted median
    median_idx <- which(cum_w >= total_w / 2)[1]
    return(x_sorted[median_idx])
  })
}


# 5. Build the Regression Tree with Weights and Multivariate Targets ===========
build_tree <- function(
    data, target, weights, features, 
    gamma = "median_heuristic", 
    max_depth = 5, min_node_size = 20, weights_ratio_max = 10,
    depth = 1, 
    mtry = 5,
    prop_value_sampled_for_split = 0.3,
    alpha = 0.05, imbalance_penalty = 0,
    use_imbalance_factor = FALSE,
    seed = 42, verbose_level = 0) {

  
  assert_data_frame(data, any.missing = FALSE)
  assert_matrix(target, mode = "numeric", any.missing = FALSE, nrows = nrow(data))
  assert_numeric(weights, any.missing = FALSE, lower = 0, len = nrow(data))
  assert_character(features, any.missing = FALSE)
  assert_true(all(features %in% colnames(data)))
  assert(
    (is.character(gamma) && length(gamma)==1 && gamma=="median_heuristic") ||
    (is.numeric(gamma)   && length(gamma)==1 && is.finite(gamma) && gamma > 0),
    "gamma must be 'median_heuristic' or a positive finite number")
  if (is.finite(max_depth)) {
    assert_count(max_depth, positive = TRUE)
  } else if (!identical(max_depth, Inf)) {
    stop("`max_depth` must be a positive finite count or Inf")
  }
  assert_count(min_node_size, positive = TRUE)
  assert_number(weights_ratio_max, lower = 0, finite = TRUE)
  assert_count(depth, positive = TRUE)
  assert_count(mtry, positive = TRUE)
  assert_number(prop_value_sampled_for_split, lower = 0, upper = 1)
  assert_number(alpha, lower = 0, upper = 1)
  assert_number(imbalance_penalty, lower = 0, finite = TRUE)
  assert_count(seed)
  assert_numeric(verbose_level, lower = 0, upper = 2, finite = TRUE)
  

  node <- list()
  
  # Check stopping criteria
  if (nrow(target) < 2*min_node_size) {
    print(paste0("Tree stopped at depth ", depth, ": Reached Min subject size."))
    node$prediction <- weighted_median(target, weights)  # Leaf node prediction
    return(node)
  }

  if (length(weights) > 0) {
    weights_ratio <- max(weights) / min(weights)
  } else {
    weights_ratio <- Inf
  }
  if (weights_ratio > weights_ratio_max) {
    print(paste0("Tree stopped at depth ", depth, ": Max weight imbalance reached."))
    print(paste0("Weights ratio: ", weights_ratio, " > ", weights_ratio_max))
    node$prediction <- weighted_median(target, weights)  # Leaf node prediction
    return(node)
  }
  if (depth > max_depth) {
    print(paste0("Tree stopped at depth ", depth, ": Max depth reached."))
    node$prediction <- weighted_median(target, weights)  # Leaf node prediction
    return(node)
  }
  
  # Check if all target values are identical (so meaningful to find a split)
  if (all(apply(target, 2, function(col) length(unique(col)) == 1))) {
    cat(paste0("Tree stopped at depth ", depth, ": Stopping criterion met - ",
               "All target values are identical.\n"))
    node$prediction <- weighted_median(target, weights)  # Leaf node prediction
    return(node)
  }
  
  # Find the best split
  min_child_size <- pmax(1, ceiling(alpha * nrow(target)))
  split <- find_best_split(
    data, target, weights, features, 
    gamma = gamma, 
    mtry = mtry,
    prop_value_sampled_for_split = prop_value_sampled_for_split,
    min_child_size = min_child_size, 
    imbalance_penalty = imbalance_penalty, 
    use_imbalance_factor = use_imbalance_factor,
    seed = seed, 
    verbose_level = verbose_level)
  
  # If no valid split is found, make a leaf node
  if (is.null(split$feature)) {
    cat(paste0("Tree stopped at depth ", depth, ": Stopping criterion met - ",
               "No valid split found.\n"))
    node$prediction <- weighted_median(target, weights)
    return(node)
  }
  
  node$feature <- split$feature
  node$split <- split$split
  node$loss <- split$loss
  
  # Split the data
  feature_col <- data[[node$feature]]
  if (is.character(feature_col) || is.factor(feature_col)) {
    left_indices <- feature_col %in% node$split
    right_indices <- !left_indices
  } else {
    left_indices <- feature_col <= node$split
    right_indices <- feature_col > node$split
  }
  
  # Extract left and right subsets
  data_left <- data[left_indices, , drop=FALSE]
  data_right <- data[right_indices, , drop=FALSE]
  target_left <- target[left_indices, , drop=FALSE]
  target_right <- target[right_indices, , drop=FALSE]
  weights_left <- weights[left_indices]
  weights_right <- weights[right_indices]
  
  # Recursively build left and right subtrees
  node$left <- build_tree(
    data = data_left, target = target_left, weights = weights_left, 
    features = features, gamma = gamma, 
    max_depth = max_depth, min_node_size = min_node_size, weights_ratio_max = weights_ratio_max,
    depth = depth + 1, mtry = mtry, 
    prop_value_sampled_for_split = prop_value_sampled_for_split, 
    alpha = alpha, imbalance_penalty = imbalance_penalty, 
    use_imbalance_factor = use_imbalance_factor,
    seed = seed, verbose_level = verbose_level)
  node$right <- build_tree(
    data = data_right, target = target_right, weights = weights_right, 
    features = features, gamma = gamma, 
    max_depth = max_depth, min_node_size = min_node_size, weights_ratio_max = weights_ratio_max,
    depth = depth + 1, mtry = mtry,
    prop_value_sampled_for_split = prop_value_sampled_for_split, 
    alpha = alpha, imbalance_penalty = imbalance_penalty, 
    use_imbalance_factor = use_imbalance_factor,
    seed = seed, verbose_level = verbose_level)
  
  return(node)
}


# 9. Print the Tree Structure ==================================================
print_tree <- function(node, depth = 0) {
  indent <- paste0(rep("  ", depth), collapse = "")
  
  if (!is.null(node$prediction)) {
    cat(paste0(
      indent, 
      "- Depth ", depth, 
      ": Leaf: Weighted Median = [", 
        paste(round(node$prediction, 4), collapse = ", "), "]\n"))
    return()
  }
  
  cat(
    paste0(
      indent, 
      "- Depth ", depth, 
      ": Node: ", node$feature, 
             " <= ", round(node$split, 4), 
             " | Loss: ", round(node$loss, 4), "\n"))
  
  # Print left and right subtrees
  print_tree(node$left, depth + 1)
  print_tree(node$right, depth + 1)
}


# 10. Take Sub-sample Respecting Weights =======================================
take_Wang_BS <- function(
  data, target, weights, 
  sampling = "Poisson", 
  seed = 42, 
  verbose_level = 0, 
  M = 1,
  N_hat = NULL,
  ids = NULL, strata = NULL,
  weights_stg1 = NULL,
  ns = NULL){

  assert_number(N_hat, lower = 0, null.ok = FALSE, .var.name = "N_hat")

  if(sampling == "Poisson") {

    set.seed(seed)
    Ni_star_mat <- rmultinom(M, N_hat, weights / sum(weights)) 
    sizes <- as.vector(Ni_star_mat)
    probs <- rep(1/weights, times = M)
    binom_mat <- matrix(
      rbinom(length(sizes), size = sizes, prob = probs),
      nrow = ns, ncol = M
    )

    n_star <- rowMeans(binom_mat)

    if(verbose_level >= 1) {
      cat("Weight imbalance:", max(n_star * weights) / min(n_star * weights), "\n",
          "Num subject sampled:", sum(n_star > 0), "\n",
          "Total sample size:", sum(n_star), "\n")
    }
    
    # return sampled data (i in 1:ns with n_star[i] > 0)
    return(list(
      data = data[n_star > 0, , drop = FALSE],
      target = target[n_star > 0, , drop = FALSE],
      sampled_weights = c(n_star * weights)[n_star > 0],
      sampled_weights_n = c(n_star * weights),
      which_non_zero = which(n_star > 0),
      n_star = n_star
    ))

  } else if(sampling == "SRSWOR") {

    set.seed(seed)
    n_star <- integer(ns)
    
    for(m in 1:M){
      Ni_star <- as.vector(rmultinom(1, N_hat, (weights) / sum(weights)))
      units <- rep.int(seq_len(ns), Ni_star)
      samps <- sample(units, size = ns, replace = FALSE)
      n_star <- n_star + tabulate(samps, nbins = ns)
    }
    n_star <- n_star / M

    return(list(
      data = data[n_star > 0, , drop = FALSE],
      target = target[n_star > 0, , drop = FALSE],
      sampled_weights = c(n_star * weights)[n_star > 0],
      sampled_weights_n = c(n_star * weights),
      which_non_zero = which(n_star > 0),
      n_star = n_star
    ))
  
  } else if(sampling == "PPSWR") {
  
    set.seed(seed)
    n_star <- integer(ns)

    for(m in 1:M){
      Ni_star <- as.vector(rmultinom(1, N_hat, (weights) / sum(weights)))
      probs <- (Ni_star * 1/weights) / sum(Ni_star * 1/weights)
      samples <- sample.int(ns, size = ns, prob = probs, replace = TRUE)
      n_star  <- n_star + tabulate(samples, nbins = ns)
    }
    n_star <- n_star / M

    return(list(
      data = data[n_star > 0, , drop = FALSE],
      target = target[n_star > 0, , drop = FALSE],
      sampled_weights = c(n_star * weights)[n_star > 0],
      sampled_weights_n = c(n_star * weights),
      which_non_zero = which(n_star > 0),
      n_star = n_star
    ))

  } else if(sampling == "StratifiedCluster") {

    assertVector(strata, len = nrow(data), 
          any.missing= FALSE, .var.name  = "strata", null.ok = FALSE)
    assertVector(ids, len = nrow(data), 
          any.missing= FALSE, .var.name  = "ids", null.ok = FALSE)
    assert_numeric(weights_stg1, 
          any.missing = FALSE, len = nrow(data), 
          .var.name = "weights_stg1", null.ok = FALSE)
    
    set.seed(seed)
    strata_vals <- unique(strata)
    strata_idx <- split(seq_along(strata), strata)
    H <- length(strata_vals)

    if(H == 1) {
     warning("Only one stratum found. 
     Check if data is indeed a stratified cluster design.")
    }

    # subject level
    n_star  <- integer(ns)

    for (m in 1:M) {
      for (h_val in strata_vals) {
        # find rows in *this* stratum
        idx_h <- strata_idx[[as.character(h_val)]]
        
        # get the clusters (PSU IDs) in this stratum
        cluster_ids_h  <- unique(ids[idx_h])
        n_h            <- length(cluster_ids_h)
        if(verbose_level >= 2) {
          cat("Stratum:", h_val, "with", n_h, "clusters.\n")
        }

        # stage 1: cluster‐level weights & bootstrap counts
        w1_clust       <- tapply(weights_stg1[idx_h], ids[idx_h], mean)
        rho_clust      <- w1_clust / sum(w1_clust)
        Nh_star_clust  <- as.vector(rmultinom(1, sum(w1_clust), rho_clust))

        # stage 2: per‐cluster multinomial draws
        prob_clust     <- (Nh_star_clust * (1/w1_clust))
        prob_clust     <- prob_clust / sum(prob_clust)
        n_star_clust   <- as.vector(rmultinom(1, length(cluster_ids_h), prob_clust))
        names(n_star_clust) <- names(w1_clust)
        if(verbose_level >= 2) {
          cat("Cluster resampled counts in stratum", h_val, ":", n_star_clust, "\n")
        }

        # map back to each row in idx_h (psu level to subject level)
        n_star[idx_h] <- n_star[idx_h] +
          n_star_clust[ as.character(ids[idx_h]) ]
      }
    }
    n_star <- n_star / M
    if(verbose_level >= 1) {
      for(h_val in strata_vals) {
        idx_h <- which(strata == h_val)
        cat("Stratum:", h_val, "final n_star: \n", n_star[idx_h],"\n")
        cat("Number of subjects sampled / total:", 
          sum(n_star[idx_h] > 0), "/", length(n_star[idx_h]),"\n")
      }
    }
    
    return(list(
      data = data[n_star > 0, , drop = FALSE],
      target = target[n_star > 0, , drop = FALSE],
      sampled_weights = c(n_star * weights)[n_star > 0],
      sampled_weights_n = c(n_star * weights),
      which_non_zero = which(n_star > 0),
      n_star = n_star
    ))
  } else {
    stop("Unsupported sampling method for Wang bootstrap.")
  }
}

take_subsample <- function(
  data, target, weights, 
  sampling = "Poisson", 
  bs_method = "Wang",
  seed = 42, 
  verbose_level = 0, 
  M = 1,
  no_design_sampling_fraction = 0.8,
  no_design_replacement = FALSE,
  N = NULL,
  ids = NULL, strata = NULL,
  weights_stg1 = NULL) {

  # data: Data frame of predictors
  # target: Matrix or data frame of multi-dimensional responses
  # weights: Vector of weights corresponding to each observation
  
  if(!is.null(N)){
    assert_count(N, positive = TRUE, .var.name = "N")
    N_hat <- N
  } else {
    N_hat <- sum(weights)
  }

  ns <- nrow(data)

  # A. No design, iid ++++++++++++++++++++++
  if(sampling == "None") {
    
    cat("Resort to the case of iid DRF.\n",
        "Subsampling will be done ", no_design_replacement, 
        " with fraction:", no_design_sampling_fraction, "\n")
    
    # If no design / sampling, do the usual subsampling 
    set.seed(seed)
    n_sample <- ceiling(no_design_sampling_fraction * ns)
    which_non_zero <- sample(seq_len(ns), size = n_sample, replace = no_design_replacement)
    n_star <- integer(ns); n_star[which_non_zero] <- 1

    return(list(
      data = data[n_star > 0, , drop = FALSE],
      target = target[n_star > 0, , drop = FALSE],
      sampled_weights = weights[n_star > 0],
      sampled_weights_n = weights[n_star > 0],
      which_non_zero = which_non_zero,
      n_star = n_star
    ))
  
  # B. Exists design +++++++++++++++++++++++
  } else if (sampling != "None") {

    # Wang BS ------------------------------------------
    if (bs_method == "Wang") {

      bs_res = take_Wang_BS(
        data = data, target = target, weights = weights,
        sampling = sampling, seed = seed, verbose_level = verbose_level,
        M = M, N_hat = N_hat, 
        ids = ids, strata = strata,
        weights_stg1 = weights_stg1,
        ns = ns
      )
      return(bs_res)
    
    # Rao-Wu BS ----------------------------------------
    } else if (bs_method == "Rao-Wu") {
      dat_full <- data.frame(data, target, weight = weights)

      if (sampling == "Poisson") {
        svy_des <- survey::svydesign(
          ids = ~1, weights = ~weight, data = dat_full)

      } else if (sampling == "SRSWOR") {
        svy_des <- survey::svydesign(
          ids = ~1, weights = ~weight, 
          fpc = rep(N_hat, nrow(dat_full)), data = dat_full)

      } else if (sampling == "PPSWOR") {
        dat_full$pi <- 1 / dat_full$weight
        svy_des <- survey::svydesign(
          ids = ~1, prob = ~pi, pps = "brewer", 
          fpc = rep(N_hat, nrow(dat_full)), data = dat_full)

      } else if (sampling == "StratifiedCluster") {
        dat_full$id <- ids; dat_full$strata <- strata
        svy_des <- survey::svydesign(
          ids = ~id, strata = ~strata, weights = ~weight, data = dat_full, nest = TRUE)

      } else {
        stop("Unsupported sampling for Rao-Wu BS.")
      }

      des_rep <- survey::as.svrepdesign(svy_des, type = "bootstrap", replicates = M)
      rep_w <- survey::weights(des_rep, type = "analysis")   # n x M
      r <- sample.int(ncol(rep_w), 1)
      sampled_weights_n <- rep_w[, r]

      if(verbose_level >= 1) {
        cat("Sampled weights:\n")
        print(summary(sampled_weights_n))
        cat("\n")
        cat("Difference with original weights:\n")
        print(summary(sampled_weights_n - weights))
        cat("\n")
      }

      return(list(
        data = data[sampled_weights_n > 0, , drop = FALSE],
        target = target[sampled_weights_n > 0, , drop = FALSE],
        sampled_weights = sampled_weights_n[sampled_weights_n > 0],
        sampled_weights_n = sampled_weights_n,
        which_non_zero = which(sampled_weights_n > 0),
        n_star = NULL
      ))
    
    } else {
      stop("When there's design, use 'Wang' for BS method.")
    }
  }

}


# 11. Build Forest by aggregating Trees and Taking Subsamples ==================
sdrf <- function(
    ntree = 10, 
    data, target, weights = rep(1, nrow(data)), 
    features, 
    gamma = "median_heuristic", 
    max_depth = 5, min_node_size = 20, weights_ratio_max = 10,
    sampling = "Poisson", 
    bs_method = "Wang",
    M = 1, 
    N = NULL,
    mtry = 5,
    prop_value_sampled_for_split = 0.3,
    alpha = 0.05, 
    imbalance_penalty = 0, 
    use_imbalance_factor = FALSE,
    seed = 42,
    verbose_level = 0,
    # only used if sampling == "None"
    no_design_sampling_fraction = 0.8,
    no_design_replacement = FALSE,
    # only used if sampling == "StratifiedCluster"
    ids = NULL, strata = NULL, weights_stg1 = NULL) {
  
  # ntree: Number of trees in the forest
  # data: Data frame of predictors
  # target: Matrix or data frame of multi-dimensional responses
  # features: Vector of feature names to consider for splitting
  # gamma: Parameter for the RBF kernel
  # sampling: sampling scheme of the original sample
  # M: number of times subsample averaged over to form the subsample
  # N: true finite population size; if not used estiamted by sum of weights
  # max_depth: Maximum depth of each tree
  # min_node_size: Minimum number of subjects required for a leaf
  # sampling: the original sampling scheme, influence sub-sampling
  # weights: Vector of observation weights

  assert_data_frame(data, any.missing = FALSE)
  assert_matrix(target, mode = "numeric", any.missing = FALSE, nrows = nrow(data))
  assert_numeric(weights, any.missing = FALSE, lower = 0, finite = TRUE, len = nrow(data))
  assert_character(features, any.missing = FALSE)
  assert_true(all(features %in% colnames(data)))
  assert(
    (is.character(gamma) && length(gamma)==1 && gamma=="median_heuristic") ||
    (is.numeric(gamma)   && length(gamma)==1 && is.finite(gamma) && gamma > 0),
    "gamma must be 'median_heuristic' or a positive finite number")
  assert_count(min_node_size, positive = TRUE)
  assert_number(weights_ratio_max, lower = 0, finite = TRUE)
  if (is.finite(max_depth)) {
    assert_count(max_depth, positive = TRUE)
  } else if (!identical(max_depth, Inf)) {
    stop("`max_depth` must be a positive finite count or Inf")
  }
  assert_character(sampling, any.missing = FALSE, len = 1)
  assert_character(bs_method, any.missing = FALSE, len = 1)
  assert_count(M, positive = TRUE)
  assert_count(N, positive = TRUE, null.ok = TRUE)
  assert_count(mtry, positive = TRUE)
  assert_number(prop_value_sampled_for_split, lower = 0, upper = 1)
  assert_number(alpha, lower = 0, upper = 1)
  assert_number(imbalance_penalty, lower = 0, finite = TRUE)
  assert_count(seed)
  assert_numeric(verbose_level, lower = 0, upper = 2, finite = TRUE)
  assert_number(no_design_sampling_fraction, lower = 0, upper = 1)
  assert_logical(no_design_replacement, len = 1)
  assert_vector(ids, any.missing = FALSE, null.ok = TRUE, len = nrow(data))
  assert_vector(strata, any.missing = FALSE, null.ok = TRUE, len = nrow(data))

  
  # Initialize a list to store all trees in the forest
  forest <- vector("list", ntree)
  i <- 1
  tries <- 0 
  max_tries <- ntree * 10

  while (i <= ntree) {

    tries <- tries + 1
    if (tries > max_tries) {
      stop("Too many trivial trees; consider increasing mtry")
    }

    # If no resampling, use all the data
    if(bs_method == "None") {
      cat("Using all the data for tree", i, " at depth 0 ...\n")
      sub_data <- data                      
      sub_target <- target                  
      sub_weights <- weights
      sub_which_non_zero <- which(weights > 0)
      sub_sampled_weights_n <- weights

    } else {
      cat("Taking subsamples", i, " at depth 0 ...\n")
      subsample <- take_subsample(
        data, target, weights, 
        sampling = sampling, 
        bs_method = bs_method,
        seed = seed + tries, 
        verbose_level = verbose_level,
        M = M, 
        no_design_sampling_fraction = no_design_sampling_fraction, 
        no_design_replacement = no_design_replacement,
        N = N,
        ids = ids, strata = strata,
        weights_stg1 = weights_stg1)
      
      # Extract the subsample data and weights nrow = #(n_star > 0)
      sub_data <- subsample$data                      
      sub_target <- subsample$target                  
      sub_weights <- subsample$sampled_weights
      sub_which_non_zero <- subsample$which_non_zero
      sub_sampled_weights_n <- subsample$sampled_weights_n
    }

    
    # If no samples are drawn, skip this tree
    if (nrow(sub_data) < 1) {
      warning(paste0("Tree", i, "has no samples. Skipping. Increase minimum node size."))
      forest[[i]] <- NULL
      next
    }
    
    # Build a regression tree on the entire data with updated weights
    cat("Building tree", i, "...\n")
    tree <- build_tree(
      data = sub_data, 
      target = sub_target, 
      weights = sub_weights, 
      features = features, 
      gamma = gamma, 
      max_depth = max_depth, 
      min_node_size = min_node_size, 
      weights_ratio_max = weights_ratio_max,
      depth = 1,
      mtry = mtry,
      prop_value_sampled_for_split = prop_value_sampled_for_split,
      alpha = alpha, 
      imbalance_penalty = imbalance_penalty,
      use_imbalance_factor = use_imbalance_factor,
      seed = seed + i,
      verbose_level = verbose_level
    )

    # re-draw if tree has no split
    if(is.null(tree$feature)){
      message(paste0("Tree ", i, " finds no valid split. Redrawing sample...\n"))
      next
    }
    
    # Store the tree and its corresponding sampled counts and weights in the forest
    forest[[i]] <- list(
      tree = tree,
      hyperparams = list(
        gamma = gamma,
        max_depth = max_depth,
        min_node_size = min_node_size,
        weights_ratio_max = weights_ratio_max,
        mtry = mtry,
        prop_value_sampled_for_split = prop_value_sampled_for_split,
        alpha = alpha,
        imbalance_penalty = imbalance_penalty
      ),
      sub_data = sub_data, 
      sub_target = sub_target,
      sub_weights = sub_weights,
      sub_which_non_zero = sub_which_non_zero,
      # vector of length not excluding those n_star == 0 for get_X_kernel() purpose
      sampled_weights_n = sub_sampled_weights_n
    )

    i <- i + 1
  }
  
  # Remove any NULL elements if trees were skipped
  forest <- forest[!sapply(forest, is.null)]
  
  return(forest)
}


# 6. Traverse Functions ========================================================
# Recursive function to traverse the tree for a single observation
# ! this returns the weighted median, not the for f(Y) based on estimated kernel

predict_tree <- function(node, obs, feat_idx) {
  current <- node
  leaf_code <- 0L
  depth <- 0L
  
  # Traverse until we hit a leaf
  while (is.null(current$prediction)) {
    depth <- depth + 1L
    fi <- feat_idx[[current$feature]]
    sp <- current$split
    
    # bit‐encode the direction at this depth: 0 bit=left, 1 bit=right
    if (obs[fi] <= sp) {
      leaf_code <- bitwShiftL(leaf_code, 1L)
      current <- current$left
    } else {
      leaf_code <- bitwShiftL(leaf_code, 1L) + 1L
      current <- current$right
    }
  }
  
  list(prediction = current$prediction,
       leaf_code  = leaf_code)
}


# 12. Get_X_kernel =============================================================
# see get_sample_weights in drf package

## A sparse matrix where each row represents a test sample, 
## and each column is a sample in the training data. 
## The value at (i, j) gives the weight of training sample j 
## for test sample i.

get_X_kernel <- function(forest, newdata, training_data, verbose_level = 0) {
  # forest: List of trees, each containing elements:
  # newdata: Data frame of predictors for test samples
  # training_data: Data frame of predictors used to build the forest
  
  if (!requireNamespace("Matrix", quietly = TRUE)) {
    stop("Package 'Matrix' is required but not installed.")
  }
  
  # Basic checks
  num_trees <- length(forest)
  if (num_trees == 0) stop("The forest is empty.")
  if (!all(colnames(newdata) %in% colnames(training_data))) {
    stop("newdata and training_data must share the same feature columns.")
  }
  
  # Precompute feature → column index map and matrix views
  feat_idx <- setNames(seq_along(training_data), names(training_data))
  X_train  <- as.matrix(training_data[ , names(feat_idx), drop = FALSE])
  X_test   <- as.matrix(newdata[ , names(feat_idx), drop = FALSE])
  n_test   <- nrow(X_test)
  n_train  <- nrow(X_train)
  
  # Initialize accumulator for the kernel
  K_sum <- Matrix(0, nrow = n_test, ncol = n_train, sparse = TRUE)
  
  # Loop over trees
  for (t in seq_len(num_trees)) {
    ti   <- forest[[t]]
    tree <- ti$tree
    wts  <- ti$sub_weights
    wts_full <- ti$sampled_weights_n
    idxs <- ti$sub_which_non_zero
    
    # Map training rows → leaf codes
    leaf_train <- vapply(
      idxs,
      function(r) predict_tree(tree, X_train[r, ], feat_idx)$leaf_code,
      integer(1)
    )
    train_leaves <- split(idxs, leaf_train)
    
    # Map test rows → leaf codes
    leaf_test <- vapply(
      seq_len(n_test),
      function(r) predict_tree(tree, X_test[r, ], feat_idx)$leaf_code,
      integer(1)
    )
    test_leaves <- split(seq_len(n_test), leaf_test)
    
    # Build sparse entries per leaf
    rows <- integer(0); cols <- integer(0); vals <- numeric(0)
    common_leaves <- intersect(names(train_leaves), names(test_leaves))
    for (ld in common_leaves) {
      tr     <- train_leaves[[ld]]
      te     <- test_leaves[[ld]]
      w_leaf <- wts[ match(tr, idxs) ] 
      rows   <- c(rows, rep(te, each = length(tr)))
      cols   <- c(cols, rep(tr, length(te)))
      vals   <- c(vals, rep(w_leaf / sum(w_leaf), length(te)))
    }
    
    # Form tree‐specific kernel and accumulate
    K_t <- sparseMatrix(i = rows, j = cols, x = vals, dims = c(n_test, n_train))
    if(verbose_level >= 2) {
      cat("Kernel for tree", t, ":\n")
      print(K_t)
    }
    K_sum <- K_sum + K_t
  }
  
  # 6) Average over trees
  K_avg <- K_sum / num_trees
  if (any(is.na(K_avg))) stop("Averaged kernel contains NA. Check.")
  return(K_avg)
}


# 13. Predict for Multiple Observations ========================================

predict_forest <- function(
    forest, newdata, 
    training_data, target, 
    functional, 
    verbose_level = 0,
    fnc = NULL) {
  
  # forest: List of trees, each containing a tree structure and sampled_indices
  # newdata: Data frame of predictors for test samples
  # functional: Prediction functional to be applied ("mean", "cdf_marginal", or "custom")
  # training_data: Original training data frame of predictors
  # target: Matrix or data frame of multi-dimensional responses
  # quantiles: Vector of quantile levels (required if functional = "quantile")
  
  assert_list(forest, min.len = 1, types = "list")
  assert_data_frame(newdata, any.missing = FALSE)
  assert_data_frame(training_data, any.missing = FALSE)
  assert(
    # base‑R numeric matrix, no NAs, correct number of rows
    check_matrix(target,
                 mode        = "numeric",
                 any.missing = FALSE,
                 nrows       = nrow(training_data)),
    # *or* any Matrix::Matrix descendant that is numeric, NA‑free and same nrow
    check_true(
      inherits(target, "Matrix") &&
      is.numeric(target@x) &&
      !anyNA(target@x) &&
      nrow(target) == nrow(training_data)
    ),
    combine = "or"
  )
  assert_choice(functional, choices = c("mean", "cdf_marginal", "mmd", "custom"))
  assert_number(verbose_level, lower = 0, upper = 2, finite = TRUE)


  # Validate inputs
  if (!functional %in% c("mean","cdf_marginal","mmd","custom")) {
    stop("Invalid functional. 
         Choose from 'mean', 'cdf_marginal', 'mmd', or 'custom'.")
  }
  
  # Prepare Y_matrix and X_kernel
  Y_matrix <- as.matrix(target)
  if (is.null(colnames(Y_matrix))) {
    colnames(Y_matrix) <- paste0("Y", seq_len(ncol(Y_matrix)))
  }
  X_kernel <- get_X_kernel(
    forest = forest, newdata = newdata, training_data = training_data, 
    verbose_level = verbose_level
  )
  d = ncol(Y_matrix); n_train = nrow(training_data); n_test = nrow(newdata)
  

  # Initialize prediction list
  prediction <- list()
  
  # Handle different functionals
  if (functional == "mean") {
    # Compute conditional mean E[Y | X = x] ------------------------------------
    # Y: [training_samples x f]
    # X_kernel: [n_test x n_train]
    # Conditional mean: X_kernel %*% Y
    
    mean_matrix <- as.matrix(X_kernel %*% Y_matrix)
    prediction <- mean_matrix
    
  } else if (functional == "cdf_marginal") {
    # Compute conditional marginal CDFs ----------------------------------------
    # Y: [n_train x d]
    # X_kernel: [n_test x n_train]
    # For each test sample and each dimension, 
    # compute the kernel weighted empirical CDF at each observed (test) value (given by newdata)
    
    # For each dimension j, we will return:
    #   unique(y_vals[[j]]): the sorted training‐sample Y values
    #   cdf_mat[[j]]: an [n_test x n_train] matrix of estimated CDFs
    y_vals <- vector("list", d)
    cdf_mat <- vector("list", d)
    names(y_vals) <- names(cdf_mat) <- colnames(Y_matrix)
    
    for (j in seq_len(d)) {
      y_j <- Y_matrix[, j]
      ord_j <- order(y_j, decreasing = FALSE)
      y_sorted <- y_j[ord_j]
      Kj <- X_kernel[, ord_j, drop = FALSE]
      
      # Add point below minimum for CDF = 0
      epsilon <- pmax(1, diff(range(y_sorted)) * 0.01)
      y_val_j <- unique(c(min(y_sorted) - epsilon, y_sorted))

      cdf_j  <- matrix(0, nrow = n_test, ncol = length(y_val_j))
      running <- t(apply(Kj, 1, cumsum))

      for (k in seq_along(y_val_j)) {
        idx <- which(y_sorted <= y_val_j[k])
        m <- if(length(idx) > 0) max(idx) else 0L
        if (m > 0L) {cdf_j[, k] <- running[, m]}
      }

      y_vals[[j]] <- y_val_j; cdf_mat[[j]] <- cdf_j
    }

    prediction <- list(
      y_vals = y_vals,
      cdf    = cdf_mat
    )
    
  } else if (functional == "mmd"){
    # Compute MMD distance between for each test point --------------------------
    # d(\hat{P}(Y|X=x), dirac(x))
    # bandwidth via median heuristic
    gamma  <- get_median_heuristic(Y_matrix, verbose_level = verbose_level)
    
    # for first term w K_yy w^T
    Ks      <- rbf_kernel(Y_matrix, Y_matrix, gamma = gamma)
    kme_mat <- X_kernel %*% Ks$K_xx
    a_vec   <- rowSums(kme_mat * X_kernel)
    
    # for cross term w^T k_{y,m_x}
    mean_mat <- X_kernel %*% Y_matrix
    Ky_mean  <- rbf_kernel(Y_matrix, mean_mat, gamma = gamma)$K_xy
    c_vec    <- rowSums(X_kernel * t(Ky_mean))
    
    # MMD^2 squared
    d2_vec <- pmax(a_vec + 1 - 2 * c_vec, 0)
    
    prediction <- sqrt(d2_vec)

  } else if  (functional == "custom") {
    # Apply a user-defined custom functional -----------------------------------
    # The 'functional' argument is expected to be a function.
    
    if (!is.function(fnc)) {
      stop("For 'custom' functional, 
           'functional' must be a function accepting Y and X_kernel.")
    }
    
    prediction <- fnc(Y = target, X_kernel = X_kernel)
  }
  
  # Return a list containing the forest structure, X_kernel, and predictions
  return(list(
    X_kernel = X_kernel,
    functional = functional,
    prediction = prediction
  ))
}

