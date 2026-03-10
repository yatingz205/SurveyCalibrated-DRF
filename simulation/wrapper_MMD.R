# for calculating MMD


## eval_mmd_truth.R  — produce table of MMD(\hat P(Y|x), P*(Y|x)) by N and nTrees
suppressMessages({
  library(dplyr); 
  library(tidyr); 
  library(purrr); 
  library(readr); 
  library(Matrix)
})

lab = "c11"
options(tibble.width = Inf)
options(width = 200)


#–– parameters and grid ––  
if(lab %in% c("c1", "c2")){
  N_vec       <- c(300, 800, 2000, 5000)
  nTrees_vec  <- c(10, 50, 200, 500)
  seed_vec    <- 42:51
} else if(lab == "c11") {
  N_vec       <- c(4000, 5000, 15000, 22500)
  nTrees_vec  <- c(10, 30, 70, 200)
  seed_vec    <- 42:51
}

out_csv     <- file.path("tables", paste0(lab, "_mmd_overall.csv"))


## =============================================================

source("../surveyDRF_fnc_0922.R")

## ------ TRUE model pieces ----------------

mu1 <- function(x1, x2, z){
  shift <- 1.5 * x2
  beta  <- 2 + 50 * z
  shift + beta * x1
}

mu2 <- function(x1, x2, z) {
  if (x2 == -1) -1.5 +  2.0 * z
  else           1.5 -  4.0 * z
}

Sigma <- function(x1, x2) {
  v1 <- 1; v2 <- 1
  rho <- 0.3
  s1 <- sqrt(v1); s2 <- sqrt(v2)
  matrix(c(v1, rho*s1*s2, rho*s1*s2, v2), 2, 2)
}

## For the **marginal** true conditional P*(Y|X=x), Z ~ N(0,1) is integrated out.
## Mean:
##   E[mu1|X] = 1.5*x2 + 2*x1   (since E[beta]=2)
##   E[mu2|X] = -1.5 if x2=-1;  +1.5 if x2=+1  (since E[z]=0)
true_mean <- function(x){
  x1 <- x[1]; x2 <- x[2]
  c(1.5 * x2 + 2 * x1,
    ifelse(x2 < 0, -1.5, 1.5))
}

## Exact Cov(Y | X = x) with z integrated out, including cross term
true_cov <- function(x) {
  x1 <- x[1]; x2 <- x[2]
  S0 <- Sigma(x1, x2)                # base noise (with correlation rho)

  var1_z <- (50 * x1)^2
  if (x2 < 0) {                      # x2 = -1 case
    var2_z <- 4
    cov_z  <- 100 * x1
  } else {                           # x2 = +1 case
    var2_z <- 16
    cov_z  <- -200 * x1
  }

  S_z <- matrix(c(var1_z, cov_z,
                  cov_z,  var2_z), 2, 2)
  S0 + S_z
}

## ---- Gaussian-kernel expectations for the truth ---------------
## Kernel: k(y,y') = exp(-||y - y'||^2 / gamma^2)
E_k_yZ <- function(y, m, S, gamma){
  d <- length(y)
  A <- diag(d) + (2/gamma^2) * S
  # (y-m)' A^{-1} (y-m) / gamma^2
  centered <- y - m
  expo <- as.numeric(t(centered) %*% solve(A, centered)) / gamma^2
  as.numeric( exp(-expo) / sqrt(det(A)) )
}
E_k_ZZ <- function(S, gamma){
  d <- nrow(S)
  B <- diag(d) + (4/gamma^2) * S
  as.numeric( 1 / sqrt(det(B)) )
}

## ---- MMD^2 at one x given weights w(x) on training Y ----------
mmd2_at_x <- function(w_row, Y_train, m_x, S_x, gamma, K_YY = NULL){
  # term1: w' K w
  if (is.null(K_YY)){
    Ks <- rbf_kernel(Y_train, Y_train, gamma = gamma)
    K_YY <- Ks$K_xx
  }
  term1 <- as.numeric(t(w_row) %*% (K_YY %*% w_row))
  # term2: sum_i w_i E[k(Y_i, Z)]
  Ek_yZ <- apply(Y_train, 1, function(yi) E_k_yZ(yi, m_x, S_x, gamma))
  term2 <- 2 * sum(w_row * Ek_yZ)
  # term3: E[k(Z,Z')]
  term3 <- E_k_ZZ(S_x, gamma)
  max(term1 - term2 + term3, 0)
}

## ------ Compute average MMD over grid for one algorithm ------
avg_mmd_for_alg <- function(alg, fit, X_train, Y_train, grid_X){
  # weights on training samples for each grid row:
  if (alg == "drf"){
    XW <- drf::get_sample_weights(forest = fit, newdata = as.data.frame(grid_X))
    # drf returns a base matrix; rows sum to 1 by construction
  } else if (alg == "sdrf"){
    XW <- get_X_kernel(forest = fit, newdata = as.data.frame(grid_X),
                       training_data = as.data.frame(X_train), verbose_level = 0)
    # get_X_kernel already normalizes rows to sum to 1
  } else stop("Unknown alg")
  
  # choose kernel bandwidth once (median heuristic on training Y)
  gamma <- get_median_heuristic(as.matrix(Y_train))
  Ks    <- rbf_kernel(as.matrix(Y_train), as.matrix(Y_train), gamma = gamma)
  KYY   <- Ks$K_xx
  
  # per-grid MMD^2
  mmd2_vec <- numeric(nrow(grid_X))
  for (i in seq_len(nrow(grid_X))){
    xi  <- grid_X[i, ]
    m_x <- true_mean(xi)
    S_x <- true_cov(xi)
    w_i <- as.numeric(XW[i, ])
    mmd2_vec[i] <- mmd2_at_x(w_i, as.matrix(Y_train), m_x, S_x, gamma, K_YY = KYY)
  }
  list(mean_mmd = mean(sqrt(mmd2_vec)),
       mean_mmd2 = mean(mmd2_vec))
}



## ---- sweep saved runs, compute table --------------------------------
dir.create("tables", showWarnings = FALSE)

grid <- tidyr::expand_grid(N = N_vec, nTrees = nTrees_vec, seed = seed_vec) %>%
  mutate(
    stamp = paste0("_N=", N, "_nTrees=", nTrees, "_seed=", seed),
    # saved artifacts
    train_file = file.path("derv", paste0(lab, "_train_and_grid", stamp, ".rds")),
    drf_file   = file.path("derv/model", paste0(lab, "_DRFfit", stamp, ".RData")),
    sdrf_file  = file.path("derv/model", paste0(lab, "_SDRFfit", stamp, ".RData"))
)


run_one_grid <- function(train_file, drf_file, sdrf_file) {
  if (!file.exists(train_file) || !file.exists(drf_file) || !file.exists(sdrf_file)) {
    stop("Missing required input file(s).")
  }

  tr <- readRDS(train_file)
  X_train <- tr$X_s
  Y_train <- as.matrix(tr$Y_s)
  grid_X  <- tr$grid_X

  e1 <- new.env(); load(drf_file, envir = e1); drf_fit  <- e1$drf_fit
  e2 <- new.env(); load(sdrf_file, envir = e2); sdrf_fit <- e2$sdrf_fit

  r_drf  <- avg_mmd_for_alg("drf",  drf_fit,  X_train, Y_train, grid_X)
  r_sdrf <- avg_mmd_for_alg("sdrf", sdrf_fit, X_train, Y_train, grid_X)

  tibble(
    alg       = c("DRF", "SDRF"),
    mean_mmd  = c(r_drf$mean_mmd,  r_sdrf$mean_mmd),
    mean_mmd2 = c(r_drf$mean_mmd2, r_sdrf$mean_mmd2)
  )
}

# skip already run cases
already <- if (file.exists(out_csv)) {
  readr::read_csv(out_csv, show_col_types = FALSE) %>%
    distinct(N, nTrees, seed, alg)
} else {
  tibble::tibble(N = integer(), nTrees = integer(), seed = integer(), alg = character())
}

todo <- anti_join(
  grid |> tidyr::expand_grid(alg = c("DRF","SDRF")) |> select(N, nTrees, seed, alg),
  already,
  by = c("N","nTrees","seed","alg")
) %>%
  left_join(grid, by = c("N","nTrees","seed")) %>%
  arrange(N, nTrees, seed, alg)


# ---- progress bar ----
pb <- txtProgressBar(min = 0, max = n_distinct(todo$N, todo$nTrees, todo$seed), style = 3)
seen_key <- NULL
wrote_header <- file.exists(out_csv)

# ---- loop over rows (one (N,nTrees,seed) at a time) ----
keys <- unique(paste(todo$N, todo$nTrees, todo$seed, sep = "_"))
for (k in seq_along(keys)) {
  key <- keys[k]
  rows_k <- todo[paste(todo$N, todo$nTrees, todo$seed, sep = "_") == key, ]
  Nk <- rows_k$N[1]; Bk <- rows_k$nTrees[1]; sk <- rows_k$seed[1]

  # compute once per (N,B,seed)
  res_one <- run_one_grid(rows_k$train_file[1], rows_k$drf_file[1], rows_k$sdrf_file[1])

  if (!is.null(res_one)) {
    out_rows <- res_one %>%
      mutate(N = Nk, nTrees = Bk, seed = sk, .before = 1L) %>%
      select(N, nTrees, seed, alg, mean_mmd, mean_mmd2)

    # append to CSV incrementally
    readr::write_csv(out_rows, out_csv, append = wrote_header)
    wrote_header <- TRUE
  }
  setTxtProgressBar(pb, k)
}
close(pb)

# ---- aggregate to the summary table ----
tbl <- readr::read_csv(out_csv, show_col_types = FALSE) %>%
  group_by(N, nTrees, alg) %>%
  summarize(
    avg_mmd   = mean(mean_mmd,  na.rm = TRUE),
    sd_mmd    = sd(mean_mmd,    na.rm = TRUE),
    avg_mmd2  = mean(mean_mmd2, na.rm = TRUE),
    sd_mmd2   = sd(mean_mmd2,   na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(N, nTrees, alg)

readr::write_csv(tbl, file.path("tables", sprintf("%s_mmd_summary.csv", lab)))
print(tbl, n = Inf)

value_cols <- c("avg_mmd2", "sd_mmd2")
tree_order <- c(10, 30, 70, 200)

tbl_wide <- tbl %>%
  filter(nTrees %in% tree_order) %>%
  mutate(nTrees = factor(nTrees, levels = tree_order)) %>%
  select(N, Algorithm = alg, nTrees, avg_mmd2, sd_mmd2) %>%
  arrange(N, Algorithm, nTrees) %>%
  pivot_longer(cols = c(avg_mmd2, sd_mmd2), names_to = "metric", values_to = "value") %>%
  unite(metric_tree, metric, nTrees) %>%
  pivot_wider(
    id_cols = c(N, Algorithm),
    names_from = metric_tree,
    values_from = value
  ) %>%
  arrange(N, factor(Algorithm, levels = c("DRF","SDRF"))) %>%
  mutate(across(starts_with("avg_mmd2_"), ~ round(.x * 100, 2)),
         across(starts_with("sd_mmd2_"),  ~ round(.x * 100, 2)))

tbl_wide %>% filter(Algorithm == "SDRF") %>%
  print(n = Inf, width = Inf)



# test run of function for one case
# res <- run_one_grid(
#   train_file = grid$train_file[1], 
#   drf_file = grid$drf_file[1], 
#   sdrf_file = grid$sdrf_file[1]
# )

# print(res)





# UPDATE

## =============================================================
##  Finite-population, design-based MMD:
##  MMD( P_hat(Y|x), P_fp(Y|x) ), where P_fp is induced from
##  the realized finite population (X_pop, Y_pop)
## =============================================================

## ---- reconstruct finite population (X_pop, Y_pop) given N, seed ----
## This mirrors the generator code up to the creation of Y, so that the
## finite population is exactly the one that produced the sample.

reconstruct_finite_population <- function(N, seed, H, p = 5) {
  set.seed(seed)

  # X generation (same as in data-gen script)
  X <- matrix(rnorm(N * p), ncol = p)
  X[, 1] <- runif(N)
  X[, 2] <- ifelse(runif(N) < 0.5, -1, 1)

  # latent Z and STRAT (consumes RNG in same order)
  Z     <- rnorm(N, mean = 0, sd = 1)
  STRAT <- sample.int(H, N, replace = TRUE)  # sample(1:H, ...)

  # Y generation using the same structural model
  Y <- t(vapply(
    1:N,
    function(i) {
      m    <- c(mu1(X[i, 1], X[i, 2], Z[i]),
                mu2(X[i, 1], X[i, 2], Z[i]))
      Sqrt <- chol(Sigma(X[i, 1], X[i, 2]))  # your Sigma(x1, x2)
      as.numeric(m + Sqrt %*% rnorm(n = 2, sd = 1))
    },
    numeric(2)
  ))

  colnames(X) <- paste0("X", 1:p)
  colnames(Y) <- paste0("Y", 1:2)
  list(X_pop = X, Y_pop = Y)
}

## ---- bandwidth for X-kernel (finite-pop conditional) ----
get_x_bandwidth <- function(X_pop, n_subsample = 1000) {
  N <- nrow(X_pop)
  m <- min(N, n_subsample)
  if (m < 2L) return(1.0)

  idx   <- sample.int(N, m)
  dists <- dist(X_pop[idx, , drop = FALSE])
  h <- median(as.numeric(dists))
  if (!is.finite(h) || h <= 0) h <- 1.0
  h
}

## ---- local (kernel) moments of Y in finite population at x ----
## Design-based "truth" at x is characterized by empirical mean and
## covariance of Y_pop, smoothed over X_pop via a Gaussian kernel.

get_local_moments_pop <- function(X_pop, Y_pop, x, h_x) {
  # Gaussian kernel in X-space: K(u) = exp(-||u||^2 / h_x^2)
  diff  <- sweep(X_pop, 2, x, "-")
  dist2 <- rowSums(diff^2)
  w_unnorm <- exp(-dist2 / (h_x^2))

  if (all(w_unnorm == 0)) {
    w <- rep(1 / nrow(X_pop), nrow(X_pop))
  } else {
    w <- w_unnorm / sum(w_unnorm)
  }

  # weighted mean of Y
  m_x <- as.numeric(t(w) %*% Y_pop)  # 1 x d

  # weighted covariance: S = sum_j w_j (y_j - m)(y_j - m)^T
  centered <- sweep(Y_pop, 2, m_x, "-")
  S_x <- t(centered) %*% (centered * w)  # d x d (w applied row-wise)

  list(mean = m_x, cov = S_x)
}

## ---- average MMD for one algorithm vs finite-pop "truth" ----
## Uses:
##  - weights on the sample Y_s from DRF/SDRF (via get_sample_weights / get_X_kernel)
##  - design-based local mean/cov from (X_pop, Y_pop)
## and the existing mmd2_at_x() which expects Gaussian truth with mean/cov.

avg_mmd_for_alg_fp_empirical <- function(alg, fit,
                                         X_train, Y_train,
                                         grid_X,
                                         X_pop, Y_pop,
                                         h_x) {
  # sample weights for each x in grid_X
  if (alg == "drf") {
    XW <- drf::get_sample_weights(
      forest = fit,
      newdata = as.data.frame(grid_X)
    )
  } else if (alg == "sdrf") {
    XW <- get_X_kernel(
      forest        = fit,
      newdata       = as.data.frame(grid_X),
      training_data = as.data.frame(X_train),
      verbose_level = 0
    )
  } else {
    stop("Unknown alg in avg_mmd_for_alg_fp_empirical")
  }

  # Y-kernel bandwidth and K_YY on the *sample* Y_train (same as superpop case)
  gamma <- get_median_heuristic(as.matrix(Y_train))
  Ks    <- rbf_kernel(as.matrix(Y_train), as.matrix(Y_train), gamma = gamma)
  KYY   <- Ks$K_xx

  mmd2_vec <- numeric(nrow(grid_X))

  for (i in seq_len(nrow(grid_X))) {
    xi  <- grid_X[i, ]
    w_i <- as.numeric(XW[i, ])

    # design-based local moments from the finite population
    mom <- get_local_moments_pop(X_pop, Y_pop, xi, h_x)
    m_x <- mom$mean
    S_x <- mom$cov

    # MMD^2 between
    #   P_hat(Y|x) = sum_i w_i delta_{Y_i}  and
    #   "truth" ~ N(m_x, S_x) (Gaussian surrogate of finite-pop conditional)
    mmd2_vec[i] <- mmd2_at_x(
      w_row   = w_i,
      Y_train = as.matrix(Y_train),
      m_x     = m_x,
      S_x     = S_x,
      gamma   = gamma,
      K_YY    = KYY
    )
  }

  list(
    mean_mmd_fp  = mean(sqrt(mmd2_vec)),
    mean_mmd2_fp = mean(mmd2_vec)
  )
}

## ---- run one (N, nTrees, seed) triple for finite-pop MMD ----
run_one_grid_fp_empirical <- function(N, seed, stamp,
                                      train_file, drf_file, sdrf_file,
                                      lab, p_dim = 5) {
  if (!file.exists(train_file) || !file.exists(drf_file) || !file.exists(sdrf_file)) {
    stop("Missing required input file(s) for finite-pop MMD.")
  }

  # Sample data and grid
  tr <- readRDS(train_file)
  X_train <- tr$X_s
  Y_train <- as.matrix(tr$Y_s)
  grid_X  <- tr$grid_X

  # Fitted forests
  e1 <- new.env(); load(drf_file,  envir = e1); drf_fit  <- e1$drf_fit
  e2 <- new.env(); load(sdrf_file, envir = e2); sdrf_fit <- e2$sdrf_fit

  # Load setting to recover H (number of strata) for RNG alignment
  setting_file <- file.path("derv", paste0(lab, "_setting", stamp, ".RData"))
  if (!file.exists(setting_file)) {
    stop("Missing setting file: ", setting_file)
  }
  e_set <- new.env(); load(setting_file, envir = e_set)
  H <- e_set$setting$H

  # Reconstruct the *finite population* (X_pop, Y_pop)
  pop <- reconstruct_finite_population(
    N    = N,
    seed = seed,
    H    = H,
    p    = p_dim
  )
  X_pop <- pop$X_pop
  Y_pop <- pop$Y_pop

  # Bandwidth in X-space for the finite-pop conditional
  h_x <- get_x_bandwidth(X_pop)

  # MMD vs finite-pop truth for DRF and SDRF
  r_drf_fp  <- avg_mmd_for_alg_fp_empirical(
    alg     = "drf",
    fit     = drf_fit,
    X_train = X_train,
    Y_train = Y_train,
    grid_X  = grid_X,
    X_pop   = X_pop,
    Y_pop   = Y_pop,
    h_x     = h_x
  )

  r_sdrf_fp <- avg_mmd_for_alg_fp_empirical(
    alg     = "sdrf",
    fit     = sdrf_fit,
    X_train = X_train,
    Y_train = Y_train,
    grid_X  = grid_X,
    X_pop   = X_pop,
    Y_pop   = Y_pop,
    h_x     = h_x
  )

  tibble(
    alg           = c("DRF", "SDRF"),
    mean_mmd_fp   = c(r_drf_fp$mean_mmd_fp,   r_sdrf_fp$mean_mmd_fp),
    mean_mmd2_fp  = c(r_drf_fp$mean_mmd2_fp,  r_sdrf_fp$mean_mmd2_fp)
  )
}

## ---- sweep grid, compute finite-pop empirical MMD table ----
out_csv_fp_emp <- file.path("tables", paste0(lab, "_mmd_finite_empirical.csv"))

already_fp_emp <- if (file.exists(out_csv_fp_emp)) {
  readr::read_csv(out_csv_fp_emp, show_col_types = FALSE) %>%
    distinct(N, nTrees, seed, alg)
} else {
  tibble::tibble(
    N      = integer(),
    nTrees = integer(),
    seed   = integer(),
    alg    = character()
  )
}

todo_fp_emp <- dplyr::anti_join(
  grid %>%
    tidyr::expand_grid(alg = c("DRF", "SDRF")) %>%
    dplyr::select(N, nTrees, seed, alg),
  already_fp_emp,
  by = c("N", "nTrees", "seed", "alg")
) %>%
  dplyr::left_join(grid, by = c("N", "nTrees", "seed")) %>%
  dplyr::arrange(N, nTrees, seed, alg)

if (nrow(todo_fp_emp) > 0) {
  pb_fp_emp <- txtProgressBar(
    min   = 0,
    max   = dplyr::n_distinct(todo_fp_emp$N, todo_fp_emp$nTrees, todo_fp_emp$seed),
    style = 3
  )

  keys_fp_emp         <- unique(paste(todo_fp_emp$N, todo_fp_emp$nTrees, todo_fp_emp$seed, sep = "_"))
  wrote_header_fp_emp <- file.exists(out_csv_fp_emp)

  for (k in seq_along(keys_fp_emp)) {
    key    <- keys_fp_emp[k]
    rows_k <- todo_fp_emp[paste(todo_fp_emp$N, todo_fp_emp$nTrees, todo_fp_emp$seed, sep = "_") == key, ]
    Nk     <- rows_k$N[1]
    Bk     <- rows_k$nTrees[1]
    sk     <- rows_k$seed[1]
    stmp   <- rows_k$stamp[1]

    res_one_fp_emp <- run_one_grid_fp_empirical(
      N          = Nk,
      seed       = sk,
      stamp      = stmp,
      train_file = rows_k$train_file[1],
      drf_file   = rows_k$drf_file[1],
      sdrf_file  = rows_k$sdrf_file[1],
      lab        = lab,
      p_dim      = ncol(tr$X_s)  # or 5 if you prefer hard-coding
    )

    out_rows_fp_emp <- res_one_fp_emp %>%
      dplyr::mutate(N = Nk, nTrees = Bk, seed = sk, .before = 1L) %>%
      dplyr::select(N, nTrees, seed, alg, mean_mmd_fp, mean_mmd2_fp)

    readr::write_csv(out_rows_fp_emp, out_csv_fp_emp, append = wrote_header_fp_emp)
    wrote_header_fp_emp <- TRUE
    setTxtProgressBar(pb_fp_emp, k)
  }
  close(pb_fp_emp)
}

## ---- aggregate finite-pop empirical MMD to summary table ----
tbl_fp_emp <- readr::read_csv(out_csv_fp_emp, show_col_types = FALSE) %>%
  dplyr::group_by(N, nTrees, alg) %>%
  dplyr::summarize(
    avg_mmd_fp   = mean(mean_mmd_fp,   na.rm = TRUE),
    sd_mmd_fp    = sd(mean_mmd_fp,     na.rm = TRUE),
    avg_mmd2_fp  = mean(mean_mmd2_fp,  na.rm = TRUE),
    sd_mmd2_fp   = sd(mean_mmd2_fp,    na.rm = TRUE),
    .groups      = "drop"
  ) %>%
  dplyr::arrange(N, nTrees, alg)

readr::write_csv(tbl_fp_emp,
                 file.path("tables", sprintf("%s_mmd_finite_empirical_summary.csv", lab)))
print(tbl_fp_emp, n = Inf)
