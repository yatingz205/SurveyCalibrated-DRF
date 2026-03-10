
# set up for multi-stage clustering design
# https://help.rc.unc.edu/sycamore-partitions/

args = commandArgs(trailingOnly=TRUE)
lab = ifelse(length(args) > 0, args[1], "c11")
N = ifelse(length(args) > 1, as.integer(args[2]), 4000)
num_psu_sampled_per_stratum = ifelse(length(args) > 2, as.integer(args[3]), 80)
H = ifelse(length(args) > 3, as.integer(args[4]), 2)
num_trees = ifelse(length(args) > 4, as.integer(args[5]), 10)
seed = ifelse(length(args) > 5, as.integer(args[6]), 42)



psu_sampling_ratio <- 0.2
pi2_target <- 0.3
p = 5
d = 2


cat(sprintf(
  "Running simulation with lab='%s', N=%d, num_trees=%d, seed=%d, p=%d\n", 
  lab, N, num_trees, seed, p)
)

set.seed(seed)
stamp = paste0("_N=", N, "_nTrees=", num_trees, "_seed=", seed)

library(drf)
source("../surveyDRF_fnc_0922.R")


# -----------------------
#      Generate Data
# -----------------------

# == Finite Pop ======================================================

cat("Generating finite population...\n")

X <- matrix(rnorm(N * p), ncol = p)
colnames(X) <- paste0("X", 1:p)
X[,1] <- runif(N)
X[,2] <- ifelse(runif(N) < 0.5, -1, 1)
Z <- rnorm(N, mean = 0, sd = 1)
STRAT <- sample(1:H, N, replace = TRUE)

mu1 <- function(x1, x2, z){
  shift <- 1.5 * x2
  beta  <- 2 + 50 * z
  shift + beta * x1
}

mu2 <- function(x1, x2, z) {
  if (x2 == -1) -1.5 +  2.0 * z
  else           1.5 -  4.0 * z
}

Sigma <- function(x1, x2, z) {
  v1 <- 1; v2 <- 1
  rho <- 0.3
  s1 <- sqrt(v1); s2 <- sqrt(v2)
  matrix(c(v1, rho*s1*s2, rho*s1*s2, v2), 2,2)
}

Y <- t( vapply(
  1:N,
  function(i) {
    # get mean vector and covariance for unit i
    m    <- c(mu1(X[i, 1], X[i, 2], Z[i]), mu2(X[i, 1], X[i, 2], Z[i]))
    Sqrt <- chol(Sigma(X[i, 1], X[i, 2], Z[i]))
    # one draw from N(m, Σ)
    as.numeric( m + Sqrt %*% rnorm(n = 2, sd = 1) )
  },
  numeric(2)
))
colnames(Y) <- paste0("Y", 1:d)


# == Get Sample ======================================================

cat("Sampling according to Stratified Cluster...\n")

library(sampling)
library(dplyr)

# Set up PSUs: 
pop <- as.data.frame(cbind(X, Y, Z, STRAT)) %>%
  group_by(STRAT) %>%
  arrange(X1) %>%
  mutate(PSU = ntile(X1, num_psu_sampled_per_stratum / psu_sampling_ratio)) %>%
  ungroup() 

# Set up size measures  
size_hi  <- 8
size_lo  <- 2
psu_frame <- pop %>%
  group_by(STRAT, PSU) %>%
  summarise(meanZ = mean(Z), .groups = "drop") %>%
  mutate(M = if_else(meanZ > 0, size_hi, size_lo)) %>%
  group_by(STRAT) %>%
  mutate(
    sumM = sum(M), 
    pi1  = pmin(1, num_psu_sampled_per_stratum * M / sumM),
    wt1  = 1/pi1) %>% 
  ungroup()

# Stage‑1: PPS sample using sampling::UPsystematic ────────
psu_sel <- psu_frame %>%
  group_by(STRAT) %>%
  group_modify(~{
    sel <- UPsystematic(.x$pi1)
    .x[sel == 1, ]
  }) %>%
  ungroup()

# Stage‑2: SRSWOR inside each SELECTED PSU ────────────────

samp <- pop %>%
  semi_join(psu_sel, by = c("STRAT","PSU")) %>%
  group_by(STRAT, PSU) %>%
  group_modify(~{
      Ni   <- nrow(.x)        
      ni   <- ceiling(pi2_target * Ni)               
      take <- srswor(ni, Ni)
      out  <- .x[take == 1, ]
      out$pi2 <- ni / Ni
      out
  }) %>%
  ungroup()

# Compute final weights  w = 1/(π₁·π₂) ─────────────────────
samp <- samp %>%
  left_join(psu_frame %>% select(STRAT, PSU, pi1), by = c("STRAT","PSU")) %>%
  mutate(weight = 1 / (pi1 * pi2))

print(summary(samp$pi1))
print(summary(samp$weight))
samp_wt_ratio <- max(samp$weight) / min(samp$weight)

setting <- list(
  N = N, 
  H = H,
  num_psu_sampled_per_stratum = num_psu_sampled_per_stratum,
  psu_sampling_ratio = psu_sampling_ratio,
  N_hat = sum(samp$weight), 
  ns = nrow(samp), 
  w_s = samp$weight, 
  pi_hi = max(1/samp$weight), pi_lo = min(1/samp$weight),
  samp_wt_max_ratio = samp_wt_ratio
)

save(setting, file = paste0("./derv/", lab, "_setting", stamp, ".RData"))


# -----------------------
#        Algorithm
# -----------------------

grid_X <- matrix(runif(200 * p), ncol = p)
grid_X[, 1] <- seq(0, 1, length.out = 200)
colnames(grid_X) <- paste0("X", 1:p)

X_s <- samp[, paste0("X", 1:p)]
Y_s <- as.matrix(samp[, paste0("Y", 1:d)])

saveRDS(list(
  X_s    = X_s, 
  Y_s    = Y_s, 
  grid_X = grid_X 
), file = paste0("./derv/", lab, "_train_and_grid", stamp, ".rds"))


# Benchmark - DRF ====================================================

drf_fit <- drf(
  X                 = X_s,
  Y                 = Y_s,
  num.trees         = num_trees,
  min.node.size     = ceiling(pmax(20, sqrt(nrow(X_s)))),  
  mtry              = 3,
  compute.oob.predictions = FALSE
)
drf_predictions <- predict(drf_fit, newdata = grid_X, functional = "mean")
drf_pred_mean <- drf_predictions$mean

save(drf_fit, file = paste0("./derv/model/",lab,"_DRFfit",stamp,".RData"))
save(drf_pred_mean, file = paste0("./derv/",lab,"_DRFpred",stamp,".RData"))



# SurveyDRF ====================================================

cat("Sample weight max ratio:", samp_wt_ratio, "\n")

t_alg_start <- proc.time()
sdrf_fit <- sdrf(
  ntree             = num_trees,
  data              = as.data.frame(X_s),
  target            = as.matrix(Y_s),
  weights           = samp$weight,    
  features          = colnames(X_s),      
  gamma             = "median_heuristic",
  max_depth         = 8,
  min_node_size     = ceiling(pmax(20, sqrt(nrow(X_s)))),  
  weights_ratio_max = 5.5*samp_wt_ratio,
  imbalance_penalty = 0,
  sampling          = "StratifiedCluster", 
  bs_method         = "Wang", 
  M                 = 1,
  mtry              = 3,      
  seed              = seed,
  verbose_level     = 0,
  ids               = samp$PSU, 
  strata            = samp$STRAT,
  weights_stg1      = 1/samp$pi1
)
t_alg_end <- proc.time()
alg_time <- t_alg_end - t_alg_start

t_pred_start <- proc.time()
sdrf_predictions <- predict_forest(
  sdrf_fit, 
  newdata = as.data.frame(grid_X), 
  training_data = as.data.frame(X_s),
  target = as.matrix(Y_s),
  functional = "mean", 
  verbose_level = 0)
t_pred_end <- proc.time()
pred_time <- t_pred_end - t_pred_start

sdrf_pred_mean <- sdrf_predictions$prediction

runtime = list(N = N, ns = nrow(X_s), alg_time = alg_time, pred_time = pred_time)
save(runtime, file = paste0("./derv/",lab,"_SDRFruntime",stamp,".RData"))
save(sdrf_fit, file = paste0("./derv/model/",lab,"_SDRFfit",stamp,".RData"))
save(sdrf_pred_mean, file = paste0("./derv/",lab,"_SDRFpred",stamp,".RData"))

cat("SDRF ran in ", alg_time[3], "seconds.\n")
cat("Script completed.\n")


