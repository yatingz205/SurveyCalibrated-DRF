

args = commandArgs(trailingOnly=TRUE)
lab = args[1]
N = ifelse(length(args) > 1, as.integer(args[2]), 2000)
num_trees = ifelse(length(args) > 2, as.integer(args[3]), 10)
seed = ifelse(length(args) > 3, as.integer(args[4]), 42)
p = ifelse(length(args) > 4, as.integer(args[5]), 5)
d = 2

cat(sprintf(
  "Running simulation with lab='%s', N=%d, num_trees=%d, seed=%d, p=%d\n", lab,N,num_trees, seed, p)
)

set.seed(seed)
stamp = paste0("_N=", N, "_nTrees=", num_trees, "_seed=", seed)

library(drf)
source("../surveyDRF_fnc_0718.R")



# == Finite Pop ======================================================

cat("Generating finite population...\n")

X           <- matrix(runif(N * p), ncol = p)
colnames(X) <- paste0("X", 1:p)
Z           <- rbinom(N, 1, 0.5)
Y           <- matrix(0, nrow = N, ncol = d)
colnames(Y) <- paste0("Y", 1:d)

# define three flat regions on X1
base_region <- cut(X[,1],
                   breaks = c(0, 0.33, 0.66, 1.0),
                   labels = c(1, 2, 3),
                   include.lowest = TRUE)
base_region <- as.numeric(as.character(base_region))

# let Z boost each region by +0.5
Y[, 1] <- base_region * Z - base_region * (1-Z) + rnorm(N, sd = 0.1)
# keep Y1 + Y2 ≈ 0
Y[, 2] <- -Y[, 1] + rnorm(N, sd = 0.1)



# == Get Sample ======================================================
#  Units with Z = 1 are much more likely to be sampled 
#  Z_s not passed into the forest 

cat("Sampling according to Poisson Design...\n")

pi_lo <- 0.20                              # inc prob. when Z = 0, wt 1/0.20 = 5
pi_hi <- 0.60                              # inc prob. when Z = 1, wt 1/0.60 = 1.67
pi_i  <- ifelse(Z == 1, pi_hi, pi_lo)      
I     <- rbinom(N, 1, pi_i)                #  Bernoulli inclusion
w_s   <- 1 / pi_i[I == 1]                  #  design weights (HT)

X_s   <- X[I == 1, , drop = FALSE]         #  OBSERVED covariates
Y_s   <- Y[I == 1, , drop = FALSE]         #  OBSERVED outcomes

# check over-sampling of Z = 1
message(sprintf("Sample size = %d (%.1f%% of pop.)", nrow(X_s), 100 * nrow(X_s) / N))
table(Z[I == 1]) / table(Z)              

setting <- list(N = N, N_hat = sum(w_s), I = I, ns = sum(I), w_s = w_s, pi_hi = pi_hi, pi_lo = pi_lo)
save(setting, file = paste0("./derv/",lab,"_setting",stamp,".RData"))


# Set up Grid for predictions (test data) =============================
grid_x1 <- seq(0, 1, length.out = 200)
grid_X  <- matrix(runif(length(grid_x1) * p), ncol = p)
grid_X[, 1] <- grid_x1
colnames(grid_X) <- paste0("X", 1:p)


# Benchmark - DRF =====================================================
drf_fit <- drf(
  X                 = as.data.frame(X_s),
  Y                 = as.matrix(Y_s),
  num.trees         = num_trees,
  min.node.size     = ceiling(pmax(20, sqrt(nrow(X_s)))),  # floor(0.02 * nrow(X_s))
  mtry              = 3,
  compute.oob.predictions = FALSE
)

drf_predictions <- predict(drf_fit, newdata = grid_X, functional = "mean")
drf_pred_mean <- drf_predictions$mean

save(drf_fit, file = paste0("./derv/model/",lab,"_DRFfit",stamp,".RData"))
save(drf_pred_mean, file = paste0("./derv/",lab,"_DRFpred",stamp,".RData"))


# Comparison - SDRF ====================================================
t_alg_start <- proc.time()
sdrf_fit <- sdrf(
  ntree             = num_trees,
  data              = as.data.frame(X_s),
  target            = as.matrix(Y_s),
  weights           = w_s,    
  features          = colnames(X_s),      
  gamma             = "median_heuristic",
  max_depth         = 5,
  min_node_size     = ceiling(pmax(20, sqrt(nrow(X_s)))),
  weights_ratio_max = 5.5*(max(w_s)/min(w_s)),
  sampling          = "Poisson",  
  mtry              = 3,
  seed              = seed,
  verbose_level     = 0
)
t_alg_end <- proc.time()
alg_time <- t_alg_end - t_alg_start

t_pred_start <- proc.time()
predictions_sdrf <- predict_forest(
  sdrf_fit, 
  newdata = as.data.frame(grid_X), 
  training_data = as.data.frame(X_s),
  target = as.matrix(Y_s),
  functional = "mean", 
  verbose_level = 0)
t_pred_end <- proc.time()
pred_time <- t_pred_end - t_pred_start

sdrf_pred_mean <- predictions_sdrf$prediction

runtime = list(N = N, ns = nrow(X_s), alg_time = alg_time, pred_time = pred_time)
save(runtime, file = paste0("./derv/",lab,"_SDRFruntime",stamp,".RData"))
save(sdrf_fit, file = paste0("./derv/model/",lab,"_SDRFfit",stamp,".RData"))
save(sdrf_pred_mean, file = paste0("./derv/",lab,"_SDRFpred",stamp,".RData"))

cat("SDRF ran in ", alg_time[3], "seconds.\n")
cat("Script completed.\n")
