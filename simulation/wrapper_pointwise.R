
suppressMessages({
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(ggplot2)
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
  seed_vec    <- 42:141
}

grid_x1 <- seq(0, 1, length.out = 200)

if(lab == "c1")  truth_vec <- rep(0, length(grid_x1))
if(lab == "c2")  truth_vec <- sin(pi * grid_x1)
if(lab == "c11") truth_vec <- 2*grid_x1


# ----------------------------------
#     Check job completion status 
# ----------------------------------

status <- expand_grid(
  N         = N_vec,
  nTrees    = nTrees_vec,
  seed      = seed_vec
  ) %>%
  mutate(
    lab                = lab,
    sdrf_runtime_file  = file.path(
      "derv",
      paste0(lab, "_SDRFruntime_N=", N,
             "_nTrees=", nTrees,
             "_seed=",   seed, ".RData")
    )
  ) %>%
  # for each row, load the file if it exists, else return NULL
  rowwise() %>%
  mutate(
    sdrf_runtime = list({
      if (file.exists(sdrf_runtime_file) && file.info(sdrf_runtime_file)$size > 0) {
        e <- new.env()
        load(sdrf_runtime_file, envir = e)
        e$runtime
      } else {
        NULL
      }
    })
  ) %>%
  ungroup() %>%
  # indicator: 1 if we got a non-NULL runtime, 0 otherwise
  mutate(
    finished = if_else(map_lgl(sdrf_runtime, ~ !is.null(.x)), 1L, 0L)
  ) %>%
  select(N, nTrees, seed, finished)

print(status, n = Inf)




# ----------------------
#     Table Summary
# ----------------------

tbl_out_dir <- "tables"

tbl_ptwise <- file.path(tbl_out_dir, paste0(lab, "_ptwise_1120.csv"))
tbl_overall <- file.path(tbl_out_dir, paste0(lab, "_overall_1120.csv"))


#  1) load everything into one long tibble ==================================
# nrow = (length(N_vec) * length(nTrees_vec) * length(seed_vec) * length(grid_x1)) 
# cols: # N, nTrees, seed, X1, drf_vec, sdrf_vec, truth_vec

all_results <- expand_grid(
    N = N_vec, nTrees = nTrees_vec, seed  = seed_vec) %>%
  mutate(
    lab = lab,
    # paths to your .RData files:
    drf_file  = file.path("./derv", paste0(
        lab, "_DRFpred_N=",  N, "_nTrees=", nTrees, "_seed=", seed, ".RData")),
    sdrf_file = file.path("./derv", paste0(
        lab, "_SDRFpred_N=", N, "_nTrees=", nTrees, "_seed=", seed, ".RData")),
    setting_file = file.path("./derv", paste0(
        lab, "_setting_N=", N, "_nTrees=", nTrees, "_seed=", seed, ".RData"))
  ) %>%
  # load each into a list-column of length-200 vectors
  rowwise() %>%
  mutate(
    drf_vec   = list({ load(drf_file);     drf_pred_mean[,1]  }),
    sdrf_vec  = list({ load(sdrf_file);    sdrf_pred_mean[,1] }),
    ns        = {load(setting_file);  setting$ns}
  ) %>%
  ungroup() %>%
  # to long form: one row per (N, nTrees, seed, grid point)
  unnest(cols = c(drf_vec, sdrf_vec)) %>%
  group_by(N, nTrees, seed) %>%
  mutate(X1 = grid_x1, truth_vec = truth_vec) %>%
  ungroup()


# 2) compute pointwise metrics averaged over seeds =========================
# nrow = (length(N_vec) * length(nTrees_vec) * length(grid_x1))
# cols: N, nTrees, alg, X1, mse, mae, mse_sd, bias (pointwise)

ptwise_res <- all_results %>%
  pivot_longer(
    cols      = c(drf_vec, sdrf_vec),
    names_to  = "alg",
    values_to = "pred_raw"
  ) %>%
  mutate(
    alg = recode(alg, drf_vec  = "drf", sdrf_vec = "sdrf")) %>%
  mutate(bias = pred_raw - truth_vec) %>%
  arrange(N, nTrees, alg, X1, seed) %>%
  group_by(N, nTrees, alg, X1) %>%
  summarize(
    ns            = mean(ns),
    pred          = mean(pred_raw),
    pred_sd       = sd(pred_raw),
    ptwise_mse    = mean(bias^2),
    ptwise_mse_sd = sd(bias^2),
    ptwise_mae    = mean(abs(bias)),
    ptwise_bias   = mean(bias),
    .groups       = "drop"
  )

print(ptwise_res, n = 30)
write.csv(ptwise_res, file = tbl_ptwise, row.names = FALSE)


# 3) compute overall metric (aggregate across X) ============================
# nrow = (length(N_vec) * length(nTrees_vec) * algorithm)

# ! for small number of seeds like 10, q1 and q3 are very noisy. 

overall_res <- ptwise_res %>%
  group_by(N, nTrees, alg) %>%
  summarize(
    # sample size
    ns = round((mean(ns)),0),
    # MSE
    avg_mse = mean(ptwise_mse),
    rmse = sqrt(mean(ptwise_mse)),
    max_mse = max(ptwise_mse),
    q1_mse = quantile(ptwise_mse, 0.25),
    q3_mse = quantile(ptwise_mse, 0.75),
    med_mse = median(ptwise_mse),
    # MAE
    avg_mae = mean(ptwise_mae),
    max_ae = max(ptwise_mae),
    # Bias
    avg_bias = mean(ptwise_bias),
    med_bias = max(ptwise_bias),
    .groups="drop"
  )

print(overall_res, width = Inf, n = Inf)
write.csv(overall_res, file = tbl_overall, row.names = FALSE)



# ----------------------
#     Plot Summary
# ----------------------

fig_out_dir <- "figures"

# Plot: X1 vs MSE (avg over seeds), color by nTrees, for a fixed N ––-----

truth_df <- tibble(
  X1    = sort(unique(ptwise_res$X1)),
  reference = rep(0, length(grid_x1))
)

ns_vec <- sort(unique(overall_res$ns))
seed_total <- length(seed_vec)

for(j in 1:length(N_vec)) {
  fixed_N <- N_vec[j]; ns <- ns_vec[j]
  p <- ggplot(
    filter(ptwise_res, N == fixed_N),
    aes(
      x     = X1,
      y     = ptwise_mse,
      color = factor(nTrees),
      shape = alg
    )) +
    geom_point(alpha = 0.7, size = 2) +
    geom_line(
      data        = truth_df,
      aes(x = X1, y = reference, linetype = "Truth"),
      linewidth   = 0.8,
      color       = "black",
      inherit.aes = FALSE
    ) +
    scale_shape_manual(
      name   = "Algorithm",
      values = c(drf = 16, sdrf = 17),  # filled circle / triangle
      labels = c(drf = "DRF", sdrf = "SDRF")
    ) +
    guides(linetype = guide_legend(title = NULL)) +
    labs(
      title = bquote(
        Pointwise~MSE~(avg~over~.(seed_total)~seeds) * "," ~ 
        N == .(fixed_N) * "," ~ 
        bar(n)[s] == .(ns)),
      x     = expression(X1),
      y     = "MSE",
      color = "nTrees"
    ) +
    guides(
      color    = guide_legend(order = 1, title = "nTrees"),
      shape    = guide_legend(order = 2, title = "Algorithm"),
      linetype = guide_legend(order = 3, title = NULL)
    ) +
    theme_minimal() +
    theme(
      legend.box    = "vertical",
      legend.position = "right"
    )

  fig_png <- file.path(fig_out_dir, sprintf(paste0(lab, "_ptwise_mse_N=%s_1120.png"), fixed_N))
  ggsave(fig_png, plot = p, width = 7, height = 4, dpi = 300, bg = "white")
}



# ------------------------
#     Computation Cost
# ------------------------

# Table Summary
all_comp <- expand_grid(
  N = N_vec, nTrees = nTrees_vec, seed = seed_vec) %>%
  mutate(
    lab = lab,
    sdrf_runtime_file = file.path(
      "derv",
      paste0(lab, "_SDRFruntime_N=", N,
             "_nTrees=", nTrees, "_seed=", seed, ".RData")
    )
  ) %>%
  rowwise() %>%
  mutate(
    sdrf_runtime = list({ load(sdrf_runtime_file); runtime })
  ) %>%
  ungroup() %>%
  mutate(
    ns       = map_dbl(sdrf_runtime, "ns"),
    cpu_time = map_dbl(sdrf_runtime, ~ unname(.x$alg_time[1]))
  ) %>%
  select(N, nTrees, seed, ns, cpu_time) %>%
  # --- aggregate across seeds ---
  group_by(N, nTrees) %>%
  summarize(
    mean_ns       = mean(ns),
    sd_ns         = sd(ns),
    mean_cpu_time = mean(cpu_time),
    sd_cpu_time   = sd(cpu_time),
    .groups = "drop"
  )

all_comp


# Plot Summary
p <- ggplot(all_comp, aes(
  x = nTrees, y = mean_cpu_time, 
  color = factor(round(mean_ns,0)))) +
  # lines + points
  geom_line(linewidth = 1) +
  geom_point(size = 2) +
  geom_errorbar(aes(
    ymin = mean_cpu_time - sd_cpu_time,
    ymax = mean_cpu_time + sd_cpu_time
  ), width = 0.1) +
  scale_y_log10(
    breaks = c(10, 100, 1000, 10000, 100000),  
    labels = scales::comma_format(accuracy = 1),
    minor_breaks = NULL
  ) +
  annotation_logticks(sides = "l") +
  labs(
    title = "Survey DRF CPU Time by Number of Trees",
    x     = "Number of Trees",
    y     = expression(Mean~CPU~Time~"(s,"~log[10]~"scale)"),
    color = expression(n[s])
  ) +
  theme_minimal() +
  theme(
    legend.position = "right",
    panel.grid.minor = element_blank()
  )

fig_png <- file.path(fig_out_dir, paste0(lab, "_comptime_1120.png"))
ggsave(fig_png, plot = p, width = 7, height = 4, dpi = 300, bg = "white") 
