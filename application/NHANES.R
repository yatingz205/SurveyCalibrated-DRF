

# -----------------------
#     Data Download
# -----------------------

# Direct link for 2011–2012 Demographics: file name = DEMO_G.XPT
url  <- "https://wwwn.cdc.gov/nchs/nhanes/2011-2012/DEMO_G.XPT"
dest <- "./DEMO_G_2011-12.xpt"      # choose any folder you like

download.file(url,
              destfile = dest,
              mode     = "wb",    # "wb" is harmless on macOS, vital on Windows
              quiet    = TRUE)    # silence progress bar

# Read it into R (haven handles SAS‐transport files)
file.info(dest)$size
saveRDS(demo, "~/Downloads/demo_2011_12.rds")
library(haven)

demo <- read_xpt("~/Desktop/DEMO_G.xpt")
colnames(demo)
nrow(demo)

# Blood Pressure
# https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2011/DataFiles/BPX_G.htm
# Body Measures
# https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2011/DataFiles/BMX_G.htm
# Glycohemoglobin
# https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2011/DataFiles/GHB_G.htm
# Plasma Fasting Glucose & Insulin
# https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2011/DataFiles/GLU_G.htm

# Save the data frame as an RDS file
demo <- read_xpt("~/Desktop/GLU_G.xpt")
saveRDS(demo, file = "~/Desktop/GLU_G.rds")
colnames(demo)


# -----------------------
#     Helper Functions
# -----------------------
source("../surveyDRF_fnc_0718.R")

# ROT with cluster count G
bandwidth_rot <- function(xj, cluster_id, C = 1.06) {
  G <- length(unique(cluster_id))
  sx <- min(stats::sd(xj, na.rm=TRUE),
            IQR(xj, na.rm=TRUE) / 1.34)
  if (!is.finite(sx) || sx == 0) sx <- 1
  C * sx * G^(-1/5)
}

# Kernel–ridge Mahalanobis distance Y
# D_i^2 = r_i^T * Θ(x_i) * r_i,  Θ(x) = ( S(x) + λ·τ(x) I )^{-1}
# S(x) = sum_j w_j(x) r_j r_j^T with Gaussian kernel weights
calculate_Mahalanobis_distance <- function(
  predictions,            # n x p matrix: \hat E[Y|X]
  Y,                      # n x p matrix: observed Y
  X,                      # data.frame or matrix of covariates
  N_psu = NULL,           # total number of Psu (for bandwidth)
  conditional_on = "AGE", # column name in X used for conditioning
  bandwidth = NULL,       # if NULL, Silverman's rule on x
  ridge = 1e-6,           # ridge multiplier λ (scaled by τ(x))
  k = NULL,               # optional: keep top-k neighbors per point (speed)
  max_ridge_grow = 1e6,   # safety cap for ridge growth
  verbose = FALSE
) {

  Y  <- as.matrix(Y)
  R  <- Y - as.matrix(predictions)
  n  <- nrow(R); p <- ncol(R)
  x  <- X[, conditional_on]

  if (!is.numeric(x)) stop("'conditional_on' variable must be numeric.")

  # Bandwidth (Silverman rule of thumb)
  if (is.null(bandwidth) || !is.finite(bandwidth) || bandwidth <= 0) {
    sx <- stats::sd(x); if (!is.finite(sx) || sx == 0) sx <- 1
    bw <- 1.06 * sx * N_psu^(-1/5)
  } else {
    bw <- bandwidth
  }

  # Pairwise Gaussian weights (column-normalized)
  U  <- (outer(x, x, "-")) / bw    # n x n
  W  <- exp(-0.5 * U * U)          # n x n

  # Keep top-k neighbors in each column (can use if n too large)
  if (!is.null(k) && k < n) {
    for (j in seq_len(n)) {
      idx <- order(W[, j], decreasing = TRUE)
      keep <- idx[seq_len(min(k, n))]
      W[-keep, j] <- 0
    }
  }
  col_sums <- colSums(W)
  col_sums[col_sums == 0] <- 1
  W <- sweep(W, 2, col_sums, "/")

  # Effective local n per column: n_eff = 1 / sum_j w_j^2
  neff <- 1 / colSums(W * W)

  # Pre-alloc
  D2   <- numeric(n)
  used_ridge <- rep(NA_real_, n)
  I_p  <- diag(p)

  # S(x_i) = t(R) %*% (w_i * R)
  # implemented as crossprod(sqrt(w_i) * R)
  for (i in seq_len(n)) {
    w  <- W[, i]
    Rw <- R * sqrt(w)   # n x p
    S  <- crossprod(Rw) # p x p

    tau <- mean(diag(S))         # scale for ridge
    lam <- ridge * if (is.finite(tau) && tau > 0) tau else 1
    lam0 <- lam

    # Cholesky-based inverse with automatic ridge inflation if needed
    # Θ = (S + lam I)^(-1)
    ok <- FALSE
    grow <- 1
    while (!ok) {
      Sr <- S + lam * I_p
      chol_obj <- try(chol(Sr), silent = TRUE)
      if (!inherits(chol_obj, "try-error")) {
        Theta <- chol2inv(chol_obj)
        ok <- TRUE
      } else {
        lam <- lam * 10
        grow <- grow * 10
        if (lam / max(lam0, .Machine$double.eps) > max_ridge_grow) {
          stop("Ridge grew too large while inverting local covariance. Consider increasing 'ridge' or bandwidth.")
        }
      }
    }
    used_ridge[i] <- lam

    ri <- R[i, ]
    D2[i] <- as.numeric(t(ri) %*% Theta %*% ri)
  }

  list(
    squared_distance = D2,
    effective_n      = neff,
    bandwidth        = bw,
    ridge_used       = used_ridge,
    conditional_on   = conditional_on
  )
}

.wquantile <- function(x, w = NULL, probs = c(0.5)) {
  x <- as.numeric(x); ok <- is.finite(x)
  if (!any(ok)) return(rep(NA_real_, length(probs)))
  x <- x[ok]
  if (is.null(w)) {
    return(as.numeric(stats::quantile(x, probs = probs, type = 7, na.rm = TRUE)))
  }
  w <- as.numeric(w)[ok]
  w[!is.finite(w) | w < 0] <- 0
  if (sum(w) == 0) return(rep(NA_real_, length(probs)))
  ord <- order(x); x <- x[ord]; w <- w[ord]
  cw <- cumsum(w) / sum(w)
  # left-continuous inverse cdf via linear interpolation
  approx(c(0, cw), c(x[1], x), xout = probs, ties = "ordered", rule = 2)$y
}

find_regions <- function(
  pred_dist, alpha_grid, quant_to_plot, weights = NULL) {

  if(is.null(weights)) {
    alg_quant <- quantile(pred_dist, probs = alpha_grid, na.rm = TRUE)
  } else {
    alg_quant <- .wquantile(pred_dist, w = weights, probs = alpha_grid)
  }

  thresholds <- sapply(quant_to_plot, function(q) {
    alg_quant[which.min(abs(alpha_grid - q))]
  })

  ind_mat <- sapply(thresholds, function(th) {
    as.integer(pred_dist <= th)
  })
  colnames(ind_mat) <- paste0("q", quant_to_plot)

  return(ind_mat)
}

strip_whitespace <- function(x) {
  gsub("\\s+", "", x)
}

plot_region <- function(
  dat, ind_mat, 
  alpha_level = 0.4, alg = "sdrf", file_stamp = ""
) {

  library(dplyr)
  library(tidyr)
  library(ggplot2)

  drf_plot <- data.frame(
    HbA1c    = dat$HbA1c,
    FPG      = dat$FPG,
    FPGlg10  = dat$FPGlg10,
    Gender   = ifelse(dat$SEX == 1, "Male", "Female"),
    Age      = dat$AGE,
    Weight   = dat$WGT,
    BMI      = dat$BMI,
    strata   = dat$strat,
    Q10      = ind_mat[, "q0.1"],
    Q25      = ind_mat[, "q0.25"],
    Q50      = ind_mat[, "q0.5"],
    Q75      = ind_mat[, "q0.75"],
    Q90      = ind_mat[, "q0.9"]
  )

  # Get axis limits
  y1rng <- c(min(drf_plot$HbA1c), 10)
  y2rng <- c(1.78, log10(200))

  # Filter to within range points
  drf_plot_filtered <- drf_plot %>%
    dplyr::filter(
      HbA1c   >= y1rng[1] & HbA1c   <= y1rng[2] &
      FPGlg10 >= y2rng[1] & FPGlg10 <= y2rng[2]
    )

  # Compute total N once
  total_n <- nrow(drf_plot_filtered)

  # Reshape indicator matrix to long format
  df_long <- drf_plot_filtered %>%
    select(HbA1c, FPGlg10, Gender, Age, Weight, BMI, strata,
          starts_with("Q")) %>%
    pivot_longer(
      cols = starts_with("Q"),
      names_to  = "Quantile",
      values_to = "Indicator"
    ) %>%
    mutate(
      Quantile  = factor(Quantile, levels = c("Q10", "Q25", "Q50", "Q75", "Q90")),
      Indicator = factor(Indicator, levels = c(0, 1))
    ) %>% 
    arrange(Quantile, Indicator)

  # Make Plot # #aebfcd #9fb2c2 
  p <- ggplot(df_long, aes(x = HbA1c, y = FPGlg10, color = Indicator)) +
    geom_point(alpha = alpha_level, size = 1.8, shape = 16) +
    facet_wrap(~ Quantile, nrow = 1) +
    scale_color_manual(
      values = c("0" = "#8395a3", "1" = "#035503"),
      labels = c("Outside", "Within"),
      name   = NULL
    ) +
    geom_vline(xintercept = 6.5,
               colour      = "darkred",
               linetype    = "dashed",
               linewidth   = 1) +
    geom_hline(yintercept = log10(125),
               colour      = "darkred",
               linetype    = "dashed",
               linewidth   = 1) +
    scale_x_continuous(limits = y1rng, expand = expansion(mult = 0.05)) +
    scale_y_continuous(limits = y2rng, expand = expansion(mult = 0.05)) +
    labs(
      title = paste0("HbA1c vs log10(FPG) Across Quantile Thresholds, ", 
        file_stamp, ", n = ", total_n),
      x     = "HbA1c (%)",
      y     = "log10 FPG (mg/dL)"
    ) +
    theme_bw() +
    theme(
      legend.position       = "bottom",
      legend.box.margin     = margin(t = -5),
      panel.grid.minor      = element_blank(),
      strip.text            = element_blank(),
      plot.title            = element_text(size = 14, hjust = 0.5),
      axis.title            = element_text(size = 14),
      axis.text             = element_text(size = 14),
      legend.text           = element_text(size = 14)
    ) +
    # 5. Add facet labels manually inside each panel
    geom_text(
      data = data.frame(
        Quantile = factor(c("Q10", "Q25", "Q50", "Q75", "Q90"),
                          levels = c("Q10", "Q25", "Q50", "Q75", "Q90")),
        HbA1c    = rep(y1rng[1] + 0.02 * diff(y1rng), 5),
        FPGlg10  = rep(y2rng[2] - 0.05 * diff(y2rng), 5),
        label    = c("Q10", "Q25", "Q50", "Q75", "Q90")
      ),
      mapping = aes(x = HbA1c, y = FPGlg10, label = label),
      inherit.aes = FALSE,
      hjust = 0, vjust = 1,
      size = 5.5, fontface = "bold"
    ) +
    # 6. Make legend symbol larger
    guides(color = guide_legend(override.aes = list(size = 4)))

  ggsave(
    filename = paste0("./figures/",alg,"_quantile_regions_", 
      strip_whitespace(file_stamp),"_",format(Sys.Date(), "%m%d"), ".png"),
    plot     = p,
    width    = 12,       # in inches
    height   = 3.5,      # in inches
    dpi      = 300,      # high resolution
    units    = "in"
  )
}


# -----------------------
#     Data Preparation
# -----------------------

suppressMessages({
  library(dplyr)
  library(tidyr)
  library(survey)
  library(ggplot2)
  library(drf)
})

demo <- readRDS("./data_NHANES/DEMO_G.rds")
bmx  <- readRDS("./data_NHANES/BMX_G.rds")
ghb  <- readRDS("./data_NHANES/GHB_G.rds")
glu  <- readRDS("./data_NHANES/GLU_G.rds")

colnames(glu)
colnames(ghb)

nrow(bmx)
colnames(bmx)

# Y1 = LBXGH (HbA1c (%), in ghb), 
# Y2 = LBXGLU (FPG (mg/dL), in glu, has specific weight) ~ AGE, SEX, WEIGHT

length(unique(ghb$SEQN))

length(unique(demo$SEQN))
table(demo$RIDSTATR)
table(demo$SDDSRVYR)

table(demo$SDMVSTRA)
table(demo$SDMVPSU)
table(demo$SDMVPSU, demo$SDMVSTRA)

# Merge datasets on SEQN
dat <- demo %>% mutate(
    in_glu = SEQN %in% glu$SEQN,
    in_ghb = SEQN %in% ghb$SEQN) %>% 
  left_join(bmx, by = "SEQN") %>%
  left_join(ghb, by = "SEQN") %>%
  left_join(glu, by = "SEQN") 

nrow(demo) # 9756
nrow(glu)  # 3239
nrow(ghb)  # 6549

tbl <- table(dat$in_glu, dat$in_ghb)
sum(tbl) == nrow(demo)

bmx$BMXWT
sum(is.na(bmx$BMXWT))  # 95
sum(is.na(bmx$BMXBMI)) # 736

# RIAGENDR = Gender
# BMXBMI = BMI; BMXWT = weight in kg
# RIDAGEYR = age in years at screening

## approximate PSU weight
weights_stg1 <- dat %>%
  group_by(SDMVSTRA, SDMVPSU) %>%
  summarise(first_stage_weight = mean(WTMEC2YR), .groups = "drop")

# Join back to dataset
dat <- dat %>%
  left_join(weights_stg1, by = c("SDMVSTRA", "SDMVPSU"))

# will focus on the SEQN-s in GLU, using wight WTSAF2YR
dat1 <- dat %>% filter(in_glu) %>%
  select(SEQN, SDMVSTRA, SDMVPSU, WTSAF2YR, first_stage_weight, 
         LBXGH, LBXGLU, RIDAGEYR, RIAGENDR, BMXWT, BMXBMI) %>%
  mutate(FPGlg10 = log10(LBXGLU)) %>%
  rename(
    subjid = SEQN,
    strat = SDMVSTRA,
    psu = SDMVPSU,
    weights = WTSAF2YR,
    weights_stg1 = first_stage_weight,
    BMI = BMXBMI,
    WGT = BMXWT,
    SEX = RIAGENDR,
    AGE = RIDAGEYR,
    BMI = BMXBMI,
    FPG = LBXGLU, 
    FPGlg10 = FPGlg10,
    HbA1c = LBXGH) %>% 
  filter(weights > 0) %>% 
  na.omit()

# 3239 subject to start with (all in FPG dataset)
# 2842 after removing weights == 0
# 2799 after further removing NAs (leaving a complete case dataset)
nrow(dat1) 
colnames(dat1)

# Save the cleaned data frame as an RDS file
saveRDS(dat1, file = "./data_NHANES/sdrf_app.rds")


# -----------------------
#     Table 1 Summary
# -----------------------
readRDS("./data_NHANES/sdrf_app.rds") -> dat1

sum(dat1$weights)

library(survey)
options(survey.lonely.psu = "adjust")
dat2 <- dat1 %>%
  mutate(
    SEX = factor(SEX, levels = c(1, 2), labels = c("Male","Female"))
  )
nhanes_des <- svydesign(
  id      = ~psu,
  strata  = ~strat,
  weights = ~weights,
  data    = dat2,
  nest    = TRUE
)
num_vars <- c("AGE","WGT","BMI","FPG","FPGlg10","HbA1c")
cat_vars <- c("SEX")  # add other categorical variables if present

library(srvyr)
install.packages("srvyr")
nhanes_srv <- as_survey(nhanes_des)

tbl <- nhanes_srv %>%
  summarize(
    med_BMI = survey_median(BMI),
    Q1_BMI  = survey_quantile(BMI, quantile = 0.25),
    Q3_BMI  = survey_quantile(BMI, quantile = 0.75),
    med_AGE = survey_median(AGE),
    Q1_AGE  = survey_quantile(AGE, quantile = 0.25),
    Q3_AGE  = survey_quantile(AGE, quantile = 0.75),
    med_FPGlg10 = survey_median(FPGlg10),
    Q1_FPGlg10  = survey_quantile(FPGlg10, quantile = 0.25),
    Q3_FPGlg10  = survey_quantile(FPGlg10, quantile = 0.75),
    med_HbA1c = survey_median(HbA1c),
    Q1_HbA1c  = survey_quantile(HbA1c, quantile = 0.25),
    Q3_HbA1c  = survey_quantile(HbA1c, quantile = 0.75),
    pct_male = survey_mean(SEX == "Male") * 100
  )
print(tbl, n = Inf, width = Inf)



# Summary of design --------------------------
summary(dat1$weights)
max(dat1$weights / min(dat1$weights)) # 50
hist(dat1$weights)
# not all weights == 0 cases having missing FPG
table(is.na(dat1$FPG), c(dat1$weights == 0))
# same num of strat and psu per strat after removing 0 weights and NAs
table(dat1$psu, dat1$strat)

# Inspect Missingness ------------------------
# get missing frequency summary by variable
sapply(dat1, function(x) sum(is.na(x)))
# missing percentage 
sapply(dat1, function(x) sum(is.na(x)) / nrow(dat1) * 100)
# missing pattern
VIM::aggr(dat1, numbers = TRUE)

svy <- svydesign(
  ids = ~psu, strata = ~strat, weights = ~weights, 
  data = dat1, nest=TRUE, lonely.psu = "certainty")

# a survey glm on the marginals
svglm_fit_y1 <- svyglm(
  FPG ~ AGE * SEX * WGT, design = svy, 
  family = gaussian(link = "identity"))
summary(svglm_fit_y1)
svglm_fit_y2 <- svyglm(
  HbA1c ~ AGE * SEX * WGT, design = svy, 
  family = gaussian(link = "identity"))
summary(svglm_fit_y2)



# Descriptive Figures =========================

df_plot <- data.frame(
  HbA1c    = dat1$HbA1c,
  FPG      = dat1$FPG,
  FPGlg10  = dat1$FPGlg10,
  Gender   = ifelse(dat1$SEX == 1, "Male", "Female"),
  Age      = dat1$AGE,
  Weight   = dat1$WGT,
  BMI      = dat1$BMI,
  strata   = dat1$strat
)

# marginal Y1, Y2 ----------
ggplot(df_plot, aes(x = HbA1c, colour = Gender, fill = Gender)) +
  geom_density(alpha = 0.3, size = 1) +
  labs(
    title = "Density of HbA1c by Gender",
    x     = "HbA1c (%)",
    y     = "Density"
  ) +
  theme_bw()

ggplot(df_plot, aes(x = FPGlg10, colour = Gender, fill = Gender)) +
  geom_density(alpha = 0.3, size = 1) +
  labs(
    title = "Density of FPG by Gender",
    x     = "log10 FPG (mg/dL)",
    y     = "Density"
  ) +
  theme_bw()

ggplot(df_plot, aes(x = Age, y = HbA1c, colour = Gender)) +
  geom_point(alpha = 0.7, size = 2) +
  geom_smooth(method = "loess", se = FALSE, linewidth = 1) +
  labs(
    title = "Scatter of HbA1c vs Age by Gender",
    x     = "Age (years)",
    y     = "HbA1c (%)",
    colour = "Gender"
  ) +
  theme_bw() +
  theme(
    legend.position = "right",
    panel.grid.minor = element_blank()
  )

ggplot(df_plot, aes(x = Age, y = FPGlg10, colour = Gender)) +
  geom_point(alpha = 0.7, size = 2) +
  geom_smooth(method = "loess", se = FALSE, linewidth = 1) +
  labs(
    title  = "Scatter of FPG vs Age by Gender",
    x      = "Age (years)",
    y      = "log10 FPG (mg/dL)",
    colour = "Gender"
  ) +
  theme_bw() +
  theme(
    legend.position  = "right",
    panel.grid.minor = element_blank()
  )

ggplot(df_plot, aes(x = Weight, y = HbA1c, colour = Gender)) +
  geom_point(alpha = 0.7, size = 2) +
  geom_smooth(method = "loess", se = FALSE, linewidth = 1) +
  labs(
    title = "Scatter of HbA1c vs Weight by Gender",
    x     = "Weight (kg)",
    y     = "HbA1c (%)",
    colour = "Gender"
  ) +
  theme_bw() +
  theme(
    legend.position = "right",
    panel.grid.minor = element_blank()
  )

ggplot(df_plot, aes(x = Weight, y = FPGlg10, colour = Gender)) +
  geom_point(alpha = 0.7, size = 2) +
  geom_smooth(method = "loess", se = FALSE, linewidth = 1) +
  labs(
    title  = "Scatter of FPG vs Weight by Gender",
    x      = "Weight (kg)",
    y      = "log10 FPG (mg/dL)",
    colour = "Gender"
  ) +
  theme_bw() +
  theme(
    legend.position  = "right",
    panel.grid.minor = element_blank()
  )

ggplot(df_plot, aes(x = BMI, y = HbA1c, colour = Gender)) +
  geom_point(alpha = 0.7, size = 2) +
  geom_smooth(method = "loess", se = FALSE, linewidth = 1) +
  labs(
    title = "Scatter of HbA1c vs Weight by Gender",
    x     = "Weight (kg)",
    y     = "HbA1c (%)",
    colour = "Gender"
  ) +
  theme_bw() +
  theme(
    legend.position = "right",
    panel.grid.minor = element_blank()
  )

ggplot(df_plot, aes(x = BMI, y = FPGlg10, colour = Gender)) +
  geom_point(alpha = 0.7, size = 2) +
  geom_smooth(method = "loess", se = FALSE, linewidth = 1) +
  labs(
    title  = "Scatter of FPG vs Weight by Gender",
    x      = "Weight (kg)",
    y      = "log10 FPG (mg/dL)",
    colour = "Gender"
  ) +
  theme_bw() +
  theme(
    legend.position  = "right",
    panel.grid.minor = element_blank()
  )

ggplot(df_plot, aes(x = Weight, y = Age, colour = Gender)) +
  geom_point(alpha = 0.7, size = 2) +
  labs(
    title  = "Scatter of Weight vs Age by Gender",
    x      = "Weight (kg)",
    y      = "Age (years)",
    colour = "Gender"
  ) +
  theme_bw() +
  theme(
    legend.position  = "right",
    panel.grid.minor = element_blank()
  )

library(corrplot)
corrplot(
  cor(df_plot[, c("HbA1c", "FPGlg10", "Age", "Weight")], 
    use = "pairwise.complete.obs", method = "spearman"),
  method = "number", type = "upper",
  title = "Spearman Correlation",
  tl.col = "black", tl.srt = 30)

# 2. Estimate the 4×4 covariance matrix via Taylor linearization
#    na.rm=TRUE makes it pairwise‑complete on each pair
cov_mat <- svyvar(
  ~ HbA1c + FPGlg10 + AGE + BMI + WGT, design = svy, na.rm  = TRUE)

# svyvar returns a matrix of covariances
cov_mat <- as.matrix(cov_mat)

# 3. Turn that into a correlation matrix
sds    <- sqrt(diag(cov_mat))
cor_mat <- cov_mat / (sds %o% sds)

# 4. Plot with corrplot
corrplot(
  cor_mat,
  method = "number",
  type   = "upper",
  title  = "Survey weighted Pearson Correlations",
  tl.col = "black",
  tl.srt = 25
)

# Joint (Y1, Y2) -----------
y1rng <- range(df_plot$HbA1c, na.rm = TRUE)
y2rng <- range(df_plot$FPGlg10, na.rm = TRUE)
ggplot(df_plot, aes(x = HbA1c, y = FPGlg10)) +
  geom_point(alpha = 0.5, color = "steelblue", size = 2, stroke = 0) +
  #stat_ellipse(level = 0.50, color = "darkred", linewidth = 1.2) +
  #stat_ellipse(level = 0.90, color = "darkred", linetype = 2, linewidth = 1.2) +
  scale_x_continuous(limits = y1rng, expand = expansion(mult = 0.05)) +
  scale_y_continuous(limits = y2rng, expand = expansion(mult = 0.05)) +
  facet_wrap(~ Gender, nrow = 1, labeller = label_both) +
  labs(
    title = "Scatter of HbA1c vs FPG by Gender",
    x = "HbA1c (%)",
    y = "FPG log10 (mg/dL)"
  ) +
  theme_bw()



# -----------------------
#        Modeling
# -----------------------

# Model Fitting =========================

# data preparation
X_s = dat1[,c("AGE", "SEX", "BMI")]
Y_s = as.matrix(dat1[,c("FPGlg10", "HbA1c")])


# set up grid for quantiles
alpha_grid <- seq(0, 1, length.out = 100)
quant_to_plot <- c(0.1, 0.25, 0.5, 0.75, 0.9)

# DRF --------------------------

library(drf)

drf_fit <- drf(
  X                 = X_s,
  Y                 = Y_s,
  num.trees         = 500,
  min.node.size     = ceiling(pmax(20, sqrt(nrow(X_s)))),  
  mtry              = 2,
  compute.oob.predictions = FALSE
)

drf_predictions <- predict(drf_fit, newdata = X_s, functional = "mean")$mean


# SDRF -------------------------- 

# Method 1
colnames(dat1)
samp_wt_ratio <- max(dat1$weights) / min(dat1$weights)
cat("Sample weight max ratio:", samp_wt_ratio, "\n")

# 50, 100, 200, 500
for(num_trees in c(500)) {
  seed <- 1112
  sdrf_fit <- sdrf(
    ntree             = num_trees,
    data              = as.data.frame(X_s),
    target            = as.matrix(Y_s),
    weights           = dat1$weights,    
    features          = colnames(X_s),      
    gamma             = "median_heuristic",
    max_depth         = 7,
    min_node_size     = ceiling(pmax(20, sqrt(nrow(X_s)))),  
    weights_ratio_max = 5.5*samp_wt_ratio,
    imbalance_penalty = 0,
    sampling          = "StratifiedCluster", 
    bs_method         = "Wang", 
    M                 = 1,
    mtry              = 2,
    seed              = seed,
    verbose_level     = 0,
    ids               = dat1$psu,
    strata            = dat1$strat,
    weights_stg1      = dat1$weights_stg1
  )
  save(sdrf_fit, 
    file = paste0("./derv/sdrf_fit_nTree=",num_trees,".RData"))

  sdrf_predictions <- predict_forest(
    sdrf_fit, 
    newdata = as.data.frame(X_s), 
    training_data = as.data.frame(X_s),
    target = as.matrix(Y_s),
    functional = "mean", 
    verbose_level = 0)
}


# -------------------------
#        Plot Results
# -------------------------

load(file = "./derv/sdrf_fit_nTree=500.RData")
sdrf_predictions <- predict_forest(
  sdrf_fit, 
  newdata = as.data.frame(X_s), 
  training_data = as.data.frame(X_s),
  target = as.matrix(Y_s),
  functional = "mean", 
  verbose_level = 0)
sdrf_predictions_mean <- sdrf_predictions$prediction

save(sdrf_predictions_mean, 
  file = "./derv/sdrf_pred_mean_nTree=500.RData")


# plot ------------
load(file = "./derv/sdrf_pred_dist_nTree=500.RData")

# by gender
idx_sub = c(dat1$SEX == 1)
idx_sub = c(dat1$SEX == 2)

sdrf_pred_dist <- calculate_Mahalanobis_distance(
  predictions = sdrf_predictions_mean[idx_sub, , drop = FALSE], 
  Y = Y_s[idx_sub, , drop = FALSE],
  X = as.data.frame(X_s[idx_sub, , drop = FALSE]),
  N_psu = 31,
  conditional_on = "SEX")

sdrf_ind_mat = find_regions(
  pred_dist = sdrf_pred_dist$squared_distance,
  alpha_grid = alpha_grid,
  quant_to_plot = quant_to_plot,
  weights = dat1$weights[idx_sub]
)

plot_region(dat = dat1[idx_sub,], ind_mat = sdrf_ind_mat, 
  file_stamp = "SEX = Male")
plot_region(dat = dat1[idx_sub,], ind_mat = sdrf_ind_mat, 
  file_stamp = "SEX = Female")


# by age group
idx_sub = c(dat1$AGE <= 30)
idx_sub = c(dat1$AGE  > 30  & dat1$AGE <= 50)
idx_sub = c(dat1$AGE  > 50  & dat1$AGE <= 70)
idx_sub = c(dat1$AGE  > 70)

sdrf_pred_dist <- calculate_Mahalanobis_distance(
  predictions = sdrf_predictions_mean[idx_sub, , drop = FALSE], 
  Y = Y_s[idx_sub, , drop = FALSE],
  X = as.data.frame(X_s[idx_sub, , drop = FALSE]),
  N_psu = 31,
  conditional_on = "AGE")

sdrf_ind_mat = find_regions(
  pred_dist = sdrf_pred_dist$squared_distance,
  alpha_grid = alpha_grid,
  quant_to_plot = quant_to_plot,
  weights = dat1$weights[idx_sub]
)

plot_region(dat = dat1[idx_sub,], ind_mat = sdrf_ind_mat,
  file_stamp = "AGE <= 30")
plot_region(dat = dat1[idx_sub,], ind_mat = sdrf_ind_mat,
  file_stamp = "30 < AGE <= 50")
plot_region(dat = dat1[idx_sub,], ind_mat = sdrf_ind_mat,
  file_stamp = "50 < AGE <= 70")
plot_region(dat = dat1[idx_sub,], ind_mat = sdrf_ind_mat,
  file_stamp = "AGE > 70")


# by BMI group
idx_sub = c(dat1$BMI <= 20)
idx_sub = c(dat1$BMI  > 20  & dat1$BMI <= 30)
idx_sub = c(dat1$BMI  > 30  & dat1$BMI <= 40)
idx_sub = c(dat1$BMI  > 40)

sdrf_pred_dist <- calculate_Mahalanobis_distance(
  predictions = sdrf_predictions_mean[idx_sub, , drop = FALSE], 
  Y = Y_s[idx_sub, , drop = FALSE],
  X = as.data.frame(X_s[idx_sub, , drop = FALSE]),
  N_psu = 31,
  conditional_on = "BMI")

sdrf_ind_mat = find_regions(
  pred_dist = sdrf_pred_dist$squared_distance,
  alpha_grid = alpha_grid,
  quant_to_plot = quant_to_plot,
  weights = dat1$weights[idx_sub]
)

plot_region(dat = dat1[idx_sub,], ind_mat = sdrf_ind_mat,
  file_stamp = "BMI <= 20")
plot_region(dat = dat1[idx_sub,], ind_mat = sdrf_ind_mat,
  file_stamp = "20 < BMI <= 30")
plot_region(dat = dat1[idx_sub,], ind_mat = sdrf_ind_mat,
  file_stamp = "30 < BMI <= 40")
plot_region(dat = dat1[idx_sub,], ind_mat = sdrf_ind_mat,
  file_stamp = "BMI > 40")