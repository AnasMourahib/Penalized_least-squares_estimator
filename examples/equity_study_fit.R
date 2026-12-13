# ==============================================================================
# PLS fit (mixture HR, no graph) for the equity study: choice of k_pair,
# fit on the training residuals, and bootstrap refits.
# Run from the root of the Penalized_least-squares_estimator repository.
#
# Modes (first command-line argument):
#   Rscript examples/equity_study_fit.R kpair <s>                 fit for the s-th candidate k_pair/n (with CV)
#   Rscript examples/equity_study_fit.R select                    collect the kpair results, choose k_pair/n
#   Rscript examples/equity_study_fit.R boot <b_start> <b_end> cv     bootstrap refits, CV in every sample
#   Rscript examples/equity_study_fit.R boot <b_start> <b_end> fixed  bootstrap refits with lambda and the
#                                                          number of columns fixed from the original fit
# ==============================================================================

library(tailDepFun)  # stdfEmp, selectGrid
library(mvtnorm)     # used by the C code for the d-dimensional HR stdf
library(zoo)

source("R/helper_functions.R")
source("R/estimation.R")
dll_path <- file.path("src", paste0("main", .Platform$dynlib.ext))
dyn.load(dll_path)


##### 0. Configuration ----------------------------------------------------------
DATA_DIR    <- "/home/users/a/m/amourahi/main_graph/Equity_study"
RESULTS_DIR <- file.path(DATA_DIR, "Results", "PLS")
KPAIR_DIR   <- file.path(RESULTS_DIR, "kpair")
BOOT_DIR    <- file.path(RESULTS_DIR, "bootstrap")
for (dir in c(RESULTS_DIR, KPAIR_DIR, BOOT_DIR)) dir.create(dir, recursive = TRUE, showWarnings = FALSE)

KN_VALUES    <- seq(0.02, 0.20, by = 0.02)   # candidate k_pair/n (one job per value)
P_PEN        <- 0.4                          # penalty exponent
NUM_CLASS    <- 5                            # cross-validation folds (one worker each)
MAX_NUM_COL  <- 20                           # largest number of columns tried
N_LAMBDA     <- 10                           # number of penalty values in the CV
GAMMA_PARAM  <- "cholesky"                   # variogram parametrized through a Cholesky factor (always valid)
N_PER_PAIR   <- 3                            # fitting grid: points per pair (105 pairs x 3 = 315 points)
N_EVAL       <- 200                          # evaluation points for the choice of k_pair
SEED         <- 7                            # bootstrap sample b uses seed SEED + b


##### 1. Data -------------------------------------------------------------------
indices <- c("SP500", "Technology", "Energy", "Financials", "Health", "Staples",
             "Treasury", "MSFT", "XOM", "HAL", "KRE", "JNJ", "BIIB", "Gold", "NEM")

garch_2021 <- readRDS(file.path(DATA_DIR, "garch_2021.rds"))              # GARCH fitted on 2006-2021

data <- as.matrix(zoo::coredata(garch_2021$Z[, indices]))                 # training residuals
colnames(data) <- indices
d <- ncol(data); N <- nrow(data)


##### 2. Grids (fixed, the same for all fits) -----------------------------------
# Fitting grid: N_PER_PAIR points of the bivariate grid for each of the d(d-1)/2 pairs
set.seed(11)
full_grid <- selectGrid(cst = c(0, 0.25, 0.5, 0.75, 1), d = d, nonzero = 2)
pair_id <- apply(full_grid, 1, function(x) paste(which(x > 0), collapse = "-"))
Grid_points <- full_grid[unlist(lapply(split(seq_len(nrow(full_grid)), pair_id), sample, size = N_PER_PAIR)), ]

# Evaluation grid for the choice of k_pair: points in (0,1)^d, all coordinates non-zero
set.seed(13)
Grid_evaluation <- matrix(runif(N_EVAL * d), nrow = N_EVAL, ncol = d)


##### 3. Functions ----------------------------------------------------------------
# d-dimensional stdf of the mixture HR model (C code)
stdf_mix_HR <- function(x, A, Gamma) {
  .C("test_stdf_mix_HR_d", as.double(x), as.integer(length(x)), as.integer(ncol(A)),
     as.double(t(A)), as.double(t(Gamma)[lower.tri(Gamma)]), result = double(1))$result
}

# PLS fit with cross-validation over the penalty and the number of columns
fit_with_cv <- function(X, k, seed) {
  lambda_grid <- (1 / sqrt(k)) * 10^seq(-6, -2, length.out = N_LAMBDA)
  cl <- make_pls_cluster(NUM_CLASS, dll_path)
  on.exit(parallel::stopCluster(cl), add = TRUE)
  main_oversteps_path_fold(lambda_grid = lambda_grid, grid = Grid_points, type = "SSR_row_HR",
                           k = k, p = P_PEN, num_class = NUM_CLASS, cl = cl, X = X,
                           max_num_col = MAX_NUM_COL, task = NULL, seed = seed,
                           maxit_cv = 250, maxit_final = 1000,
                           cv_tolerance = 0.001, use_cv_tolerance = TRUE, refined_grid = 0,
                           type_CV = "cross_validation_path_fold2",
                           gamma_param = GAMMA_PARAM, verbose = TRUE)
}

# PLS fit with the penalty (already scaled) and the number of columns fixed
fit_fixed <- function(X, k, lambda, num_col, seed) {
  R <- apply(X, 2, rank)
  w_total <- vapply(seq_len(nrow(Grid_points)), function(m) stdfEmp(R, k, Grid_points[m, ]), numeric(1))
  start <- as.double(t(starting_point(X, num_col)))
  param_estim_path_fold2(d = d, r = num_col, grid = Grid_points, lambda = lambda, num_col = num_col,
                         start = start, start_dep = NULL, type = "SSR_row_HR", p = P_PEN, w = w_total,
                         task = NULL, seed = seed, maxit = 1000, gamma_param = GAMMA_PARAM)
}

named_parameters <- function(A, Gamma) {
  rownames(A) <- indices; dimnames(Gamma) <- list(indices, indices)
  list(A = A, Gamma = Gamma, extreme_directions = lapply(extract_signatures(A), function(J) indices[J]))
}


##### 4. Run ----------------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
mode <- if (length(args) >= 1) args[1] else "kpair"

if (mode == "kpair") {
  s  <- if (length(args) >= 2) as.integer(args[2]) else 1L
  kn <- KN_VALUES[s]; k <- round(kn * N)
  cat("k_pair/n =", kn, "| k =", k, "| fitting points =", nrow(Grid_points), "\n")
  t0 <- Sys.time()
  fit <- fit_with_cv(data, k, SEED)
  par <- named_parameters(fit$Estimation$pls_matrix, fit$Estimation$pls_dep)
  R <- apply(data, 2, rank)
  empirical_stdf <- vapply(seq_len(N_EVAL), function(m) stdfEmp(R, k, Grid_evaluation[m, ]), numeric(1))
  fitted_stdf    <- vapply(seq_len(N_EVAL), function(m) stdf_mix_HR(Grid_evaluation[m, ], par$A, par$Gamma), numeric(1))
  loss <- sum((empirical_stdf - fitted_stdf)^2)
  run_time <- difftime(Sys.time(), t0, units = "hours")
  cat("STDF loss =", loss, "| number of columns =", fit$num_col, "| time =", format(run_time), "\n")
  saveRDS(c(list(kn = kn, k = k, loss = loss, empirical_stdf = empirical_stdf, fitted_stdf = fitted_stdf,
                 num_col = fit$num_col, lambda_optim = fit$lambda_optim, run_time = run_time, fit = fit), par),
          file.path(KPAIR_DIR, sprintf("kpair_%02d.rds", s)))
}

if (mode == "select") {
  files <- list.files(KPAIR_DIR, pattern = "^kpair_.*\\.rds$", full.names = TRUE)
  results <- lapply(files, readRDS)
  summary <- data.frame(kn = sapply(results, `[[`, "kn"), k = sapply(results, `[[`, "k"),
                        loss = sapply(results, `[[`, "loss"), num_col = sapply(results, `[[`, "num_col"),
                        lambda = sapply(results, `[[`, "lambda_optim"),
                        hours = sapply(results, function(x) as.numeric(x$run_time)))
  summary <- summary[order(summary$kn), ]
  print(summary)
  best <- results[[which.min(sapply(results, `[[`, "loss"))]]
  cat("Selected k_pair/n:", best$kn, "| number of columns:", best$num_col, "| lambda:", best$lambda_optim, "\n")
  saveRDS(list(summary = summary, kn_optim = best$kn, k_optim = best$k, best_result = best),
          file.path(RESULTS_DIR, "choice_kpair_stdf.rds"))
}

if (mode == "boot") {
  b_start <- as.integer(args[2]); b_end <- as.integer(args[3])
  boot_mode <- if (length(args) >= 4) args[4] else "cv"
  stopifnot(boot_mode %in% c("cv", "fixed"))
  choice <- readRDS(file.path(RESULTS_DIR, "choice_kpair_stdf.rds"))
  kn <- choice$kn_optim; k <- round(kn * N)
  for (b in b_start:b_end) {
    set.seed(SEED + b)
    boot <- data[sample.int(N, N, replace = TRUE), , drop = FALSE]
    t0 <- Sys.time()
    if (boot_mode == "cv") {
      fit <- fit_with_cv(boot, k, SEED + b)
      A <- fit$Estimation$pls_matrix; Gamma <- fit$Estimation$pls_dep; num_col <- fit$num_col; lambda <- fit$lambda_optim
    } else {
      num_col <- choice$best_result$num_col; lambda <- choice$best_result$lambda_optim
      fit <- fit_fixed(boot, k, lambda, num_col, SEED + b)
      A <- fit$pls_matrix; Gamma <- fit$pls_dep
    }
    run_time <- difftime(Sys.time(), t0, units = "hours")
    cat("Bootstrap", b, "(", boot_mode, ") | number of columns =", num_col, "| time =", format(run_time), "\n")
    saveRDS(c(list(b = b, boot_mode = boot_mode, kn = kn, k = k, num_col = num_col, lambda = lambda,
                   run_time = run_time, fit = fit), named_parameters(A, Gamma)),
            file.path(BOOT_DIR, sprintf("boot_%03d_%s.rds", b, boot_mode)))
  }
}
