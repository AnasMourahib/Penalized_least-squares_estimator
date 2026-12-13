# ==============================================================================
# PLS fit (mixture HR, no graph) on the training residuals of the equity study
# (Section 6 of Mourahib, Segers and Engelke). Run from the repository root.
# ==============================================================================

library(tailDepFun)
source("R/helper_functions.R")
source("R/estimation.R")
dll_path <- file.path("src", paste0("main", .Platform$dynlib.ext))
dyn.load(dll_path)

DATA_DIR <- "/home/users/a/m/amourahi/main_graph/Equity_study"   # folder with garch_2021.rds
OUT_FILE <- file.path(DATA_DIR, "Results", "PLS_fit_training.rds")

indices <- c("SP500", "Technology", "Energy", "Financials", "Health", "Staples",
             "Treasury", "MSFT", "XOM", "HAL", "KRE", "JNJ", "BIIB", "Gold", "NEM")
garch_2021 <- readRDS(file.path(DATA_DIR, "garch_2021.rds"))
X <- as.matrix(zoo::coredata(garch_2021$Z[, indices]))   # training residuals, 3902 x 15
colnames(X) <- indices
N <- nrow(X); d <- ncol(X)

# ---- Tuning parameters ----------------------------------------------------------
KN          <- 0.138                     # k/n selected for the mixture HR forest (choice_kpair_stdf.rds)
k           <- round(KN * N)             # 538
p           <- 0.4                       # penalty exponent
num_class   <- 5                         # cross-validation folds
max_num_col <- 20                        # largest number of columns tried
grid        <- selectGrid(cst = c(0, 0.25, 0.5, 0.75, 1), d = d, nonzero = 2)   # 105 pairs x 16 = 1680 points
lambda_grid <- (1 / sqrt(k)) * 10^seq(-6, -2, length.out = 20)
GAMMA_BOUNDS <- c(0.05, 10)              # bounds of the variogram entries
SEED        <- 7

# ---- Fit --------------------------------------------------------------------------
set.seed(SEED)
cl <- make_pls_cluster(num_class, dll_path)
fit <- main_oversteps_path_fold(lambda_grid = lambda_grid, grid = grid, type = "SSR_row_HR",
                                k = k, p = p, num_class = num_class, cl = cl, X = X,
                                max_num_col = max_num_col, task = NULL, seed = SEED,
                                maxit_cv = 250, maxit_final = 1000,
                                cv_tolerance = 0.001, use_cv_tolerance = TRUE, refined_grid = 0,
                                type_CV = "cross_validation_path_fold2",
                                lower_dep = GAMMA_BOUNDS[1], upper_dep = GAMMA_BOUNDS[2], verbose = TRUE)
parallel::stopCluster(cl)

A     <- fit$Estimation$pls_matrix; rownames(A) <- indices
Gamma <- fit$Estimation$pls_dep;    dimnames(Gamma) <- list(indices, indices)
saveRDS(list(fit = fit, A = A, Gamma = Gamma, k = k, KN = KN, p = p, gamma_bounds = GAMMA_BOUNDS, seed = SEED), OUT_FILE)
