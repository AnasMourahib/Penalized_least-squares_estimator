# ==============================================================================
# Quick example: fit the mixture Husler-Reiss model with a FIXED number of columns and a FIXED penalty to the
# GARCH residuals of 15 US equity, sector, Treasury and gold series (training period 2006-2021, 3902 days).
# Takes a few minutes on a laptop. For the choice of the penalty and of the number of columns by cross-validation,
# see examples/equity_fit_cv.R.
#
# Run from the root of the repository, after compiling the C code once:
#   R CMD SHLIB -o src/main.so src/main.c        (Windows: -o src/main.dll)
#   Rscript examples/equity_fit_fixed.R
# Requires the R packages tailDepFun and zoo (and xts to read the data).
# ==============================================================================

library(tailDepFun)  # stdfEmp, selectGrid
library(zoo)

source("R/helper_functions.R")
source("R/estimation.R")
dyn.load(file.path("src", paste0("main", .Platform$dynlib.ext)))


##### Settings ------------------------------------------------------------------
NUM_COL       <- 9           # number of columns of A (value selected by cross-validation in equity_fit_cv.R)
LAMBDA        <- 2.65696e-05 # penalty (value selected by cross-validation in equity_fit_cv.R for 9 columns)
KN            <- 0.138       # k/n: fraction of upper order statistics used by the empirical stdf
P_PEN         <- 0.4         # exponent of the row-wise penalty
N_PER_PAIR    <- 3           # fitting grid: points per pair of variables (105 pairs x 3 = 315 points)
GAMMA_START_P <- 0.985       # quantile level of the empirical variogram used as starting value of Gamma
SEED          <- 7


##### Data ----------------------------------------------------------------------
indices <- c("SP500", "Technology", "Energy", "Financials", "Health", "Staples",
             "Treasury", "MSFT", "XOM", "HAL", "KRE", "JNJ", "BIIB", "Gold", "NEM")
garch_2021 <- readRDS("data/garch_2021.rds")                       # GARCH fitted on 2006-2021
X <- as.matrix(zoo::coredata(garch_2021$Z[, indices]))             # standardized residuals, 3902 x 15
colnames(X) <- indices
d <- ncol(X); N <- nrow(X); k <- round(KN * N)


##### Fitting grid: N_PER_PAIR points of the bivariate grid for each pair ---------
set.seed(11)
full_grid <- selectGrid(cst = c(0, 0.25, 0.5, 0.75, 1), d = d, nonzero = 2)
pair_id <- apply(full_grid, 1, function(x) paste(which(x > 0), collapse = "-"))
grid <- full_grid[unlist(lapply(split(seq_len(nrow(full_grid)), pair_id), sample, size = N_PER_PAIR)), ]


##### Fit -------------------------------------------------------------------------
R <- apply(X, 2, rank)
w <- vapply(seq_len(nrow(grid)), function(m) stdfEmp(R, k, grid[m, ]), numeric(1))   # empirical stdf on the grid
start <- as.double(t(starting_point(X, NUM_COL)))                                     # starting value of A (k-means)
G0 <- empirical_variogram(X, p = GAMMA_START_P)                                       # starting value of Gamma
t0 <- Sys.time()
fit <- param_estim_path_fold2(d = d, r = NUM_COL, grid = grid, lambda = LAMBDA, num_col = NUM_COL,
                              start = start, start_dep = t(G0)[lower.tri(G0)], type = "SSR_row_HR", p = P_PEN,
                              w = w, task = NULL, seed = SEED, maxit = 1000, gamma_param = "cholesky")
cat("Time:", format(Sys.time() - t0), "| optimizer convergence code:", fit$convergence, "\n")


##### Results ---------------------------------------------------------------------
A <- fit$pls_matrix; rownames(A) <- indices
Gamma <- fit$pls_dep; dimnames(Gamma) <- list(indices, indices)
print(round(A, 3))                                                   # coefficient matrix (rows sum to one)
print(round(Gamma, 2))                                               # variogram matrix
lapply(seq_len(NUM_COL), function(j) indices[A[, j] > 0.02])         # extreme directions (entries above 0.02)
