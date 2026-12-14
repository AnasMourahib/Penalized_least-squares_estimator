# ==============================================================================
# Full example: fit the mixture Husler-Reiss model to the GARCH residuals of 15 US equity, sector, Treasury and
# gold series (training period 2006-2021, 3902 days), choosing the penalty by cross-validation and the number of
# columns by increasing it (1, 2, ...) until a column of A is set to zero.
# Takes a few hours (about 1.5 hours on a cluster node with 6 cores); for a quick try with a fixed number of
# columns, see examples/equity_fit_fixed.R.
#
# Run from the root of the repository, after compiling the C code once:
#   R CMD SHLIB -o src/main.so src/main.c        (Windows: -o src/main.dll)
#   Rscript examples/equity_fit_cv.R
# Requires the R packages tailDepFun and zoo (and xts to read the data). Uses NUM_CLASS + 1 cores.
# ==============================================================================

library(tailDepFun)  # stdfEmp, selectGrid
library(zoo)

source("R/helper_functions.R")
source("R/estimation.R")
dll_path <- file.path("src", paste0("main", .Platform$dynlib.ext))
dyn.load(dll_path)


##### Settings ------------------------------------------------------------------
KN            <- 0.138       # k/n: fraction of upper order statistics used by the empirical stdf
P_PEN         <- 0.4         # exponent of the row-wise penalty
NUM_CLASS     <- 5           # cross-validation folds (one parallel worker each)
MAX_NUM_COL   <- 20          # largest number of columns tried
N_LAMBDA      <- 10          # number of penalty values in the cross-validation
MAXIT_CV      <- 100         # iterations of each fit inside the cross-validation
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
# Penalty grid; it is multiplied internally by sqrt(log(d * num_col)) for num_col columns
lambda_grid <- (1 / sqrt(k)) * 10^seq(-4, 0, length.out = N_LAMBDA)
G0 <- empirical_variogram(X, p = GAMMA_START_P)                     # starting value of Gamma
set.seed(SEED)
cl <- make_pls_cluster(NUM_CLASS, dll_path)
t0 <- Sys.time()
fit <- main_oversteps_path_fold(lambda_grid = lambda_grid, grid = grid, type = "SSR_row_HR",
                                k = k, p = P_PEN, num_class = NUM_CLASS, cl = cl, X = X,
                                max_num_col = MAX_NUM_COL, task = NULL, seed = SEED,
                                maxit_cv = MAXIT_CV, maxit_final = 1000,
                                cv_tolerance = 0.001, use_cv_tolerance = TRUE, refined_grid = 0,
                                type_CV = "cross_validation_path_fold2",
                                gamma_param = "cholesky", start_dep = t(G0)[lower.tri(G0)], verbose = TRUE)
parallel::stopCluster(cl)
cat("Time:", format(Sys.time() - t0), "\n")


##### Results ---------------------------------------------------------------------
cat("Selected number of columns:", fit$num_col, "| selected penalty:", fit$lambda_optim, "\n")
A <- fit$Estimation$pls_matrix; rownames(A) <- indices
Gamma <- fit$Estimation$pls_dep; dimnames(Gamma) <- list(indices, indices)
print(round(A, 3))
print(round(Gamma, 2))
lapply(seq_len(ncol(A)), function(j) indices[A[, j] > 0.02])        # extreme directions (entries above 0.02)
saveRDS(list(fit = fit, A = A, Gamma = Gamma, k = k), "equity_fit_cv.rds")
