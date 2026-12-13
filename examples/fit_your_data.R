# ============================================================
# Fit a mixture Husler-Reiss (or mixture logistic) model to your own data
# with the penalized least-squares estimator. Run from the repository root.
# ============================================================

library(tailDepFun)  # stdfEmp, selectGrid

source("R/helper_functions.R")
source("R/estimation.R")
dll_path <- file.path("src", paste0("main", .Platform$dynlib.ext))
dyn.load(dll_path)

# ---- Data: an n x d numeric matrix, one column per variable --------------
X <- as.matrix(read.csv("my_data.csv"))  # replace by your own file
N <- nrow(X)
d <- ncol(X)

# ---- Settings --------------------------------------------------------------
type <- "SSR_row_HR"        # "SSR_row_HR" (mixture HR) or "SSR_row_log" (mixture logistic)
k <- round(0.05 * N)        # number of upper order statistics used by the empirical stdf
p <- 0.4                    # exponent of the row-wise penalty
num_class <- 5              # number of cross-validation folds
max_num_col <- 5            # largest number of columns tried

# Evaluation points of the stable tail dependence function.
# For SSR_row_HR only points with exactly two non-zero coordinates are used.
grid <- selectGrid(cst = c(0, 0.25, 0.5, 0.75, 1), d = d, nonzero = if (type == "SSR_row_HR") 2 else c(2, 3))

# Penalty grid around 1 / sqrt(k); it is multiplied by sqrt(log(d * num_col)) internally.
lambda_grid <- (1 / sqrt(k)) * 10^seq(-6, -2, length.out = 20)

# ---- Fit ---------------------------------------------------------------------
set.seed(1)
cl <- make_pls_cluster(num_class, dll_path)
fit <- main_oversteps_path_fold(lambda_grid = lambda_grid, grid = grid, type = type, k = k, p = p, num_class = num_class, cl = cl, X = X, max_num_col = max_num_col, seed = 1)
parallel::stopCluster(cl)

# ---- Results ----------------------------------------------------------------
fit$num_col                  # selected number of columns
fit$Estimation$pls_matrix    # estimated coefficient matrix A (rows sum to one)
fit$Estimation$pls_dep       # estimated variogram matrix Gamma (HR) or alpha (logistic)
extract_signatures(fit$Estimation$pls_matrix)  # estimated extreme directions
saveRDS(fit, "fit.rds")
