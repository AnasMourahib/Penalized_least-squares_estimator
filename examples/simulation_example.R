# ============================================================
# Simulation example: generate data from a mixture HR model with a sparse
# coefficient matrix, add noise, fit the model and compare extreme directions.
# Run from the repository root. Requires mev, gtools, copula and matrixcalc.
# ============================================================

library(tailDepFun)
library(mev)
library(copula)
library(matrixcalc)

source("R/helper_functions.R")
source("R/estimation.R")
dll_path <- file.path("src", paste0("main", .Platform$dynlib.ext))
dyn.load(dll_path)

seed <- 1
set.seed(seed)

d <- 3
r <- 3
N <- 2000
k <- 0.05 * N
p <- 0.4
Gamma <- matrix(0.14, d, d); diag(Gamma) <- 0

A <- simulate_sparse_A(d = d, r = r, sparse_proportion = 0.3)
X <- N_generate_Mix_hr(N = N, A = A, Gamma = Gamma)
X <- pmax(X, Noise_simulator(N = N, d = d, shape = 4))

grid <- selectGrid(cst = c(0, runif(4, 0.4, 0.6), 1), d = d, nonzero = 2)
lambda_grid <- (1 / sqrt(k)) * 10^seq(-6, -2, length.out = 20)

cl <- make_pls_cluster(5, dll_path)
fit <- main_oversteps_path_fold(lambda_grid = lambda_grid, grid = grid, type = "SSR_row_HR", k = k, p = p, num_class = 5, cl = cl, X = X, task = "ED_identification", seed = seed)
parallel::stopCluster(cl)

true_directions <- extract_signatures(A)
estimated_directions <- extract_signatures(fit$Estimation$pls_matrix)
EDS(true_directions, estimated_directions)  # 0 = extreme directions recovered exactly
