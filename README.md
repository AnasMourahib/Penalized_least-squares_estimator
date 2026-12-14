# Penalized least-squares estimator for mixture models of extremal dependence

R and C code for the penalized least-squares (PLS) estimator of the coefficient matrix $A$ and the dependence parameters of a mixture Hüsler–Reiss or mixture logistic model. The non-zero pattern of the estimated columns of $A$ gives the estimated extreme directions. The number of columns is selected by fitting models with $1, 2, \ldots$ columns and stopping at the first fit with a zero column; the penalty is selected by cross-validation.

## Contents

- `R/estimation.R`: estimation (`param_estim_path_fold2`), cross-validation (`cross_validation_path_fold2`, `cross_validation_standard`), the fit for a fixed number of columns (`main_fit`), the selection of the number of columns (`main_oversteps_path_fold`) and a helper to start the parallel workers (`make_pls_cluster`).
- `R/helper_functions.R`: cross-validation weights (`W_calculus`), starting values (`starting_point`), extreme directions of a matrix and the extreme-direction score (`extract_signatures`, `EDS`), and data generators used in the simulations.
- `src/main.c`: the stable tail dependence functions and the penalized least-squares criteria (`SSR_row_HR`, `SSR_row_log`), called from R through `.C`.
- `examples/equity_fit_fixed.R`: **quick start** (a few minutes). Fits the model to the GARCH residuals in `data/garch_2021.rds` with a fixed number of columns and a fixed penalty.
- `examples/equity_fit_cv.R`: the same data, with the penalty chosen by cross-validation and the number of columns chosen by increasing it until a column is set to zero (a few hours).
- `examples/simulation_example.R`: simulate from a mixture HR model, fit it, and compare the extreme directions.
- `examples/equity_study_fit.R` and `examples/submit_*.sh`: the equity study of the paper (fit on the training residuals and bootstrap refits) as SLURM jobs.
- `data/garch_2021.rds`: GARCH fits (2006-2021) of 15 daily return series (S&P 500, sector indices, Treasury, single stocks, gold); the standardized residuals are in `$Z` (an xts object, 3902 days).

The previous version of the repository, with the scripts and results of the paper, is in the branch `archive-before-cleanup-`.

## Requirements

R packages: `tailDepFun` (always), and for the simulations `mev`, `gtools`, `copula` and `matrixcalc`.

```r
install.packages(c("tailDepFun", "mev", "gtools", "copula", "matrixcalc"))
```

Compile the C code once, from the repository root:

```sh
R CMD SHLIB -o src/main.so src/main.c     # Linux / macOS
R CMD SHLIB -o src/main.dll src/main.c    # Windows (requires Rtools)
```

## Quick start

From the repository root, after installing `tailDepFun`, `zoo` and `xts` and compiling the C code:

```r
Rscript examples/equity_fit_fixed.R   # fixed number of columns and penalty: a few minutes
Rscript examples/equity_fit_cv.R      # cross-validation over the penalty and the number of columns: a few hours
```

For your own data, replace the data block in `examples/equity_fit_cv.R` (from `readRDS(...)` to `colnames(X) <- ...`) by your own $n \times d$ matrix `X`, then use the selected values in `examples/equity_fit_fixed.R` for quick refits.

## Usage

From the repository root:

```r
library(tailDepFun)
source("R/helper_functions.R")
source("R/estimation.R")
dll_path <- file.path("src", paste0("main", .Platform$dynlib.ext))
dyn.load(dll_path)

X <- as.matrix(read.csv("my_data.csv"))   # n x d data matrix
k <- round(0.05 * nrow(X))
grid <- selectGrid(cst = c(0, 0.25, 0.5, 0.75, 1), d = ncol(X), nonzero = 2)
lambda_grid <- (1 / sqrt(k)) * 10^seq(-6, -2, length.out = 20)

cl <- make_pls_cluster(5, dll_path)        # one worker per cross-validation fold
fit <- main_oversteps_path_fold(lambda_grid = lambda_grid, grid = grid, type = "SSR_row_HR", k = k, p = 0.4, num_class = 5, cl = cl, X = X)
parallel::stopCluster(cl)

fit$Estimation$pls_matrix   # estimated A
fit$Estimation$pls_dep      # estimated variogram matrix Gamma
```

Main arguments of `main_oversteps_path_fold`:

- `type`: `"SSR_row_HR"` (mixture Hüsler–Reiss) or `"SSR_row_log"` (mixture logistic).
- `k`: number of upper order statistics used by the empirical stable tail dependence function.
- `grid`: points where the stable tail dependence function is evaluated. For `"SSR_row_HR"`, only points with exactly two non-zero coordinates are used (`nonzero = 2` in `selectGrid`).
- `lambda_grid`: penalty values; they are multiplied internally by `sqrt(log(d * num_col))`.
- `p`: exponent of the row-wise penalty.
- `num_class`: number of cross-validation folds.
- `max_num_col`: largest number of columns tried.
- `task`: `NULL` (default) for the full estimation, which returns a matrix $A$ with unit row sums; `"ED_identification"` stops after the joint fit, which is enough to read off the extreme directions.
- `seed`: seed for the random starting values of the dependence parameters.
- `start_dep`: starting value of the dependence parameters (variogram entries for HR, as the upper triangle row by row; e.g. from `empirical_variogram()`). Default `NULL`: the starting values used in the simulations.
- `gamma_param` (HR only): `"free"` (default) bounds each variogram entry separately, so the estimate need not be a valid variogram matrix in dimension $d$; `"cholesky"` parametrizes the variogram through the Cholesky factor of $\Sigma^{(1)} = (\Gamma_{1s} + \Gamma_{1t} - \Gamma_{st})_{s,t \neq 1}/2$, so that every estimate is valid (`lower_dep` and `upper_dep` are then ignored).
- `lower_dep`, `upper_dep`: bounds of the dependence parameters (variogram entries for HR, $\alpha$ for the logistic). Defaults: $[0.05, 1]$ for HR and $[0.1, 0.3]$ for the logistic, as in the simulations; for real data with weaker dependence, raise `upper_dep` (e.g. 10).

The output contains the final fit (`Estimation`), the selected number of columns (`num_col`), the selected penalty (`lambda_optim`), the cross-validation scores, and diagnostics for every number of columns tried (`diagnostics`).
