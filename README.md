# PC-LeanQR

## R code and example

### Description

This repository provides R and C++ code for PC-LeanQR, a Bayesian quantile regression method for estimation and variable selection with high-dimensional predictors. It also includes a simulation example using normally distributed errors and the data-generating design described in the manuscript.

### Functions

The main R function `PC_LeanQR()` fits the PC-LeanQR model for coefficient estimation, quantile prediction, and variable selection. It returns posterior summaries and retained draws.

#### PC-LeanQR estimator

```r
fit <- PC_LeanQR(x, y, tau, rs, nburn = 1000, nsave = 1000,
                 backend = "auto", store_u = TRUE)
```

**Inputs**

- `x`: an `n`-by-`p` numeric predictor matrix, with observations in rows and predictors in columns. Supply finite values and omit an intercept column; the intercept is estimated separately.
- `y`: a numeric response vector of length `n`, matching the row order of `x`, with finite values.
- `tau`: the target quantile level, strictly between 0 and 1, such as `0.25`, `0.5`, or `0.75`.
- `rs`: the random seed used for the sampler.
- `nburn`: the number of discarded burn-in iterations; defaults to `1000` and can be zero.
- `nsave`: the positive number of retained posterior draws; defaults to `1000`.
- `backend`: `"Rcpp"` uses the compiled C++ implementation and `"R"` uses the R reference implementation. The default `"auto"` tries C++ first and falls back to R with a warning if compilation fails.
- `store_u`: whether to retain latent-variable draws; defaults to `TRUE`. Set to `FALSE` to reduce memory use.

Additional options control intercept updates (`intercept_update`, `collapsed_intercept`), Gaussian sampling (`gaussian_backend`, `woodbury_switch`), slice sampling (`slice_width`), prior hyperparameters (`prior`), and training-metric computation (`compute_metrics`, `metrics_chunk_size`).

**Outputs**

The function returns a list `fit`. Coefficient summaries and draw matrices follow the column order of the input `x`.

- `betaEst`: a length-`p` vector of posterior mean regression coefficients.
- `interceptEst`: the posterior mean intercept.
- `label_est`: a length-`p` vector of posterior inclusion probabilities. Select predictors with `which(fit$label_est >= 0.5)`, as in the manuscript.
- `beta_draws`: a `p`-by-`nsave` matrix of retained coefficient draws.
- `intercept_draws`: a vector of `nsave` retained intercept draws.
- `Z_record`: a `p`-by-`nsave` matrix of binary inclusion indicators.
- `betaEst_active`: a length-`p` vector averaging each coefficient multiplied by its inclusion indicator across retained iterations.
- `u_record`: an `n`-by-`nsave` matrix of latent-variable draws, or `NULL` when `store_u = FALSE`.
- `qrloss_record` and `MSE_record`: per-draw training quantile loss and mean squared error, calculated when `compute_metrics = TRUE` (the default).

The list also contains draws of model hyperparameters. `attr(fit, "sampler_info")` records the backend, priors, and sampling settings used. To predict a conditional quantile for new observations, use `drop(fit$interceptEst + x_new %*% fit$betaEst)`, with columns of `x_new` in the same order as `x`.

## Requirements

Install R and these CRAN packages:

```r
install.packages(c("Rcpp", "RcppArmadillo", "GIGrvg"))
```

The C++ backend requires a C++11 compiler configured for R (for example, Rtools on Windows). The first call compiles the C++ source; subsequent calls in the same R session reuse it.

### A simulation example

The following example uses the manuscript's simulation design: 200 observations, 1,000 predictors with correlation `0.5^|j-k|`, intercept 2, and ten nonzero coefficients at indices 1, 3, ..., 19. The example sets `tau = 0.5`. The first 100 observations are used for fitting and the rest for testing. Predictor columns are permuted before fitting and the results are mapped back to the original order.


Set `edis` to choose the error distribution:

| `edis` | Error distribution before centering |
|---|---|
| `"N"` | Standard normal `N(0, 1)` (default). |
| `"AL"` | Skew-Laplace with location 0, scale 1, and skewness parameter 1, generated with `rmutil`. |
| `"T"` | Student's t with 2 degrees of freedom. |
| `"MN"` | Contaminated normal mixture `0.85 N(0, 1) + 0.15 N(0, 25)`, with variances 1 and 25. |

N, AL, and T errors are centered by subtracting their population `tau` quantiles. For MN, the generated sample's empirical `tau` quantile is subtracted, matching the simulation code. `edis` controls data generation in this example; it is not an argument to `PC_LeanQR()`. For AL, first run `install.packages("rmutil")`.

Run the complete example below from the repository root, or run `examples/simulated.R`. The C++ source is compiled on the first call.

```r
# Manuscript simulation setting with normal errors.
# Run from the repository root: Rscript examples/simulated.R
source("R/function.R")
source("R/PC_LeanQR.R")

set.seed(123)
n <- 100L; p <- 1000L; tau <- 0.5; rho <- 0.5
beta <- numeric(p)
beta[seq(1L, 19L, by = 2L)] <- c(1.8, 1.6, 1.4, 1.2, 1.0, -1.0, -1.2, -1.4, -1.6, -1.8)
X <- matrix(rnorm(2L * n * p), nrow = 2L * n, ncol = p)
for (j in 2:p) X[, j] <- rho * X[, j - 1L] + sqrt(1 - rho^2) * X[, j]
edis <- "N"  # Choose "N", "AL", "T", or "MN".

error <- generate_errors(n = 2L * n, tau = tau, edis = edis)
y <- as.numeric(2 + X %*% beta + error)
ind <- sample.int(p)
# Run one chain; assess convergence and effective sample sizes for analysis.
fit <- PC_LeanQR(X[1:n, ind, drop = FALSE], y[1:n], tau = tau, rs = 123,
                 nburn = 5000, nsave = 5000, backend = "Rcpp", store_u = FALSE)
estimate <- pip <- numeric(p)
estimate[ind] <- fit$betaEst
pip[ind] <- fit$label_est
stopifnot(all(dim(fit$beta_draws) == c(p, 5000L)), all(is.finite(estimate)),
          all(pip >= 0 & pip <= 1))
prediction <- as.numeric(fit$interceptEst + X[(n + 1L):(2L * n), , drop = FALSE] %*% estimate)
residual <- y[(n + 1L):(2L * n)] - prediction
cat("Error distribution:", edis, "\n")
cat("Intercept estimate:", fit$interceptEst, "(true: 2)\n")
cat("Test quantile loss:", mean(residual * (tau - (residual < 0))), "\n")
cat("Selected variables (PIP >= 0.5):", sum(pip >= 0.5), "\n")
active <- seq(1L, 19L, by = 2L)
print(data.frame(variable = active, true = beta[active], estimate = estimate[active], inclusion_probability = pip[active]))
```

The example runs one chain with 5,000 burn-in and 5,000 retained iterations. It reports the posterior mean intercept, test quantile loss, number of variables selected using posterior inclusion probability at least 0.5, and estimates for the ten true signals. Use multiple chains and assess convergence and effective sample sizes before drawing conclusions.

For new observations, use `drop(fit$interceptEst + x_new %*% fit$betaEst)`, where `x_new` has the same column order as the matrix supplied to `PC_LeanQR()`.

## Files

- `R/PC_LeanQR.R`: main function and R reference implementation.
- `R/pc_leanqr.cpp`: C++ implementation, compiled on first use.
- `R/function.R`: error-generation function `generate_errors()`.
- `examples/simulated.R`: manuscript-based example with selectable error distributions.

## Citation and license

Citation and license information must be supplied by the project authors before publication. No license is granted by this README.






