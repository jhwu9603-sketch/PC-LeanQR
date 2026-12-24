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
                 nburn = 10000, nsave = 10000, backend = "Rcpp", collapsed_intercept = TRUE, store_u = FALSE)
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





