# Generate centered errors for the manuscript simulation.
# n: positive integer number of errors; tau: quantile in (0, 1).
# edis: "N", "AL", "T", or "MN"; returns a numeric vector of length n.
# N/AL/T use population quantiles; MN uses the generated sample quantile.
# Uses the current R random-number state: call set.seed() externally if needed.
generate_errors <- function(n, tau, edis = c("N", "AL", "T", "MN")) {
  if (!is.numeric(n) || length(n) != 1L || !is.finite(n) ||
      n < 1 || n != floor(n) || n > .Machine$integer.max)
    stop("n must be a positive integer.")
  if (!is.numeric(tau) || length(tau) != 1L || !is.finite(tau) ||
      tau <= 0 || tau >= 1)
    stop("tau must lie strictly between 0 and 1.")
  edis <- match.arg(edis)
  switch(edis,
    N = rnorm(n) - qnorm(tau),
    AL = {
      if (!requireNamespace("rmutil", quietly = TRUE))
        stop("For edis = 'AL', install the rmutil package first.")
      rmutil::rskewlaplace(n, m = 0, s = 1, f = 1) -
        rmutil::qskewlaplace(tau, m = 0, s = 1, f = 1)
    },
    T = rt(n, df = 2) - qt(tau, df = 2),
    MN = {
      contaminated <- rbinom(n, size = 1, prob = 0.15)
      z <- rnorm(n, sd = ifelse(contaminated == 1, 5, 1))
      z - unname(quantile(z, probs = tau, type = 7))
    }
  )
}
