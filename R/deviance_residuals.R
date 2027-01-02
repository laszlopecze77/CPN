# Internal: deviance residuals for the CPN model.
#
# The unit deviance compares the fitted log-likelihood of an observation with
# the largest value any mean could give it (mu, sigma and size fixed).
cpn_deviance_residuals <- function(y, lambda, mu, sigma, k_max, size = NULL) {
  k <- seq_len(k_max)

  # Log-density of one non-zero observation, computed without underflow
  log_density <- function(y_i, lambda_i) {
    terms <- log_count(k, lambda_i, size) +
      stats::dnorm(y_i, mean = k * mu, sd = sqrt(k) * sigma, log = TRUE)
    top <- max(terms)
    top + log(sum(exp(terms - top)))
  }

  grid <- seq(log(1e-8), log(3 * k_max), length.out = 100)
  step <- grid[2] - grid[1]

  unit_deviance <- function(y_i, lambda_i) {
    # P(Y = 0) is largest (equal to 1) at lambda = 0
    if (y_i == 0) return(-2 * log_count(0, lambda_i, size))

    profile <- function(t) log_density(y_i, exp(t))
    # A grid search first, because there can be more than one local maximum
    best <- grid[which.max(vapply(grid, profile, numeric(1)))]
    saturated <- stats::optimize(profile, c(best - step, best + step),
                                 maximum = TRUE, tol = 1e-8)$objective
    fitted <- log_density(y_i, lambda_i)
    # The fitted value is itself a candidate for the maximum
    2 * (max(saturated, fitted) - fitted)
  }

  d <- mapply(unit_deviance, y, lambda)
  unname(sign(y - lambda * mu) * sqrt(d))
}
