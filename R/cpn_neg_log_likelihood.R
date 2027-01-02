#' Negative Log-Likelihood for Compound Poisson-Normal Regression
#'
#' Computes the negative log-likelihood for a regression model where
#' the response is assumed to follow a Compound Poisson-Normal distribution.
#'
#' @param beta_mu_sigma Numeric vector. Contains the regression coefficients
#'   for the log-link Poisson mean (`lambda`), followed by the mean (`mu`)
#'   and standard deviation (`sigma`) of the Normal components, and for
#'   \code{family = "negbin"} by the negative binomial `size`.
#' @param X Numeric matrix. The design matrix for the regression model
#'   (rows = observations, columns = covariates).
#' @param y Numeric vector. The observed responses.
#' @param k_max Integer. Maximum number of Poisson events to consider for
#'   truncation in likelihood approximation (default is 10).
#' @param offset Numeric. Offset added to the log of the Poisson mean
#'   (default is 0).
#' @param family Distribution of the number of events, \code{"poisson"}
#'   (default) or \code{"negbin"}.
#'
#' @return A numeric value giving the negative log-likelihood. Returns
#'   `Inf` if invalid parameters are provided or numerical issues occur.
#'
#' @details The function computes the likelihood for each observation as a
#'   weighted sum over a finite number of Poisson-Normal mixtures,
#'   truncating at `k_max`. The sum is evaluated on the log scale. If the
#'   log-likelihood is not finite, the function returns `Inf`.
#'
#' @examples
#' X <- matrix(c(1, 2, 3, 4), ncol = 2)
#' y <- c(0.5, 1.5)
#' beta_mu_sigma <- c(0.1, 0.2, 1, 0.5)
#' cpn_neg_log_likelihood(beta_mu_sigma, X, y, k_max = 10)
#'
#' @export
cpn_neg_log_likelihood <- function(beta_mu_sigma,
                                   X, # nolint
                                   y,
                                   k_max = 10,
                                   offset = 0,
                                   family = c("poisson", "negbin")) {
  family <- match.arg(family)
  stopifnot(
    !is.na(beta_mu_sigma),
    is.numeric(beta_mu_sigma),
    is.numeric(X),
    is.numeric(y),
    is.numeric(k_max)
  )

  # Extract parameters
  p <- ncol(X)
  beta <- beta_mu_sigma[1:p]        # Regression coefficients for lambda
  mu <- beta_mu_sigma[p + 1]        # Mean of normal components
  sigma <- beta_mu_sigma[p + 2]     # Std dev of normal components

  if (sigma <= 0) return(Inf)       # Penalize invalid sigma

  size <- NULL
  if (family == "negbin") {
    size <- beta_mu_sigma[p + 3]
    if (size <= 0) return(Inf)
  }

  # Linear predictor for lambda (log-link)
  eta <- X %*% beta + offset
  lambda_vec <- as.vector(exp(eta))  # Observation-specific lambda

  # Log-likelihood: log P(N = 0) for zeros, otherwise a log-sum-exp over a
  # matrix (observations x k) of count-Normal terms
  zero <- y == 0
  loglik <- sum(log_count(0, lambda_vec[zero], size))
  nz <- which(!zero)
  if (length(nz) > 0) {
    k <- rep(seq_len(k_max), each = length(nz))
    log_terms <- matrix(
      log_count(k, lambda_vec[nz], size) +
        stats::dnorm(y[nz], mean = k * mu, sd = sqrt(k) * sigma, log = TRUE),
      nrow = length(nz)
    )
    top <- log_terms[cbind(seq_along(nz),
                           max.col(log_terms, ties.method = "first"))]
    if (any(!is.finite(top))) return(Inf)
    loglik <- loglik + sum(top + log(rowSums(exp(log_terms - top))))
  }

  if (!is.finite(loglik)) return(Inf)

  -loglik
}

# Internal: log probability of k events with mean lambda. Poisson if size is
# NULL, negative binomial otherwise
log_count <- function(k, lambda, size = NULL) {
  if (is.null(size)) return(stats::dpois(k, lambda, log = TRUE))
  stats::dnbinom(k, size = size, mu = lambda, log = TRUE)
}
