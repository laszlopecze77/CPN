#' Negative Log-Likelihood for Compound Poisson-Normal Regression
#'
#' Computes the negative log-likelihood for a regression model where
#' the response is assumed to follow a Compound Poisson-Normal distribution.
#'
#' @param beta_mu_sigma Numeric vector. Contains the regression coefficients
#'   for the log-link Poisson mean (`lambda`), followed by the mean (`mu`)
#'   and standard deviation (`sigma`) of the Normal components.
#' @param X Numeric matrix. The design matrix for the regression model
#'   (rows = observations, columns = covariates).
#' @param y Numeric vector. The observed responses.
#' @param k_max Integer. Maximum number of Poisson events to consider for
#'   truncation in likelihood approximation (default is 10).
#' @param offset Numeric. Offset added to the log of the Poisson mean
#'   (default is 0).
#'
#' @return A numeric value giving the negative log-likelihood. Returns
#'   `Inf` if invalid parameters are provided or numerical issues occur.
#'
#' @details The function computes the likelihood for each observation as a
#'   weighted sum over a finite number of Poisson-Normal mixtures,
#'   truncating at `k_max`. If any resulting likelihood is zero, the function
#'   returns `Inf` to penalize the parameter set.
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
                                   offset = 0) {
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

  # Linear predictor for lambda (log-link)
  eta <- X %*% beta + offset
  lambda_vec <- as.vector(exp(eta))  # Observation-specific lambda

  # Compute likelihood for all observations at once: P(N = 0) for zeros,
  # otherwise a matrix (observations x k) of Poisson-Normal terms
  likelihoods <- stats::dpois(0, lambda_vec)
  nz <- which(y != 0)
  if (length(nz) > 0) {
    k <- rep(seq_len(k_max), each = length(nz))
    terms <- stats::dpois(k, lambda_vec[nz]) *
      stats::dnorm(y[nz], mean = k * mu, sd = sqrt(k) * sigma)
    likelihoods[nz] <- rowSums(matrix(terms, nrow = length(nz)))
  }

  # If any likelihood is 0 (log(0) = -Inf), return Inf for the negative
  # log-likelihood
  if (any(likelihoods <= 0)) return(Inf)

  -sum(log(likelihoods))
}
