#' Compound Poisson-Normal Regression
#'
#' Fits a Compound Poisson-Normal (CPN) regression model to the response
#' variable using maximum likelihood estimation via the Nelder-Mead method,
#' with several starting values and restarts
#' \insertCite{Nelder1965}{CPN}.
#'
#' @param formula A formula specifying the model, e.g., `y ~ x1 + x2`.
#' @param data An optional data frame, list, or environment containing the
#'   variables in the model. If not found in `data`, the variables are
#'   taken from the environment from which `cpn` is called.
#' @param mu_init Optional initial value for the Normal mean parameter.
#'   If `NULL`, moment-based starting values are used.
#' @param sigma_init Optional initial value for the Normal standard deviation.
#'   If `NULL`, moment-based starting values are used.
#' @param k_max Upper limit of summation used in approximating the Poisson
#'   convolution. Should be between 10 and 100. Default is 10. If it is too
#'   small, estimates may be biased, even for Poisson means around 10. A
#'   warning is given when this is detected; refit with `k_max = 100` and
#'   compare the results. With \code{family = "negbin"}, whose counts have
#'   longer
#'   tails, values up to 500 are allowed.
#' @param family Distribution of the number of events: \code{"poisson"}
#'   (default) or \code{"negbin"}, a negative binomial with mean \code{lambda}
#'   and variance \code{lambda + lambda^2 / size}.
#'
#' @details
#' The function fits a regression model where the response is assumed to follow
#' a Compound Poisson-Normal distribution. The model estimates regression
#' coefficients for the Poisson intensity, and mean and standard deviation of
#' the Normal component.
#'
#' The optimization is performed via maximum likelihood using the Nelder-Mead
#' method. Standard errors are computed via the observed information matrix
#' using numerical Hessian. If the Hessian is singular or not positive
#' definite, a warning is issued and standard errors are returned as `NA`.
#' Rank-deficient design matrices are rejected.
#'
#' With \code{family = "negbin"} the covariates still act on the log of the mean
#' number of events, and \code{size} is common to all observations. As
#' \code{size} grows the model approaches the Poisson one. If the estimate
#' exceeds 1000, a warning is given, the standard error of \code{size} is
#' \code{NA} and the other standard errors treat \code{size} as fixed.
#'
#' @return An object of class `"cpn"` containing the following components:
#' \item{coefficients}{Estimated regression coefficients.}
#' \item{mu}{Estimated mean of the Normal component.}
#' \item{sigma}{Estimated standard deviation of the Normal component.}
#' \item{size}{Estimated negative binomial size, \code{NULL} for Poisson.}
#' \item{family}{The distribution of the number of events.}
#' \item{se}{Standard errors of the estimated parameters.}
#' \item{model}{The model frame used.}
#' \item{terms}{The terms object from the model.}
#' \item{formula}{The model formula.}
#' \item{data}{The original data passed in.}
#' \item{deviance_residuals}{Deviance residuals. Each compares the fitted
#'   log-likelihood with the largest value any Poisson mean could give that
#'   observation, with \code{mu} and \code{sigma} held at their estimates.}
#' \item{fitted_values}{Fitted values (Poisson mean times Normal mean).}
#' \item{neg_log_likelihood}{Negative log-likelihood at the optimum.}
#' \item{convergence}{0 if the fit was stable after restarts, otherwise 1.}
#' \item{message}{Description of the convergence status.}
#' \item{null_deviance}{Null model deviance.}
#' \item{residual_deviance}{Residual deviance of the fitted model.}
#' \item{df_null}{Degrees of freedom for the null model.}
#' \item{df_residual}{Degrees of freedom for the fitted model.}
#' \item{k_max}{Value used to truncate the Poisson convolution sum.}
#' \item{call}{The matched function call.}
#'
#' @references
#' \insertRef{Nelder1965}{CPN}
#'
#' @examples
#' set.seed(123)
#' data <- simulate_cpn_data()
#'
#' fit <- cpn(y ~ x1 + x2, data = data)
#' summary(fit)
#'
#' @importFrom Rdpack reprompt
#' @importFrom stats as.formula model.frame model.matrix model.response
#' @importFrom stats optim setNames sd dnorm dpois terms
#' @export
#'
cpn <- function(formula,
                data = NULL,
                mu_init = NULL,
                sigma_init = NULL,
                k_max = 10,
                family = c("poisson", "negbin")) {
  family <- match.arg(family)

  null_or_numeric_1l <- function(x) {
    is.null(x) || (is.numeric(x) && length(x) == 1L && is.finite(x))
  }
  stopifnot(
    inherits(formula, "formula"),
    null_or_numeric_1l(mu_init),
    null_or_numeric_1l(sigma_init),
    is.null(sigma_init) || sigma_init >= 0,
    null_or_numeric_1l(k_max)
  )
  check_k_range(k_max, family)

  # Build model frame and design matrix
  # (allow formula to work with or without data argument)
  formula <- stats::as.formula(formula, env = parent.frame())
  mf <- stats::model.frame(formula = formula, data = data)
  y <- stats::model.response(mf)
  X <- stats::model.matrix(attr(mf, "terms"), data = mf) # nolint
  check_model_data(y, X)

  offset <- stats::model.offset(mf)
  if (is.null(offset)) offset <- rep(0, length(y))

  fit <- fit_cpn_ml(X, y, k_max, mu_init, sigma_init, offset, family)
  beta_hat <- fit$par
  fit$value <- cpn_neg_log_likelihood(beta_hat, X, y, k_max = k_max,
                                      offset = offset, family = family)

  se_hat <- cpn_standard_errors(beta_hat, X, y, k_max, offset, family)

  param_names <- c(colnames(X), "mu", "sigma",
                   if (family == "negbin") "size")
  names(beta_hat) <- param_names
  names(se_hat) <- param_names

  # Compute fitted values (linear predictor)
  eta <- as.vector(X %*% beta_hat[seq_len(ncol(X))]) + offset
  lambda_hat <- exp(eta) # Poisson mean
  size_hat <- if (family == "negbin") beta_hat["size"]
  check_k_max(beta_hat, X, y, k_max, offset, lambda_hat, fit$value, family)
  check_size_boundary(size_hat)
  mu_hat <- beta_hat["mu"]
  sigma_hat <- beta_hat["sigma"]

  dev_res <- cpn_deviance_residuals(y, lambda_hat, mu_hat, sigma_hat, k_max,
                                    size_hat)

  # Null model (intercept only)
  X_null <- matrix(1, nrow = nrow(X), ncol = 1) # nolint
  colnames(X_null) <- "(Intercept)" # nolint
  null_par <- fit_cpn_ml(X_null, y, k_max, offset = offset,
                         family = family)$par
  null_lambda <- exp(null_par[1] + offset)

  null_deviance <- sum(cpn_deviance_residuals(
    y, null_lambda, null_par[2], null_par[3], k_max,
    if (family == "negbin") null_par[4]
  )^2)
  residual_deviance <- sum(dev_res^2)
  # intercept, mu, sigma and, for the negative binomial, size
  df_null <- length(y) - 3 - (family == "negbin")
  df_residual <- length(y) - length(beta_hat)

  model_frame <- stats::model.frame(formula, data)
  terms_obj <- stats::terms(model_frame)

  structure(
    list(
      coefficients = stats::setNames(beta_hat[seq_len(ncol(X))], colnames(X)),
      mu = beta_hat["mu"],
      sigma = beta_hat["sigma"],
      size = size_hat,
      family = family,
      se = se_hat,
      model = model_frame,
      terms = terms_obj,
      formula = formula,
      data = data,
      deviance_residuals = dev_res,
      fitted_values = lambda_hat * mu_hat,
      neg_log_likelihood = fit$value,
      convergence = fit$convergence,
      message = fit$message,
      null_deviance = null_deviance,
      residual_deviance = residual_deviance,
      df_null = df_null,
      df_residual = df_residual,
      k_max = k_max,
      call = match.call()
    ),
    class = "cpn"
  )
}

# Internal: a negative binomial size above this is effectively Poisson
size_limit <- 1000

# Internal: allowed truncation limits
check_k_range <- function(k_max, family) {
  upper <- if (family == "negbin") 500 else 100
  if (k_max < 10 || k_max > upper) {
    stop("k_max should be between 10 and ", upper)
  }
}

# Internal: Hessian of the negative log-likelihood. A size at the Poisson
# boundary carries no information and is held fixed (NA row and column)
cpn_hessian <- function(par, X, y, k_max, offset, family) { # nolint
  free <- seq_along(par)
  if (family == "negbin" && par[length(par)] > size_limit) {
    free <- free[-length(free)]
  }
  H <- matrix(NA_real_, length(par), length(par)) # nolint
  H[free, free] <- numDeriv::hessian( # nolint
    func = function(p) {
      full <- par
      full[free] <- p
      cpn_neg_log_likelihood(full, X, y, k_max = k_max, offset = offset,
                             family = family)
    },
    x = par[free]
  )
  list(H = H, free = free)
}

# Internal: standard errors from the numerical Hessian, NA if not available
cpn_standard_errors <- function(par, X, y, k_max, offset, # nolint
                                family = "poisson") {
  se <- rep(NA_real_, length(par))
  h <- tryCatch(
    cpn_hessian(par, X, y, k_max, offset, family),
    error = function(e) {
      warning("Failed to compute Hessian: ", e$message)
      NULL
    }
  )
  if (is.null(h)) return(se)
  H <- h$H[h$free, h$free, drop = FALSE] # nolint

  if (any(!is.finite(H))) {
    warning("Hessian contains non-finite values; SEs are not available.")
  } else if (any(eigen(H, symmetric = TRUE, only.values = TRUE)$values <= 0)) {
    warning("Hessian is not positive definite; SEs are not available.")
  } else {
    se[h$free] <- sqrt(diag(solve(H)))
  }
  se
}

# Internal: warn if the negative binomial fit is at the Poisson boundary
check_size_boundary <- function(size) {
  if (!is.null(size) && size > size_limit) {
    warning("size is very large: there is no sign of overdispersed counts; ",
            "consider family = \"poisson\"")
  }
}

# Internal: warn if k_max is too small. Truncation pulls the fitted lambda down,
# so the tail probability alone can miss a bad fit. Also compare with a much
# longer sum at the same estimates
check_k_max <- function(par, X, y, k_max, offset, lambda, value, # nolint
                        family = "poisson") {
  negbin <- family == "negbin"
  upper <- if (negbin) 500 else 100
  longer <- cpn_neg_log_likelihood(par, X, y, k_max = 2 * upper,
                                   offset = offset, family = family)
  tail <- if (negbin) {
    stats::pnbinom(k_max, size = par[length(par)], mu = lambda,
                   lower.tail = FALSE)
  } else {
    stats::ppois(k_max, lambda, lower.tail = FALSE)
  }
  if (any(tail > 0.01) || isTRUE(abs(value - longer) > 0.1)) {
    advice <- if (k_max < upper) {
      paste0("refit with k_max = ", upper, " and compare")
    } else {
      "consider a normal regression model"
    }
    warning("k_max = ", k_max, " may be too small and estimates may be ",
            "biased; ", advice)
  }
}

# Internal: reject responses and design matrices that cannot be fitted
check_model_data <- function(y, X) { # nolint
  if (!is.numeric(y) || !is.null(dim(y)) || any(!is.finite(y))) {
    stop("The response must be a numeric vector of finite values")
  }
  if (qr(X)$rank < ncol(X)) {
    stop("The design matrix is rank deficient: remove redundant predictors")
  }
}
