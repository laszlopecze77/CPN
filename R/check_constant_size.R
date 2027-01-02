#' Check the assumption of a common event size
#'
#' \code{cpn()} lets predictors change only the event rate. For each predictor,
#' this function compares that model with one in which the mean (\code{mu}) and
#' standard deviation (\code{sigma}) of the event size also depend on the
#' predictor, using a likelihood ratio test.
#'
#' @param fit A \code{cpn} object with at least one predictor.
#'
#' @return A data frame with one row per predictor: the likelihood ratio
#'   statistic, its degrees of freedom, the p-value, the Holm-adjusted p-value,
#'   and the ranges of \code{mu} and \code{sigma} estimated when they are
#'   allowed to vary.
#'
#' @details A small p-value is evidence that the event size is not common. A
#'   large p-value does not show that it is: the test has little power in small
#'   samples. The p-values rely on a large-sample approximation. Predictors are
#'   examined one at a time, and only linear trends in \code{mu} and
#'   \code{log(sigma)} are tested for numeric predictors.
#'
#' @examples
#' dat <- simulate_cpn_data(200, beta = c(0.5, -0.3, 0.3))
#' fit <- cpn(y ~ x1 + x2, data = dat)
#' check_constant_size(fit)
#'
#' @export
check_constant_size <- function(fit) {
  if (!inherits(fit, "cpn")) stop("fit must be a cpn object")
  if (cpn_family(fit) != "poisson") {
    stop("check_constant_size() supports only family = \"poisson\"")
  }
  mf <- fit$model
  factors <- attr(attr(mf, "terms"), "factors")
  if (length(factors) == 0) stop("The model has no predictors to check")
  vars <- rownames(factors)[rowSums(factors) > 0]

  X <- stats::model.matrix(attr(mf, "terms"), data = mf) # nolint
  y <- stats::model.response(mf)
  offset <- stats::model.offset(mf)
  if (is.null(offset)) offset <- 0
  s <- stats::sd(y)
  data <- list(X = X, y = y / s, offset = offset, k_max = fit$k_max)
  start <- unname(c(fit$coefficients, fit$mu / s, log(fit$sigma / s)))

  null <- size_fit(start, data, matrix(0, length(y), 0))
  rows <- lapply(vars, function(v) size_test(v, mf[[v]], data, null, s))
  out <- do.call(rbind, rows)
  out$p_holm <- stats::p.adjust(out$p_value, method = "holm")
  out[c("variable", "LR", "df", "p_value", "p_holm", "mu_range",
        "sigma_range")]
}

# Internal: negative log-likelihood when mu and sigma depend on the columns of Z
size_nll <- function(theta, data, Z) { # nolint
  p <- ncol(data$X)
  q <- ncol(Z)
  lambda <- as.vector(exp(data$X %*% theta[seq_len(p)] + data$offset))
  mu <- theta[p + 1] + as.vector(Z %*% theta[p + 2 + seq_len(q)])
  sigma <- exp(theta[p + 2] + as.vector(Z %*% theta[p + 2 + q + seq_len(q)]))

  zero <- data$y == 0
  nz <- which(!zero)
  k <- rep(seq_len(data$k_max), each = length(nz))
  terms <- matrix(
    stats::dpois(k, lambda[nz], log = TRUE) +
      stats::dnorm(data$y[nz], k * mu[nz], sqrt(k) * sigma[nz], log = TRUE),
    nrow = length(nz)
  )
  top <- terms[cbind(seq_along(nz), max.col(terms, ties.method = "first"))]
  value <- sum(lambda[zero]) - sum(top + log(rowSums(exp(terms - top))))
  if (is.finite(value)) value else 1e10
}

# Internal: minimise size_nll from the given start, then polish
size_fit <- function(start, data, Z) { # nolint
  best <- stats::optim(start, size_nll, data = data, Z = Z, method = "BFGS",
                       control = list(maxit = 1000, reltol = 1e-10))
  for (i in 1:2) {
    nm <- stats::optim(best$par, size_nll, data = data, Z = Z,
                       control = list(maxit = 3000, reltol = 1e-10))
    best <- stats::optim(nm$par, size_nll, data = data, Z = Z, method = "BFGS",
                         control = list(maxit = 1000, reltol = 1e-10))
  }
  best
}

# Internal: likelihood ratio test for one predictor
size_test <- function(name, x, data, null, s) {
  Z <- stats::model.matrix(~x)[, -1, drop = FALSE] # nolint
  if (is.numeric(x)) Z <- scale(Z) # nolint
  q <- ncol(Z)
  alt <- size_fit(c(null$par, rep(0, 2 * q)), data, Z)
  lr <- max(0, 2 * (null$value - alt$value))

  p <- ncol(data$X)
  mu <- alt$par[p + 1] + Z %*% alt$par[p + 2 + seq_len(q)]
  sigma <- exp(alt$par[p + 2] + Z %*% alt$par[p + 2 + q + seq_len(q)])
  span <- function(v) paste(signif(range(v) * s, 3), collapse = " to ")

  data.frame(
    variable = name, LR = lr, df = 2 * q,
    p_value = stats::pchisq(lr, 2 * q, lower.tail = FALSE),
    mu_range = span(mu), sigma_range = span(sigma)
  )
}
