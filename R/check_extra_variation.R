#' Check for variation that the model does not capture
#'
#' Is there variation that the independent Compound Poisson-Normal model does
#' not capture well, in a way that a within-observation correlation would
#' explain? The function compares the fitted model with one in which any two
#' event sizes of the same observation have correlation \code{rho}, using a
#' likelihood ratio test of \code{rho = 0}.
#'
#' @param fit A \code{cpn} object.
#'
#' @return A data frame with the estimated \code{rho}, the likelihood ratio
#'   statistic \code{LR} and the \code{p_value}.
#'
#' @details A small p-value does not tell which assumption fails. Possible
#'   causes
#'   are:
#'   \itemize{
#'     \item dependence between event sizes within an observation,
#'     \item event counts that are not Poisson, such as rates that vary between
#'       otherwise similar observations,
#'     \item an omitted predictor of the event rate or the event size,
#'     \item event sizes that differ between observations,
#'     \item event sizes that are not normal.
#'   }
#'   A large p-value does not rule out any of these, because the test can miss
#'   them, especially in small samples. \code{rho} is a measure of lack of fit
#'   and should not be read as an estimated correlation unless the other causes
#'   can be excluded.
#'
#' @examples
#' dat <- simulate_cpn_data(200, beta = c(0.5, -0.3, 0.3))
#' fit <- cpn(y ~ x1 + x2, data = dat)
#' check_extra_variation(fit)
#'
#' @export
check_extra_variation <- function(fit) {
  if (!inherits(fit, "cpn")) stop("fit must be a cpn object")
  if (cpn_family(fit) != "poisson") {
    stop("check_extra_variation() supports only family = \"poisson\"")
  }
  if (fit$k_max < 2) stop("Refit with k_max of at least 2")
  mf <- fit$model
  X <- stats::model.matrix(attr(mf, "terms"), data = mf) # nolint
  y <- stats::model.response(mf)
  offset <- stats::model.offset(mf)
  if (is.null(offset)) offset <- 0
  s <- stats::sd(y)
  data <- list(X = X, y = y / s, offset = offset, k_max = fit$k_max)
  start <- unname(c(fit$coefficients, fit$mu / s, log(fit$sigma / s)))

  # Smallest correlation that is possible among k_max events
  lower <- -1 / (fit$k_max - 1) + 1e-4
  fit_from <- function(par, ...) {
    stats::optim(par, rho_nll, data = data, ..., method = "L-BFGS-B",
                 control = list(maxit = 1000, factr = 1e4))
  }
  null <- fit_from(start, rho = 0)
  alts <- lapply(c(lower / 2, 0, 0.3), function(r) {
    fit_from(c(null$par, r),
             lower = c(rep(-Inf, length(null$par)), lower),
             upper = c(rep(Inf, length(null$par)), 0.99))
  })
  alt <- alts[[which.min(vapply(alts, `[[`, numeric(1), "value"))]]
  lr <- max(0, 2 * (null$value - alt$value))

  data.frame(rho = alt$par[length(alt$par)], LR = lr,
             p_value = stats::pchisq(lr, 1, lower.tail = FALSE))
}

# Internal: negative log-likelihood with correlated event sizes. The last
# element of theta is rho, unless rho is given
rho_nll <- function(theta, data, rho = NULL) {
  p <- ncol(data$X)
  if (is.null(rho)) rho <- theta[p + 3]
  lambda <- as.vector(exp(data$X %*% theta[seq_len(p)] + data$offset))
  zero <- data$y == 0
  nz <- which(!zero)
  k <- rep(seq_len(data$k_max), each = length(nz))
  sd <- exp(theta[p + 2]) * sqrt(k * (1 + (k - 1) * rho))
  terms <- matrix(
    stats::dpois(k, lambda[nz], log = TRUE) +
      stats::dnorm(data$y[nz], k * theta[p + 1], sd, log = TRUE),
    nrow = length(nz)
  )
  top <- terms[cbind(seq_along(nz), max.col(terms, ties.method = "first"))]
  value <- sum(lambda[zero]) - sum(top + log(rowSums(exp(terms - top))))
  if (is.finite(value)) value else 1e10
}
