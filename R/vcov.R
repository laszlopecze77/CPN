#' Variance-Covariance Matrix for a CPN Model
#'
#' Computes the variance-covariance matrix of parameter estimates from a fitted
#' Compound Poisson-Normal (CPN) regression model using the numerical Hessian
#' of the negative log-likelihood.
#'
#' @param object An object of class \code{"cpn"} returned
#' by the \code{\link{cpn}} function.
#' @param ... Additional arguments (currently unused).
#'
#' @return A variance-covariance matrix of the model parameters. Rows and
#' columns are named
#' according to the model parameters (regression coefficients, \code{mu},
#' and \code{sigma}).
#' If the Hessian is singular, contains \code{NA} values, or is otherwise
#' invalid, a matrix
#' of \code{NA} values is returned with an appropriate warning.
#'
#' @details
#' The Hessian matrix of the negative log-likelihood is computed using
#' numerical finite differences
#' (via the \code{\link[numDeriv]{hessian}} function). The variance-covariance
#' matrix is then obtained
#' by inverting this Hessian. The result reflects local curvature and can be
#' used to compute standard
#' errors and confidence intervals for the parameters.
#'
#' @seealso \code{\link{cpn}}, \code{\link{summary.cpn}},
#'  \code{\link[numDeriv]{hessian}}
#'
#' @examples
#' set.seed(123)
#' df <- data.frame(x = rnorm(100))
#' df$y <- sapply(exp(0.5 * df$x), function(lam) {
#'   k <- rpois(1, lam)
#'   if (k == 0) return(0)
#'   sum(rnorm(k, mean = 1, sd = 1))
#' })
#' fit <- cpn(y ~ x, data = df)
#' vcov(fit)
#'
#' @importFrom numDeriv hessian
#' @export
vcov.cpn <- function(object, ...) {
  # Full parameter vector (coefficients, mu, sigma and, if present, size)
  full_params <- c(object$coefficients, object$mu, object$sigma, object$size)
  family <- if (is.null(object$size)) "poisson" else "negbin"

  # Compute Hessian
  offset <- stats::model.offset(object$model)
  if (is.null(offset)) offset <- 0
  h <- cpn_hessian(
    full_params,
    X = stats::model.matrix(object$terms, object$model),   # nolint
    y = stats::model.response(object$model),
    k_max = object$k_max,
    offset = offset,
    family = family
  )
  H <- h$H[h$free, h$free, drop = FALSE] # nolint

  # Check Hessian validity
  if (any(!is.finite(H)) ||
        any(eigen(H, symmetric = TRUE, only.values = TRUE)$values <= 0)) {
    warning("Hessian is not positive definite; vcov not available.")
    return(matrix(NA_real_, nrow = length(full_params),
                  ncol = length(full_params),
                  dimnames = list(names(full_params), names(full_params))))
  }

  # Return named variance-covariance matrix
  V <- matrix(NA_real_, length(full_params), length(full_params)) # nolint
  V[h$free, h$free] <- solve(H) # nolint
  dimnames(V) <- list(names(full_params), names(full_params))  # nolint
  V
}
