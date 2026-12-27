#' Compute Akaike Information Criterion (AIC) for a CPN Model
#'
#' Calculates the AIC for a fitted Compound Poisson-Normal (CPN) model.
#'
#' @param object An object of class \code{"cpn"}, typically produced by a CPN
#' model fitting function.
#' @param ... Additional arguments (currently unused).
#' @param k Numeric penalty per parameter; the default is \code{2},
#' corresponding to the traditional AIC.
#'
#' @return A numeric value representing the AIC of the model.
#'
#' @seealso \code{\link{logLik}}, \code{\link{BIC}}, \code{\link{AIC}}
#'
#' @export

AIC.cpn <- function(object, ..., k = 2) {
  models <- list(object, ...)
  n_par <- vapply(models, function(m) length(m$se), integer(1))
  nll <- vapply(models, function(m) m$neg_log_likelihood, numeric(1))
  aic <- k * n_par + 2 * nll
  if (length(models) == 1L) return(aic)
  labels <- vapply(as.list(substitute(list(object, ...)))[-1], deparse1, "")
  data.frame(df = n_par, AIC = aic, row.names = make.unique(labels))
}
