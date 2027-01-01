#' Predict Method for CPN Model Objects
#'
#' Computes predictions from a fitted Compound Poisson-Normal (CPN) regression
#' model. Supports predictions on the link, rate, or response scale, with
#' optional confidence intervals.
#'
#' @param object An object of class `cpn`, typically the result of a call to a
#' function fitting a Compound Poisson-Normal regression model.
#' @param newdata An optional data frame in which to look for variables
#' with which to predict. If omitted, the original model data is used.
#' @param type Type of prediction: \code{"link"} returns the linear
#' predictor \eqn{\eta = X\beta}; \code{"rate"} returns \eqn{\exp(\eta)};
#' \code{"response"} returns the mean response
#' \eqn{E[Y] = \mu \cdot \exp(\eta)}.
#' @param interval Type of interval calculation. Either \code{"none"} (default)
#' or \code{"confidence"} for confidence intervals around the predicted values.
#' @param level Confidence level for the interval. Defaults to 0.95.
#' @param ... Further arguments passed to or from other methods (not currently
#' used).
#'
#' @return If \code{interval = "none"}, returns a numeric vector of predicted
#' values on the specified scale. If \code{interval = "confidence"}, returns a
#' data frame with columns:
#' \describe{
#'   \item{\code{fit}}{Predicted value}
#'   \item{\code{lwr}}{Lower bound of the confidence interval}
#'   \item{\code{upr}}{Upper bound of the confidence interval}
#' }
#'
#' @details For predictions on the response scale with confidence intervals,
#' the standard errors of both the linear predictor and the estimated \code{mu}
#' parameter are combined using the delta method.
#'
#' Factor levels in \code{newdata} are aligned to match those used in the
#' original model fit, and unknown levels are an error. There is one prediction
#' per row of \code{newdata}; rows with missing predictors give \code{NA}.
#'
#' @seealso \code{\link{cpn}}, \code{\link{vcov}}, \code{\link{model.matrix}},
#'   \code{\link{predict}}
#'
#' @examples
#' set.seed(123)
#' data <- simulate_cpn_data()
#'
#' fit <- cpn(y ~ x1 + x2, data = data)
#' predict(fit, type = "response", interval = "confidence")
#'
#' @export
predict.cpn <- function(object,
                        newdata = NULL,
                        type = c("link", "rate", "response"),
                        interval = c("none", "confidence"),
                        level = 0.95,
                        ...) {
  type <- match.arg(type)
  interval <- match.arg(interval)
  terms_noy <- delete.response(object$terms)

  design <- predict_design(object, terms_noy, newdata)
  X <- design$X # nolint
  offset <- design$offset

  beta_hat <- object$coefficients
  eta <- as.vector(X %*% beta_hat) + offset
  mu_hat <- object$mu
  z <- qnorm(1 - (1 - level) / 2)

  if (interval == "none") {
    if (type == "link") return(eta)
    if (type == "rate") return(exp(eta))
    if (type == "response") return(mu_hat * exp(eta))
  }

  # Confidence intervals
  V_full <- vcov(object)  # nolint
  beta_names <- names(beta_hat)
  V_beta <- V_full[beta_names, beta_names, drop = FALSE] # nolint
  se_eta <- sqrt(rowSums((X %*% V_beta) * X))

  if (type == "link") {
    lwr <- eta - z * se_eta
    upr <- eta + z * se_eta
    return(data.frame(fit = eta, lwr = lwr, upr = upr))
  }

  if (type == "rate") {
    lwr <- exp(eta - z * se_eta)
    upr <- exp(eta + z * se_eta)
    return(data.frame(fit = exp(eta), lwr = lwr, upr = upr))
  }

  # Response scale with delta method
  exp_eta <- exp(eta)
  fit <- mu_hat * exp_eta
  grad <- cbind(X * fit, exp_eta) # derivatives for beta and mu
  keep <- c(beta_names, "mu")
  se_fit <- sqrt(rowSums((grad %*% V_full[keep, keep]) * grad))
  lwr <- fit - z * se_fit
  upr <- fit + z * se_fit

  data.frame(fit = fit, lwr = lwr, upr = upr)
}

# Internal: design matrix and offset for predict.cpn(). Rows of newdata with
# missing values are kept, so that predictions stay aligned with the input
predict_design <- function(object, terms_noy, newdata) {
  if (is.null(newdata)) {
    mf <- object$model
  } else {
    for (v in intersect(names(object$model), names(newdata))) {
      if (is.factor(object$model[[v]])) {
        known <- levels(object$model[[v]])
        values <- as.character(newdata[[v]])
        unknown <- setdiff(values[!is.na(values)], known)
        if (length(unknown) > 0) {
          stop("Unknown level(s) of factor ", v, " in newdata: ",
               paste(unknown, collapse = ", "))
        }
        newdata[[v]] <- factor(values, levels = known,
                               ordered = is.ordered(object$model[[v]]))
      }
    }
    mf <- stats::model.frame(
      terms_noy, data = newdata, na.action = stats::na.pass,
      xlev = stats::.getXlevels(object$terms, object$model)
    )
  }
  X <- stats::model.matrix(terms_noy, data = mf, # nolint
                           contrasts.arg = attr(object$model, "contrasts"))
  offset <- stats::model.offset(mf)
  if (is.null(offset)) offset <- 0
  list(X = X, offset = offset)
}
