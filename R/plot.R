#' Plot Diagnostics for a CPN Model
#'
#' Generates diagnostic plots for a fitted Compound Poisson-Normal (CPN) model
#' object.
#' Options include a residuals vs fitted values plot and a Q-Q plot of the
#' deviance residuals.
#'
#' @param x An object of class \code{"cpn"}, typically resulting from a CPN
#' model fitting function.
#' @param which A character string specifying the type of plot to produce.
#'   Options are \code{"residuals"} (default) for a residuals vs fitted values
#'   plot,
#'   and \code{"qq"} for a Q-Q plot of deviance residuals.
#' @param ... Additional graphical parameters passed to the underlying plotting
#' functions.
#'
#' @details
#' The residuals vs fitted plot helps assess non-linearity, unequal error
#' variances, and outliers.
#' The Q-Q plot checks for normality of deviance residuals.
#'
#' @return This function is called for its side effects and does not return a
#' value.
#'
#' @seealso \code{\link{residuals.cpn}}, \code{\link{fitted.cpn}}
#'
#' @export

plot.cpn <- function(x, which = c("residuals", "qq"), ...) {
  which <- match.arg(which)
  if (which == "residuals") {
    plot(x$fitted_values, x$deviance_residuals,
         xlab = "Fitted values",
         ylab = "Deviance residuals",
         main = "Residuals vs Fitted")
    graphics::abline(h = 0, col = "red", lty = 2)
  } else if (which == "qq") {
    stats::qqnorm(x$deviance_residuals)
    stats::qqline(x$deviance_residuals, col = "red")
  }
}

#' Plot Posterior Distributions of Expected Means from bCPN Model
#'
#' Plots posterior density estimates of the \code{Expected} parameter(s)
#' from an MCMC output of the \code{bcpn} function.
#'
#' @param x A \code{bcpn} object, as returned by \code{bcpn}.
#' @param param_names Character vector of parameter names to plot. Defaults to
#'   all \code{Expected} parameters found.
#' @param col Colors for the density lines.
#'    Default is \code{c("skyblue", "salmon")}.
#' @param lwd Line width for density lines. Default is 2.
#' @param add_medians Logical indicating whether to add median vertical lines.
#'    Default TRUE.
#' @param ... Additional graphical parameters passed to \code{plot}.
#'
#' @importFrom graphics abline legend lines text
#' @return No return value, called for its side effect of drawing a plot.
#'
#' @export
plot.bcpn <- function(x,
                      param_names = NULL,
                      col = c("skyblue", "salmon"),
                      lwd = 2,
                      add_medians = TRUE,
                      ...) {

  mcmc_mat <- as.matrix(x)

  # Detect both scalar and vector 'Expected'
  available_params <- grep("^Expected(\\[|$)", colnames(mcmc_mat), value = TRUE)

  if (length(available_params) == 0) {
    stop("No 'Expected' parameters found in MCMC output.")
  }

  if (is.null(param_names)) {
    param_names <- available_params
  } else {
    if (!all(param_names %in% available_params)) {
      stop("Some param_names not found in MCMC output.")
    }
  }

  n_params <- length(param_names)

  if (n_params == 1) {
    # Single Expected parameter (scalar or Expected[1])
    param1 <- mcmc_mat[, param_names[1]]
    dens1 <- stats::density(param1)
    median1 <- stats::median(param1)

    plot(dens1, col = col[1], lwd = lwd,
         xlab = "Expected Value",
         ylab = "Density",
         main = "Posterior Distribution of the Mean",
         ...)

    if (add_medians) {
      graphics::abline(v = median1, col = col[1], lwd = 2, lty = 2)
      graphics::text(median1, 0, labels = round(median1, 2),
                     col = col[1], pos = 4, srt = 45)
    }

    graphics::legend("topright", legend = param_names[1],
                     col = col[1], lwd = lwd, bty = "n")

  } else if (n_params >= 2) {
    # At least two Expected parameters (e.g., two-level factor model)
    param1 <- mcmc_mat[, param_names[1]]
    param2 <- mcmc_mat[, param_names[2]]

    dens1 <- stats::density(param1)
    dens2 <- stats::density(param2)

    median1 <- stats::median(param1)
    median2 <- stats::median(param2)

    ymax <- max(dens1$y, dens2$y)

    plot(dens1, col = col[1], lwd = lwd,
         xlab = "Expected Value",
         ylab = "Density",
         main = "Posterior Distributions of the Means",
         ylim = c(0, ymax * 1.1),
         ...)

    lines(dens2, col = col[2], lwd = lwd)

    if (add_medians) {
      graphics::abline(v = median1, col = col[1], lwd = 2, lty = 2)
      graphics::abline(v = median2, col = col[2], lwd = 2, lty = 2)

      graphics::text(median1, 0, labels = round(median1, 2),
                     col = col[1], pos = 4, srt = 45)
      graphics::text(median2, 0, labels = round(median2, 2),
                     col = col[2], pos = 4, srt = 45)
    }

    graphics::legend("topright", legend = param_names[1:2],
                     col = col[1:2], lwd = lwd, bty = "n")
  } else {
    stop("Unexpected number of 'Expected' parameters found.")
  }
}
