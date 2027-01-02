#' Analysis of Deviance for CPN Models
#'
#' Computes an analysis of deviance table for objects of class `cpn`, either:
#' 1. sequentially by model terms (Type I ANOVA) when one model is supplied, or
#' 2. by comparing two or more nested models.
#'
#' @param object An object of class `cpn`, typically the result of a call
#'   to [cpn()].
#' @param ... Optional additional objects of class `cpn` for model comparison.
#'
#' The \code{Deviance} column is the likelihood ratio statistic
#' (twice the change in log-likelihood). Because \code{mu} and \code{sigma}
#' are re-estimated in every model, it differs from the change in
#' \code{Resid. Dev}.
#'
#' @return An object of class `"anova"` inheriting from `"data.frame"`,
#' containing:
#' - If one model is provided: sequential deviance table by added terms.
#' - If multiple models are provided: deviance comparison between models.
#'
#' @details
#' When a single model is supplied, this function refits the model with terms
#' added sequentially and reports the change in residual deviance. Every refit
#' uses the observations of the full model, so rows with missing values in any
#' of its variables are left out throughout.
#'
#' When multiple models are supplied, they are assumed to be nested and ordered
#' by increasing complexity (based on residual degrees of freedom). The function
#' then compares their deviances using chi-squared tests. All models must have
#' been fitted to the same observations, otherwise an error is raised.
#'
#' @examples
#' # Simulated data
#' set.seed(123)
#' data <- simulate_cpn_data()
#'
#' # Sequential analysis of deviance
#' fit <- cpn(y ~ x1 + x2, data = data)
#' anova(fit)
#'
#' # Model comparison
#' fit1 <- cpn(y ~ x1, data = data)
#' fit2 <- cpn(y ~ x1 + x2, data = data)
#' anova(fit1, fit2)
#'
#' @export
anova.cpn <- function(object, ...) {
  if (length(list(...)) > 0) {
    # Model comparison
    h_anova_comp(object, ...)
  } else {
    # Sequential analysis of deviance
    h_anova_seq(object)
  }
}

#' Helper function: Analysis of Deviance for Comparison of CPN Models
#'
#' Computes an analysis of deviance table for objects of class `cpn`,
#' by comparing two or more nested models.
#'
#' @param ... `cpn` models to compare.
#'
#' @return An object of class `"anova"` inheriting from `"data.frame"`,
#'   containing sequential deviance table by added terms.
#'
#' @details
#' The multiple supplied models are assumed to be nested and ordered
#' by increasing complexity (based on residual degrees of freedom). The function
#' then compares their deviances using chi-squared tests.
#'
#' @noRd
h_anova_comp <- function(...) {
  models <- list(...)

  # Check all inputs are of class "cpn"
  if (!all(sapply(models, inherits, "cpn"))) {
    stop("All inputs must be of class 'cpn'")
  }

  # Extract and order by residual df (increasing model complexity)
  df_res <- sapply(models, function(m) m$df_residual)
  dev <- sapply(models, function(m) m$residual_deviance)
  nll <- sapply(models, function(m) m$neg_log_likelihood)
  n_models <- length(models)

  # A likelihood ratio test needs the same observations in every model
  n_obs <- vapply(models, function(m) nrow(m$model), integer(1))
  if (length(unique(n_obs)) > 1) {
    stop("Models were fitted to different numbers of observations (",
         paste(n_obs, collapse = ", "), "): refit them on the same data")
  }
  rows_used <- lapply(models, function(m) rownames(m$model))
  if (length(unique(rows_used)) > 1) {
    stop("Models were fitted to different observations: ",
         "refit them on the same data")
  }

  ord <- order(df_res)
  models <- models[ord]
  df_res <- df_res[ord]
  dev <- dev[ord]
  nll <- nll[ord]

  # Compute differences and p-values
  df_diff <- c(NA, diff(df_res))
  # Likelihood ratio statistic. It is not the difference in residual deviance,
  # because mu and sigma are re-estimated in every model
  dev_diff <- c(NA, 2 * diff(nll))
  families <- vapply(models, cpn_family, character(1))
  p_vals <- c(NA, comparison_p_values(dev_diff[-1], df_diff[-1], families))

  # Build comparison table
  structure(
    data.frame(
      Model = paste0("Model ", seq_len(n_models)),
      `Resid. Df` = df_res,
      `Resid. Dev` = dev,
      Df = df_diff,
      Deviance = dev_diff,
      `Pr(>Chi)` = p_vals,
      check.names = FALSE
    ),
    class = c("anova.cpn", "data.frame")
  )
}

# Internal: the count distribution of a fitted model
cpn_family <- function(x) if (is.null(x$family)) "poisson" else x$family

# Internal: p-values for successive models, ordered from the largest to the
# smallest. Poisson is the negative binomial
# with infinite size, on the boundary of the parameter space, so going from one
# to the other uses an equal mixture of chi-squared with df - 1 and df
comparison_p_values <- function(statistic, df, families) {
  larger <- families[-length(families)]
  smaller <- families[-1]
  if (any(larger == "poisson" & smaller == "negbin")) {
    stop("A Poisson model cannot be larger than a negative binomial model")
  }
  p <- stats::pchisq(statistic, df, lower.tail = FALSE)
  boundary <- larger == "negbin" & smaller == "poisson"
  statistic <- pmax(statistic[boundary], 0)
  fewer <- ifelse(df[boundary] > 1,
                  stats::pchisq(statistic, df[boundary] - 1,
                                lower.tail = FALSE),
                  as.numeric(statistic == 0))
  p[boundary] <- 0.5 * (fewer + p[boundary])
  p
}

# The data for sequential refits: only the observations used in the full model,
# so that a term with missing values cannot change the sample between steps
h_anova_data <- function(x) {
  omitted <- attr(x$model, "na.action")
  if (is.null(omitted)) return(x$data)
  data <- if (is.data.frame(x$data)) {
    x$data
  } else {
    stats::get_all_vars(x$formula, data = x$data)
  }
  data[-as.integer(omitted), , drop = FALSE]
}

#' Helper function: Sequential Analysis of Deviance for CPN Models
#'
#' Computes an analysis of deviance table for objects of class `cpn`,
#' sequentially by model terms (Type I ANOVA) when one model is supplied, or
#'
#' @param x a `cpn` model.
#'
#' @return An object of class `"anova"` inheriting from `"data.frame"`,
#'   containing deviance comparison between models.
#'
#' @details
#' This function refits the model with terms added sequentially and reports the
#' change in residual deviance.
#'
#' @noRd
h_anova_seq <- function(x) {

  terms_obj <- stats::terms(x)
  term_labels <- attr(terms_obj, "term.labels")

  if (length(term_labels) == 0) {
    warning("Model contains only an intercept. No terms to test.")
    return(invisible(NULL))
  }

  response <- as.character(attr(terms_obj, "variables"))[2]
  data <- h_anova_data(x)

  # Offsets are not terms, so they have to be kept in every refit
  offsets <- vapply(
    attr(terms_obj, "offset"),
    function(i) deparse1(attr(terms_obj, "variables")[[i + 1]]),
    character(1)
  )

  # Intercept-only model
  null_formula <- stats::reformulate(c("1", offsets), response)
  environment(null_formula) <- environment(x$formula)
  fit_prev <- cpn(null_formula, data = data, k_max = x$k_max,
                  family = cpn_family(x))
  dev_prev <- fit_prev$residual_deviance
  df_prev <- fit_prev$df_residual
  nll_prev <- fit_prev$neg_log_likelihood

  rows <- list()
  rows[[1]] <- list(
    Term = "NULL",
    Df = NA,
    Deviance = NA,
    `Resid. Df` = df_prev,
    `Resid. Dev` = dev_prev,
    `Pr(>Chi)` = NA
  )

  for (i in seq_along(term_labels)) {
    term <- term_labels[i]
    current_formula <- stats::reformulate(
      c(term_labels[1:i], offsets), response
    )
    environment(current_formula) <- environment(x$formula)
    fit_curr <- cpn(current_formula, data = data, k_max = x$k_max,
                    family = cpn_family(x))

    dev_curr <- fit_curr$residual_deviance
    df_curr <- fit_curr$df_residual

    df_diff <- df_prev - df_curr
    dev_diff <- 2 * (nll_prev - fit_curr$neg_log_likelihood)
    p_val <- if (!is.na(df_diff) && df_diff > 0) {
      stats::pchisq(dev_diff, df = df_diff, lower.tail = FALSE)
    } else {
      NA
    }

    rows[[i + 1]] <- list(
      Term = term,
      Df = df_diff,
      Deviance = dev_diff,
      `Resid. Df` = df_curr,
      `Resid. Dev` = dev_curr,
      `Pr(>Chi)` = p_val
    )

    nll_prev <- fit_curr$neg_log_likelihood
    df_prev <- df_curr
  }

  rows_list <- lapply(rows, function(row) {
    as.data.frame(row, check.names = FALSE)
  })

  structure(
    do.call(rbind, rows_list),
    rownames = NULL,
    class = c("anova.cpn", "data.frame")
  )
}

#' @export
print.anova.cpn <- function(x, digits = max(4, getOption("digits") - 2), ...) {
  signif_stars <- if ("Pr(>Chi)" %in% names(x)) {
    stats::symnum(x$`Pr(>Chi)`,
                  corr = FALSE, na = FALSE,
                  cutpoints = c(0, 0.001, 0.01, 0.05, 0.1, 1),
                  symbols = c("***", "**", "*", ".", " "))
  } else {
    NULL
  }

  out <- data.frame(x, stringsAsFactors = FALSE, check.names = FALSE)

  if (!is.null(signif_stars)) {
    out$Signif <- signif_stars
  }

  # Convert NAs to empty strings (only for display)
  out_print <- out
  out_print[] <- lapply(out_print, function(col) {
    if (is.numeric(col)) {
      ifelse(is.na(col), "", formatC(col, digits = digits, format = "g"))
    } else {
      ifelse(is.na(col), "", as.character(col))
    }
  })

  print(out_print, right = TRUE, row.names = FALSE, ...)

  if (!is.null(signif_stars)) {
    cat("---\n")
    cat("Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1\n")
  }

  invisible(x)
}
