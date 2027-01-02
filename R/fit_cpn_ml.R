# Internal: multi-start maximum likelihood for the CPN model.
# Returns parameters on the natural scale: c(beta, mu, sigma), followed by the
# size for the negative binomial.
fit_cpn_ml <- function(X, y, k_max, mu_init = NULL, sigma_init = NULL, # nolint
                       offset = rep(0, nrow(X)), family = "poisson") {
  p <- ncol(X)
  negbin <- family == "negbin"

  # Work with y / s so that the optimizer does not depend on the units of y
  s <- stats::sd(y)
  if (!is.finite(s) || s == 0) stop("y must not be constant")
  z <- y / s

  objective <- function(theta) {
    # exp() keeps sigma and size positive
    par <- c(theta[seq_len(p + 1)], exp(theta[-seq_len(p + 1)]))
    if (!all(is.finite(par))) return(Inf)
    # Beyond this the likelihood is flat: size is effectively infinite
    if (negbin && par[p + 3] > 10 * size_limit) return(Inf)
    value <- cpn_neg_log_likelihood(par, X, z, k_max = k_max,
                                    offset = offset, family = family)
    if (is.finite(value)) value else Inf
  }

  # Moment-based starting values: P(Y = 0) = exp(-lambda),
  # E[Y] = lambda * mu, Var(Y) = lambda * (mu^2 + sigma^2)
  p0 <- mean(y == 0)
  lambda0 <- if (p0 > 0 && p0 < 1) -log(p0) else 1

  start_from <- function(m, size = NULL) {
    # For the negative binomial, P(Y = 0) = (size / (size + lambda))^size
    base <- if (negbin && p0 > 0 && p0 < 1) {
      size * (p0^(-1 / size) - 1)
    } else {
      lambda0
    }
    lambda <- min(base * m, k_max / 2)
    mu <- if (is.null(mu_init)) mean(z) / lambda else mu_init / s
    sigma <- if (is.null(sigma_init)) {
      sqrt(max(stats::var(z) / lambda - mu^2, 0.05))
    } else {
      max(sigma_init / s, 1e-3)
    }
    beta <- qr.coef(qr(X), rep(log(lambda / mean(exp(offset))), nrow(X)))
    c(beta, mu, log(sigma), if (negbin) log(size))
  }

  run_nm <- function(start) {
    stats::optim(start, objective, method = "Nelder-Mead",
                 control = list(maxit = 5000, reltol = 1e-10))
  }

  starts <- expand.grid(m = c(0.5, 1, 2), size = if (negbin) c(0.7, 5) else 1)
  fits <- Map(function(m, size) {
    tryCatch(run_nm(start_from(m, size)), error = function(e) NULL)
  }, starts$m, starts$size)
  fits <- Filter(function(f) !is.null(f) && is.finite(f$value), fits)
  if (length(fits) == 0) stop("Optimization failed from all starting values")
  best <- fits[[which.min(vapply(fits, `[[`, numeric(1), "value"))]]

  # Nelder-Mead can stall on a collapsed simplex: restart from the best point
  # (which builds a new simplex) until the fit stops improving
  stable <- FALSE
  for (i in seq_len(20)) {
    new <- run_nm(best$par)
    gain <- best$value - new$value
    if (gain >= 0) best <- new
    if (gain < 1e-6 && best$convergence == 0) {
      stable <- TRUE
      break
    }
  }
  convergence <- if (stable) 0L else 1L
  message <- if (stable) "stable after restarts" else "still improving"
  if (!stable) warning("cpn() did not converge: ", message)

  theta <- best$par
  list(
    par = unname(c(theta[seq_len(p)], theta[p + 1] * s,
                   exp(theta[p + 2]) * s, if (negbin) exp(theta[p + 3]))),
    convergence = convergence,
    message = message
  )
}
