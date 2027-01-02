#' Bayesian Compound Poisson-Normal (bCPN) Regression Model
#'
#' Fits a Bayesian Compound Poisson-Normal regression model using JAGS.
#' Supports intercept-only or single binary factor models.
#'
#' @param formula A formula specifying the model. Must be either intercept-only
#'   (`y ~ 1`) or contain exactly one binary factor (`y ~ factor`).
#' @param data A data frame containing the variables in the model.
#' @param n_iter Integer. Number of MCMC iterations to run after burn-in.
#'   Default is 20,000.
#' @param burn_in Integer. Number of MCMC burn-in iterations. Default is 5,000.
#' @param n_chains Integer. Number of MCMC chains. Default is 1.
#' @param k_max Deprecated and ignored. It is kept so that older code still
#'   runs, and will be removed in a future release.
#' @param priors A named list specifying prior distributions as JAGS model
#'   strings. Defaults are:
#'   \itemize{
#'     \item \code{beta_0}: prior for intercept (default:
#'           \code{"dnorm(0, 0.000001)"})
#'     \item \code{beta_1}: prior for factor levels (default:
#'           \code{"dnorm(0, 0.00001)"})
#'     \item \code{mu}: prior for normal mean (default:
#'           \code{"dnorm(0, 0.000000001)"})
#'     \item \code{sigma}: prior for normal sd (default:
#'           \code{"dgamma(0.01, 0.01)"})
#'   }
#'   The priors for \code{mu} and \code{sigma} apply to \code{y / sd(y)},
#'   not to \code{y} in its original units.
#'
#' @param seed Optional single integer. With the same seed, data, arguments and
#'   software versions, the results are identical. The state of R's random
#'   number generator is not changed.
#'
#' @return An \code{mcmc.list} object from the \code{coda} package containing
#'   posterior samples for monitored parameters (including \code{mu},
#'   \code{sigma}, \code{Expected}, and \code{Diff} if applicable).
#'
#' @details
#' The model assumes the response follows a Compound Poisson-Normal
#' distribution where the count variable \(X\) is Poisson-distributed with a
#' log-linear model for its rate parameter, and the observations \(y\) are
#' normal with mean \(\eqn{\mu} X\) and variance \(\eqn{\sigma}^2 X\) (with a
#' large variance if \(X=0\)).
#'
#' The model is fitted to \code{y / sd(y)} and the samples are converted back,
#' so the results do not depend on the units of \code{y}.
#'
#' The counts are sampled by JAGS, so no truncation of the Poisson
#' distribution is needed. Starting values are based on the moments of
#' \code{y}. Check convergence, for example with several chains and
#' \code{coda::gelman.diag}.
#'
#' A warning is given if \code{mu} has an effective sample size below 100, or,
#' with several chains, an R-hat above 1.1. This is common when the Poisson
#' mean is large.
#'
#' Only models with an intercept or a single binary factor are supported.
#'
#' @examples
#' testdata <- simulate_cpn_data()
#' fit <- bcpn(y ~ x1, data = testdata, n_iter = 20000)
#' summary(fit)
#'
#' @importFrom rjags jags.model coda.samples
#' @importFrom stats as.formula model.frame model.response terms update
#' @export
bcpn <- function(formula,
                 data,
                 n_iter = 20000,
                 burn_in = 5000,
                 n_chains = 1,
                 k_max = NULL,
                 priors = list(
                   beta_0 = "dnorm(0, 0.000001)",
                   beta_1 = "dnorm(0, 0.00001)",
                   mu = "dnorm(0, 0.000000001)",
                   sigma = "dgamma(0.01, 0.01)"
                 ),
                 seed = NULL) {

  stopifnot(
    inherits(formula, "formula"),
    is.data.frame(data)
  )

  if (!is.null(k_max)) {
    warning("k_max is deprecated in bcpn() and is ignored")
  }

  formula <- stats::as.formula(formula, env = parent.frame())
  mf <- stats::model.frame(formula = formula, data = data)
  y <- stats::model.response(mf)

  terms_rhs <- attr(terms(formula), "term.labels")

  # Fit y / s, so that the result does not depend on the units of y. The point
  # mass at zero and the priors for mu and sigma are defined on this scale
  s <- stats::sd(y, na.rm = TRUE)
  if (!is.finite(s) || s == 0) stop("y must not be constant")
  y <- y / s

  # Starting values. E[Y]^2 / Var(Y) is close to lambda when sigma is small
  # relative to mu. Starting far from this makes the chains mix very slowly
  lambda0 <- max(mean(y)^2 / stats::var(y), 0.5)
  start_values <- function() {
    lambda <- lambda0 * stats::runif(1, 0.7, 1.4)
    mu <- mean(y) / lambda
    X <- if (mu != 0) pmax(1, round(y / mu)) else rep(1, length(y)) # nolint
    sigma <- sqrt(max(stats::var(y) / lambda - mu^2,
                      0.1 * stats::var(y) / lambda))
    list(beta_0 = log(lambda), mu = mu, sigma = sigma, X = as.vector(X))
  }

  if (length(terms_rhs) == 0) {
    ## Intercept-only model
    N <- length(y) #nolint
    model_cpn <- sprintf("
    model {
      beta_0 ~ %s
      mu ~ %s
      sigma ~ %s
      tau <- 1 / (sigma * sigma)

      lambda <- exp(beta_0)
      Expected <- mu * lambda

      for (i in 1:N) {
        X[i] ~ dpois(lambda)
        tau_Y[i] <- ifelse(X[i] > 0, tau / X[i], 1e10)
        y[i] ~ dnorm(mu * X[i], tau_Y[i])
      }
    }
    ", priors$beta_0, priors$mu, priors$sigma)

    data_list <- list(N = N, y = y)
    inits <- start_values
    monitor_params <- c("mu", "sigma", "Expected")

  } else if (length(terms_rhs) == 1) {
    ## Single binary factor model
    trt_var <- terms_rhs[1]
    trt <- factor(mf[[trt_var]]) # same rows as y
    if (nlevels(trt) != 2) {
      stop("Treatment factor must have exactly 2 levels.")
    }

    N <- length(y) #nolint

    model_cpn <- sprintf("
    model {
      for (k in 1:2) {
        beta_1[k] ~ %s
      }
      beta_0 ~ %s
      mu ~ %s
      sigma ~ %s
      tau <- 1 / (sigma * sigma)

      for (k in 1:2) {
        reslambda[k] <- exp(beta_0 + beta_1[k])
        Expected[k] <- mu * reslambda[k]
      }

      Diff <- Expected[2] - Expected[1]

      for (i in 1:N) {
        X[i] ~ dpois(lambda[i])
        log(lambda[i]) <- beta_0 + beta_1[trt[i]]
        tau_Y[i] <- ifelse(X[i] > 0, tau / X[i], 1e10)
        y[i] ~ dnorm(mu * X[i], tau_Y[i])
      }
    }
    ", priors$beta_1, priors$beta_0, priors$mu, priors$sigma)

    data_list <- list(
      N = N,
      y = y,
      trt = as.numeric(trt)
    )
    inits <- function() c(start_values(), list(beta_1 = c(0, 0)))

    monitor_params <- c("mu", "sigma", "Expected", "Diff")

  } else {
    stop("Only intercept-only or single binary factor models are supported.")
  }

  if (!requireNamespace("rjags", quietly = TRUE)) {
    stop("Package 'rjags' required.")
  }

  if (!is.null(seed)) {
    # Seed R for the starting values and leave the caller's RNG state as it was
    old_rng <- get0(".Random.seed", globalenv(), inherits = FALSE)
    on.exit(restore_rng(old_rng))
    set.seed(seed)
    inits <- seeded_inits(inits, seed)
  }

  model <- rjags::jags.model(textConnection(model_cpn),
                             data = data_list,
                             inits = inits
                             , n.chains = n_chains)
  stats::update(model, burn_in)

  samples <- rjags::coda.samples(model, variable.names = monitor_params,
                                 n.iter = n_iter)
  samples <- rescale_samples(samples, s)

  check_mixing(samples, n_chains)

  class(samples) <- c("bcpn", class(samples))
  samples
}


# Internal: give every chain its own JAGS seed, derived from seed
seeded_inits <- function(inits, seed) {
  force(inits)
  chain <- 0
  function() {
    chain <<- chain + 1
    c(inits(), list(.RNG.name = "base::Mersenne-Twister",
                    .RNG.seed = seed + chain - 1))
  }
}

# Internal: restore the state of R's random number generator
restore_rng <- function(state) {
  if (is.null(state)) {
    rm(".Random.seed", envir = globalenv())
  } else {
    assign(".Random.seed", state, envir = globalenv())
  }
}

# Internal: convert samples from the y / sd(y) scale back to the units of y
rescale_samples <- function(samples, s) {
  for (i in seq_along(samples)) {
    scaled <- grep("^(mu|sigma|Diff|Expected)(\\[|$)", colnames(samples[[i]]))
    samples[[i]][, scaled] <- samples[[i]][, scaled] * s
  }
  samples
}

# Internal: warn if the chains mix poorly
check_mixing <- function(samples, n_chains) {
  # mu and lambda can be weakly identified, even when the means are not
  mat <- as.matrix(samples)
  ess <- coda::effectiveSize(samples[, "mu"])
  rhat <- if (n_chains > 1) {
    coda::gelman.diag(samples[, "mu"])$psrf[1, 1]
  } else {
    NA
  }
  if (isTRUE(ess < 100) || isTRUE(rhat > 1.1)) {
    expected <- mat[, grep("^Expected", colnames(mat))[1]]
    lambda <- stats::median(expected / mat[, "mu"])
    advice <- if (isTRUE(lambda > 5)) {
      paste("If only the means matter, consider a normal model",
            "(with unequal variances for two groups)")
    } else {
      "Try more iterations"
    }
    warning("mu and lambda are poorly estimated (effective sample size of mu ",
            round(ess), ", lambda about ", round(lambda), "). ", advice)
  }
}


