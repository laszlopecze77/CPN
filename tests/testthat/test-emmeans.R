set.seed(123)
# Function to simulate a Compound Poisson-Normal dataset
simulate_cpn <- function(n, lambda, mu, sigma) {
  counts <- rpois(n, lambda)  # Poisson counts
  data <- sapply(counts, function(k) sum(rnorm(k, mean = mu, sd = sigma)))
  data
}

##### Negative mu - Example 1 #####
set.seed(123)

sim_data1 <- simulate_cpn(n = 100, lambda = 1.3, mu = -400, sigma = 400)
sim_data2 <- simulate_cpn(n = 100, lambda = 1, mu = -400, sigma = 400)

# Combine data and group labels
sim_data_pooled <- c(sim_data1, sim_data2)
group <- factor(c(rep(1, length(sim_data1)), rep(2, length(sim_data2))))
df_sim <- data.frame(y = sim_data_pooled, group = group)

# Fit model
cpn_fit <- cpn(y ~ group, data = df_sim)

library(emmeans)
test_that(
  "emmeans output matches manual calculation for cpn model",
  {
    # Run emmeans on link and response (rate) scales
    emm_link <- emmeans(cpn_fit, ~group)
    emm_resp <- emmeans(cpn_fit, ~group, type = "response")

    # Create reference grid and design matrix
    grid <- ref_grid(cpn_fit)@grid
    X <- model.matrix(delete.response(terms(cpn_fit)), grid) # nolint

    # Extract relevant quantities
    bhat <- cpn_fit$coefficients[
      setdiff(names(cpn_fit$coefficients), c("mu", "sigma"))
    ]
    eta_hat <- as.vector(X[, names(bhat), drop = FALSE] %*% bhat)

    V_beta <- vcov(cpn_fit)[names(bhat), names(bhat)]   # nolint
    var_eta <- sapply(seq_len(nrow(X)), function(i) {
      xi <- X[i, , drop = FALSE]
      as.numeric(xi %*% V_beta %*% t(xi))
    })
    se_eta <- sqrt(var_eta)

    z <- qnorm(0.975)
    ci_link_lower <- eta_hat - z * se_eta
    ci_link_upper <- eta_hat + z * se_eta

    # Rate scale (exp(eta)), matching emmeans(..., type = "response")
    response_hat <- exp(eta_hat)
    se_response <- sqrt((exp(eta_hat))^2 * var_eta)
    ci_resp_lower <- response_hat - z * se_response
    ci_resp_upper <- response_hat + z * se_response

    # Extract emmeans summaries
    summ_link <- summary(emm_link)
    summ_resp <- summary(emm_resp)

    # Set tolerance
    tol <- 0.1

    for (i in seq_along(grid$group)) {
      # Link scale checks
      expect_equal(summ_link$emmean[i], eta_hat[i], tolerance = tol)
      expect_equal(summ_link$SE[i], se_eta[i], tolerance = tol)
      expect_equal(summ_link$asymp.LCL[i], ci_link_lower[i], tolerance = tol)
      expect_equal(summ_link$asymp.UCL[i], ci_link_upper[i], tolerance = tol)

      # Rate scale checks
      expect_equal(summ_resp$response[i], response_hat[i], tolerance = tol)
      expect_equal(summ_resp$SE[i], se_response[i], tolerance = tol)
      expect_equal(summ_resp$asymp.LCL[i], ci_resp_lower[i], tolerance = tol)
      expect_equal(summ_resp$asymp.UCL[i], ci_resp_upper[i], tolerance = tol)
    }
  }
)

test_that("pairwise contrasts are identical for rate and mean modes", {
  set.seed(1234)
  data <- simulate_cpn_data()
  # Fit using a larger truncation limit
  fit30 <- cpn(y ~ x1 + x2, data = data, k_max = 30)
  # Estimate marginal means
  rate <- emmeans(
    fit30,
    ~ x1,
    type = "response"
  )

  mean_outcome <- emmeans(
    fit30,
    ~ x1,
    type = "response",
    mode = "mean"
  )

  # Calculate pairwise contrasts
  pairs_rate <- as.data.frame(pairs(rate))
  pairs_mean <- as.data.frame(pairs(mean_outcome))

  # Check that the same contrast is evaluated
  expect_identical(
    pairs_rate$contrast,
    pairs_mean$contrast
  )

  # Check equality of pairwise statistics
  expect_equal(
    pairs_rate$ratio,
    pairs_mean$ratio,
    tolerance = 1e-8
  )

  expect_equal(
    pairs_rate$SE,
    pairs_mean$SE,
    tolerance = 1e-8
  )

  expect_equal(
    pairs_rate$z.ratio,
    pairs_mean$z.ratio,
    tolerance = 1e-8
  )

  expect_equal(
    pairs_rate$p.value,
    pairs_mean$p.value,
    tolerance = 1e-8
  )

  # Check null hypothesis
  expect_equal(
    pairs_rate$null,
    pairs_mean$null
  )

  # Check degrees of freedom
  expect_equal(
    pairs_rate$df,
    pairs_mean$df
  )
})

test_that("mode = 'mean' returns mu * lambda", {
  set.seed(123)
  d <- simulate_cpn_data()
  fit <- cpn(y ~ x1, data = d)
  rate <- summary(emmeans::emmeans(fit, ~x1, type = "response"))
  avg <- summary(emmeans::emmeans(fit, ~x1, type = "response",
                                  mode = "mean"))
  expect_equal(avg$response, rate$response * unname(fit$mu))
})

# Tests for the emmeans interface implemented by CPN.
#
# These tests deliberately check the emmeans results against the model
# matrix and vcov() calculations, rather than only checking that emmeans()
# returns an object.

make_emmeans_test_data <- function(n = 240) {
  set.seed(20261229)
  dat <- CPN::simulate_cpn_data(
    n = n,
    beta = c(-0.25, 0.35, 0.20),
    mu = 2,
    sigma = 1.25
  )
  # Ensure both factor levels and a useful range of x2 are represented.
  dat$x1 <- factor(dat$x1, levels = c("A", "B"))
  dat
}

fit_emmeans_test_model <- function() {
  dat <- make_emmeans_test_data()
  CPN::cpn(y ~ x1 * x2, data = dat)
}

test_that("recover_data.cpn recovers the model variables and factor levels", {
  dat <- make_emmeans_test_data()
  fit <- CPN::cpn(y ~ x1 * x2, data = dat)

  recovered <- emmeans::recover_data(fit)

  expect_true(all(c("x1", "x2") %in% names(recovered)))
  expect_identical(levels(recovered$x1), levels(dat$x1))
  expect_equal(nrow(recovered), nrow(dat))
})

test_that("emm_basis.cpn returns aligned design and covariance matrices", {
  fit <- fit_emmeans_test_model()
  grid <- emmeans::ref_grid(fit)@grid
  basis <- emmeans::emm_basis(
    fit,
    trms = stats::delete.response(fit$terms),
    xlev = list(x1 = levels(fit$model$x1)),
    grid = grid
  )

  expect_equal(ncol(basis$X), length(fit$coefficients))
  expect_named(as.data.frame(basis$X), names(fit$coefficients))
  expect_named(basis$bhat, names(fit$coefficients))
  # emmeans does not require dimnames on the covariance matrix.
  # Check its dimensions and values instead.
  expect_equal(dim(basis$V), c(length(fit$coefficients),
                               length(fit$coefficients)))
  expect_equal(
    unname(basis$V),
    unname(stats::vcov(fit)[names(fit$coefficients),
                            names(fit$coefficients), drop = FALSE]),
    tolerance = 1e-8
  )
  expect_true(all(is.finite(basis$V)))
  expect_true(all(is.finite(basis$X)))
  expect_equal(basis$dffun(1, basis$dfargs), Inf)
})

test_that("factor EMMs agree with manual linear predictor calculations", {
  fit <- fit_emmeans_test_model()

  # At the mean of x2, compare EMMs for x1 with X %*% beta.
  emm <- emmeans::emmeans(fit, ~ x1, at = list(x2 = mean(fit$model$x2)))
  grid <- as.data.frame(emm)
  # x2 is averaged over at the specified value and is therefore not
  # necessarily retained as a column in the EMM grid.
  grid$x2 <- mean(fit$model$x2)
  X <- stats::model.matrix( # nolint
    stats::delete.response(fit$terms),
    grid
  )
  beta <- fit$coefficients
  X <- X[, names(beta), drop = FALSE] # nolint
  V <- stats::vcov(fit)[names(beta), names(beta), drop = FALSE] # nolint

  eta <- drop(X %*% beta)
  se <- sqrt(diag(X %*% V %*% t(X)))
  z <- stats::qnorm(0.975)
  result <- as.data.frame(summary(emm))

  expect_equal(unname(result$emmean), unname(eta), tolerance = 1e-7)
  expect_equal(unname(result$SE), unname(se), tolerance = 1e-7)
  expect_equal(
    unname(result$asymp.LCL),
    unname(eta - z * se),
    tolerance = 1e-7
  )
  expect_equal(
    unname(result$asymp.UCL),
    unname(eta + z * se),
    tolerance = 1e-7
  )
})

test_that("continuous predictor trends can be estimated", {
  fit <- fit_emmeans_test_model()

  trends <- emmeans::emtrends(fit, ~ x1, var = "x2")
  result <- as.data.frame(summary(trends))

  expect_equal(nrow(result), nlevels(fit$model$x1))
  expect_true(all(is.finite(result$x2.trend)))
  expect_true(all(is.finite(result$SE)))
  expect_true(all(result$SE > 0))
})

test_that("interaction EMMs are available for each factor level", {
  fit <- fit_emmeans_test_model()

  emm <- emmeans::emmeans(
    fit,
    ~ x1 | x2,
    at = list(x2 = c(-0.5, 0, 0.5))
  )
  result <- as.data.frame(summary(emm))

  expect_equal(nrow(result), 2L * 3L)
  expect_setequal(unique(as.character(result$x1)), c("A", "B"))
  expect_setequal(unique(result$x2), c(-0.5, 0, 0.5))
  expect_true(all(is.finite(result$emmean)))
})

test_that("pairwise contrasts are calculated from the EMMs", {
  fit <- fit_emmeans_test_model()

  emm <- emmeans::emmeans(fit, ~ x1, at = list(x2 = 0))
  contrast <- emmeans::contrast(emm, method = "pairwise")
  contrast_result <- as.data.frame(summary(contrast))

  expect_equal(nrow(contrast_result), 1L)
  expect_true(all(is.finite(contrast_result$estimate)))
  expect_true(all(is.finite(contrast_result$SE)))
  expect_true(all(contrast_result$SE > 0))
  expect_true(all(contrast_result$p.value >= 0 &
                    contrast_result$p.value <= 1))
})

test_that("response-scale EMMs are the back-transformed link-scale EMMs", {
  fit <- fit_emmeans_test_model()

  emm_link <- emmeans::emmeans(fit, ~ x1, at = list(x2 = 0))
  emm_response <- emmeans::emmeans(
    fit, ~ x1, at = list(x2 = 0), type = "response"
  )

  link <- as.data.frame(summary(emm_link))
  response <- as.data.frame(summary(emm_response))

  # The CPN emm_basis declares a log link. emmeans therefore exponentiates
  # the estimate and confidence limits; its response-scale SE uses the
  # delta method.
  expect_equal(response$response, exp(link$emmean), tolerance = 1e-7)
  expect_equal(response$SE, exp(link$emmean) * link$SE,
               tolerance = 1e-7)
  expect_equal(response$asymp.LCL, exp(link$asymp.LCL),
               tolerance = 1e-7)
  expect_equal(response$asymp.UCL, exp(link$asymp.UCL),
               tolerance = 1e-7)
})

test_that("emmeans handles a model without an intercept", {
  dat <- make_emmeans_test_data()
  fit <- CPN::cpn(y ~ 0 + x1, data = dat)

  emm <- emmeans::emmeans(fit, ~ x1)
  result <- as.data.frame(summary(emm))

  expect_equal(nrow(result), nlevels(dat$x1))
  expect_true(all(is.finite(result$emmean)))
  expect_true(all(is.finite(result$SE)))
})
