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
  X <- stats::model.matrix(
    stats::delete.response(fit$terms),
    grid
  )
  beta <- fit$coefficients
  X <- X[, names(beta), drop = FALSE]
  V <- stats::vcov(fit)[names(beta), names(beta), drop = FALSE]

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
