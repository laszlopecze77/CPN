set.seed(3)
d <- simulate_cpn_data(n = 200)
fit <- cpn(y ~ x1 + x2, data = d, k_max = 30)

test_that("deviance residuals are finite and do not depend on units", {
  small <- d
  small$y <- d$y / 1000
  fit_small <- cpn(y ~ x1 + x2, data = small, k_max = 30)
  expect_true(all(is.finite(residuals(fit_small))))
  expect_equal(residuals(fit_small), residuals(fit), tolerance = 1e-3)
  expect_equal(fit_small$null_deviance, fit$null_deviance, tolerance = 1e-3)
})

test_that("a zero has unit deviance 2 * lambda", {
  zero <- d$y == 0
  lambda <- predict(fit, type = "rate")
  expect_equal(residuals(fit)[zero]^2, 2 * lambda[zero], ignore_attr = TRUE)
})

test_that("anova uses the likelihood ratio", {
  reduced <- cpn(y ~ x1, data = d, k_max = 30)
  lr <- 2 * (reduced$neg_log_likelihood - fit$neg_log_likelihood)
  expect_equal(anova(reduced, fit)$Deviance[2], lr)
  expect_equal(utils::tail(anova(fit)$Deviance, 1), lr, tolerance = 1e-5)
})
