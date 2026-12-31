set.seed(1)
d <- simulate_cpn_data(n = 300, beta = c(-0.5, -0.3, 0.3))
d$ex <- stats::runif(300, 0.5, 2)

test_that("AIC and BIC work", {
  a <- cpn(y ~ x1, data = d)
  b <- cpn(y ~ x1 + x2, data = d)
  expect_equal(nrow(AIC(a, b)), 2)
  expect_true(is.finite(stats::BIC(b)))
})

