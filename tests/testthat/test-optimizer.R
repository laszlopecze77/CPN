make_data <- function(n = 500) {
  set.seed(3)
  d <- as.data.frame(matrix(rnorm(n * 6), n))
  k <- rpois(n, exp(-0.5 + 0.3 * d$V1 - 0.3 * d$V2 + 0.2 * d$V3))
  d$y <- ifelse(k == 0, 0, rnorm(n, 5 * k, sqrt(k)))
  d
}

test_that("cpn finds the optimum with several predictors", {
  fit <- cpn(y ~ ., data = make_data())
  expect_equal(fit$convergence, 0)
  expect_equal(unname(fit$mu), 5, tolerance = 0.05)
  expect_lt(fit$neg_log_likelihood, 879)
})

test_that("estimates do not depend on the units of y", {
  d <- make_data()
  fit <- cpn(y ~ V1 + V2, data = d)
  d$y <- d$y / 1000
  small <- cpn(y ~ V1 + V2, data = d)
  expect_equal(small$coefficients, fit$coefficients, tolerance = 1e-4)
  expect_equal(unname(small$mu * 1000), unname(fit$mu), tolerance = 1e-4)
})

test_that("invalid inputs are rejected", {
  d <- make_data()
  d$V7 <- d$V1
  expect_error(cpn(y ~ V1 + V7, data = d), "rank deficient")
  d$y[1] <- Inf
  expect_error(cpn(y ~ V1, data = d), "finite")
  d$y <- 1
  expect_error(cpn(y ~ V1, data = d), "constant")
})
