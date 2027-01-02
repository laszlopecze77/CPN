skip_on_cran()

set.seed(11)
d <- simulate_cpn_data(600, beta = c(0.5, -0.3, 0.3), mu = 2, sigma = 1,
                       family = "negbin", size = 1.5)
fit <- suppressWarnings(
  cpn(y ~ x1 + x2, data = d, k_max = 60, family = "negbin")
)
pois <- suppressWarnings(cpn(y ~ x1 + x2, data = d, k_max = 60))

test_that("negbin recovers the parameters", {
  truth <- c(0.5, -0.3, 0.3, 2, 1, 1.5)
  z <- (unname(coef(fit)) - truth) / unname(sqrt(diag(vcov(fit))))
  expect_true(all(abs(z) < 4))
  expect_named(coef(fit)[4:6], c("mu", "sigma", "size"))
  expect_equal(unname(fit$se), unname(sqrt(diag(vcov(fit)))), tolerance = 1e-4)
})

test_that("negbin likelihood matches a direct calculation", {
  par <- c(0, 1, 1, 2)
  y <- c(0, 1.3)
  k <- 1:50
  direct <- stats::dnbinom(0, size = 2, mu = 1) *
    sum(stats::dnbinom(k, size = 2, mu = 1) * stats::dnorm(1.3, k, sqrt(k)))
  value <- cpn_neg_log_likelihood(par, matrix(1, 2, 1), y, k_max = 50,
                                  family = "negbin")
  expect_equal(value, -log(direct))
})

test_that("negbin methods work", {
  expect_equal(attr(logLik(fit), "df"), 6)
  expect_equal(fit$df_null, 600 - 4)
  expect_equal(fit$df_residual, 600 - 6)
  expect_output(print(fit), "negative binomial")
  expect_output(print(summary(fit)), "negative binomial")
  ci <- predict(fit, type = "response", interval = "confidence")
  expect_true(all(is.finite(ci$lwr)))
  expect_equal(update(fit, . ~ . - x2)$family, "negbin")
  expect_equal(anova(fit)$`Resid. Df`[1], fit$df_null)
  expect_error(check_constant_size(fit), "poisson")
  expect_error(check_extra_variation(fit), "poisson")
})

test_that("Poisson against negbin uses the boundary p-value", {
  tab <- anova(pois, fit)
  expect_equal(
    tab$`Pr(>Chi)`[2],
    0.5 * stats::pchisq(tab$Deviance[2], 1, lower.tail = FALSE)
  )
})

test_that("default family is Poisson and k_max limits differ", {
  expect_equal(pois$family, "poisson")
  expect_null(pois$size)
  expect_error(cpn(y ~ x1, data = d, k_max = 200), "between 10 and 100")
  expect_error(cpn(y ~ x1, data = d, k_max = 600, family = "negbin"), "500")
})

test_that("Poisson counts put negbin at the boundary with a warning", {
  set.seed(4)
  n <- rep(1:3, length.out = 400)
  p <- data.frame(y = stats::rnorm(400, 3 * n, 0.3 * sqrt(n)))
  w <- testthat::capture_warnings(
    f <- cpn(y ~ 1, data = p, family = "negbin")
  )
  expect_true(any(grepl("no sign of overdispersed", w)))
  expect_true(is.na(f$se[["size"]]))
  expect_true(all(is.finite(f$se[1:3])))
})
