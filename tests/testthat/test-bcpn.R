skip_on_cran()
# -------------------------------------------------------------------------
# Shared test data
# -------------------------------------------------------------------------

set.seed(1)
d <- simulate_cpn_data(
  n = 300,
  beta = c(-0.5, -0.3, 0.3)
)
d$ex <- stats::runif(300, 0.5, 2)
# -------------------------------------------------------------------------
# Bayesian model
# -------------------------------------------------------------------------

test_that("bcpn handles missing values and has its own plot method", {
  d2 <- d
  d2$y[2] <- NA

  fit <- bcpn(
    y ~ x1,
    data = d2,
    n_iter = 200,
    burn_in = 100
  )

  expect_s3_class(fit, "bcpn")
  expect_s3_class(fit, "mcmc.list")

  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())

  expect_no_error(plot(fit))
  expect_no_error(
    plot(coda::as.mcmc.list(coda::mcmc(cbind(a = 1:10))))
  )
})


test_that("simulate_cpn_data does not reset the random seed", {
  expect_false(identical(simulate_cpn_data(), simulate_cpn_data()))
})

test_that("offsets are used in fitting, prediction and anova", {
  plain <- cpn(y ~ x2, data = d)
  off <- cpn(y ~ x2 + offset(log(ex)), data = d)
  expect_false(isTRUE(all.equal(plain$coefficients, off$coefficients)))
  expect_equal(predict(off, type = "response"), unname(fitted(off)),
               ignore_attr = TRUE)
  expect_equal(predict(off, newdata = d, type = "response"),
               unname(fitted(off)), ignore_attr = TRUE)
  expect_equal(utils::tail(anova(off)$`Resid. Dev`, 1), off$residual_deviance,
               tolerance = 1e-5)
})

test_that("AIC and BIC work", {
  a <- cpn(y ~ x1, data = d)
  b <- cpn(y ~ x1 + x2, data = d)
  expect_equal(nrow(AIC(a, b)), 2)
  expect_true(is.finite(stats::BIC(b)))
})

test_that("raw residuals handle missing values and transformed responses", {
  d2 <- d
  d2$x2[3] <- NA
  expect_length(residuals(cpn(y ~ x2, data = d2), "raw"), 299)
  expect_length(residuals(cpn(abs(y) ~ x2, data = d), "raw"), 300)
})

test_that("anova and update keep k_max", {
  fit <- cpn(y ~ x1 + x2, data = d, k_max = 40)
  expect_equal(utils::tail(anova(fit)$`Resid. Dev`, 1), fit$residual_deviance,
               tolerance = 1e-5)
  expect_equal(update(fit, . ~ . - x2)$k_max, 40)
})

test_that("a small k_max gives a warning", {
  set.seed(2)
  k <- stats::rpois(200, 15)
  big <- data.frame(y = stats::rnorm(200, k, sqrt(k)))
  expect_warning(cpn(y ~ 1, data = big), "k_max")
})

test_that("bcpn handles missing values and has its own plot method", {
  d2 <- d
  d2$y[2] <- NA
  fit <- suppressWarnings(
    bcpn(y ~ x1, data = d2, n_iter = 200, burn_in = 100)
  )
  expect_s3_class(fit, "bcpn")
  expect_s3_class(fit, "mcmc.list")
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_no_error(plot(fit))
  expect_no_error(plot(coda::as.mcmc.list(coda::mcmc(cbind(a = 1:10)))))
})

test_that("the default k_max is enough for small Poisson means", {
  set.seed(3)
  k <- stats::rpois(500, 2)
  dat <- data.frame(y = stats::rnorm(500, k, sqrt(k)))
  expect_no_warning(fit <- cpn(y ~ 1, data = dat))
  expect_equal(fit$k_max, 10)
  wide <- cpn(y ~ 1, data = dat, k_max = 100)
  expect_equal(fit$neg_log_likelihood, wide$neg_log_likelihood,
               tolerance = 1e-5)
})

test_that("a biased fit with the default k_max gives a warning", {
  set.seed(3)
  k <- stats::rpois(500, 10)
  dat <- data.frame(y = stats::rnorm(500, k, sqrt(k)))
  expect_warning(cpn(y ~ 1, data = dat), "k_max")
})

test_that("bcpn does not truncate large Poisson means", {
  set.seed(4)
  k <- stats::rpois(300, 30)
  dat <- data.frame(y = stats::rnorm(300, k, 0.5 * sqrt(k)))
  fit <- suppressWarnings(
    bcpn(y ~ 1, data = dat, n_iter = 1000, burn_in = 1000)
  )
  expected <- as.matrix(fit)[, "Expected"]
  expect_equal(stats::median(expected), mean(dat$y), tolerance = 0.05)
})

test_that("bcpn warns that k_max is deprecated", {
  suppressWarnings(expect_warning(
    bcpn(y ~ 1, data = d, n_iter = 100, burn_in = 100, k_max = 10),
    "deprecated"
  ))
})

test_that("bcpn warns only when mu is poorly estimated", {
  sim <- function(lambda) {
    set.seed(1)
    k <- stats::rpois(300, lambda)
    data.frame(y = stats::rnorm(300, k, 0.5 * sqrt(k)))
  }
  expect_warning(bcpn(y ~ 1, data = sim(30), n_iter = 5000), "normal model")
  expect_no_warning(bcpn(y ~ 1, data = sim(2), n_iter = 10000))
  expect_warning(bcpn(y ~ 1, data = sim(30), n_iter = 5000, n_chains = 3),
                 "poorly estimated")
})

test_that("bcpn is reproducible with a seed and keeps R's RNG state", {
  set.seed(1)
  d <- simulate_cpn_data()
  run <- function(seed) {
    fit <- suppressWarnings(bcpn(y ~ x1, data = d, n_iter = 500,
                                 burn_in = 500, n_chains = 2, seed = seed))
    as.matrix(fit)
  }
  set.seed(10)
  first <- run(42)
  after <- stats::runif(1)
  set.seed(99)
  expect_identical(run(42), first)
  expect_false(identical(run(43), first))
  set.seed(10)
  expect_identical(stats::runif(1), after)
})
