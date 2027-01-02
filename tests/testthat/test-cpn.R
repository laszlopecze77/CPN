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

# Data used for argument validation and formula environment tests
set.seed(123)
n <- 100
x <- stats::rnorm(n)
lambda <- exp(-0.5 + 0.2 * x)
N <- stats::rpois(n, lambda) # nolint
y <- ifelse(N == 0, 0, stats::rnorm(n, mean = N * 3, sd = sqrt(N)))


# -------------------------------------------------------------------------
# Argument validation
# -------------------------------------------------------------------------

test_that("cpn checks initialization parameters", {
  # mu_init
  expect_error(cpn(y ~ x, mu_init = c(1, 2)))
  expect_error(cpn(y ~ x, mu_init = "a"))
  expect_no_error(cpn(y ~ x, mu_init = 1))
  expect_no_error(cpn(y ~ x, mu_init = NULL))

  # sigma_init
  expect_error(cpn(y ~ x, sigma_init = c(1, 2)))
  expect_error(cpn(y ~ x, sigma_init = "a"))
  expect_error(cpn(y ~ x, sigma_init = -1))
  expect_no_error(cpn(y ~ x, sigma_init = 1))
  expect_no_error(cpn(y ~ x, sigma_init = NULL))

  # Default initialization parameters
  expect_no_error(cpn(y ~ x))
})

test_that("cpn checks k_max", {
  expect_error(cpn(y ~ x, k_max = c(1, 2)))
  expect_error(cpn(y ~ x, k_max = 1))
  expect_error(cpn(y ~ x, k_max = 1000))
  expect_error(cpn(y ~ x, k_max = "a"))

  expect_no_error(cpn(y ~ x, k_max = 10))
  expect_no_error(cpn(y ~ x, k_max = 100))
})

test_that("cpn takes formula terms from the environment without data", {
  expect_no_error(cpn(y ~ x, mu_init = 1))
  expect_error(cpn(y ~ x2, mu_init = 1))
})


# -------------------------------------------------------------------------
# Parameter estimation
# -------------------------------------------------------------------------

test_that("cpn estimates are close to true parameters", {
  true_beta <- c(-0.5, -0.3, 0.3)
  true_mu <- 3
  true_sigma <- 1

  set.seed(123)
  dat <- simulate_cpn_data(
    n = 1000,
    beta = true_beta,
    mu = true_mu,
    sigma = true_sigma
  )

  fit <- cpn(y ~ x1 + x2, data = dat)

  beta_hat <- coef(fit, full = FALSE)

  expect_named(beta_hat, c("(Intercept)", "x1B", "x2"))

  expect_equal(
    unname(beta_hat),
    true_beta,
    tolerance = 0.1
  )
  expect_equal(unname(fit$mu), true_mu, tolerance = 0.1)
  expect_equal(unname(fit$sigma), true_sigma, tolerance = 0.1)
})

test_that("cpn recovers parameters with an explicit k_max", {
  true_beta <- c(0.5, -0.3, 0.7)

  set.seed(123)
  dat <- simulate_cpn_data(
    n = 1000,
    beta = true_beta,
    mu = 1,
    sigma = 2
  )

  expect_no_warning(
    fit <- cpn(y ~ x1 + x2, data = dat, k_max = 40)
  )

  expect_equal(unname(coef(fit, full = FALSE)), true_beta, tolerance = 0.1)
  expect_equal(unname(fit$mu), 1, tolerance = 0.1)
  expect_equal(unname(fit$sigma), 2, tolerance = 0.1)
})


# -------------------------------------------------------------------------
# Residuals and missing values
# -------------------------------------------------------------------------

test_that("raw residuals handle missing values and transformed responses", {
  d2 <- d
  d2$x2[3] <- NA

  expect_length(residuals(cpn(y ~ x2, data = d2), "raw"), 299)
  expect_length(residuals(cpn(abs(y) ~ x2, data = d), "raw"), 300)
})


# -------------------------------------------------------------------------
# Simulation
# -------------------------------------------------------------------------

test_that("simulate_cpn_data does not reset the random seed", {
  expect_false(
    identical(simulate_cpn_data(), simulate_cpn_data())
  )
})


# -------------------------------------------------------------------------
# Offsets, prediction and model updates
# -------------------------------------------------------------------------

test_that("offsets are used in fitting, prediction and anova", {
  plain <- cpn(y ~ x2, data = d)
  off <- cpn(y ~ x2 + offset(log(ex)), data = d)

  expect_false(isTRUE(all.equal(
    plain$coefficients,
    off$coefficients
  )))

  expect_equal(
    predict(off, type = "response"),
    unname(fitted(off)),
    ignore_attr = TRUE
  )

  expect_equal(
    predict(off, newdata = d, type = "response"),
    unname(fitted(off)),
    ignore_attr = TRUE
  )

  expect_equal(
    utils::tail(anova(off)$`Resid. Dev`, 1),
    off$residual_deviance,
    tolerance = 1e-5
  )
})

test_that("anova and update preserve k_max", {
  fit <- cpn(y ~ x1 + x2, data = d, k_max = 40)

  expect_equal(
    utils::tail(anova(fit)$`Resid. Dev`, 1),
    fit$residual_deviance,
    tolerance = 1e-5
  )

  expect_equal(update(fit, . ~ . - x2)$k_max, 40)
})


# -------------------------------------------------------------------------
# k_max behaviour
# -------------------------------------------------------------------------

test_that("a small k_max gives a warning", {
  set.seed(2)
  k <- stats::rpois(200, 15)
  big <- data.frame(y = stats::rnorm(200, k, sqrt(k)))

  expect_warning(cpn(y ~ 1, data = big), "k_max")
})

test_that("the default k_max is sufficient for small Poisson means", {
  set.seed(3)
  k <- stats::rpois(500, 2)
  dat <- data.frame(y = stats::rnorm(500, k, sqrt(k)))

  expect_no_warning(fit <- cpn(y ~ 1, data = dat))

  expect_equal(fit$k_max, 10)

  wide <- cpn(y ~ 1, data = dat, k_max = 100)

  expect_equal(
    fit$neg_log_likelihood,
    wide$neg_log_likelihood,
    tolerance = 1e-5
  )
})

test_that("a biased fit with the default k_max gives a warning", {
  set.seed(3)
  k <- stats::rpois(500, 10)
  dat <- data.frame(y = stats::rnorm(500, k, sqrt(k)))

  expect_warning(cpn(y ~ 1, data = dat), "k_max")
})


test_that("simulate_cpn_data does not reset the random seed", {
  expect_false(
    identical(simulate_cpn_data(), simulate_cpn_data())
  )
})
