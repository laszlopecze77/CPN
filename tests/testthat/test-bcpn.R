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
