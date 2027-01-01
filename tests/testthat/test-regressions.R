skip_on_cran()

set.seed(1)
d <- simulate_cpn_data(n = 300, beta = c(-0.5, -0.3, 0.3))

test_that("sequential anova uses the same rows at every step", {
  d2 <- d
  d2$x2[1:60] <- NA
  tab <- anova(cpn(y ~ x1 + x2, data = d2))
  expect_equal(tab$Df[-1], c(1, 1))
  expect_equal(tab, anova(cpn(y ~ x1 + x2, data = d2[-(1:60), ])))
})

test_that("sequential anova handles missing values without a data argument", {
  y <- d$y
  x1 <- d$x1
  x2 <- d$x2
  x2[1:60] <- NA
  expect_equal(anova(cpn(y ~ x1 + x2))$Df[-1], c(1, 1))
})

test_that("anova comparison rejects models fitted to different rows", {
  d2 <- d
  d2$x2[1:60] <- NA
  small <- cpn(y ~ x1, data = d2)
  expect_error(anova(small, cpn(y ~ x1 + x2, data = d2)), "numbers of obs")
  other <- cpn(y ~ x1, data = d[61:300, ])
  same_n <- cpn(y ~ x1 + x2, data = d[1:240, ])
  expect_error(anova(other, same_n), "different observations")
})

test_that("predict returns one value per row of newdata", {
  fit <- cpn(y ~ x1 + x2, data = d)
  new <- data.frame(x1 = c("A", NA, "B"), x2 = c(0, 0, NA))
  expect_equal(is.na(unname(predict(fit, new))), c(FALSE, TRUE, TRUE))
  ci <- predict(fit, new, type = "response", interval = "confidence")
  expect_equal(nrow(ci), 3)
  expect_error(predict(fit, data.frame(x1 = "C", x2 = 0)), "Unknown level")
})

test_that("bcpn does not depend on the units of y", {
  set.seed(5)
  k <- stats::rpois(300, 2)
  dat <- data.frame(y = stats::rnorm(300, k, 0.5 * sqrt(k)))
  run <- function(s) {
    fit <- suppressWarnings(
      bcpn(y ~ 1, data = data.frame(y = dat$y * s), n_iter = 5000)
    )
    colMeans(as.matrix(fit))[c("Expected", "mu", "sigma")] / s
  }
  base <- run(1)
  expect_equal(run(1e-6), base, tolerance = 0.1)
  expect_equal(run(1e6), base, tolerance = 0.1)
})

test_that("update works with new data only", {
  fit <- cpn(y ~ x1 + x2, data = d)
  new <- update(fit, data = d[1:200, ])
  expect_equal(nrow(new$model), 200)
  expect_equal(deparse(new$formula), deparse(fit$formula))
})

test_that("plot keeps the user's layout", {
  fit <- cpn(y ~ x1, data = d)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  graphics::par(mfrow = c(1, 2))
  plot(fit)
  expect_equal(graphics::par("mfrow"), c(1, 2))
})
