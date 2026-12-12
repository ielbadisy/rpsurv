mfit <- function() {
  d <- survival::veteran
  list(d = d, fit = rpsurv(survival::Surv(time, status) ~ trt + karno + celltype, data = d, df = 3,
                           tve = "trt", tve.df = 2))
}
# mean of conditional predictions at coefficients b, for a numerical gradient
mmean <- function(fit, b, nd, nd0 = NULL, tt) {
  fit$coefficients <- b
  m <- function(z) colMeans(matrix(predict(fit, z, times = tt)$est, ncol = length(tt), byrow = TRUE))
  if (is.null(nd0)) m(nd) else m(nd) - m(nd0)
}
numse <- function(fit, nd, nd0, tt) {
  b <- coef(fit); h <- 1e-6
  J <- vapply(seq_along(b), function(j) { e <- replace(numeric(length(b)), j, h)
    (mmean(fit, b + e, nd, nd0, tt) - mmean(fit, b - e, nd, nd0, tt)) / (2 * h) }, numeric(length(tt)))
  sqrt(rowSums((J %*% fit$vcov) * J))
}

test_that("marginal survival is the mean of conditional curves, with the delta-method SE", {
  f <- mfit(); tt <- c(30, 90, 180)
  nd <- transform(f$d, trt = 2)
  p <- predict(f$fit, nd, times = tt, se.fit = TRUE, marginal = TRUE)
  expect_equal(p$est, mmean(f$fit, coef(f$fit), nd, NULL, tt), tolerance = 1e-10)
  expect_true(all(p$id == 1L) && all(p$lower < p$est & p$est < p$upper & p$lower > 0 & p$upper < 1))
  se <- numse(f$fit, nd, NULL, tt); z <- qnorm(0.975); ll <- log(-log(p$est)); sl <- se / abs(p$est * log(p$est))
  expect_equal(p$lower, exp(-exp(ll + z * sl)), tolerance = 1e-5)
})

test_that("marginal sdiff is the difference of marginal curves, with the delta-method SE", {
  f <- mfit(); tt <- c(30, 90, 180)
  nd <- transform(f$d, trt = 2); nd0 <- transform(f$d, trt = 1)
  p <- predict(f$fit, nd, nd0, times = tt, type = "sdiff", se.fit = TRUE, marginal = TRUE)
  expect_equal(p$est, mmean(f$fit, coef(f$fit), nd, nd0, tt), tolerance = 1e-10)
  expect_equal((p$upper - p$lower) / (2 * qnorm(0.975)), numse(f$fit, nd, nd0, tt), tolerance = 1e-5)
})

test_that("marginal = TRUE is refused for other types", {
  f <- mfit()
  expect_error(predict(f$fit, f$d, times = 30, type = "hazard", marginal = TRUE), "survival")
})
