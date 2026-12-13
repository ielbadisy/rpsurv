test_that("non-convergence of optim() gives a warning", {
  expect_warning(
    rpsurv(survival::Surv(time, status) ~ karno, data = veteran, control = list(maxit = 3)),
    "did not converge"
  )
})

test_that("a rank-deficient design and a singular Hessian are reported", {
  d <- veteran
  d$k2 <- 2 * d$karno
  w <- character()
  fit <- withCallingHandlers(
    rpsurv(survival::Surv(time, status) ~ karno + k2, data = d),
    warning = function(cnd) {
      w <<- c(w, conditionMessage(cnd))
      invokeRestart("muffleWarning")
    }
  )
  expect_true(any(grepl("rank deficient.*k2", w)))
  expect_true(any(grepl("singular", w)))
  expect_true(all(is.na(vcov(fit))))
})

test_that("a non-positive-definite Hessian warns once", {
  d <- veteran
  d$start <- pmin(d$time / 2, 5)
  w <- character()
  fit <- withCallingHandlers(
    rpsurv(survival::Surv(start, time, status) ~ karno, data = d, tve = "karno"),
    warning = function(cnd) {
      w <<- c(w, conditionMessage(cnd))
      invokeRestart("muffleWarning")
    }
  )
  expect_length(grep("not positive definite", w), 1L)
})

test_that("well-behaved fits give no warnings", {
  expect_silent(rpsurv(survival::Surv(time, status) ~ trt + karno, data = veteran, tve = "karno"))
  expect_silent(rpsurv(survival::Surv(time, status) ~ trt + karno + age, data = veteran,
                       nle = "age", scale = "odds"))
  for (k in 1:6) {
    expect_silent(rpsurv(survival::Surv(time, status) ~ karno, data = veteran, df = k))
  }
})

test_that("invalid inputs give informative errors", {
  d <- veteran
  d$status <- 0
  expect_error(rpsurv(survival::Surv(time, status) ~ karno, data = d), "no events")
  expect_error(rpsurv(survival::Surv(time, status) ~ karno, data = veteran, df = 2.5), "whole number")
  expect_error(rpsurv(survival::Surv(time, status) ~ karno, data = veteran, df = 0), "whole number")
  expect_error(rpsurv(survival::Surv(time, status) ~ karno, data = veteran, tve = "karno",
                      tve.df = 1.5), "whole number")
  expect_error(rpsurv(survival::Surv(time, status) ~ karno, data = veteran,
                      knots = log(c(1, 50, 50, 999))), "duplicated")
})

test_that("tied centiles that merge knots are reported", {
  expect_warning(k <- defaultknots(c(rep(0, 10), rep(1, 30), rep(2, 30), 3), 4), "tied")
  expect_equal(k, c(0, 1, 2, 3))
})

test_that("print and summary report observations dropped for missingness", {
  d <- veteran
  d$karno[1:5] <- NA
  fit <- rpsurv(survival::Surv(time, status) ~ karno, data = d)
  expect_equal(fit$n, nrow(d) - 5L)
  expect_output(print(fit), "5 observations deleted due to missingness")
  expect_output(print(summary(fit)), "5 observations deleted due to missingness")
})

test_that("non-positive times are rejected instead of giving NaN", {
  fit <- rpsurv(survival::Surv(time, status) ~ trt + karno, data = veteran, tve = "karno")
  expect_error(predict(fit, newdata = data.frame(trt = 1, karno = 60), times = c(0, 1)), "positive")
  expect_error(tvecurve(fit, "karno", times = c(0, 1)), "positive")
  expect_error(rmstdiff(fit, data.frame(trt = 1, karno = 60), data.frame(trt = 0, karno = 60),
                         tau = -1), "positive")
})

test_that("a non-positive fitted hazard is reported by predict and tvecurve", {
  fit <- rpsurv(survival::Surv(time, status) ~ trt + karno, data = veteran, tve = "karno")
  bad <- fit
  # make d(eta)/d(log t) negative at both times for a karno of 100 (mildly, so survival does not round to 1)
  bad$coefficients["karno:s(logt)1"] <- -0.05
  expect_warning(predict(bad, newdata = data.frame(trt = 1, karno = 100), times = c(10, 100),
                         type = "hazard"), "hazard is not positive")
  expect_warning(predict(bad, newdata = data.frame(trt = 1, karno = 100),
                         newdata0 = data.frame(trt = 1, karno = 50), times = c(10, 100),
                         type = "hr"), "hazard is not positive")
  expect_warning(tvecurve(bad, "karno", times = c(10, 100), ref = 50), "hazard is not positive")
  # survival-based predictions: the curve itself increases
  hi <- data.frame(trt = 1, karno = 100); lo <- data.frame(trt = 1, karno = 50); tt <- c(10, 100)
  expect_warning(p <- predict(bad, hi, times = tt), "survival increases")
  expect_gt(p$est[2], p$est[1])
  expect_warning(predict(bad, hi, times = tt, marginal = TRUE), "survival increases")
  expect_warning(predict(bad, hi, lo, times = tt, type = "sdiff"), "survival increases")
  expect_warning(rmstdiff(bad, hi, lo, tau = 100), "survival increases")
  expect_silent(predict(fit, hi, times = tt, se.fit = TRUE))
  expect_silent(predict(fit, newdata = data.frame(trt = 1, karno = 100), times = c(10, 100),
                        type = "hazard", se.fit = TRUE))
})

test_that("unusable standard errors are reported by predict and the effect curves", {
  fit <- rpsurv(survival::Surv(time, status) ~ trt + karno, data = veteran, tve = "karno",
                nle = "karno")
  na_fit <- fit
  na_fit$vcov[] <- NA_real_
  expect_warning(predict(na_fit, newdata = data.frame(trt = 1, karno = 60), times = 10,
                         se.fit = TRUE), "unavailable")
  expect_warning(nlecurve(na_fit, "karno", at = 70, ref = 50), "unavailable")
  npd <- fit
  npd$vcov <- -diag(diag(fit$vcov))
  dimnames(npd$vcov) <- dimnames(fit$vcov)
  expect_warning(tvecurve(npd, "karno", times = 10), "not positive definite")
})

test_that("summary() gives NA SEs with one clear warning for a non-PD vcov", {
  fit <- rpsurv(survival::Surv(time, status) ~ trt + karno, data = veteran, df = 2)
  fit$vcov[2, 2] <- -1
  w <- character()
  s <- withCallingHandlers(summary(fit), warning = function(cnd) {
    w <<- c(w, conditionMessage(cnd)); invokeRestart("muffleWarning")
  })
  expect_length(w, 1L)
  expect_match(w, "not positive definite")
  expect_true(any(is.na(s$coefficients[, "se(coef)"])))
})

test_that("summary() puts nle and tve spline terms in their own block, without exp()", {
  d <- transform(brcancer, hormon = as.numeric(hormon))
  f <- rpsurv(survival::Surv(rectime, censrec) ~ hormon + x1, d, nle = "x1", tve = "hormon", tve.df = 2)
  s <- summary(f)
  expect_equal(rownames(s$coefficients)[s$spline],
               c("x1:s(x)1", "x1:s(x)2", "x1:s(x)3", "hormon:s(logt)1", "hormon:s(logt)2"))
  out <- capture.output(print(s))
  cov <- out[seq(grep("^Covariate effects", out), grep("^Spline terms", out) - 1L)]
  expect_true(any(grepl("^hormon ", cov)))
  expect_false(any(grepl(":s\\(", cov)))
  expect_false(any(grepl("e\\+", cov))) # no exp() of spline terms forcing scientific notation
})

test_that("left truncation: the fit reaches the higher of the local maxima", {
  # PH, turning-hazard baseline, entry uniform on (0, 0.5): the likelihood has several local maxima.
  # rpsurv 0.9.0 (Kaplan-Meier start ignoring entry) stopped at -788.164 on these data.
  S0 <- function(t) 0.7 * exp(-0.3 * t^2.5) + 0.3 * exp(-0.1 * t^0.8)
  set.seed(2)
  n <- 600; z <- rbinom(n, 1, 0.5); u <- runif(n)
  t <- exp(vapply(seq_len(n), function(i)
    uniroot(function(s) S0(exp(s))^exp(-0.5 * z[i]) - u[i], c(-12, 6))$root, 0))
  c <- pmin(runif(n, 2, 8), 6); e <- runif(n, 0, 0.5)
  d <- data.frame(entry = e, time = pmin(t, c), status = as.numeric(t <= c), z)
  d <- d[d$time > d$entry, ]
  f <- rpsurv(survival::Surv(entry, time, status) ~ z, d)
  expect_equal(f$loglik, -787.747278, tolerance = 1e-6)
  expect_true(all(is.finite(sqrt(diag(vcov(f))))))
})
