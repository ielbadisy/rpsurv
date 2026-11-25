# PH data with a log-normal baseline, examined at 4 random visits: left-, interval- and right-censored
ic_sim <- function(n, b = c(0.5, -0.7), nexact = 0) {
  x <- stats::rnorm(n); z <- stats::rbinom(n, 1, 0.5)
  t <- exp(stats::qnorm(1 - exp(log(stats::runif(n)) * exp(-(b[1] * x + b[2] * z)))) * 0.6 + 0.3)
  v <- cbind(0, t(apply(matrix(stats::runif(n * 4, 0.1, 1.2), n), 1, cumsum)))
  L <- apply(v * (v < t), 1, max); R <- apply(ifelse(v >= t, v, Inf), 1, min)
  L[L == 0] <- NA; R[!is.finite(R)] <- NA
  ex <- seq_len(nexact); L[ex] <- R[ex] <- t[ex]
  data.frame(L, R, x, z)
}
ic_types <- function(d) table(unclass(survival::Surv(d$L, d$R, type = "interval2"))[, 3])

test_that("df = 1 is survreg's Weibull, log-logistic and log-normal model", {
  set.seed(1)
  d <- ic_sim(500, nexact = 50)
  expect_length(ic_types(d), 4L)
  DIST <- c(hazard = "weibull", odds = "loglogistic", normal = "lognormal")
  for (sc in names(DIST)) {
    f <- rpsurv(survival::Surv(L, R, type = "interval2") ~ x + z, d, df = 1, scale = sc)
    s <- survival::survreg(survival::Surv(L, R, type = "interval2") ~ x + z, d, dist = DIST[[sc]])
    expect_lt(abs(f$loglik - s$loglik[2]), 1e-6)
    # eta = (log t - mu) / sigma, decreasing in mu on every scale
    expect_equal(coef(f)[c("x", "z")], -coef(s)[c("x", "z")] / s$scale, tolerance = 1e-4)
  }
})

test_that("mixed censoring: equivalent codings give the same fit", {
  set.seed(2)
  d <- ic_sim(400, nexact = 40)
  f <- rpsurv(survival::Surv(L, R, type = "interval2") ~ x + z, d, df = 3)
  expect_true(f$ic)
  expect_equal(f$nevent, sum(!is.na(d$R)))
  # left-censored rows as L = 0
  f0 <- rpsurv(survival::Surv(ifelse(is.na(L), 0, L), R, type = "interval2") ~ x + z, d, df = 3)
  expect_equal(coef(f0), coef(f), tolerance = 1e-8)
  # Surv(time, time2, event, type = "interval")
  y <- unclass(survival::Surv(d$L, d$R, type = "interval2"))
  d$t1 <- y[, 1]; d$t2 <- ifelse(y[, 3] == 3, y[, 2], NA); d$ev <- y[, 3]
  fi <- rpsurv(survival::Surv(t1, t2, ev, type = "interval") ~ x + z, d, df = 3)
  expect_equal(fi$loglik, f$loglik)
  expect_equal(coef(fi), coef(f))
  expect_output(print(f), "interval-censored \\(40 exact, \\d+ right-, \\d+ left-, \\d+ interval-censored\\)")
})

test_that("exact and right-censored rows coded as intervals give the right-censored fit", {
  d <- veteran
  d$L <- d$time; d$R <- ifelse(d$status == 1, d$time, NA)
  for (sc in c("hazard", "odds", "normal")) {
    a <- rpsurv(survival::Surv(time, status) ~ trt + karno, d, df = 3, tve = "trt", nle = "karno", scale = sc)
    b <- rpsurv(survival::Surv(L, R, type = "interval2") ~ trt + karno, d, df = 3, tve = "trt",
                nle = "karno", scale = sc)
    expect_equal(b$knots, a$knots)
    expect_equal(b$loglik, a$loglik, tolerance = 1e-8)
    expect_equal(coef(b), coef(a), tolerance = 1e-6)
    expect_equal(vcov(b), vcov(a), tolerance = 1e-4)
  }
  # Surv(time, event, type = "left"): event 0 is left-censored
  dl <- transform(d, L = ifelse(status == 1, time, NA), R = time)
  expect_equal(coef(rpsurv(survival::Surv(time, status, type = "left") ~ trt, d, df = 2)),
               coef(rpsurv(survival::Surv(L, R, type = "interval2") ~ trt, dl, df = 2)))
})

test_that("the interval-censored gradient is the derivative of the log-likelihood", {
  skip_if_not_installed("numDeriv")
  set.seed(3)
  d <- ic_sim(300, nexact = 30)
  for (sc in c("hazard", "odds", "normal")) {
    f <- rpsurv(survival::Surv(L, R, type = "interval2") ~ x + z, d, df = 3, tve = "z", scale = sc)
    b <- coef(f) * 0.98
    w <- stats::runif(nrow(d))
    fn <- function(b) rp_ic_negloglik_grad_cpp(b, f$X, f$dX, f$X2, f$status, f$log_time, rp_scale_code(sc), w)
    expect_equal(fn(b)$gradient, numDeriv::grad(function(b) fn(b)$value, b), tolerance = 1e-6)
  }
})

test_that("with the same knots the likelihood is rstpm2's", {
  skip_if_not_installed("rstpm2")
  suppressPackageStartupMessages(library(rstpm2)) # stpm2() calls internal gsm() unqualified
  set.seed(2024)
  d <- ic_sim(1000)
  y <- unclass(survival::Surv(d$L, d$R, type = "interval2"))
  d$t1 <- y[, 1]; d$t2 <- ifelse(y[, 3] == 3, y[, 2], y[, 1]); d$ev <- y[, 3]
  f <- rpsurv(survival::Surv(t1, t2, ev, type = "interval") ~ x + z, d, df = 3)
  k <- f$knots
  r <- rstpm2::stpm2(survival::Surv(t1, t2, ev, type = "interval") ~ x + z, data = d,
                     smooth.formula = ~ nsx(log(t1), knots = k[2:3], Boundary.knots = k[c(1, 4)]))
  expect_lt(abs(f$loglik + r@min), 1e-6)
  expect_equal(coef(f)[c("x", "z")], coef(r)[c("x", "z")], tolerance = 1e-4)
})

test_that("log hazard ratios agree with icenReg's semi-parametric and parametric PH fits", {
  skip_if_not_installed("icenReg")
  set.seed(2024)
  d <- ic_sim(1000)
  d0 <- transform(d, L = ifelse(is.na(L), 0, L), R = ifelse(is.na(R), Inf, R))
  f1 <- rpsurv(survival::Surv(L, R, type = "interval2") ~ x + z, d, df = 1)
  pw <- icenReg::ic_par(cbind(L, R) ~ x + z, d0, model = "ph", dist = "weibull")
  expect_equal(coef(f1)[c("x", "z")], coef(pw)[c("x", "z")], tolerance = 1e-4)
  expect_lt(abs(f1$loglik - pw$llk), 1e-6)
  sp <- icenReg::ic_sp(cbind(L, R) ~ x + z, d0, model = "ph")
  for (k in 2:4) {
    f <- rpsurv(survival::Surv(L, R, type = "interval2") ~ x + z, d, df = k)
    expect_lt(max(abs(coef(f)[c("x", "z")] - coef(sp))), 0.005)
  }
})

test_that("log hazard ratios are close to unbiased under interval censoring", {
  skip_on_cran()
  set.seed(5)
  B <- 100
  r <- t(replicate(B, {
    f <- rpsurv(survival::Surv(L, R, type = "interval2") ~ x + z, ic_sim(400), df = 3)
    se <- sqrt(diag(vcov(f)))[c("x", "z")]
    c(coef(f)[c("x", "z")], abs(coef(f)[c("x", "z")] - c(0.5, -0.7)) < stats::qnorm(0.975) * se)
  }))
  expect_lt(max(abs(colMeans(r[, 1:2]) - c(0.5, -0.7))), 0.03)
  expect_true(all(colMeans(r[, 3:4]) > 0.88))
})

test_that("methods work for interval-censored fits, or stop clearly", {
  set.seed(4)
  d <- ic_sim(300, nexact = 20)
  f <- rpsurv(survival::Surv(L, R, type = "interval2") ~ x + z, d, df = 3, tve = "z", nle = "x")
  p <- predict(f, data.frame(x = 0, z = 1), se.fit = TRUE)
  expect_equal(nrow(p), 100L)
  expect_true(all(diff(p$est) <= 0) && all(is.finite(p$se)))
  expect_equal(p$time[100], max(d$L, d$R, na.rm = TRUE))
  hr <- predict(f, data.frame(x = 0, z = 1), data.frame(x = 0, z = 0), type = "hr", times = 1:2)
  expect_true(all(is.finite(hr$est)))
  expect_s3_class(summary(f), "summary.rpsurv")
  expect_true(is.finite(BIC(f)))
  expect_true(all(is.finite(tvecurve(f, "z")$est)))
  expect_true(all(is.finite(nlecurve(f, "x")$est)))
  pdf(NULL); on.exit(grDevices::dev.off())
  plot(f, newdata = data.frame(x = 0, z = 0:1))
  km <- plot(f, type = "km", by = "z")
  expect_setequal(km$curve, c("km", "model"))
  expect_error(residuals(f), "interval-censored")
  expect_error(plot(f, type = "coxsnell"), "interval-censored")
  d$st <- factor(ifelse(is.na(d$R), 0, 1), 0:2)
  expect_error(rpcr(survival::Surv(L, R, type = "interval2") ~ x, d), "interval-censored")
})

test_that("(0, Inf] rows are dropped with a warning, as if fitted on the subset", {
  set.seed(5)
  d <- ic_sim(200, nexact = 10); d$w <- stats::runif(200)
  d$L[1:3] <- 0; d$R[1:3] <- NA; d$R[4] <- Inf; d$L[4:5] <- d$R[5] <- NA; d$x[6] <- NA
  fm <- survival::Surv(L, R, type = "interval2") ~ x + z
  expect_warning(f <- rpsurv(fm, d, df = 3, weights = w), "^5 row\\(s\\) with censoring interval \\(0, Inf\\]")
  g <- rpsurv(fm, d[-(1:5), ], df = 3, weights = w)
  ex <- c("call", "na.action")
  expect_equal(f[setdiff(names(f), ex)], g[setdiff(names(g), ex)])
  expect_equal(c(f$n, length(f$na.action)), c(194L, 1L))
  expect_equal(c(nobs(logLik(f)), AIC(f), f$nevent), c(nobs(logLik(g)), AIC(g), g$nevent))
  nd <- data.frame(x = c(-1, 1), z = 0:1)
  expect_equal(predict(f, nd, se.fit = TRUE), predict(g, nd, se.fit = TRUE))
  # Surv(type = "interval"): (0, Inf) with event 3 is void too, (L, Inf) with event 3 right-censored
  d <- transform(d, t1 = ifelse(is.na(L), 0, L), t2 = ifelse(is.na(R), Inf, R),
                 ev = 3 - 2 * (L == R) %in% TRUE)
  expect_warning(fi <- rpsurv(survival::Surv(t1, t2, ev, type = "interval") ~ x + z, d, df = 3, weights = w),
                 "^5 row")
  expect_equal(fi$loglik, g$loglik)
  expect_equal(coef(fi), coef(g))
})
