skip_rstpm2 <- !requireNamespace("rstpm2", quietly = TRUE)

get_brcancer <- function() {
  d <- get(data("brcancer", package = "rstpm2", envir = environment()))
  d$hormon <- as.numeric(d$hormon)
  d
}

test_that("basic PH fit recovers a sensible model on brcancer", {
  d <- get_brcancer()
  fit <- rpsurv(survival::Surv(rectime, censrec) ~ hormon, data = d, df = 4, scale = "hazard")
  expect_s3_class(fit, "rpsurv")
  expect_equal(fit$convergence, 0L)
  expect_true(fit$loglik > -3000)
  expect_true(is.finite(sqrt(diag(fit$vcov))["hormon"]))
})

test_that("PH scale matches rstpm2::stpm2 coefficients and log-likelihood", {
  skip_if_not_installed("rstpm2")
  suppressPackageStartupMessages(library(rstpm2)) # stpm2() calls internal gsm() unqualified
  d <- get_brcancer()
  fit <- rpsurv(survival::Surv(rectime, censrec) ~ hormon, data = d, df = 4, scale = "hazard")
  ref <- rstpm2::stpm2(survival::Surv(rectime, censrec) ~ hormon, data = d, df = 4)

  expect_equal(unname(coef(fit)["hormon"]), unname(coef(ref)["hormon"]), tolerance = 1e-3)
  expect_equal(fit$loglik, -ref@min, tolerance = 1e-4)
})

test_that("PO and probit scales match rstpm2::stpm2", {
  skip_if_not_installed("rstpm2")
  suppressPackageStartupMessages(library(rstpm2)) # stpm2() calls internal gsm() unqualified
  d <- get_brcancer()

  fit_po <- rpsurv(survival::Surv(rectime, censrec) ~ hormon, data = d, df = 4, scale = "odds")
  ref_po <- rstpm2::stpm2(survival::Surv(rectime, censrec) ~ hormon, data = d, df = 4, link.type = "PO")
  expect_equal(unname(coef(fit_po)["hormon"]), unname(coef(ref_po)["hormon"]), tolerance = 1e-3)

  fit_pr <- rpsurv(survival::Surv(rectime, censrec) ~ hormon, data = d, df = 4, scale = "normal")
  ref_pr <- rstpm2::stpm2(survival::Surv(rectime, censrec) ~ hormon, data = d, df = 4, link.type = "probit")
  expect_equal(unname(coef(fit_pr)["hormon"]), unname(coef(ref_pr)["hormon"]), tolerance = 1e-3)
})

test_that("predict returns monotone decreasing survival curves", {
  d <- get_brcancer()
  fit <- rpsurv(survival::Surv(rectime, censrec) ~ hormon, data = d, df = 4)
  pred <- predict(fit, newdata = data.frame(hormon = 0), type = "survival")
  expect_true(all(diff(pred$est) <= 1e-8))
  expect_true(all(pred$est >= 0 & pred$est <= 1))
})

test_that("residuals and print/summary methods run without error", {
  d <- get_brcancer()
  fit <- rpsurv(survival::Surv(rectime, censrec) ~ hormon, data = d, df = 4)
  expect_length(residuals(fit, type = "coxsnell"), fit$n)
  expect_length(residuals(fit, type = "martingale"), fit$n)
  expect_length(residuals(fit, type = "deviance"), fit$n)
  expect_true(all(residuals(fit, type = "coxsnell") >= 0))
  expect_output(print(fit))
  expect_output(print(summary(fit)))
})

test_that("kmcompareplot and coxsnellplot run without error", {
  d <- get_brcancer()
  fit <- rpsurv(survival::Surv(rectime, censrec) ~ hormon, data = d, df = 4)
  tmp <- tempfile(fileext = ".png")
  grDevices::png(tmp)
  expect_error(kmcompareplot(fit, by = "hormon"), NA)
  expect_error(coxsnellplot(fit), NA)
  grDevices::dev.off()
  unlink(tmp)
})

test_that("time-varying effect (tve) fits without error", {
  d <- get_brcancer()
  fit <- rpsurv(survival::Surv(rectime, censrec) ~ hormon, data = d, df = 4, tve = "hormon", tve.df = 2)
  expect_s3_class(fit, "rpsurv")
  expect_true(fit$convergence == 0L)
})

test_that("predict(type = 'hr') matches exp(coef) under proportional hazards", {
  d <- get_brcancer()
  fit <- rpsurv(survival::Surv(rectime, censrec) ~ hormon, data = d, df = 4)
  tt <- seq(min(d$rectime[d$censrec == 1]), max(d$rectime), length.out = 10)

  hr <- predict(fit,
    newdata = data.frame(hormon = 1), newdata0 = data.frame(hormon = 0),
    times = tt, type = "hr"
  )
  expect_equal(hr$est, rep(exp(unname(coef(fit)["hormon"])), length(tt)), tolerance = 1e-8)
})

test_that("predict(type = 'hr') is the ratio of two type = 'hazard' predictions under tve", {
  d <- get_brcancer()
  tt <- seq(200, 2000, length.out = 8)

  fit <- rpsurv(survival::Surv(rectime, censrec) ~ hormon, data = d, df = 4, tve = "hormon", tve.df = 3)
  h1 <- predict(fit, newdata = data.frame(hormon = 1), times = tt, type = "hazard")
  h0 <- predict(fit, newdata = data.frame(hormon = 0), times = tt, type = "hazard")
  hr <- predict(fit,
    newdata = data.frame(hormon = 1), newdata0 = data.frame(hormon = 0),
    times = tt, type = "hr"
  )
  expect_equal(hr$est, h1$est / h0$est)
})

test_that("predict(type = 'hr') matches rstpm2::predict(type = 'hr') under tve (interactive cross-check)", {
  skip_if_not_installed("rstpm2")
  skip_on_cran()
  skip_on_ci()
  # S4/S3 predict() dispatch for rstpm2's "stpm2" class is not reliably
  # visible from inside another package's namespace under R CMD check
  # (it resolves via UseMethod() there rather than the S4 method rstpm2
  # registers once attached at top level), so this cross-check is kept
  # interactive-only rather than run under automated R CMD check/CI; the
  # two tests above already cover exactness (PH closed form) and internal
  # consistency (ratio of two hazard predictions).
  skip_if_not(interactive(), "rstpm2 predict() S4 cross-check is interactive-only")
  suppressPackageStartupMessages(library(rstpm2))
  d <- get_brcancer()
  tt <- seq(200, 2000, length.out = 8)

  fit <- rpsurv(survival::Surv(rectime, censrec) ~ hormon, data = d, df = 4, tve = "hormon", tve.df = 3)
  hr <- predict(fit,
    newdata = data.frame(hormon = 1), newdata0 = data.frame(hormon = 0),
    times = tt, type = "hr"
  )

  ref <- rstpm2::stpm2(survival::Surv(rectime, censrec) ~ hormon, data = d, df = 4, tvc = list(hormon = 3))
  ref_hr <- predict(ref, newdata = data.frame(hormon = 0), type = "hr", var = "hormon", full = TRUE, grid = TRUE)
  ref_est <- stats::approx(ref_hr$rectime, ref_hr$Estimate, xout = tt)$y
  expect_equal(hr$est, ref_est, tolerance = 0.1)
})

test_that("analytic log(hazard) and survival gradients match numDeriv on all three scales", {
  skip_if_not_installed("numDeriv")
  d <- get_brcancer()

  for (sc in c("hazard", "odds", "normal")) {
    fit <- rpsurv(survival::Surv(rectime, censrec) ~ hormon, data = d, df = 4, scale = sc)
    tt <- c(200, 800, 1800)
    log_tt <- log(tt)
    cov_i <- data.frame(hormon = 1)

    des <- rpsurv:::rp_predict_design(fit, cov_i, log_tt)
    grad_loghaz_analytic <- rpsurv:::rp_grad_loghaz(des, sc)
    grad_surv_analytic <- rpsurv:::rp_grad_surv(des, sc)

    loghaz_fun <- function(b) {
      obj <- fit; obj$coefficients <- b
      d2 <- rpsurv:::rp_predict_design(obj, cov_i, log_tt)
      log(rpsurv:::rp_hazard_from_design(d2, tt, sc))
    }
    surv_fun <- function(b) {
      obj <- fit; obj$coefficients <- b
      rpsurv:::rp_predict_design(obj, cov_i, log_tt)$S
    }

    grad_loghaz_numeric <- numDeriv::jacobian(loghaz_fun, fit$coefficients)
    grad_surv_numeric <- numDeriv::jacobian(surv_fun, fit$coefficients)

    expect_equal(unname(grad_loghaz_analytic), unname(grad_loghaz_numeric), tolerance = 1e-4)
    expect_equal(unname(grad_surv_analytic), unname(grad_surv_numeric), tolerance = 1e-4)
  }
})

test_that("predict(se.fit = TRUE) works for hazard, hr and sdiff and gives sane intervals", {
  d <- get_brcancer()
  fit <- rpsurv(survival::Surv(rectime, censrec) ~ hormon, data = d, df = 4, tve = "hormon", tve.df = 3)
  tt <- seq(200, 2000, length.out = 6)

  hz <- predict(fit, newdata = data.frame(hormon = 1), times = tt, type = "hazard", se.fit = TRUE)
  expect_true(all(hz$lower <= hz$est & hz$est <= hz$upper))
  expect_true(all(hz$lower > 0))

  hr <- predict(fit,
    newdata = data.frame(hormon = 1), newdata0 = data.frame(hormon = 0),
    times = tt, type = "hr", se.fit = TRUE
  )
  expect_true(all(hr$lower <= hr$est & hr$est <= hr$upper))
  expect_true(all(hr$lower > 0))

  sd <- predict(fit,
    newdata = data.frame(hormon = 1), newdata0 = data.frame(hormon = 0),
    times = tt, type = "sdiff", se.fit = TRUE
  )
  expect_true(all(sd$lower <= sd$est & sd$est <= sd$upper))
  expect_true(all(sd$est >= -1 & sd$est <= 1))
})

test_that("rmstdiff matches a manual trapezoidal integral of predict(type = 'sdiff') and has a sane SE", {
  d <- get_brcancer()
  fit <- rpsurv(survival::Surv(rectime, censrec) ~ hormon, data = d, df = 4, tve = "hormon", tve.df = 3)
  tau <- 1500

  rd <- rmstdiff(fit, newdata = data.frame(hormon = 1), newdata0 = data.frame(hormon = 0),
                   tau = tau, se.fit = TRUE, n_grid = 300)
  expect_true(rd$se > 0)
  expect_true(rd$lower <= rd$est && rd$est <= rd$upper)

  grid <- seq(1e-6, tau, length.out = 300)
  sd <- predict(fit,
    newdata = data.frame(hormon = 1), newdata0 = data.frame(hormon = 0),
    times = grid, type = "sdiff"
  )
  manual <- sum(diff(grid) * (sd$est[-1] + sd$est[-length(sd$est)]) / 2)
  expect_equal(rd$est, manual, tolerance = 1e-6)
})

test_that("predict(type = 'hr') errors without both newdata and newdata0", {
  d <- get_brcancer()
  fit <- rpsurv(survival::Surv(rectime, censrec) ~ hormon, data = d, df = 4)
  expect_error(predict(fit, newdata = data.frame(hormon = 1), type = "hr"), "newdata0")
  expect_error(predict(fit, newdata0 = data.frame(hormon = 0), type = "hr"), "newdata0")
})

test_that("left truncation (counting-process) matches rstpm2::stpm2", {
  skip_if_not_installed("rstpm2")
  suppressPackageStartupMessages(library(rstpm2))
  d <- get_brcancer()
  set.seed(1)
  d$entry <- d$rectime * stats::runif(nrow(d), 0, 0.3)

  fit <- rpsurv(survival::Surv(entry, rectime, censrec) ~ hormon, data = d, df = 4)
  ref <- rstpm2::stpm2(survival::Surv(entry, rectime, censrec) ~ hormon, data = d, df = 4)

  expect_true(fit$counting)
  expect_equal(unname(coef(fit)["hormon"]), unname(coef(ref)["hormon"]), tolerance = 1e-2)
  expect_equal(fit$loglik, -ref@min, tolerance = 1e-2)
})

test_that("genuine time-varying covariate (counting-process split data) fits and improves fit vs baseline", {
  d <- get_brcancer()
  d$id <- seq_len(nrow(d))
  # split each subject's follow-up at the midpoint and let x1 change value there,
  # simulating a covariate that is updated partway through follow-up
  half <- d$rectime / 2
  first <- data.frame(id = d$id, start = 0, stop = half, status = 0, hormon = d$hormon, x1 = d$x1)
  second <- data.frame(id = d$id, start = half, stop = d$rectime, status = d$censrec,
                        hormon = d$hormon, x1 = d$x1 + 1)
  long <- rbind(first, second)
  long <- long[long$start < long$stop, ]

  fit <- rpsurv(survival::Surv(start, stop, status) ~ hormon + x1, data = long, df = 4)
  expect_s3_class(fit, "rpsurv")
  expect_true(fit$counting)
  expect_true(fit$convergence == 0L)
  expect_true(is.finite(coef(fit)["x1"]))
})

test_that("tve on a large-scale covariate gives a positive-definite vcov (veteran karno)", {
  fit <- rpsurv(survival::Surv(time, status) ~ trt + karno, data = veteran, tve = "karno")
  expect_equal(fit$convergence, 0L)
  expect_true(all(is.finite(sqrt(diag(vcov(fit))))))
  expect_gt(min(eigen(vcov(fit), symmetric = TRUE, only.values = TRUE)$values), 0)
  expect_no_warning(summary(fit))
  # stored reference: rstpm2 1.6.9, stpm2(Surv(time, status) ~ trt + karno,
  # data = veteran, df = 4, tvc = list(karno = 3))
  expect_equal(fit$loglik, -718.43730, tolerance = 1e-6)
  expect_equal(unname(coef(fit)[c("trt", "karno")]), c(-0.02426851, -0.03462938), tolerance = 1e-3)
  expect_equal(unname(sqrt(diag(vcov(fit)))[c("(Intercept)", "trt", "karno")]),
               c(2.31288908, 0.18918273, 0.05287666), tolerance = 1e-4)

  tc <- tvecurve(fit, "karno", ref = 50)
  expect_true(all(is.finite(tc$se)) && all(tc$se > 0))
  expect_true(all(is.finite(tc$lower)) && all(is.finite(tc$upper)))
  fit2 <- rpsurv(survival::Surv(time, status) ~ trt + karno, data = veteran,
                 tve = "karno", nle = "karno")
  expect_true(all(is.finite(sqrt(diag(vcov(fit2))))))
  expect_true(all(is.finite(tvecurve(fit2, "karno", ref = 50)$se)))
})

# Map an rpsurv fit into stpm2's parameterisation (same model space, different
# spline bases): X_rp = X_st M, so b_st = M b_rp and V_st = M V_rp M'.
rp_in_stpm2_basis <- function(fit, ref) {
  M <- qr.solve(ref@args$X, fit$X)
  list(coef = drop(M %*% coef(fit)), vcov = M %*% vcov(fit) %*% t(M))
}

test_that("tve fits match rstpm2::stpm2 in coefficients and full vcov", {
  skip_if_not_installed("rstpm2")
  suppressPackageStartupMessages(library(rstpm2)) # stpm2() calls internal gsm() unqualified
  d <- get_brcancer()
  cases <- list(
    list(rpsurv(survival::Surv(time, status) ~ trt + karno, data = veteran, tve = "karno"),
         rstpm2::stpm2(survival::Surv(time, status) ~ trt + karno, data = veteran, df = 4,
                       tvc = list(karno = 3))),
    list(rpsurv(survival::Surv(rectime, censrec) ~ hormon + x1 + x5, data = d, tve = "x1"),
         rstpm2::stpm2(survival::Surv(rectime, censrec) ~ hormon + x1 + x5, data = d, df = 4,
                       tvc = list(x1 = 3))),
    list(rpsurv(survival::Surv(rectime, censrec) ~ hormon + x6, data = d, tve = "x6", scale = "normal"),
         rstpm2::stpm2(survival::Surv(rectime, censrec) ~ hormon + x6, data = d, df = 4,
                       tvc = list(x6 = 3), link.type = "probit"))
  )
  for (cs in cases) {
    fit <- cs[[1]]; ref <- cs[[2]]
    mapped <- rp_in_stpm2_basis(fit, ref)
    expect_equal(fit$loglik, -ref@min, tolerance = 1e-6)
    expect_equal(unname(mapped$coef), unname(coef(ref)), tolerance = 1e-3)
    expect_equal(unname(sqrt(diag(mapped$vcov))), unname(sqrt(diag(vcov(ref)))), tolerance = 1e-3)
  }
})

test_that("a factor covariate is coded by treatment contrasts and matches rstpm2::stpm2", {
  fit <- rpsurv(survival::Surv(time, status) ~ celltype + karno, data = veteran)
  expect_false("celltypesquamous" %in% names(coef(fit)))
  expect_true(all(c("celltypesmallcell", "celltypeadeno", "celltypelarge") %in% names(coef(fit))))
  expect_equal(qr(fit$X)$rank, ncol(fit$X))
  expect_true(all(is.finite(sqrt(diag(vcov(fit))))))
  skip_if_not_installed("rstpm2")
  suppressPackageStartupMessages(library(rstpm2)) # stpm2() calls internal gsm() unqualified
  ref <- rstpm2::stpm2(survival::Surv(time, status) ~ celltype + karno, data = veteran, df = 4)
  mapped <- rp_in_stpm2_basis(fit, ref)
  expect_equal(fit$loglik, -ref@min, tolerance = 1e-6)
  expect_equal(unname(mapped$coef), unname(coef(ref)), tolerance = 1e-3)
  expect_equal(unname(sqrt(diag(mapped$vcov))), unname(sqrt(diag(vcov(ref)))), tolerance = 1e-3)
})

test_that("cumulative hazard confidence limits are ordered and do not overflow", {
  for (sc in c("hazard", "odds", "normal")) {
    fit <- rpsurv(survival::Surv(time, status) ~ karno, data = veteran, scale = sc)
    p <- predict(fit, newdata = data.frame(karno = c(30, 90)), times = c(1, 50, 300, 1e5),
                 type = "cumhaz", se.fit = TRUE)
    expect_true(all(is.finite(p$est)))
    expect_true(all(p$lower <= p$est & p$est <= p$upper))
    s <- predict(fit, newdata = data.frame(karno = c(30, 90)), times = c(1, 50, 300),
                 type = "survival", se.fit = TRUE)
    ok <- s$est > 1e-12
    expect_equal(p$est[p$time <= 300][ok], -log(s$est[ok]), tolerance = 1e-8)
    expect_equal(p$lower[p$time <= 300][ok], -log(s$upper[ok]), tolerance = 1e-8)
  }
})

test_that("summary() baseline table has no exp(coef) and prints without scientific notation", {
  bc <- brcancer
  bc$hormon <- as.numeric(bc$hormon)
  fit <- rpsurv(survival::Surv(rectime, censrec) ~ hormon, data = bc, df = 4)
  out <- capture.output(summary(fit))
  base <- out[grep("^Baseline spline terms", out) + 1L]
  expect_false(grepl("exp(coef)", base, fixed = TRUE))
  expect_true(any(grepl("^\\(Intercept\\) +-19\\.5955 +3\\.2573", out)))
  expect_true(any(grepl("Log-likelihood = -2606.47, AIC = 5224.94", out, fixed = TRUE)))
  expect_true(any(grepl("n = 686, number of events = 299, parameters = 6", out, fixed = TRUE)))
})

test_that("rmstdiff gives one conditional contrast per row of a multi-row newdata", {
  d <- get_brcancer()
  fit <- rpsurv(survival::Surv(rectime, censrec) ~ hormon + x1, data = d, df = 4,
                tve = "hormon", tve.df = 2)
  nd <- data.frame(x1 = c(40, 55, 70))
  rc <- rmstdiff(fit, transform(nd, hormon = 1), transform(nd, hormon = 0),
                  tau = 1500, se.fit = TRUE)
  expect_named(rc, c("id", "est", "se", "lower", "upper"))
  expect_equal(rc$id, 1:3)
  for (i in 1:3) {
    one <- rmstdiff(fit, data.frame(hormon = 1, x1 = nd$x1[i]), data.frame(hormon = 0, x1 = nd$x1[i]),
                     tau = 1500, se.fit = TRUE)
    expect_named(one, c("est", "se", "lower", "upper"))
    expect_equal(unlist(rc[i, -1]), unlist(one), ignore_attr = TRUE)
  }
  expect_error(rmstdiff(fit, transform(nd, hormon = 1), data.frame(hormon = 0, x1 = 40), tau = 1500),
               "same number of rows")
  expect_error(rmstdiff(fit, transform(nd, hormon = 1), transform(nd, hormon = 0), tau = 1500,
                         marginal = NA), "marginal")
})

test_that("conditional rmstdiff matches rstpm2 predict(type = 'rmstdiff')", {
  skip_if_not_installed("rstpm2")
  suppressPackageStartupMessages(library(rstpm2)) # stpm2() calls internal gsm() unqualified
  d <- get_brcancer()
  fit <- rpsurv(survival::Surv(rectime, censrec) ~ hormon + x1, data = d, df = 4,
                tve = "hormon", tve.df = 2)
  ref <- rstpm2::stpm2(survival::Surv(rectime, censrec) ~ hormon + x1, data = d, df = 4,
                       tvc = list(hormon = 2))
  nd <- data.frame(x1 = c(40, 55, 70))
  rc <- rmstdiff(fit, transform(nd, hormon = 1), transform(nd, hormon = 0),
                  tau = 1500, se.fit = TRUE, n_grid = 2000)
  # call the S4 method directly (dispatch from a package namespace is
  # unreliable under R CMD check); rstpm2 reports unexposed minus exposed
  pred_stpm2 <- methods::selectMethod("predict", "stpm2")
  rr <- pred_stpm2(ref, newdata = transform(nd, hormon = 0, rectime = 1500), type = "rmstdiff",
                   var = "hormon", exposed = function(data) transform(data, hormon = 1),
                   se.fit = TRUE, n.gauss.quad = 200)
  expect_equal(rc$est, -rr$Estimate, tolerance = 1e-4)
  expect_equal(rc$se, (rr$upper - rr$lower) / (2 * stats::qnorm(0.975)), tolerance = 1e-3)
})

test_that("marginal rmstdiff averages the row contrasts, with the averaged-gradient SE", {
  d <- get_brcancer()
  fit <- rpsurv(survival::Surv(rectime, censrec) ~ hormon + x1, data = d, df = 4,
                tve = "hormon", tve.df = 2)
  nd <- d[1:25, ]
  d1 <- transform(nd, hormon = 1); d0 <- transform(nd, hormon = 0)
  rc <- rmstdiff(fit, d1, d0, tau = 1500, se.fit = TRUE)
  m <- rmstdiff(fit, d1, d0, tau = 1500, se.fit = TRUE, marginal = TRUE)
  expect_named(m, c("est", "se", "lower", "upper"))
  expect_equal(nrow(m), 1L)
  expect_equal(m$est, mean(rc$est), tolerance = 1e-10)
  # SE lies between that of the average of independent contrasts and the mean SE
  expect_true(m$se <= mean(rc$se) + 1e-8 && m$se > 0)
  # numerical gradient of the marginal estimate wrt the coefficients
  f_est <- function(b) {
    g <- fit; g$coefficients <- b
    rmstdiff(g, d1, d0, tau = 1500, marginal = TRUE)$est
  }
  b <- fit$coefficients
  grad <- vapply(seq_along(b), function(j) {
    h <- 1e-5 * max(1, abs(b[j])); bp <- b; bm <- b; bp[j] <- b[j] + h; bm[j] <- b[j] - h
    (f_est(bp) - f_est(bm)) / (2 * h)
  }, 0)
  expect_equal(m$se, sqrt(drop(grad %*% fit$vcov %*% grad)), tolerance = 1e-4)
})

test_that("predict(type = 'rmst') matches rstpm2 and is consistent with rmstdiff", {
  skip_if_not_installed("rstpm2")
  suppressPackageStartupMessages(library(rstpm2))
  d <- get_brcancer()
  nd <- data.frame(hormon = c(0, 1, 1), x1 = c(40, 55, 70))
  pred_stpm2 <- methods::selectMethod("predict", "stpm2")
  for (sc in c("hazard", "odds", "normal")) {
    fit <- rpsurv(survival::Surv(rectime, censrec) ~ hormon + x1, data = d, df = 4, scale = sc,
                  tve = "hormon", tve.df = 2)
    ref <- rstpm2::stpm2(survival::Surv(rectime, censrec) ~ hormon + x1, data = d, df = 4,
                         tvc = list(hormon = 2),
                         link.type = c(hazard = "PH", odds = "PO", normal = "probit")[[sc]])
    p <- predict(fit, nd, times = c(800, 1500), type = "rmst", se.fit = TRUE)
    expect_named(p, c("id", "time", "est", "lower", "upper"))
    expect_equal(p$id, rep(1:3, each = 2)); expect_equal(p$time, rep(c(800, 1500), 3))
    for (tau in c(800, 1500)) {
      rr <- pred_stpm2(ref, newdata = transform(nd, rectime = tau), type = "rmst", se.fit = TRUE,
                       n.gauss.quad = 200)
      q <- p[p$time == tau, ]
      expect_equal(q$est, rr$Estimate, tolerance = 1e-4)
      expect_equal(q$upper - q$lower, rr$upper - rr$lower, tolerance = 5e-3)
    }
    a <- predict(fit, transform(nd, hormon = 1), times = 1500, type = "rmst")$est
    b <- predict(fit, transform(nd, hormon = 0), times = 1500, type = "rmst")$est
    expect_equal(a - b, rmstdiff(fit, transform(nd, hormon = 1), transform(nd, hormon = 0), tau = 1500)$est)
  }
})

test_that("marginal rmst is the mean over rows with the averaged-gradient SE", {
  d <- get_brcancer()
  fit <- rpsurv(survival::Surv(rectime, censrec) ~ hormon + x1, data = d, df = 4, tve = "hormon", tve.df = 2)
  nd <- d[1:25, ]
  rm <- function(f, ...) predict(f, nd, times = 1500, type = "rmst", ...)
  m <- rm(fit, marginal = TRUE, se.fit = TRUE)
  expect_equal(nrow(m), 1L)
  expect_equal(m$est, mean(rm(fit)$est))
  b <- fit$coefficients
  grad <- vapply(seq_along(b), function(j) {
    h <- 1e-5 * max(1, abs(b[j])); up <- dn <- fit
    up$coefficients[j] <- b[j] + h; dn$coefficients[j] <- b[j] - h
    (rm(up, marginal = TRUE)$est - rm(dn, marginal = TRUE)$est) / (2 * h)
  }, 0)
  expect_equal((m$upper - m$lower) / (2 * stats::qnorm(0.975)), sqrt(drop(grad %*% fit$vcov %*% grad)),
               tolerance = 1e-4)
  expect_error(predict(fit, nd, type = "rmst"), "requires `times`")
})

test_that("Surv() is re-exported, so a bare Surv() works without attaching survival", {
  expect_identical(rpsurv::Surv, survival::Surv)
  d <- data.frame(time = c(5, 8, 12, 20, 25, 30, 41, 50), status = c(1, 1, 0, 1, 1, 0, 1, 1))
  fit <- eval(quote(rpsurv(Surv(time, status) ~ 1, d, df = 1)), list(d = d), asNamespace("rpsurv"))
  expect_s3_class(fit, "rpsurv")
})
