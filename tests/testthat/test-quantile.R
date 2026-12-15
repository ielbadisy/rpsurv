qdat <- function() { set.seed(11); transform(survival::veteran, x = rbinom(nrow(survival::veteran), 1, 0.5)) }
qnd <- data.frame(age = c(40, 70), karno = c(80, 40), x = c(0, 1))
P <- c(0.01, 0.1, 0.3, 0.5, 0.7, 0.9, 0.98)
# survival at the returned quantiles, for each row of newdata
sback <- function(f, nd, q) t(vapply(seq_len(nrow(nd)), function(i) predict(f, nd[i, ], times = q[i, ])$est, P))

test_that("quantiles invert the fitted survival on the three scales, with tve and nle", {
  d <- qdat(); fo <- survival::Surv(time, status) ~ age + karno + x
  fits <- list(
    rpsurv(fo, d, df = 4),
    rpsurv(fo, d, df = 3, scale = "odds"),
    rpsurv(fo, d, df = 3, scale = "normal"),
    rpsurv(fo, d, df = 3, tve = c("karno", "x"), tve.df = 2),
    rpsurv(fo, d, df = 1, tve = "x", tve.df = 3),
    rpsurv(fo, d, df = 3, nle = "age", nle.df = 3, tve = "x", tve.df = 2)
  )
  for (f in fits) {
    q <- quantile(f, P, qnd)
    expect_equal(dim(q), c(2L, length(P)))
    expect_equal(colnames(q)[4], "50%")
    expect_true(all(t(apply(q, 1, diff)) > 0))
    expect_equal(sback(f, qnd, q), matrix(1 - P, 2, length(P), byrow = TRUE), tolerance = 1e-10)
  }
})

test_that("quantiles match a numerical root search, also beyond the boundary knots", {
  d <- qdat(); f <- rpsurv(survival::Surv(time, status) ~ karno + x, d, df = 3, tve = "x")
  p <- c(1e-6, 0.5, 1 - 1e-6)
  q <- quantile(f, p, qnd[2, ])
  num <- vapply(p, function(pp) exp(uniroot(function(u) predict(f, qnd[2, ], times = exp(u))$est - (1 - pp),
                                            c(-20, 30), tol = 1e-12)$root), 1)
  expect_equal(as.vector(q), num, tolerance = 1e-8)
  expect_true(q[1] < exp(f$knots[1]) && q[3] > exp(f$knots[length(f$knots)]))
  expect_equal(as.vector(quantile(f, c(0, 1), qnd[2, ])), c(0, Inf))
})

test_that("quantiles agree with flexsurv's numerical inversion for the same spline model", {
  skip_if_not_installed("flexsurv")
  d <- qdat()
  f <- rpsurv(survival::Surv(time, status) ~ karno, d, df = 3)
  g <- flexsurv::flexsurvspline(survival::Surv(time, status) ~ karno, d, knots = f$knots[2:3],
                                bknots = f$knots[c(1, 4)])
  nd <- data.frame(karno = c(40, 80))
  qf <- t(vapply(1:2, function(i) summary(g, newdata = nd[i, , drop = FALSE], type = "quantile",
                                         quantiles = c(0.1, 0.5, 0.9), ci = FALSE)[[1]]$est, numeric(3)))
  expect_equal(unname(quantile(f, c(0.1, 0.5, 0.9), nd)), qf, tolerance = 1e-4)
})

test_that("factor covariates and default newdata", {
  f <- rpsurv(survival::Surv(time, status) ~ celltype + karno, survival::veteran, df = 3)
  q <- quantile(f, 0.5)
  expect_equal(nrow(q), nrow(survival::veteran))
  nd <- data.frame(celltype = factor("large", levels(survival::veteran$celltype)), karno = 60)
  expect_equal(quantile(f, 0.5, nd)[1, 1], q[which(survival::veteran$celltype == "large" &
                                                    survival::veteran$karno == 60)[1], 1])
  expect_error(quantile(f, 1.5), "probs")
})

test_that("simulated times reproduce the fitted survival and refit to the same coefficients", {
  d <- qdat(); f <- rpsurv(survival::Surv(time, status) ~ karno + x, d, df = 3, tve = "x", tve.df = 2)
  s <- simulate(f, nsim = 4000, newdata = qnd[2, ], seed = 3)
  expect_equal(dim(s), c(1L, 4000L))
  tt <- c(20, 50, 100, 200, 400)
  emp <- vapply(tt, function(a) mean(unlist(s) > a), 1)
  expect_equal(emp, predict(f, qnd[2, ], times = tt)$est, tolerance = 0.03)
  expect_identical(simulate(f, 2, seed = 9), simulate(f, 2, seed = 9))
  set.seed(5); big <- d[sample(nrow(d), 20000, TRUE), ]
  tt <- simulate(f, newdata = big, seed = 2)$sim_1
  big$time <- pmin(tt, 600); big$status <- as.integer(tt <= 600)
  g <- rpsurv(survival::Surv(time, status) ~ karno + x, big, df = 3, tve = "x", tve.df = 2, knots = f$knots)
  expect_equal(coef(g)[c("karno", "x")], coef(f)[c("karno", "x")], tolerance = 0.1)
})

test_that("rpcr fits are refused", {
  set.seed(1); d <- survival::veteran
  d$ev <- factor(ifelse(d$status == 1, sample(1:2, nrow(d), TRUE), 0), 0:2)
  f <- rpcr(survival::Surv(time, ev) ~ karno, d, df = 2)
  expect_error(quantile(f), "rpcr")
  expect_error(simulate(f), "rpcr")
})
