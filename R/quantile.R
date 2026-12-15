# Event-time quantiles and simulated event times, by exact inversion of the fitted spline.
# The linear predictor is a natural cubic spline in u = log(t): cubic between consecutive knots of the
# baseline and tve splines, linear beyond the boundary knots. Solving S(t | x) = s is then a cubic
# equation within one knot interval, or a linear one in a tail (Bungey et al., 2025, for the
# proportional-hazards model; the tve terms only add knots).

# Target value of the linear predictor for a survival probability s.
#' @keywords internal
rp_link <- function(scale) {
  switch(scale,
    hazard = function(s) log(-log(s)),
    odds = function(s) log((1 - s) / s),
    normal = function(s) -stats::qnorm(s)
  )
}

# Cubic coefficients, in w = u - k[j], of the linear predictor on each knot interval, one row per subject.
#' @keywords internal
rp_pieces <- function(object, cov) {
  k <- sort(unique(c(object$knots, unlist(object$tve_knots))))
  J <- length(k) - 1L; h <- diff(k); n <- nrow(cov)
  w <- c(0, 1 / 3, 2 / 3)
  u <- c(as.vector(outer(w, h) + rep(k[-length(k)], each = 3)), k[length(k)])
  E <- matrix(0, n, length(u))
  ch <- max(1L, floor(2e5 / length(u)))
  for (r in split(seq_len(n), ceiling(seq_len(n) / ch))) {
    cr <- cov[rep(r, each = length(u)), , drop = FALSE]
    X <- rp_design(rep(u, length(r)), cr, object$knots, object$tve, object$tve_knots,
                   object$nle, object$nle_knots)$X
    E[r, ] <- matrix(X %*% object$coefficients, ncol = length(u), byrow = TRUE)
  }
  C <- lapply(seq_len(J), function(j) {
    V <- outer(h[j] * c(w, 1), 0:3, "^")
    E[, 3L * (j - 1L) + 1:4, drop = FALSE] %*% t(solve(V))
  })
  list(k = k, h = h, C = C)
}

# Range of each cubic over its interval, from the end points and the stationary points inside it.
#' @keywords internal
rp_range <- function(C, h) {
  ev <- function(w) C[, 1] + C[, 2] * w + C[, 3] * w^2 + C[, 4] * w^3
  a <- 3 * C[, 4]; b <- 2 * C[, 3]; c0 <- C[, 2]
  disc <- b^2 - 4 * a * c0
  sq <- sqrt(pmax(disc, 0))
  s1 <- ifelse(abs(a) > 1e-12, (-b - sq) / (2 * a), -c0 / b)
  s2 <- ifelse(abs(a) > 1e-12, (-b + sq) / (2 * a), -c0 / b)
  vals <- cbind(ev(0), ev(h))
  for (s in list(s1, s2)) {
    ok <- disc >= 0 & is.finite(s) & s > 0 & s < h
    vals <- cbind(vals, ifelse(ok, ev(pmin(pmax(s, 0), h)), NA))
  }
  dmin <- pmin(C[, 2], C[, 2] + 2 * C[, 3] * h + 3 * C[, 4] * h^2)
  ok <- abs(a) > 1e-12 & -b / (2 * a) > 0 & -b / (2 * a) < h
  dmin <- pmin(dmin, ifelse(ok, c0 - b^2 / (4 * a), Inf))
  list(lo = apply(vals, 1, min, na.rm = TRUE), hi = apply(vals, 1, max, na.rm = TRUE), dmin = dmin)
}

# Time at which the survival of subject i first reaches S[i, m], for a matrix S of probabilities.
#' @keywords internal
rp_qtime <- function(object, cov, S) {
  P <- rp_pieces(object, cov); k <- P$k; h <- P$h; J <- length(h)
  R <- lapply(seq_len(J), function(j) rp_range(P$C[[j]], h[j]))
  if (any(vapply(R, function(r) any(r$dmin <= 0), NA))) {
    warning("the fitted hazard is not positive over part of follow-up for some rows: the fitted survival increases with time there, so the time returned is the first at which survival reaches the requested value. This happens with sparse data, mostly under `tve`; see ?predict.rpsurv.",
            call. = FALSE)
  }
  y <- rp_link(object$scale)(S)
  e1 <- P$C[[1]][, 1]; s1 <- P$C[[1]][, 2]
  CJ <- P$C[[J]]; eK <- rowSums(CJ * outer(rep(h[J], nrow(CJ)), 0:3, "^"))
  sK <- CJ[, 2] + 2 * CJ[, 3] * h[J] + 3 * CJ[, 4] * h[J]^2
  out <- matrix(NA_real_, nrow(S), ncol(S))
  for (i in seq_len(nrow(S))) for (m in seq_len(ncol(S))) {
    v <- y[i, m]
    out[i, m] <- if (is.na(v)) NA_real_ else if (v == -Inf) 0 else if (v == Inf) Inf else
      if (v <= e1[i] && s1[i] > 0) exp(k[1] + (v - e1[i]) / s1[i]) else {
      u <- NA_real_
      for (j in seq_len(J)) {
        if (v < R[[j]]$lo[i] || v > R[[j]]$hi[i]) next
        cf <- P$C[[j]][i, ]; cf[1] <- cf[1] - v
        r <- polyroot(cf[seq_len(max(which(cf != 0), 1L))])
        r <- Re(r)[abs(Im(r)) < 1e-6 * max(1, h[j])]
        r <- r[r >= -1e-9 & r <= h[j] + 1e-9]
        if (length(r)) { u <- k[j] + min(pmin(pmax(r, 0), h[j])); break }
      }
      if (is.na(u)) u <- if (v > eK[i] && sK[i] > 0) k[J + 1L] + (v - eK[i]) / sK[i] else Inf
      exp(u)
    }
  }
  out
}

#' Quantiles of the fitted event-time distribution
#'
#' The time by which a proportion `probs` of subjects with given covariate values has had the event,
#' that is the time `t` at which the fitted survival `S(t | x)` equals `1 - probs`. `probs = 0.5` gives
#' the median survival time.
#'
#' The linear predictor of a Royston-Parmar model is a restricted cubic spline in log time: linear
#' before the first knot and after the last, cubic between consecutive knots. Each quantile is
#' therefore the root of a cubic (or linear) equation, solved exactly rather than by a numerical
#' search over the survival curve, as derived by Bungey et al. (2025) for proportional-hazards models.
#' Time-varying effects (`tve`) are splines in log time too, so with them the linear predictor is
#' still cubic between the knots of all splines, and the same solution holds. It holds on the three
#' scales. Non-linear effects (`nle`) do not depend on time and only shift the linear predictor.
#'
#' Quantiles are those of the event time from time 0, also for fits with delayed entry. A quantile
#' beyond the last knot uses the linear tail of the spline, so it is an extrapolation. When the
#' fitted survival does not fall to `1 - probs`, the quantile is `Inf`. If the fitted survival
#' increases over part of follow-up (see the section "Survival curves that increase" in
#' [predict.rpsurv()]), a warning is given and the first time at which survival reaches
#' `1 - probs` is returned.
#'
#' @param x a fitted `"rpsurv"` object. Not available for [rpcr()] fits.
#' @param probs numeric vector of probabilities in \[0, 1\]: the proportion of subjects with the
#'   event by the returned time.
#' @param newdata a data frame of covariate values, one row per subject, as in [predict.rpsurv()].
#'   Defaults to the covariate values used to fit the model.
#' @param ... unused.
#' @return A matrix with one row per row of `newdata` and one column per value of `probs`, named as
#'   in [stats::quantile()] (for example `"50%"`), holding times on the scale of the fitted data.
#' @references Bungey, G., Moller, J., Saunders, J. and Kapetanakis, V. (2025). Deriving an analytical
#'   solution to inversion of Royston/Parmar restricted cubic spline parametric survival models for
#'   discrete event simulation. *PharmacoEconomics*. \doi{10.1007/s40273-025-01569-x}
#' @seealso [simulate.rpsurv()] to draw event times, [predict.rpsurv()].
#' @examples
#' fit <- rpsurv(survival::Surv(time, status) ~ trt + karno, data = veteran, df = 3, tve = "trt")
#' nd <- data.frame(trt = 1:2, karno = 60)
#' quantile(fit, probs = c(0.25, 0.5, 0.75), newdata = nd)
#'
#' # the survival at the median is 0.5
#' q <- quantile(fit, 0.5, newdata = nd[1, ])
#' predict(fit, nd[1, ], times = q)$est
#' @importFrom stats quantile
#' @export
quantile.rpsurv <- function(x, probs = c(0.25, 0.5, 0.75), newdata = NULL, ...) {
  rp_no_rpcr(x, "quantile()")
  if (!is.numeric(probs) || anyNA(probs) || any(probs < 0 | probs > 1)) {
    stop("`probs` must be numeric values in [0, 1]", call. = FALSE)
  }
  cov <- if (is.null(newdata)) x$cov_data else rp_newdata_cov(x, newdata)
  S <- matrix(1 - probs, nrow(cov), length(probs), byrow = TRUE)
  out <- rp_qtime(x, cov, S)
  dimnames(out) <- list(rownames(cov), paste0(format(100 * probs, trim = TRUE), "%"))
  out
}

#' Simulate event times from a fitted model
#'
#' Draws event times from the fitted Royston-Parmar model, one per row of `newdata` for each of
#' `nsim` simulations, by inverting the fitted survival function at uniform random values: each time
#' is `quantile(object, probs = U, newdata)` for `U` uniform on (0, 1). The inversion is exact (see
#' [quantile.rpsurv()]), so simulated data reproduce the fitted survival curves, including
#' time-varying and non-linear effects. Times past the last knot come from the linear tail of the
#' spline. Times are uncensored: add censoring as needed, for example by taking the minimum with a
#' censoring time.
#'
#' @param object a fitted `"rpsurv"` object. Not available for [rpcr()] fits.
#' @param nsim number of simulated event times per row of `newdata`.
#' @param seed an object specifying if and how the random number generator should be initialised, as
#'   in [stats::simulate()].
#' @param newdata a data frame of covariate values, one row per subject, as in [predict.rpsurv()].
#'   Defaults to the covariate values used to fit the model.
#' @param ... unused.
#' @return A data frame with one row per row of `newdata` and columns `sim_1`, ..., `sim_nsim` of
#'   event times, with the attribute `"seed"` as in [stats::simulate()].
#' @seealso [quantile.rpsurv()].
#' @examples
#' fit <- rpsurv(survival::Surv(time, status) ~ trt + karno, data = veteran, df = 3, tve = "trt")
#' tt <- simulate(fit, nsim = 2, seed = 1)
#' head(tt)
#'
#' # a simulated data set with administrative censoring at 500 days, refitted
#' d <- transform(veteran, time = pmin(tt$sim_1, 500), status = as.integer(tt$sim_1 <= 500))
#' coef(rpsurv(survival::Surv(time, status) ~ trt + karno, data = d, df = 3, tve = "trt"))
#' @importFrom stats simulate
#' @export
simulate.rpsurv <- function(object, nsim = 1, seed = NULL, newdata = NULL, ...) {
  rp_no_rpcr(object, "simulate()")
  if (!exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) stats::runif(1)
  if (is.null(seed)) {
    RNGstate <- get(".Random.seed", envir = .GlobalEnv)
  } else {
    R.seed <- get(".Random.seed", envir = .GlobalEnv)
    set.seed(seed)
    RNGstate <- structure(seed, kind = as.list(RNGkind()))
    on.exit(assign(".Random.seed", R.seed, envir = .GlobalEnv))
  }
  cov <- if (is.null(newdata)) object$cov_data else rp_newdata_cov(object, newdata)
  n <- nrow(cov)
  S <- matrix(stats::runif(n * nsim), n, nsim)
  out <- as.data.frame(rp_qtime(object, cov, S))
  names(out) <- paste0("sim_", seq_len(nsim))
  attr(out, "seed") <- RNGstate
  out
}
