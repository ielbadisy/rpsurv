rp_inv_link <- function(scale) {
  switch(scale,
    hazard = function(eta) exp(-exp(eta)),
    odds = function(eta) 1 / (1 + exp(eta)),
    normal = function(eta) stats::pnorm(-eta)
  )
}

# Event times, or for interval-censored fits the finite endpoints of the rows with an event.
#' @keywords internal
rp_evtimes <- function(object) c(object$time[object$status > 0], object$time2[object$status == 3])

# Design and predictions for every row of `cov_i` at every time: rows in order, all times of row 1 first.
#' @keywords internal
rp_predict_design <- function(object, cov_i, log_times) {
  nt <- length(log_times); n <- nrow(cov_i)
  cov_rep <- cov_i[rep(seq_len(n), each = nt), , drop = FALSE]
  design <- rp_design(rep(log_times, n), cov_rep, object$knots, object$tve, object$tve_knots,
                      object$nle, object$nle_knots)
  X <- design$X
  dX <- design$dX
  eta <- as.numeric(X %*% object$coefficients)
  deta <- as.numeric(dX %*% object$coefficients)
  S <- rp_inv_link(object$scale)(eta)
  list(X = X, dX = dX, eta = eta, deta = deta, S = S)
}

#' @keywords internal
rp_hazard_from_design <- function(d, times, scale) {
  switch(scale,
    hazard = d$deta / times * exp(d$eta),
    odds = d$deta / times * exp(d$eta) * d$S,
    normal = d$deta / times * exp(stats::dnorm(d$eta, log = TRUE)) / d$S
  )
}

# Gradient (wrt beta) of log(hazard), one row per time point.
#' @keywords internal
rp_grad_loghaz <- function(d, scale) {
  base <- d$dX / d$deta
  switch(scale,
    hazard = base + d$X,
    odds = base + d$S * d$X,
    normal = base - d$eta * d$X + (stats::dnorm(d$eta) / d$S) * d$X
  )
}

# Gradient (wrt beta) of the survival function, one row per time point.
#' @keywords internal
rp_grad_surv <- function(d, scale) {
  switch(scale,
    hazard = -exp(d$eta) * d$S * d$X,
    odds = -d$S * (1 - d$S) * d$X,
    normal = -stats::dnorm(d$eta) * d$X
  )
}

# Quadratic-form SE, one value per row of `grad` (n_times x p matrix). A
# negative quadratic form (possible only with a non-positive-definite vcov)
# gives NaN without R's generic "NaNs produced"; rp_check_output() then
# explains it.
#' @keywords internal
rp_delta_se <- function(grad, V) {
  q <- rowSums((grad %*% V) * grad)
  q[!is.na(q) & q < 0] <- NaN
  sqrt(q)
}

# Cumulative hazard -log S(eta), computed without underflow of S.
#' @keywords internal
rp_cumhaz <- function(eta, scale) {
  switch(scale,
    hazard = exp(eta),
    odds = ifelse(eta > 0, eta + log1p(exp(-eta)), log1p(exp(eta))),
    normal = -stats::pnorm(eta, lower.tail = FALSE, log.p = TRUE)
  )
}

#' @keywords internal
rp_check_times <- function(times, arg = "times") {
  if (!is.numeric(times) || !length(times) || any(!is.finite(times)) || any(times <= 0)) {
    stop("`", arg, "` must be positive, finite numbers (the model is defined on log time)", call. = FALSE)
  }
  invisible(times)
}

# Warn once, with the reason, when a prediction or effect curve contains
# non-finite values. `deta` holds d(eta)/d(log t) for hazard-based outputs:
# a non-positive value means the fitted hazard is not positive there.
#' @keywords internal
rp_check_output <- function(est, se = NULL, V = NULL, deta = NULL) {
  n_haz <- if (is.null(deta)) 0L else sum(!is.na(deta) & deta <= 0)
  if (n_haz) {
    warning(sprintf(
      "the fitted hazard is not positive at %d of %d evaluation point(s): the fitted survival increases with time there, so the predictions at those times and covariate values are not valid. This happens with sparse data, mostly under `tve`, or when extrapolating; try fewer `tve` covariates or a smaller `tve.df`. Hazard-based estimates there are negative, NaN or infinite.",
      n_haz, length(deta)
    ), call. = FALSE)
  }
  bad_est <- sum(is.nan(est) | is.infinite(est))
  if (bad_est && !n_haz) {
    warning(sprintf("%d estimate(s) are NaN or infinite (numerical overflow or underflow at extreme times or covariate values)",
                    bad_est), call. = FALSE)
  }
  if (!is.null(se)) {
    if (!is.null(V) && any(!is.finite(V))) {
      warning("the variance-covariance matrix is unavailable (see the warning from rpsurv()); standard errors and confidence limits are NA",
              call. = FALSE)
    } else {
      bad_se <- sum(is.nan(se) | is.infinite(se))
      if (bad_se && !n_haz) {
        warning(sprintf(
          "%d standard error(s) are NaN or infinite%s",
          bad_se,
          if (!is.null(V) && min(eigen(V, symmetric = TRUE, only.values = TRUE)$values) < 0) {
            " because the variance-covariance matrix is not positive definite (see the warning from rpsurv())"
          } else ""
        ), call. = FALSE)
      }
    }
  }
  invisible(NULL)
}

# Covariate design columns (object$cov_data layout) for new data. `newdata`
# is normally given on the original variables of the formula (factors or
# character levels, untransformed numeric variables) and is coded through
# the fitted terms, factor levels and contrasts, as in predict.lm(). For
# backward compatibility, data that already holds the design columns (for
# example `celltypeadeno`) is used as is.
#' @keywords internal
rp_newdata_cov <- function(object, newdata, arg = "newdata") {
  newdata <- as.data.frame(newdata)
  cn <- colnames(object$cov_data)
  if (!length(cn)) return(newdata[, character(0), drop = FALSE])
  tt <- object$cov_terms
  vars <- if (is.null(tt)) cn else all.vars(tt)
  if (!is.null(tt) && all(vars %in% names(newdata))) {
    for (v in intersect(names(object$xlevels), names(newdata))) {
      x <- newdata[[v]]
      bad <- setdiff(unique(as.character(x[!is.na(x)])), object$xlevels[[v]])
      if (length(bad)) {
        stop(sprintf("`%s` has level(s) of %s not seen when fitting: %s (fitted levels: %s)",
                     arg, v, paste(bad, collapse = ", "),
                     paste(object$xlevels[[v]], collapse = ", ")), call. = FALSE)
      }
    }
    mm <- tryCatch({
      mf <- stats::model.frame(tt, newdata, na.action = stats::na.pass, xlev = object$xlevels)
      if (!is.null(cl <- attr(tt, "dataClasses"))) stats::.checkMFClasses(cl, mf)
      stats::model.matrix(tt, mf, contrasts.arg = object$contrasts)
    }, error = function(e) {
      stop("`", arg, "` could not be coded like the fitted data: ", conditionMessage(e), call. = FALSE)
    })
    if (!all(cn %in% colnames(mm)) || nrow(mm) != nrow(newdata)) {
      stop("`", arg, "` could not be coded like the fitted data (design columns ",
           paste(setdiff(cn, colnames(mm)), collapse = ", "), " missing)", call. = FALSE)
    }
    return(as.data.frame(mm[, cn, drop = FALSE], optional = TRUE))
  }
  if (all(cn %in% names(newdata))) return(newdata[, cn, drop = FALSE])
  stop("`", arg, "` is missing covariate(s): ",
       paste(setdiff(vars, names(newdata)), collapse = ", "), call. = FALSE)
}

# Row indices in blocks of about 20,000 design rows: fast, with bounded memory.
#' @keywords internal
rp_chunks <- function(n, nt) split(seq_len(n), (seq_len(n) - 1L) %/% max(1L, 20000L %/% nt))

# Marginal (standardised) survival, or survival difference when cov0 is given: the mean over rows
# at each time, with a delta-method SE from the mean gradient (rows treated as fixed).
#' @keywords internal
rp_marginal <- function(object, cov1, cov0, times, se.fit) {
  lt <- log(times); nt <- length(lt); cn <- colnames(object$cov_data); n <- nrow(cov1)
  est <- numeric(nt); G <- matrix(0, nt, length(object$coefficients)); deta <- list()
  add <- function(cov, i, sign) {
    d <- rp_predict_design(object, cov[i, cn, drop = FALSE], lt)
    est <<- est + sign * rowSums(matrix(d$S, nt))
    if (se.fit) G <<- G + sign * rowsum(rp_grad_surv(d, object$scale), rep(seq_len(nt), length(i)))
    deta[[length(deta) + 1L]] <<- d$deta
  }
  for (i in rp_chunks(n, nt)) {
    add(cov1, i, 1)
    if (!is.null(cov0)) add(cov0, i, -1)
  }
  est <- est / n
  out <- data.frame(id = 1L, time = times, est = est)
  if (se.fit) {
    se <- rp_delta_se(G / n, object$vcov); z <- stats::qnorm(0.975)
    if (is.null(cov0)) {
      # log(-log S) scale: d/dS log(-log S) = 1 / (S log S)
      sl <- se / abs(est * log(est)); ll <- log(-log(est))
      out$lower <- exp(-exp(ll + z * sl)); out$upper <- exp(-exp(ll - z * sl))
    } else {
      out$lower <- est - z * se; out$upper <- est + z * se
    }
  }
  rp_check_output(out$est, if (se.fit) se, object$vcov, unlist(deta))
  out
}

# Restricted mean survival time up to `tau` for each row of cov1 (minus that of cov0 when given), by the
# trapezoidal rule, with its gradient wrt beta: a weighted sum of the survival gradients. With
# `marginal`, the mean over rows.
#' @keywords internal
rp_rmst <- function(object, cov1, cov0 = NULL, tau, n_grid = 200, se.fit = FALSE, marginal = FALSE) {
  n <- nrow(cov1)
  grid <- seq(0, tau, length.out = n_grid)
  grid[1] <- .Machine$double.eps # avoid log(0) in the design
  lt <- log(grid); w <- diff(grid)
  trapw <- c(0, w / 2) + c(w / 2, 0) # standard trapezoidal node weights
  est <- numeric(n); G <- matrix(0, n, length(object$coefficients)); deta <- list()
  add <- function(cov, i, sign) {
    d <- rp_predict_design(object, cov[i, , drop = FALSE], lt)
    est[i] <<- est[i] + sign * colSums(trapw * matrix(d$S, n_grid))
    if (se.fit) {
      G[i, ] <<- G[i, ] + sign * rowsum(trapw * rp_grad_surv(d, object$scale), rep(seq_along(i), each = n_grid))
    }
    deta[[length(deta) + 1L]] <<- d$deta
  }
  for (i in rp_chunks(n, n_grid)) {
    add(cov1, i, 1)
    if (!is.null(cov0)) add(cov0, i, -1)
  }
  if (marginal) { est <- mean(est); G <- matrix(colMeans(G), nrow = 1L) }
  list(est = est, se = if (se.fit) rp_delta_se(G, object$vcov), deta = unlist(deta))
}

#' Predict from a fitted Royston-Parmar model
#'
#' @param object a fitted `"rpsurv"` object.
#' @param newdata a data frame of covariate values, one row per subject,
#'   on the original variables of the model formula: factors (or character
#'   values) by their levels, numeric variables untransformed, as for
#'   [survival::coxph()]. Factor levels not seen when fitting give an
#'   error. A data frame holding the design columns instead (for example
#'   `celltypeadeno` for the treatment-contrast indicator of a factor
#'   `celltype`) is also accepted.
#'   Defaults to the covariate values used to fit the model. For
#'   `type %in% c("hr", "sdiff")`, this is the *numerator*/contrast
#'   covariate profile.
#' @param newdata0 a data frame of covariate values, the *reference*
#'   profile for `type %in% c("hr", "sdiff")`, with the same number of
#'   rows as `newdata`. Required (and only used) for those two types.
#' @param times numeric vector of times at which to predict. Defaults to
#'   a grid over the observed follow-up. For `type = "rmst"`, the restriction
#'   time(s), which must be given.
#' @param type one of `"survival"`, `"hazard"`, `"cumhaz"`, `"link"`,
#'   `"hr"`, `"sdiff"` or `"rmst"`.
#'   \describe{
#'     \item{`"hr"`}{The model-implied instantaneous hazard ratio,
#'       `hazard(newdata) / hazard(newdata0)`, computed as the ratio of
#'       two `type = "hazard"` predictions. This is the correct contrast
#'       under a time-varying effect (`tve`), where the naive
#'       `exp(eta1 - eta0)` is not the instantaneous hazard ratio in
#'       general.}
#'     \item{`"sdiff"`}{The survival difference,
#'       `survival(newdata) - survival(newdata0)`.}
#'     \item{`"rmst"`}{The restricted mean survival time of each profile, the
#'       integral of its survival curve from 0 to each value of `times`
#'       (trapezoidal rule on 200 points, as in [rmstdiff()], which gives the
#'       difference between two profiles).}
#'   }
#' @param se.fit logical; if `TRUE`, adds `lower`/`upper` 95% confidence
#'   limits via the delta method: on the linear-predictor scale for
#'   `"survival"`/`"cumhaz"`/`"link"`; on the log scale for `"hazard"`/
#'   `"hr"` (so limits stay positive); on the natural scale for
#'   `"sdiff"` and `"rmst"`.
#' @param marginal logical; if `TRUE` (only for `type = "survival"`,
#'   `"sdiff"` or `"rmst"`), return the marginal (standardised) curve, the mean over the
#'   rows of `newdata` (and `newdata0`) at each time, as one curve with
#'   `id = 1`. Setting a covariate to one value in every row (for example
#'   `transform(data, trt = 1)` against `transform(data, trt = 0)`) gives the
#'   standardised survival or survival difference over the covariate mix of
#'   `data`. The delta-method standard error treats the rows as fixed, as in
#'   [rmstdiff()]. Limits of the survival curve are computed on the
#'   log(-log) scale, so they stay within (0, 1); those of the difference
#'   and of the restricted mean on the natural scale.
#' @param ... unused.
#' @return a long-format data frame with columns `id`, `time`, `est`,
#'   and optionally `lower`/`upper`.
#' @section Survival curves that increase:
#' A Royston-Parmar model does not force the fitted cumulative hazard to increase with time. The
#' likelihood requires a positive hazard only at the observed events, each at its own covariate
#' values, so with sparse data and time-varying effects the predicted survival of other covariate
#' values can increase over part of follow-up. `predict()` and [rmstdiff()] warn when the fitted
#' hazard is not positive at a requested time. To check a fit, predict over a fine grid of times for
#' the covariate values of interest; `predict(fit)` does so for all rows used in the fit. If the
#' warning appears, use fewer `tve` covariates or a smaller `tve.df`.
#' @examples
#' \donttest{
#' dat <- data.frame(
#'   time = rexp(200, 0.2), status = rbinom(200, 1, 0.7), x1 = rbinom(200, 1, 0.5)
#' )
#' fit <- rpsurv(survival::Surv(time, status) ~ x1, data = dat, tve = "x1")
#' tt <- seq(0.5, 4, length.out = 20)
#'
#' hr <- predict(fit,
#'   newdata = data.frame(x1 = 1), newdata0 = data.frame(x1 = 0),
#'   times = tt, type = "hr", se.fit = TRUE
#' )
#' head(hr)
#'
#' sd <- predict(fit,
#'   newdata = data.frame(x1 = 1), newdata0 = data.frame(x1 = 0),
#'   times = tt, type = "sdiff", se.fit = TRUE
#' )
#' head(sd)
#'
#' # restricted mean survival time up to 2 and 4, for each profile
#' predict(fit, newdata = data.frame(x1 = 0:1), times = c(2, 4), type = "rmst", se.fit = TRUE)
#' }
#' @importFrom stats predict
#' @export
predict.rpsurv <- function(object, newdata = NULL, newdata0 = NULL, times = NULL,
                            type = c("survival", "hazard", "cumhaz", "link", "hr", "sdiff", "rmst"),
                            se.fit = FALSE, marginal = FALSE, ...) {
  type <- match.arg(type)
  z <- stats::qnorm(0.975)
  if (!is.logical(marginal) || length(marginal) != 1L || is.na(marginal)) {
    stop("`marginal` must be TRUE or FALSE", call. = FALSE)
  }
  if (marginal && !type %in% c("survival", "sdiff", "rmst")) {
    stop("`marginal = TRUE` is available for `type = \"survival\"`, `\"sdiff\"` and `\"rmst\"` only", call. = FALSE)
  }
  if (type == "rmst" && is.null(times)) {
    stop("`type = \"rmst\"` requires `times`, the restriction time(s)", call. = FALSE)
  }

  if (is.null(times)) {
    times <- seq(min(rp_evtimes(object)), max(object$time, object$time2), length.out = 100)
  }
  rp_check_times(times)
  log_times <- log(times)
  inv_link <- rp_inv_link(object$scale)
  V <- object$vcov
  all_deta <- list()
  all_se <- list()

  if (type %in% c("hr", "sdiff")) {
    if (is.null(newdata) || is.null(newdata0)) {
      stop("`type = \"", type, "\"` requires both `newdata` (contrast profile) and ",
           "`newdata0` (reference profile).", call. = FALSE)
    }
    newdata <- rp_newdata_cov(object, newdata, "newdata")
    newdata0 <- rp_newdata_cov(object, newdata0, "newdata0")
    if (nrow(newdata) != nrow(newdata0)) {
      stop("`newdata` and `newdata0` must have the same number of rows.", call. = FALSE)
    }
    if (marginal) return(rp_marginal(object, newdata, newdata0, times, se.fit))

    results <- vector("list", nrow(newdata))
    for (i in seq_len(nrow(newdata))) {
      cov1 <- newdata[i, colnames(object$cov_data), drop = FALSE]
      cov0 <- newdata0[i, colnames(object$cov_data), drop = FALSE]
      d1 <- rp_predict_design(object, cov1, log_times)
      d0 <- rp_predict_design(object, cov0, log_times)

      if (type == "hr") {
        h1 <- rp_hazard_from_design(d1, times, object$scale)
        h0 <- rp_hazard_from_design(d0, times, object$scale)
        est <- h1 / h0
        all_deta[[i]] <- c(d1$deta, d0$deta)
        out <- data.frame(id = i, time = times, est = est)
        if (se.fit) {
          grad <- rp_grad_loghaz(d1, object$scale) - rp_grad_loghaz(d0, object$scale)
          se_log <- rp_delta_se(grad, V)
          all_se[[i]] <- se_log
          out$lower <- est * exp(-z * se_log)
          out$upper <- est * exp(z * se_log)
        }
      } else {
        est <- d1$S - d0$S
        all_deta[[i]] <- c(d1$deta, d0$deta)
        out <- data.frame(id = i, time = times, est = est)
        if (se.fit) {
          grad <- rp_grad_surv(d1, object$scale) - rp_grad_surv(d0, object$scale)
          se_diff <- rp_delta_se(grad, V)
          all_se[[i]] <- se_diff
          out$lower <- est - z * se_diff
          out$upper <- est + z * se_diff
        }
      }
      results[[i]] <- out
    }
    res <- do.call(rbind, results)
    rp_check_output(res$est, if (se.fit) unlist(all_se), V,
                    unlist(all_deta))
    return(res)
  }

  newdata <- if (is.null(newdata)) object$cov_data else rp_newdata_cov(object, newdata)
  if (type == "rmst") {
    m <- lapply(times, function(tau) rp_rmst(object, newdata, NULL, tau, se.fit = se.fit, marginal = marginal))
    est <- unlist(lapply(m, `[[`, "est")); se <- unlist(lapply(m, `[[`, "se"))
    n <- length(m[[1]]$est)
    res <- data.frame(id = rep(seq_len(n), length(times)), time = rep(times, each = n), est = est)
    if (se.fit) res <- transform(res, lower = est - z * se, upper = est + z * se)
    rp_check_output(est, se, V, unlist(lapply(m, `[[`, "deta")))
    res <- res[order(res$id), ]; rownames(res) <- NULL
    return(res)
  }
  if (marginal) return(rp_marginal(object, newdata, NULL, times, se.fit))

  results <- vector("list", nrow(newdata))
  for (i in seq_len(nrow(newdata))) {
    cov_i <- newdata[i, colnames(object$cov_data), drop = FALSE]
    d <- rp_predict_design(object, cov_i, log_times)
    X <- d$X; eta <- d$eta

    est <- switch(type,
      link = eta,
      survival = d$S,
      cumhaz = rp_cumhaz(eta, object$scale),
      hazard = rp_hazard_from_design(d, times, object$scale)
    )
    if (type != "link") all_deta[[i]] <- d$deta

    out <- data.frame(id = i, time = times, est = est)

    if (se.fit && type %in% c("survival", "cumhaz", "link")) {
      se_eta <- rp_delta_se(X, V)
      all_se[[i]] <- se_eta
      lo_eta <- eta - z * se_eta
      hi_eta <- eta + z * se_eta
      if (type == "link") {
        out$lower <- lo_eta
        out$upper <- hi_eta
      } else if (type == "survival") {
        out$lower <- inv_link(hi_eta)
        out$upper <- inv_link(lo_eta)
      } else {
        # the cumulative hazard increases with eta
        out$lower <- rp_cumhaz(lo_eta, object$scale)
        out$upper <- rp_cumhaz(hi_eta, object$scale)
      }
    } else if (se.fit && type == "hazard") {
      grad <- rp_grad_loghaz(d, object$scale)
      se_log <- rp_delta_se(grad, V)
      all_se[[i]] <- se_log
      out$lower <- est * exp(-z * se_log)
      out$upper <- est * exp(z * se_log)
    }
    results[[i]] <- out
  }

  res <- do.call(rbind, results)
  rp_check_output(res$est, if (se.fit) unlist(all_se), V,
                  unlist(all_deta))
  res
}

#' Restricted mean survival time difference between two covariate profiles
#'
#' Integrates the survival difference `sdiff = S(t | newdata) -
#' S(t | newdata0)` from 0 to `tau` by the trapezoidal rule, with an
#' optional delta-method standard error and 95% confidence interval.
#'
#' Row `i` of `newdata` is contrasted with row `i` of `newdata0`. By
#' default (`marginal = FALSE`) one conditional contrast is returned per
#' row. With `marginal = TRUE`, the restricted mean survival times are
#' averaged over the rows under each profile and their difference is
#' returned: setting the exposure to each of its levels in the analysis
#' data (for example `transform(data, trt = 1)` and
#' `transform(data, trt = 0)`) gives the standardised (marginal,
#' g-formula) RMST difference.
#'
#' @param object a fitted `"rpsurv"` object.
#' @param newdata a data frame, the contrast covariate profiles (on the
#'   original variables, as in [predict.rpsurv()]), one row per profile.
#' @param newdata0 a data frame of reference covariate profiles, with the
#'   same number of rows as `newdata`.
#' @param tau numeric restriction time.
#' @param se.fit logical; if `TRUE`, adds a delta-method standard error
#'   and 95% confidence interval. The delta method is applied directly to
#'   the trapezoidal-weighted sum of the survival-difference gradients
#'   (a linear combination of the model coefficients' asymptotic normal
#'   distribution stays normal), not by resampling. For a marginal
#'   contrast the gradient is the average of the row gradients; the
#'   standard error treats the rows of `newdata` as fixed, so it does not
#'   include the sampling variability of the covariate distribution
#'   (usually small for a contrast; use the bootstrap if it matters).
#' @param n_grid number of grid points used for the trapezoidal
#'   integration (default 200).
#' @param marginal logical; if `TRUE`, return the marginal (standardised)
#'   contrast averaged over the rows of `newdata` and `newdata0`.
#' @return a data frame with columns `est` and, if `se.fit = TRUE`, `se`,
#'   `lower`, `upper`. It has one row for a one-row `newdata` or for
#'   `marginal = TRUE`; otherwise one row per row of `newdata`, with an
#'   extra leading `id` column (the row number).
#' @examples
#' \donttest{
#' dat <- data.frame(
#'   time = rexp(200, 0.2), status = rbinom(200, 1, 0.7),
#'   x1 = rbinom(200, 1, 0.5), x2 = rnorm(200)
#' )
#' fit <- rpsurv(survival::Surv(time, status) ~ x1 + x2, data = dat, tve = "x1")
#' rmstdiff(fit, newdata = data.frame(x1 = 1, x2 = 0),
#'           newdata0 = data.frame(x1 = 0, x2 = 0), tau = 4, se.fit = TRUE)
#'
#' # one conditional contrast per row
#' nd <- data.frame(x2 = c(-1, 0, 1))
#' rmstdiff(fit, transform(nd, x1 = 1), transform(nd, x1 = 0), tau = 4, se.fit = TRUE)
#'
#' # marginal (standardised) contrast over the sample
#' rmstdiff(fit, transform(dat, x1 = 1), transform(dat, x1 = 0), tau = 4,
#'           se.fit = TRUE, marginal = TRUE)
#' }
#' @export
rmstdiff <- function(object, newdata, newdata0, tau, se.fit = FALSE, n_grid = 200,
                      marginal = FALSE) {
  stopifnot(inherits(object, "rpsurv"))
  rp_no_rpcr(object, "rmstdiff()")
  if (!is.numeric(tau) || length(tau) != 1L || !is.finite(tau) || tau <= 0) {
    stop("`tau` must be a single positive, finite number", call. = FALSE)
  }
  if (!is.numeric(n_grid) || length(n_grid) != 1L || n_grid < 2) {
    stop("`n_grid` must be a single number >= 2", call. = FALSE)
  }
  if (!is.logical(marginal) || length(marginal) != 1L || is.na(marginal)) {
    stop("`marginal` must be TRUE or FALSE", call. = FALSE)
  }
  cov1 <- rp_newdata_cov(object, newdata, "newdata")
  cov0 <- rp_newdata_cov(object, newdata0, "newdata0")
  n <- nrow(cov1)
  if (n < 1L || nrow(cov0) != n) {
    stop("`newdata` and `newdata0` must have the same number of rows (at least one).", call. = FALSE)
  }

  m <- rp_rmst(object, cov1, cov0, tau, n_grid, se.fit, marginal)
  out <- data.frame(est = m$est)
  if (se.fit) {
    z <- stats::qnorm(0.975)
    out$se <- m$se
    out$lower <- m$est - z * m$se
    out$upper <- m$est + z * m$se
  }
  rp_check_output(m$est, m$se, object$vcov, m$deta)
  if (nrow(out) > 1L) out <- cbind(id = seq_len(nrow(out)), out)
  out
}
