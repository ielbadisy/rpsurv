rp_scale_code <- function(scale) {
  switch(scale,
    hazard = 0L, ph = 0L,
    odds = 1L, po = 1L,
    normal = 2L, probit = 2L,
    stop("`scale` must be one of \"hazard\", \"odds\", \"normal\"", call. = FALSE)
  )
}

rp_link_fun <- function(scale) {
  switch(scale,
    hazard = , ph = function(S) log(-log(S)),
    odds = , po = function(S) log((1 - S) / S),
    normal = , probit = function(S) stats::qnorm(1 - S)
  )
}

# Spline df for one term: a single value, or a vector named by covariate.
rp_user_knots <- function(k, var) {
  if (!is.numeric(k) || length(k) < 2L || any(!is.finite(k)) || anyDuplicated(k)) {
    stop("`nle.knots` for ", var, " must hold at least two distinct finite values", call. = FALSE)
  }
  sort(as.numeric(k))
}

rp_term_df <- function(df, var, arg) {
  if (length(df) == 1L && is.null(names(df))) {
    k <- df
  } else {
    if (is.null(names(df)) || !var %in% names(df)) {
      stop("`", arg, "` must be a single value or a vector named by covariate (missing ", var, ")", call. = FALSE)
    }
    k <- df[[var]]
  }
  if (!is.numeric(k) || !is.finite(k) || k < 1 || k != round(k)) {
    stop("`", arg, "` for ", var, " must be a whole number >= 1", call. = FALSE)
  }
  as.integer(k)
}

# Start values: regress the link of the Kaplan-Meier curve on log time. With delayed entry the
# Kaplan-Meier must use the entry times too: ignoring them overstates early survival, and the fit can
# then stop short of the maximum.
rp_start_values <- function(time, status, p, scale, max_n = 20000L, entry = NULL) {
  beta0 <- rep(0, p)
  if (length(time) > max_n) {
    idx <- as.integer(seq.int(1L, length(time), length.out = max_n))
    time <- time[idx]
    status <- status[idx]
    entry <- entry[idx]
  }
  sf <- if (any(entry > 0)) survival::survfit(survival::Surv(entry, time, status) ~ 1)
        else survival::survfit(survival::Surv(time, status) ~ 1)
  keep <- sf$surv > 0 & sf$surv < 1 & sf$time > 0
  if (sum(keep) >= 2L) {
    link <- rp_link_fun(scale)
    y <- link(sf$surv[keep])
    x <- log(sf$time[keep])
    ok <- is.finite(y) & is.finite(x)
    if (sum(ok) >= 2L) {
      fit <- stats::lm(y[ok] ~ x[ok])
      beta0[1L] <- unname(stats::coef(fit)[1L])
      beta0[2L] <- unname(stats::coef(fit)[2L])
    }
  }
  if (!is.finite(beta0[2L]) || beta0[2L] <= 0) beta0[2L] <- 1
  if (!is.finite(beta0[1L])) beta0[1L] <- 0
  beta0
}

#' Fit a Royston-Parmar flexible parametric survival model
#'
#' @param formula a survival formula. Either `Surv(time, status) ~ covariates`
#'   for standard right-censored data, or `Surv(start, stop, status) ~ covariates`
#'   (counting-process form) for left-truncated data and/or genuine
#'   **time-varying covariates** (a covariate whose *value* changes over
#'   follow-up): split each subject's follow-up into intervals of constant
#'   covariate values and pass one row per interval. See Details.
#'   Interval-censored data are given as `Surv(L, R, type = "interval2")` or
#'   `Surv(time, time2, event, type = "interval")` (also `Surv(time, event, type = "left")`);
#'   see "Interval-censored data" below.
#' @param data a data frame.
#' @param df degrees of freedom for the baseline spline in log time
#'   (number of interior knots is `df - 1`). Default 4.
#' @param knots optional numeric vector of ALL baseline knots (boundary
#'   knots first/last), overriding `df`.
#' @param tve character vector of covariate names allowed a **time-varying
#'   effect** (non-proportional hazards/odds/probit): the covariate's
#'   *coefficient* beta(t) is modelled as its own spline in log time, while
#'   its value is still fixed for a subject. This is distinct from a
#'   time-varying *covariate* (see `formula`); the two can be combined.
#' @param tve.df degrees of freedom for each time-varying effect spline: a
#'   single value for all `tve` covariates, or a vector named by covariate.
#'   Default 3.
#' @param nle character vector of numeric covariate names allowed a smooth
#'   **non-linear effect** g(x), modelled as a restricted cubic spline in the
#'   covariate's value (linear beyond the boundary knots, placed at the
#'   minimum and maximum of the covariate; interior knots at equally spaced
#'   centiles). The effect does not change over time. A covariate can be in
#'   both `nle` and `tve`: its log-hazard contribution is then
#'   g(x) + beta(t) x, and [nlecurve()] and [tvecurve()] return the two
#'   components separately.
#' @param nle.df degrees of freedom for each non-linear effect spline (1 is
#'   linear): a single value for all `nle` covariates, or a vector named by
#'   covariate. Default 3.
#' @param nle.knots optional named list of ALL knots (boundary knots first/last, on the
#'   covariate's scale) for some or all `nle` covariates, overriding `nle.df` for them,
#'   e.g. `list(x = c(-2, -0.5, 0.5, 2))`. Fixed knots keep the spline basis, and so the
#'   meaning of its coefficients, the same across data sets: needed to pool the coefficients
#'   over multiply imputed data sets, where default knots move with the imputed values.
#' @param scale one of `"hazard"` (proportional hazards, the Royston-Parmar
#'   default), `"odds"` (proportional odds) or `"normal"` (probit).
#' @param weights optional case weights: a numeric vector with one non-negative value per row of `data`,
#'   or the name of a column of `data` (evaluated like `weights` in [stats::lm()]). Each row's
#'   log-likelihood contribution is multiplied by its weight, so integer weights give the same fit as
#'   replicating rows. The variance is the inverse Hessian of the weighted log-likelihood (right for
#'   frequency weights); for sampling or inverse-probability weights use a robust variance, as
#'   [rpcr()] does.
#' @param control list of control parameters passed to [stats::optim()].
#'   The optimisation runs on an internal orthogonalised parameterisation
#'   (see Details), so parameter-scale settings such as `parscale` or
#'   `ndeps` refer to that parameterisation.
#'
#' @details
#' # Time-varying effect vs. time-varying covariate
#' These are two distinct extensions and `rpsurv()` supports both, separately
#' or combined:
#' * **Time-varying effect** (non-proportional hazards): a covariate's value
#'   is fixed for a subject but its *association with the outcome* changes
#'   over time, e.g. a treatment effect that fades. Request this with `tve`.
#' * **Time-varying covariate**: a covariate's *value* itself changes during
#'   follow-up, e.g. a lab measurement updated at clinic visits. Represent
#'   this in the data as counting-process (start, stop] intervals, one row
#'   per interval with the covariate value held constant within it, and fit
#'   with `Surv(start, stop, status) ~ ...`. `rpsurv()` handles the
#'   corresponding left-truncated likelihood automatically.
#'
#' # Non-linear effect vs. time-varying effect
#' `tve` lets a covariate's effect change with *time*; `nle` lets it change
#' with the covariate's own *value*. Each has its own argument and spline
#' degrees of freedom, so the two components are fitted, reported, and
#' extracted separately: [tvecurve()] returns beta(t) and [nlecurve()]
#' returns g(x) - g(ref).
#'
#' # Interval-censored data
#' With `Surv(L, R, type = "interval2")` each row is an exact event (`L == R`), right-censored
#' (`R` is `NA` or `Inf`), left-censored (`L` is `NA` or 0) or interval-censored (`0 < L < R < Inf`),
#' and the rows may be mixed. Rows with interval (0, Inf] (`L` is `NA` or 0 and `R` is `NA` or `Inf`)
#' carry no information: they are dropped with a warning giving their number, and are not counted
#' in `n` or among the rows deleted for missing values. With eta(t) the linear predictor on the model
#' scale (on the default hazard scale the log cumulative hazard, eta(t) = s(log t; gamma) + x beta, so
#' S(t) = exp(-exp(eta(t)))), the log-likelihood contributions are log f(t), log S(L),
#' log(1 - S(R)) and log(S(L) - S(R)) (Finkelstein, 1986), each with its analytic gradient. All three
#' `scale`s, `tve`, `nle`, `knots` and `weights` work as with right-censored data. A model with
#' `df = 1` is the Weibull (hazard scale), log-logistic (odds) or log-normal (normal) model of
#' [survival::survreg()], with the same log-likelihood; on the hazard scale its `beta` is
#' `-coef(survreg) / survreg$scale`.
#'
#' Default knots are the centiles (as for event times) of the log of every finite, positive
#' interval endpoint of a row with an event: exact times, the upper bound of left-censored rows and
#' both bounds of interval-censored rows. Right-censored rows carry no knots, as with right-censored
#' data. `rstpm2::stpm2()` uses the lower bound of each such row only; using both ends places the
#' boundary knots so that every interval known to hold an event lies within them, and with exact and
#' right-censored rows only the knots, and so the fit, are those of `Surv(time, status)`.
#'
#' Left truncation (counting-process data) cannot be combined with interval censoring, [rpcr()] does
#' not accept it, and [residuals.rpsurv()] (hence the Cox-Snell plot) is not defined for such fits.
#' [kmcompareplot()] draws the Turnbull (1976) nonparametric estimate in place of Kaplan-Meier. The
#' number of events reported (and used by `BIC()`) counts the rows that are not right-censored.
#'
#' # Estimation
#' The log-likelihood and its analytic gradient are maximised with BFGS
#' over a linear reparameterisation of the coefficients in which the design
#' matrix has orthogonal, unit-scale columns (from its QR decomposition).
#' This keeps the problem well conditioned when covariates on large scales
#' multiply the time spline basis in `tve` terms. The Hessian is obtained by
#' central differences of the analytic gradient in that parameterisation,
#' and the coefficients and their variance-covariance matrix are mapped
#' back exactly to the scale of the original design.
#' @references
#' Royston P, Parmar MKB (2002). Flexible parametric proportional-hazards and proportional-odds
#' models for censored survival data, with application to prognostic modelling and estimation of
#' treatment effects. *Statistics in Medicine*, 21(15), 2175-2197. \doi{10.1002/sim.1203}
#'
#' Turnbull BW (1976). The empirical distribution function with arbitrarily grouped, censored and
#' truncated data. *Journal of the Royal Statistical Society, Series B*, 38(3), 290-295.
#' \doi{10.1111/j.2517-6161.1976.tb01597.x}
#'
#' Finkelstein DM (1986). A proportional hazards model for interval-censored failure time data.
#' *Biometrics*, 42(4), 845-854. \doi{10.2307/2530698}
#' @return an object of class `"rpsurv"`.
#' @examples
#' \donttest{
#' # interval-censored: L = R exact, R = NA right-, L = NA left-censored
#' set.seed(1)
#' n <- 300; x <- rbinom(n, 1, 0.5); t <- rweibull(n, 1.5, exp(-0.4 * x / 1.5))
#' v <- runif(n, 0.2, 1) # visits at v and 2v
#' L <- ifelse(t < v, NA, ifelse(t < 2 * v, v, 2 * v))
#' R <- ifelse(t < v, v, ifelse(t < 2 * v, 2 * v, NA))
#' fit <- rpsurv(survival::Surv(L, R, type = "interval2") ~ x, data = data.frame(L, R, x), df = 2)
#' summary(fit)
#' }
#' @export
rpsurv <- function(formula, data, df = 4, knots = NULL, tve = NULL, tve.df = 3,
                    nle = NULL, nle.df = 3, nle.knots = NULL, scale = c("hazard", "odds", "normal"),
                    control = list(), weights = NULL) {
  scale <- match.arg(scale)
  w <- eval(substitute(weights), data, parent.frame())
  scale_code <- rp_scale_code(scale)

  mf <- stats::model.frame(formula, data, na.action = stats::na.pass)
  resp <- stats::model.response(mf)
  if (!inherits(resp, "Surv")) stop("LHS of `formula` must be a Surv() object", call. = FALSE)
  ic <- attr(resp, "type") %in% c("interval", "left")
  if (!ic && !attr(resp, "type") %in% c("right", "counting")) {
    stop("`formula` must use Surv(time, status), Surv(start, stop, status) or interval-censored ",
         "Surv(L, R, type = \"interval2\")", call. = FALSE)
  }
  # (0, Inf] rows go before na.omit(), so they are not counted as missing; `keep` then also aligns
  # `weights` and the raw covariates with the frame
  keep <- if (attr(resp, "type") == "interval") !rp_ic_void(resp) else rep(TRUE, nrow(mf))
  if (!all(keep)) {
    warning(sprintf("%d row(s) with censoring interval (0, Inf] carry no information and were dropped",
                    sum(!keep)), call. = FALSE)
  }
  mf <- `attr<-`(stats::na.omit(mf[keep, , drop = FALSE]), "terms", attr(mf, "terms"))
  resp <- stats::model.response(mf)
  counting <- attr(resp, "type") == "counting"
  time2 <- NULL
  if (ic) {
    y <- rp_ic_response(resp)
    entry <- rep(0, nrow(resp))
    time <- y$t1; time2 <- y$t2; status <- y$type
  } else if (counting) {
    entry <- resp[, 1L]
    time <- resp[, 2L]
    status <- resp[, 3L]
  } else {
    entry <- rep(0, nrow(resp))
    time <- resp[, 1L]
    status <- resp[, 2L]
  }
  if (is.null(w)) w <- rep(1, length(time)) else {
    w <- w[keep]
    if (length(na <- attr(mf, "na.action"))) w <- w[-as.integer(na)]
    if (length(w) != length(time) || any(!is.finite(w) | w < 0)) {
      stop("`weights` must be finite, non-negative and one per row of `data`", call. = FALSE)
    }
  }
  if (any(time <= 0)) stop("all exit times must be > 0", call. = FALSE)
  if (!any(status > 0)) stop("no events in the data: the model cannot be fitted", call. = FALSE)
  if (any(entry < 0) || any(entry >= time)) stop("entry times must satisfy 0 <= start < stop", call. = FALSE)
  log_time <- log(time)
  has_entry <- as.numeric(entry > 0)
  status_num <- as.numeric(status)
  log_entry_safe <- entry
  log_entry_safe[log_entry_safe <= 0] <- 1
  log_entry_safe <- log(log_entry_safe)

  cov_terms <- attr(stats::terms(formula), "term.labels")
  cov_tt <- NULL
  xlevels <- NULL
  contrasts <- NULL
  cov_vars <- NULL
  if (length(cov_terms)) {
    # Build the covariate columns with an intercept and then drop it, so a
    # factor is coded by treatment contrasts (k - 1 columns). Without the
    # intercept, model.matrix() returns all k indicator columns of the first
    # factor, which are collinear with the model's own intercept. The terms
    # (with their predvars), factor levels and contrasts are kept so that
    # new data given on the original variables is coded the same way.
    cov_tt <- stats::delete.response(stats::terms(mf))
    attr(cov_tt, "intercept") <- 1L
    mm <- stats::model.matrix(cov_tt, mf)
    xlevels <- stats::.getXlevels(cov_tt, mf)
    contrasts <- attr(mm, "contrasts")
    cov_data <- as.data.frame(mm[, colnames(mm) != "(Intercept)", drop = FALSE],
                              optional = TRUE)
    cov_vars <- tryCatch({
      v <- stats::get_all_vars(cov_tt, data)[keep, , drop = FALSE]
      na_rows <- attr(mf, "na.action")
      if (length(na_rows)) v <- v[-as.integer(na_rows), , drop = FALSE]
      if (nrow(v) == nrow(cov_data)) v else NULL
    }, error = function(e) NULL)
  } else {
    cov_data <- data.frame(row.names = seq_along(time))[FALSE, , drop = FALSE]
    cov_data <- cov_data[seq_along(time), , drop = FALSE]
  }

  if (!is.null(tve)) {
    missing_tve <- setdiff(tve, names(cov_data))
    if (length(missing_tve)) {
      stop("`tve` variable(s) not found among covariates: ", paste(missing_tve, collapse = ", "),
           rp_factor_hint(missing_tve, names(cov_data), xlevels), call. = FALSE)
    }
  }

  if (!is.null(nle)) {
    missing_nle <- setdiff(nle, names(cov_data))
    if (length(missing_nle)) {
      stop("`nle` variable(s) not found among numeric covariates: ", paste(missing_nle, collapse = ", "),
           rp_factor_hint(missing_nle, names(cov_data), xlevels), call. = FALSE)
    }
    if (anyDuplicated(nle)) stop("`nle` must not contain duplicates", call. = FALSE)
  }

  # Knots: log event times; with interval censoring, the log of every finite endpoint of a row with
  # an event (exact times, upper bounds of left-censored rows, both ends of interval-censored rows)
  log_ev <- if (ic) log(c(time[status > 0], time2[status == 3])) else log_time[status == 1]
  if (is.null(knots)) {
    knots <- defaultknots(log_ev, df)
  } else {
    knots <- sort(knots)
    if (length(knots) < 2L || any(!is.finite(knots))) {
      stop("`knots` must contain at least two finite values (the boundary knots)", call. = FALSE)
    }
    if (anyDuplicated(knots)) {
      stop("`knots` must not contain duplicated values: a repeated knot gives an all-zero spline column", call. = FALSE)
    }
  }

  tve_knots <- NULL
  if (!is.null(tve) && length(tve)) {
    tve_knots <- stats::setNames(
      lapply(tve, function(v) defaultknots(log_ev, rp_term_df(tve.df, v, "tve.df"))),
      tve
    )
  }

  if (length(nle.knots) && (is.null(names(nle.knots)) || !all(names(nle.knots) %in% nle))) {
    stop("`nle.knots` must be a list named by `nle` covariates", call. = FALSE)
  }
  nle_knots <- NULL
  if (!is.null(nle) && length(nle)) {
    nle_knots <- stats::setNames(
      lapply(nle, function(v) {
        if (!is.null(nle.knots[[v]])) return(rp_user_knots(nle.knots[[v]], v))
        x <- cov_data[[v]]
        k <- rp_term_df(nle.df, v, "nle.df")
        if (length(unique(x)) < k + 2L) {
          stop("`nle` covariate ", v, " has too few distinct values for nle.df = ", k, call. = FALSE)
        }
        defaultknots(x, k)
      }),
      nle
    )
  }

  design <- rp_design(log_time, cov_data, knots, tve, tve_knots, nle, nle_knots)
  X <- design$X
  dX <- design$dX
  p <- ncol(X)
  p_base <- design$p_base

  Xentry <- if (any(has_entry > 0)) {
    rp_design(log_entry_safe, cov_data, knots, tve, tve_knots, nle, nle_knots)$X
  } else {
    matrix(0, nrow(X), p)
  }

  X2 <- if (ic) rp_design(log(time2), cov_data, knots, tve, tve_knots, nle, nle_knots)$X
  # start values from midpoint imputation of the censoring intervals
  tm <- if (ic) ifelse(status == 3, (time + time2) / 2, ifelse(status == 2, time / 2, time)) else time
  beta0 <- rp_start_values(tm, as.numeric(status > 0), p, scale, entry = if (!ic) entry)
  # With delayed entry the likelihood can have several local maxima (the baseline below the
  # earliest entries is weakly identified): also start from the Kaplan-Meier that ignores entry,
  # and keep the better fit
  starts <- list(beta0)
  if (!ic && any(has_entry > 0)) starts[[2L]] <- rp_start_values(tm, as.numeric(status > 0), p, scale)

  # Optimise over gamma = T^{-1} beta, with T chosen so that the working
  # design X %*% T is orthogonal with unit-RMS columns. eta is linear in
  # beta, so X, dX and Xentry all map through the same T and the likelihood
  # is unchanged. Without this, products such as a tve covariate in the
  # tens times a cubic spline in log time make the Hessian so ill
  # conditioned that BFGS stops early and the finite-difference Hessian is
  # not positive definite.
  rp_check_rank(X)
  Tm <- rp_reparam(X)
  Z <- X %*% Tm
  dZ <- dX %*% Tm
  Zentry <- Xentry %*% Tm
  Z2 <- if (ic) X2 %*% Tm

  # optim() calls fn() then gr() at the same trial point on every BFGS step;
  # cache the (fused) C++ call so each point is only evaluated once
  cache <- new.env(parent = emptyenv())
  evaluate <- function(gamma) {
    if (is.null(cache$gamma) || !identical(gamma, cache$gamma)) {
      cache$result <- if (ic) rp_ic_negloglik_grad_cpp(gamma, Z, dZ, Z2, status_num, log_time, scale_code, w)
        else rp_negloglik_grad_cpp(gamma, Z, dZ, Zentry, has_entry, log_time, status_num, scale_code, w)
      cache$gamma <- gamma
    }
    cache$result
  }
  negloglik <- function(gamma) evaluate(gamma)$value
  gradient  <- function(gamma) evaluate(gamma)$gradient

  opt_control <- utils::modifyList(list(maxit = 500, reltol = 1e-10), control)
  fits <- lapply(starts, function(b0) stats::optim(drop(solve(Tm, b0)), negloglik, gradient,
                                                   method = "BFGS", control = opt_control, hessian = TRUE))
  fit <- fits[[which.min(vapply(fits, `[[`, 0, "value"))]]
  if (fit$convergence != 0L) {
    warning(sprintf(
      "optim() did not converge (code %d%s): the estimates may not maximise the likelihood. Try a larger `control = list(maxit = )` or fewer spline df.",
      fit$convergence, if (is.null(fit$message)) "" else paste0(", ", fit$message)
    ), call. = FALSE)
  }
  if (fit$value >= 1e9) {
    warning("at the final estimates the fitted cumulative hazard decreases over some observed follow-up (non-positive hazard at an event time, or survival increasing between entry and exit); the reported log-likelihood is a penalty value and the estimates are unreliable. Try fewer spline df.",
            call. = FALSE)
  }

  # Hessian of the analytic gradient (central differences) in the working
  # parameterisation, mapped back exactly: Var(beta) = T Var(gamma) T'.
  hess <- (fit$hessian + t(fit$hessian)) / 2
  vcov <- Tm %*% rp_invert_hessian(hess, if (fit$convergence == 0L) gradient(fit$par)) %*% t(Tm)
  vcov <- (vcov + t(vcov)) / 2
  beta <- drop(Tm %*% fit$par)

  fit <- structure(
    list(
      coefficients = stats::setNames(beta, colnames(X)),
      vcov = `dimnames<-`(vcov, list(colnames(X), colnames(X))),
      loglik = -fit$value,
      n = length(time),
      nevent = sum(status > 0),
      df = p,
      convergence = fit$convergence,
      scale = scale,
      knots = knots,
      tve = tve,
      tve_knots = tve_knots,
      nle = nle,
      nle_knots = nle_knots,
      counting = counting,
      na.action = attr(mf, "na.action"),
      formula = formula,
      call = match.call(),
      terms = stats::terms(formula),
      p_base = p_base,
      time = time,
      entry = entry,
      has_entry = has_entry,
      status = status,
      weights = w,
      log_time = log_time,
      cov_data = cov_data,
      cov_terms = cov_tt,
      xlevels = xlevels,
      contrasts = contrasts,
      cov_vars = cov_vars,
      X = X,
      dX = dX,
      Xentry = Xentry
    ),
    class = "rpsurv"
  )
  if (ic) fit[c("ic", "time2", "X2")] <- list(TRUE, time2, X2)
  fit
}

# Interval-censored response as row type (0 right, 1 exact, 2 left, 3 interval-censored), t1 and t2:
# S(t1), f(t1), 1 - S(t1), S(t1) - S(t2). An interval starting at 0 is left-censored at its upper end.
#' @keywords internal
rp_ic_response <- function(y) {
  if (attr(y, "type") == "left") return(list(type = ifelse(y[, 2L] == 1, 1, 2), t1 = y[, 1L], t2 = y[, 1L]))
  ty <- y[, 3L]; t1 <- y[, 1L]; t2 <- y[, 2L]
  ty[ty == 3 & t2 == Inf] <- 0
  l0 <- ty == 3 & t1 <= 0
  ty[l0] <- 2; t1[l0] <- t2[l0]
  t2[ty != 3] <- t1[ty != 3]
  if (any(t1 <= 0)) {
    stop("all times must be > 0 (a left-censored interval may start at 0 or NA, but not end there)",
         call. = FALSE)
  }
  list(type = as.numeric(ty), t1 = t1, t2 = t2)
}

# Rows of an interval-type Surv carrying no information: (0, Inf], coded right-censored at 0, as
# (0, Inf) interval-censored, or as NA when L is NA and R is NA or Inf
#' @keywords internal
rp_ic_void <- function(y) {
  t1 <- y[, 1L]; s <- y[, 3L]
  (is.na(t1) & is.na(s) | t1 <= 0 & (s == 0 | s == 3 & y[, 2L] == Inf)) %in% TRUE
}

# For a `tve` / `nle` name that is a factor, list its design columns.
#' @keywords internal
rp_factor_hint <- function(missing, cols, xlevels) {
  f <- intersect(missing, names(xlevels))
  if (!length(f)) return("")
  cand <- unlist(lapply(f, function(v) cols[startsWith(cols, v)]))
  paste0(". A factor enters the model through its treatment-contrast indicator column(s); name those instead: ",
         paste(cand, collapse = ", "))
}

# Warn when the design matrix is numerically rank deficient: the model is
# then not identified (aliased columns), and its estimates and standard
# errors are not meaningful.
#' @keywords internal
rp_check_rank <- function(X) {
  q <- qr(X)
  if (q$rank < ncol(X)) {
    aliased <- colnames(X)[q$pivot[seq.int(q$rank + 1L, ncol(X))]]
    warning(sprintf(
      "the design matrix is rank deficient (rank %d < %d parameters): the model is not identified. Aliased column(s): %s. Remove collinear or constant covariates, or reduce the spline df.",
      q$rank, ncol(X), paste(aliased, collapse = ", ")
    ), call. = FALSE)
  }
  invisible(q$rank)
}

# Invert the (working-scale) Hessian of the negative log-likelihood. A
# Hessian that is not finite, not positive definite, or singular gives a
# single clear warning; a gradient that is still far from zero at a positive
# definite Hessian means the optimiser stopped short of the maximum. The
# inverse is returned whenever it exists (so behaviour is unchanged apart
# from the warning), and NA otherwise.
#' @keywords internal
rp_invert_hessian <- function(hess, grad = NULL) {
  p <- ncol(hess)
  na <- matrix(NA_real_, p, p)
  if (any(!is.finite(hess))) {
    warning("the Hessian of the log-likelihood has non-finite entries; standard errors are unavailable (NA)",
            call. = FALSE)
    return(na)
  }
  ev <- eigen(hess, symmetric = TRUE, only.values = TRUE)$values
  inv <- tryCatch(solve(hess), error = function(e) NULL)
  if (is.null(inv)) {
    warning("the Hessian of the log-likelihood is singular, so the variance-covariance matrix does not exist; standard errors are unavailable (NA). The model is probably not identified: check for collinear or constant covariates, or reduce the spline df.",
            call. = FALSE)
    return(na)
  }
  if (min(ev) <= 0) {
    warning(sprintf(
      "the Hessian of the log-likelihood is not positive definite (smallest eigenvalue %.3g): the fit is not at a well-defined maximum, so the variance-covariance matrix is not positive definite and some standard errors are NaN or unreliable. Common causes are too many spline df for the number of events, or a fitted hazard close to zero over part of follow-up.",
      min(ev)
    ), call. = FALSE)
  } else if (!is.null(grad) && all(is.finite(grad))) {
    decrement <- sum(grad * (inv %*% grad)) / 2
    if (decrement > 1e-3) {
      warning(sprintf(
        "the optimiser stopped before reaching a stationary point (a Newton step would still raise the log-likelihood by about %.3g); estimates and standard errors may be inaccurate. Try a larger `control = list(maxit = )` or a smaller `reltol`.",
        decrement
      ), call. = FALSE)
    }
  }
  inv
}

# Linear reparameterisation beta = T gamma used during optimisation: T is
# sqrt(n) R^{-1} from the QR decomposition of X, so X %*% T has orthogonal
# columns with unit mean square. If X is numerically rank deficient (the
# model is then not identified anyway), fall back to scaling each column by
# its largest absolute value, which is always invertible.
#' @keywords internal
rp_reparam <- function(X) {
  p <- ncol(X)
  q <- qr(X)
  if (q$rank == p) {
    return(backsolve(qr.R(q), diag(p))[order(q$pivot), , drop = FALSE] * sqrt(nrow(X)))
  }
  s <- apply(abs(X), 2L, max)
  s[!is.finite(s) | s == 0] <- 1
  diag(1 / s, nrow = p)
}
