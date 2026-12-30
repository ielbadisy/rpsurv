# rpsurv 0.9.5

* Marginal predictions and `rmstdiff()` are faster on many rows: the design is built for blocks of rows instead of one row at a time. Estimates and intervals are unchanged.

# rpsurv 0.9.4

* `Surv()` is re-exported from 'survival', so `library(rpsurv)` alone is enough to write `rpsurv(Surv(time, status) ~ x, data)`. Previously a bare `Surv()` in the formula failed unless 'survival' was attached.

# rpsurv 0.9.3

* New `quantile()` method: the time by which a given proportion of subjects has had the event, for each row of `newdata` (`probs = 0.5` gives the median survival time). The linear predictor is a restricted cubic spline in log time, so each quantile is the root of a cubic equation between two knots, or of a linear one in a tail, solved exactly rather than by a numerical search (Bungey et al., 2025, PharmacoEconomics, for proportional-hazards models). Time-varying effects are splines in log time too, so the same solution holds with `tve`, as well as with `nle` and on the three scales. Quantiles agree with `flexsurv::flexsurvspline()` (to 1e-4, its numerical tolerance) and with a root search on `predict()` (to 1e-8).
* New `simulate()` method: event times drawn from the fitted model by inverting the fitted survival at uniform values, `nsim` per row of `newdata`, with `seed` as in `stats::simulate()`. Simulated data reproduce the fitted survival curves, with time-varying and non-linear effects. 1,000 times take about 0.02 seconds, against about 8 seconds for a root search on `predict()`.
* Both methods warn when the fitted survival increases over part of follow-up, and then return the first time at which survival reaches the requested value. Both stop for `rpcr()` fits.

# rpsurv 0.9.2

* `predict()` gains `type = "rmst"`: the restricted mean survival time of each row of `newdata` up to each value of `times`, with a delta-method 95% interval, and its mean over the rows with `marginal = TRUE`. Previously only differences were available, from `rmstdiff()`. Estimates and intervals agree with `rstpm2::predict(type = "rmst")`. `rmstdiff()` is unchanged.
* `predict()` for `rpcr()` fits gains `marginal = TRUE` for `type = "cif"` and `"cifdiff"`: the standardised cumulative incidence. The argument was previously ignored without a message. `residuals()`, `rmstdiff()`, `coxsnellplot()` and `kmcompareplot()` now stop for `rpcr()` fits, where their results had no clear meaning.
* `predict()` (types `"survival"`, `"cumhaz"` and `"sdiff"`, also with `marginal = TRUE`, and `"cif"` and `"cifdiff"` for `rpcr()` fits) and `rmstdiff()` now warn when the fitted hazard is not positive at an evaluation time, that is when the predicted survival increases with time there. Only hazard-based predictions did so before. Estimates are unchanged. With sparse data and time-varying effects this can happen for covariate values away from the observed events; `rstpm2::stpm2()` gives the same curves, since both packages reach the same maximum. The help page of `predict()` explains how to check a fit.
* Fits on small data are faster: blocks of 4,096 rows or fewer are no longer split between threads, so data sets below that size no longer pay for starting every thread at each likelihood evaluation. Estimates are unchanged.
* Includes 0.8.10 and 0.8.11, developed in parallel with 0.9.0 and 0.9.1.
* `rpcr()` no longer fails when `data` has a column named `e`.

# rpsurv 0.9.1

* Left-truncated (counting-process) fits: starting values now come from the Kaplan-Meier estimate with delayed entry, and the fit is also run from the previous starting values, keeping the higher likelihood. With delayed entry the likelihood can have several local maxima, because the baseline below the earliest entry times is weakly identified; previously some fits stopped at a lower maximum (up to 1 log-likelihood unit lower in simulated data with early entries), with a non-positive-definite Hessian. Fits without delayed entry are unchanged.
* `summary()` prints the spline coefficients of `nle` and `tve` terms in their own block, without `exp(coef)`, as for the baseline spline. Previously they were mixed with the covariate effects, where `exp()` of a large spline coefficient (e.g. 1e34 or `Inf`) pushed the table into scientific notation. Use `nlecurve()` and `tvecurve()` to read these terms.

# rpsurv 0.9.0

* `rpsurv()` fits interval-censored data: `Surv(L, R, type = "interval2")`, `Surv(time, time2, event, type = "interval")` or `Surv(time, event, type = "left")`, with exact, right-censored (`R` is `NA` or `Inf`), left-censored (`L` is `NA` or 0) and interval-censored rows mixed freely. The rows contribute f(t), S(L), 1 - S(R) and S(L) - S(R) (Finkelstein, 1986), evaluated with their analytic gradient in C++, on all three scales and with `tve`, `nle`, `knots` and `weights`. Default knots are centiles of the log of every finite endpoint of the rows with an event (exact times, upper bounds of left-censored rows, both bounds of interval-censored rows), so exact and right-censored rows alone give the right-censored fit exactly.
* Validation: with `df = 1` the log-likelihood equals `survival::survreg()`'s Weibull, log-logistic and log-normal fits (to 1e-6) and `icenReg::ic_par()`'s Weibull PH fit; with the same knots it equals `rstpm2::stpm2()`'s (to 1e-7). With `df` 2 to 4, log hazard ratios differ from `icenReg::ic_sp()` (semi-parametric PH) by less than 0.002 on 1,000 simulated subjects, and by 0.006 to 0.010 on average over 500 simulated data sets of 500 subjects, with a bias below 0.01 (Monte Carlo SE 0.003 to 0.005).
* For interval-censored fits, `print()` gives the number of rows of each type, `predict()`, `plot()`, `summary()`, `tvecurve()`, `nlecurve()` and `rmstdiff()` work as before, and `kmcompareplot()` / `plot(type = "km")` draw the Turnbull estimate in place of Kaplan-Meier. `residuals()` and the Cox-Snell plot stop with an error (not defined without the event time), as does `rpcr()`. The number of events counts the rows that are not right-censored.
* Rows with interval (0, Inf] (`L` is `NA` or 0 and `R` is `NA` or `Inf`; or `Surv(0, Inf, 3, type = "interval")`) carry no information: `rpsurv()` drops them with one warning giving their number, instead of stopping with an error for `L = 0`, or counting them as missing for `L = NA`. The fit, `n`, the number of events, `weights`, `logLik()`/AIC and `predict()` are those of the fit on the remaining rows. With `type = "interval"`, an interval `(L, Inf)` with event 3 is now right-censored at `L`.
* `Surv(time, event, type = "left")` was previously read as right-censored data; it is now fitted as left-censored data.

# rpsurv 0.8.11

* `predict()` gains `marginal =` for `type = "survival"` and `"sdiff"`: the standardised survival curve (or survival difference), the mean over the rows of `newdata` (and `newdata0`) at each time, with a delta-method 95% interval that treats the rows as fixed, as `rmstdiff(marginal = TRUE)` does. Limits of the survival curve are on the log(-log) scale, so they stay within (0, 1). Default output is unchanged.

# rpsurv 0.8.10

* `tvecurve()` works for a time-varying effect of a factor level, such as `tve = "size>50"`. The level's indicator column was renamed (`size.50`) when the prediction profile was built, so `type = "hr"` stopped with "non-conformable arguments". Column names are now matched literally, also for `type = "link"` and for a covariate with a non-linear effect.

# rpsurv 0.8.9

* `rpsurv()` and `rpcr()` gain `nle.knots =`, a list naming all knots of the non-linear effect spline per covariate, which overrides `nle.df`. The default knots sit at centiles of the covariate, so they move between multiply imputed data sets and the spline coefficients then mean something different in each; fixed knots give the same basis everywhere, so the coefficients can be pooled with Rubin's rules. Default output is unchanged.

# rpsurv 0.8.8

* `plot(<rpcr>)` gains `scale =` (default 1, unchanged output): a multiplier of the `"cif"` and
  `"cifdiff"` curves and bands, e.g. `scale = 100` for events per 100 (percentage points); the y label
  then ends in "per 100" and the returned predictions are on the plotted scale.

# rpsurv 0.8.7

* `plot(<rpcr>, type = "cifdiff")` draws the difference in cumulative incidence `F(t | newdata) - F(t | newdata0)` over time with its 95% delta-method band and a dashed line at 0 (`ref.line =`). The delta-method standard error agrees with a simulation from the asymptotic law of the coefficients, and the difference with the true value and the Aalen-Johansen estimate under a simulated Fine-Gray model.
* `kmcompareplot()` gains `minn =` (groups of `by` with fewer subjects are not drawn, for example `minn = 10` drops a one-patient level), `levels =` (which groups to draw, in order), `labels =` (the two curve labels) and `grouplabels =` (the group labels). `plot(type = "km")` passes them on.
* Plot look (bug fix, numbers unchanged): default colours of `plot.rpsurv()`, `plot.rpcr()` and `kmcompareplot()` are now black, blue (#0072B2), vermillion (#D55E00), then the other Okabe-Ito colours, instead of the base palette and `hcl.colors("Dark 3")`. A single-group `kmcompareplot()` draws the model curve in blue, not red, and its legend reads "Kaplan-Meier" and "Model" instead of "rpsurv". The default y label of `coxsnellplot()` is shortened to "Cumulative hazard of residuals" so that it is not clipped in short figures.
* `coxsnellplot()` gains `col =` (residual curve) and `ref.col =` (reference line, `NA` drops it); the reference line is now grey, not red. `plot(type = "coxsnell")` accepts `col`.

# rpsurv 0.8.6

* `plot.rpsurv()` and `plot.rpcr()` gain `labels =`, one legend label per row of `newdata` (for example `labels = c("Remission", "Relapse")`), replacing the labels built from the `newdata` columns. `legend =` also accepts such a vector of labels; a single position keyword, `TRUE` and `FALSE` work as before. Custom labels switch the legend on, also for a single curve.

# rpsurv 0.8.5

* New `rpcr()`: a flexible parametric Fine-Gray model for competing risks, a Royston-Parmar model for the subdistribution hazard of one cause fitted by inverse-probability-of-censoring weighted likelihood (Lambert, Wilkes and Crowther, 2017). It gives subdistribution hazard ratios with a subject-clustered robust variance, and a smooth cumulative incidence function. The subdistribution hazard ratios and their standard errors agree with `cmprsk::crr()`, and the cumulative incidence with the Aalen-Johansen estimate. `tve`, `nle` and the odds and probit scales work as in `rpsurv()`.
* New `predict.rpcr()` (`type = "cif"`, `"cifdiff"`, `"shr"`, `"link"`, with delta-method limits) and `plot.rpcr()` (`type = "cif"` or `"shr"`).
* `rpsurv()` gains `weights` for case weights. Integer weights give the same fit as replicated rows.
* `AIC()` and `BIC()` with several models now return a data frame with one row per model and columns `df` and `AIC` (or `BIC`), as `stats::AIC()` does. Previously only the first model's value was returned. A single model still gives a single value.

# rpsurv 0.8.4

* Exported functions were renamed to glued lowercase names (no underscores). The old names still work but are deprecated and will be removed in a future release.

| Old | New |
|---|---|
| `coxsnell_plot()` | `coxsnellplot()` |
| `km_compare_plot()` | `kmcompareplot()` |
| `rmst_diff()` | `rmstdiff()` |

# rpsurv 0.8.3

* `rmst_diff()` accepts a multi-row `newdata` (with a `newdata0` of the same number of rows) and returns one conditional contrast per row, each with its delta-method standard error, in a data frame with a leading `id` column. Previously only one-row data were allowed. A one-row call returns the same one-row data frame as before.
* `rmst_diff()` gains `marginal = TRUE` for a marginal (standardised) contrast: the restricted mean survival times are averaged over the rows of `newdata` and of `newdata0`, for example the analysis data with the exposure set to each level, with a delta-method standard error from the averaged gradient. Conditional values agree with `rstpm2` (`predict(type = "rmstdiff")`) and the marginal standard error agrees with a nonparametric bootstrap.
* The spline helpers are exported and documented as `rcsbasis()` (restricted cubic spline basis and its derivative) and `defaultknots()` (default knot placement); they were the internal `rcs_basis()` and `default_knots()`. `defaultknots()` returns the same knots as `rstpm2::stpm2()`, and `rcsbasis()` spans the same space as `rstpm2::nsx()` on the same knots.

# rpsurv 0.8.2

* `plot()` gains `type = "coxsnell"` and `type = "km"` (with a `by` argument), so every built-in plot goes through `plot()`. They draw the same plots as `coxsnell_plot()` and `km_compare_plot()`, which are kept. Arguments that do not apply to a diagnostic (`newdata`, `times`, `ci`) give an error rather than being ignored.

* `summary()` no longer shows `exp(coef)` for the baseline spline terms: it has no interpretation, and a tiny `exp(intercept)` pushed the whole table into scientific notation. Tables follow the session's `digits` and `scipen` options; log-likelihood, AIC and BIC are printed with two decimals in `print()` and `summary()`.

* `predict()`, `rmst_diff()`, `plot()` and the other functions taking
  `newdata` / `newdata0` now accept covariates on the original variables
  of the formula, like `coxph()` and `stpm2()`: factors or character
  values by their levels, untransformed numeric variables for terms such
  as `log(karno)` or `poly(age, 2)`, and interactions. Previously a factor
  had to be given as its treatment-contrast indicator columns (for example
  `celltypeadeno`), otherwise `predict()` stopped with "`newdata` is
  missing covariate(s)". The fit now stores its terms, factor levels and
  contrasts; levels not seen when fitting give a clear error, and data
  holding the indicator columns is still accepted. Naming a factor in
  `tve` or `nle` now lists its indicator columns in the error.
* `km_compare_plot()` compared Kaplan-Meier with the survival curve at
  the mean covariate profile, a different estimand that is biased when
  covariates vary. The model curve is now the population-averaged
  survival of the group (mean of the individual predicted curves), and
  for counting-process data (left truncation, time-varying covariates)
  the cumulated average hazard of the rows at risk, which is what the
  left-truncated Kaplan-Meier estimates. `by` failed for factors ("group
  length is 0"); it now takes any variable of the formula or a grouping
  vector (for example `cut(age, 3)`), gives each group its own colour and
  a legend saying which group is which, and the plotted coordinates are
  returned invisibly.
* `plot.rpsurv()`: the y axis now covers the confidence band (it was set
  from the point estimates only, so the band was clipped); survival is
  drawn on [0, 1]. The default profile no longer averages factor
  indicator columns into a non-existent "mean" level: numeric variables
  are at their mean and factors at their most common level. Several
  curves get a legend labelled from the `newdata` rows, placed in the
  emptiest corner (`legend` argument). `type = "hazard"` now also draws
  its confidence band.
* `plot.tvecurve()`: the default y label said "per unit" of the
  covariate for `type = "hr"`, but the hazard ratio is for `ref + 1`
  versus `ref` and depends on `ref` under a time-varying effect; the label
  now says so. For `type = "link"` the label names the model scale (log
  cumulative hazard ratio, log cumulative odds ratio, or probit-scale
  effect) instead of a generic "beta(t)".
* `coxsnell_plot()` now uses the Nelson-Aalen estimator as documented
  (it used `-log` of Kaplan-Meier, infinite when the last residual is an
  event), and draws both axes on the same range from 0 so the y = x line
  is the diagonal.
* `plot.rpsurv()`, `km_compare_plot()` and `coxsnell_plot()` accept `xlab`
  and `ylab` in `...` (previously an error, "formal argument matched by
  multiple actual arguments").

* `summary()` and `confint()` give NA standard errors with one clear warning when the vcov is not positive definite, instead of R's generic "NaNs produced".

* Fixed non-positive-definite variance-covariance matrices (NaN standard
  errors, "NaNs produced" in `summary()`) for fits with a time-varying
  effect of a covariate on a large scale, e.g. `tve = "karno"` on
  `veteran`. The covariate times the cubic spline in log time made the
  optimisation badly conditioned, so the optimiser stopped early and the
  finite-difference Hessian was indefinite. `rpsurv()` now optimises over
  an orthogonalised linear reparameterisation of the design (from its QR
  decomposition) and maps the coefficients and variance-covariance matrix
  back exactly. Standard errors of `tve` fits on continuous covariates now
  agree with `rstpm2::stpm2()`; earlier finite standard errors for such
  fits could also be inaccurate. Point estimates are unchanged up to
  optimiser tolerance. Settings in `control` such as `parscale` now refer
  to the internal parameterisation.
* Factor covariates are now coded by treatment contrasts (one column per
  non-reference level). Previously the first factor in the formula got an
  indicator column for every level, which is collinear with the model
  intercept: the model was not identified and its standard errors were
  NaN, without a warning. Factor fits now match `rstpm2::stpm2()`.
* `predict(type = "cumhaz", se.fit = TRUE)` returned the confidence
  limits swapped (`lower` above `upper`). The cumulative hazard and its
  limits are now computed directly from the linear predictor, so they no
  longer overflow to `Inf` when the survival probability underflows to 0
  (also used by `residuals()`).
* `rpsurv()` no longer fails silently. It now warns when `optim()` does
  not converge (`convergence != 0`), when the optimiser stops short of a
  stationary point, when the design matrix is rank deficient (naming the
  aliased columns), when the Hessian is singular or not finite (standard
  errors `NA`), when the Hessian is not positive definite (one warning; the
  variance-covariance matrix is then not positive definite and
  `summary()` / `confint()` report the affected standard errors as `NA`), and when the final estimates sit on the
  likelihood penalty for a decreasing cumulative hazard. Tied centiles
  that merge spline knots now warn, like knots dropped at a boundary.
* `rpsurv()` now stops with an informative error for data without events,
  non-integer or non-positive `df`, `tve.df` or `nle.df` (previously
  truncated silently), and duplicated user `knots`.
* `print()` and `summary()` report observations dropped because of missing
  values, as `print.coxph()` does.
* `predict()`, `tvecurve()` and `rmst_diff()` now reject non-positive or
  non-finite `times` / `tau` (time 0 previously gave `NaN` silently).
  `predict()`, `tvecurve()`, `nlecurve()` and `rmst_diff()` warn once,
  with the reason, when the fitted hazard is not positive at some
  evaluation points (hazard-based estimates are then negative or `NaN`),
  when the variance-covariance matrix is unavailable, or when standard
  errors are `NaN` because it is not positive definite. `residuals()`
  warns about negative or non-finite Cox-Snell residuals.
* New tests validate `nle` fits, alone and combined with `tve`, on the
  hazard, odds and probit scales against `rstpm2::stpm2()` with the same
  natural-spline model space (log-likelihood, coefficients and full
  variance-covariance matrix), and check `nlecurve()` and `tvecurve()`
  standard errors against a numerical delta method.

# rpsurv 0.8.1

* `tvecurve()` and `nlecurve()` now return data frames of class
  `"tvecurve"` and `"nlecurve"`, which keep the covariate, reference value
  and scale as attributes.
* New `plot()` methods for both: the hazard ratio (or log effect) against
  time or against the covariate, with its 95% confidence band, a reference
  line at no effect and a log y axis by default. `add = TRUE` overlays
  curves.

# rpsurv 0.8.0

* New `nle` and `nle.df` arguments to `rpsurv()`: a smooth non-linear
  effect g(x) for numeric covariates, modelled as a restricted cubic
  spline in the covariate (knots at its range and equally spaced
  centiles, basis rescaled to [0, 1] for conditioning). It is specified
  separately from the time-varying effect (`tve`, `tve.df`), and a
  covariate may have both, giving g(x) + beta(t) x. `nle.df = 1`
  reproduces the linear fit exactly.
* `tve.df` and `nle.df` accept a single value or a vector named by
  covariate.
* New `nlecurve()`: g(x) - g(ref) with a delta-method 95% confidence
  interval (the log hazard ratio versus `ref` on the hazard scale when
  the covariate is not also time-varying).
* New `tvecurve()`: the time-varying effect, either as the log
  instantaneous hazard ratio per unit increase (`type = "hr"`, matching
  `predict(type = "hr")`) or as the coefficient function beta(t) on the
  linear-predictor scale (`type = "link"`). For a covariate in both `nle`
  and `tve`, `tvecurve()` and `nlecurve()` return the two components
  separately, and their sum equals the total log hazard ratio.

# rpsurv 0.7.1

* CRAN resubmission: added a `<doi:10.1002/sim.1203>` link for the
  Royston and Parmar (2002) reference in the `DESCRIPTION` Description
  field, and added `\value` documentation for `coxsnell_plot()`,
  `km_compare_plot()`, and `plot.rpsurv()`.

# rpsurv 0.7.0

* Added `predict.rpsurv(type = "hr")`: the model-implied instantaneous
  hazard ratio between a contrast covariate profile (`newdata`) and a
  reference profile (`newdata0`), computed as the ratio of two
  `type = "hazard"` predictions. This is the correct contrast under a
  time-varying effect (`tve`), where `exp(eta1 - eta0)` is not the
  instantaneous hazard ratio in general. Matches `exp(coef)` exactly
  under proportional hazards and agrees with `rstpm2::predict(...,
  type = "hr")` under `tve` to within Monte Carlo/spline-basis tolerance.
  `se.fit` is not yet supported for `type = "hr"` (nor for `"hazard"`).

# rpsurv 0.6.1

## CRAN submission prep

* Bundled three datasets, each chosen for a specific package feature
  rather than as a generic example: `brcancer` (baseline fitting example,
  identical to `rstpm2::brcancer`), `veteran` (a well-known
  non-proportional-hazards effect, illustrating `tve`, identical to
  `survival::veteran`), and `heart` (Stanford heart transplant data,
  already in counting-process format with a time-varying covariate,
  identical to `survival::heart`). Removes the need for `rstpm2` to be
  installed just to run the README/vignette examples.
* Added a detailed `README.md` with real executed output (fit/summary/
  predict, time-varying effects, diagnostics, and the `rstpm2`/`flexsurv`
  speed benchmark table).
* Added a GitHub Actions `R-CMD-check.yaml` workflow and matching README
  badges.
* Fixed `.Rbuildignore`: `data-raw/` (containing a cached benchmark `.rds`)
  was shipping in the source tarball as a non-standard top-level
  directory; also ignored `cran-comments.md` and `*.Rcheck`.
* Added `cran-comments.md` for the first CRAN submission.

# rpsurv 0.6.0

* Standardized author name casing to "El Badisy" (title case) in
  `Authors@R` and citation-facing fields, matching the rest of the
  package suite.

# rpsurv 0.5.0

## Performance

* Delegated the restricted cubic spline basis (`rcs_basis()`) to a C++
  implementation (`rcs_basis_cpp()`), rather than R's vectorised-but-
  interpreted arithmetic.
* Cached the fused log-likelihood/gradient C++ call keyed on the
  parameter vector, since `optim(method = "BFGS")` otherwise evaluates
  `fn` and `gr` separately at every trial point, doubling data passes for
  the same parameter vector.
* Closed-form starting values are now computed from a bounded (default
  20,000-row) subsample of the Kaplan-Meier curve, avoiding an
  O(n log n) sort of the full data purely for initialization.
* Added a reproducible speed benchmark (`data-raw/benchmark.R`) against
  `rstpm2::stpm2` and `flexsurv::flexsurvspline`, plus a full vignette
  covering the model, API, and benchmark.

# rpsurv 0.4.0

* Added support for left-truncated / counting-process data
  (`Surv(start, stop, status)`), enabling genuine time-varying covariates
  (as opposed to time-varying *effects*, see `tve`): each interval
  contributes `log S(stop) - log S(start)`, correctly conditioning on
  survival to `start` under the covariate values of the *previous*
  interval. The same mechanism handles ordinary left truncation (delayed
  entry) when covariate values don't change.
* Added deviance residuals and `km_compare_plot()` (fitted vs.
  Kaplan-Meier calibration diagnostic).
* Renamed `tvc` to `tve` (time-varying effect) throughout the fitting,
  predict, and summary API, to avoid confusion with the new
  time-varying-*covariate* support above (a different, data-representation-
  level concept).

# rpsurv 0.3.0

* Added `predict.rpsurv()` (`type = "survival"`/`"hazard"`/`"cumhaz"`/
  `"link"`, with optional delta-method confidence limits) and
  `plot.rpsurv()`.
* Added `print`/`summary`/`coef`/`vcov`/`logLik`/`AIC`/`BIC`/`confint`
  methods, matching `coxph()`'s output style: interpretable covariate
  effects (hazard/odds ratios, Wald tests) are reported separately from
  the baseline spline's nuisance coefficients.
* Added Cox-Snell and martingale residuals plus `coxsnell_plot()`.
* Validated against `rstpm2::stpm2` and `flexsurv::flexsurvspline` on
  `rstpm2::brcancer` across all three link scales (hazard, odds, normal);
  coefficients, standard errors, and log-likelihoods agree to 4-5 decimal
  places.

# rpsurv 0.2.0

* Added the parallel C++ log-likelihood and its analytic gradient
  (`RcppParallel::parallelReduce`), and `rpsurv()`, the main model-fitting
  function, with support for a time-varying effect (`tve`) via its own
  spline in log time multiplying the covariate.

# rpsurv 0.1.0

* Initial implementation: restricted cubic spline basis in log time
  (`rcs_basis()`) and the Royston-Parmar design matrix builder, following
  Royston and Parmar (2002).
