#' Fit a generalized linear model for panel data
#'
#' Fast pooled, fixed-effects ("within") and random-effects panel GLMs,
#' backed by an Rcpp/RcppArmadillo/RcppParallel numerical core. See the
#' package vignette for the estimators currently implemented per family.
#'
#' @param formula a model formula, e.g. `y ~ x1 + x2`.
#'   `lag(x, k)`, `lead(x, k)` and `diff(x)` are taken within each
#'   individual on the grid of sorted distinct time values (see
#'   "Lags and differences" in [panglm()]; needs
#'   `index = c(id, time)`); the first waves of each individual get `NA`
#'   and leave the sample, and `lag(x, 0:2)` gives several lags
#' @section Lags and differences:
#' Inside the formula, `lag(x, k)`, `lead(x, k)` and
#' `diff(x, lag, differences)` are taken within each individual, never
#' across individuals. Shifts step through the sorted distinct values of
#' the time index, so `lag(x, 1)` is the value at the previous observed
#' wave. With gaps in the time index this differs from plm: for waves
#' coded 2010, 2012, 2014, `lag(x, 1)` at 2012 is the 2010 value in
#' panglm, while `plm::lag()` (which shifts by the numeric time value)
#' gives `NA`. To obtain plm's behaviour, keep a row for every period,
#' with `NA` outcomes for the missing waves. [pangmm()] uses the same rule.
#' The first `k` waves of each individual get `NA` and leave the
#' estimation sample. `diff()` follows base R's `diff(x, lag, differences)`;
#' plm's third argument of `diff()` is `shift`, not `differences`.
#' The same rule applies in [paniv()], [panqr()] and [panfmm()].
#' @param data a data.frame containing the variables in `formula` and `index`
#' @param index length-1 or length-2 character vector identifying the
#'   individual (and optionally time) columns, e.g. `c("id", "time")`
#' @param model one of `"pooling"`, `"within"`, `"random"`, `"between"`.
#'   The between estimator (`family = "gaussian"` only) is least squares on
#'   the individual means of the outcome and the regressors, one row per
#'   individual, as in `plm(model = "between")`; it uses only the variation
#'   between individuals and is the cross-sectional counterpart of the
#'   within estimator. Its robust covariances (`"HC1"`, `"cluster"`) are the
#'   same, since each individual is one observation of the means regression.
#' @param family one of `"gaussian"`, `"poisson"`, `"binomial"`, `"probit"`,
#'   `"negbin"`, `"gamma"`, `"ologit"`, `"oprobit"`, `"beta"`, `"tobit"`,
#'   or a family spec from [gaussianfamily()] / [poissonfamily()] /
#'   [binomialfamily()] / [negbinfamily()] / [gammafamily()] /
#'   [orderedfamily()] / [betafamily()] / [tobitfamily()]. Base R family
#'   objects with a matching distribution and link are also accepted and
#'   mapped onto these: `stats::gaussian()`, `stats::poisson()`,
#'   `stats::binomial("logit")`, `stats::binomial("probit")` and
#'   `stats::Gamma("log")`; other stats families stop with an error naming
#'   the panglm constructor to use.
#' @param weights optional nonnegative observation (prior) weights: the
#'   name of a column of `data` or a numeric vector with one value per row
#'   of `data`, e.g. inverse probability weights for attrition.
#'   Nontrivial weights are supported for `model = "pooling"` (all
#'   families); the fit then maximizes the weighted (pseudo) log-likelihood
#'   and robust covariances use the weighted scores. For `model = "random"`
#'   the weights must be constant within individuals (one weight per
#'   individual, e.g. a baseline sampling weight) and the fit maximizes
#'   the weighted sum of the individual integrated log-likelihoods; the
#'   Gaussian model is then estimated by maximum likelihood instead of
#'   Swamy-Arora FGLS (as `method = "ml"`). Use `vcov = "cluster"` for design-based standard
#'   errors. Weighted fixed-effects fits are rejected.
#' @param offset optional model offset (the name of a column of `data` or a
#'   numeric vector with one value per row of `data`), added to any `offset()` terms of
#'   `formula`, e.g. `offset(log(population))` for counts per head. Offsets are supported
#'   for `model = "pooling"` and for `model = "random"` with random slopes, with families
#'   `"gaussian"`, `"poisson"`, `"binomial"`, `"negbin"` and `"gamma"`; other models
#'   reject a nonzero offset rather than ignore it.
#' @param na.action missing-data action passed to [stats::model.frame()]
#' @param effect one of `"individual"` or `"twoways"` (individual + time
#'   fixed effects). `"twoways"` is implemented for `model = "within"`
#'   only: `family = "gaussian"` (iterative alternating-projections
#'   demeaning, iterated until it converges to tolerance, with a warning
#'   if the limit of 10,000 sweeps is reached first), `"poisson"` and
#'   `"negbin"` (both via outer-IRLS / inner-weighted-FWL, the algorithm behind `fixest::feglm()`), and
#'   `"binomial"`, the two-way conditional (Chamberlain) logit: the
#'   individual effects are conditioned out exactly and the time effects
#'   are estimated as time dummies inside the conditional likelihood, as in
#'   `survival::clogit(y ~ x + factor(time) + strata(id), method = "exact")`.
#'   For the two-way logit `coef()` holds the slopes only; the time effects
#'   (first time level as reference, `NA` when not identified) and their
#'   standard errors are in `fit$time_effects` and `fit$time_effects_se`,
#'   and the classical and robust covariances of the slopes account for
#'   their estimation.
#' @param vcov one of `"classical"`, `"HC1"` (heteroskedasticity-robust),
#'   `"HC3"` (its small-sample jackknife version, pooled GLMs and the
#'   Gaussian within model, see [vcov.panglm()]) or
#'   `"cluster"` (cluster-robust, clustered by the panel individual by
#'   default). For `model = "random"` only `"classical"` and `"cluster"`
#'   are available; the cluster covariance uses the individual scores of
#'   the integrated likelihood, so clusters must contain whole individuals.
#'   See [vcov.panglm()] to recompute a different type after fitting.
#' @param cre logical. If `TRUE`, fit a correlated random effects
#'   (Mundlak) model: the individual means of every time-varying regressor
#'   are added to the design matrix, named `mean_<column>`. Available for
#'   `model = "pooling"` and `model = "random"` and every family. The slopes
#'   of the time-varying regressors then have a within interpretation, and
#'   the joint Wald test of the mean terms is a Hausman-type (Mundlak)
#'   test, reported by [summary.panglm()] with the covariance stored on the
#'   fit: it is robust to heteroskedasticity and within-individual
#'   correlation only when that covariance is (`vcov = "cluster"`, or
#'   `"HC1"` for heteroskedasticity alone); with the default classical
#'   covariance it assumes the model's error structure.
#'   Defaults to `dynamic`.
#' @param dynamic logical. If `TRUE`, fit a dynamic model with the
#'   Wooldridge (2005) solution to the initial conditions problem: the
#'   outcome of the previous wave (`lag_<y>`) and the outcome of the first
#'   observed wave (`initial_<y>`) are added to the regressors, the first
#'   wave is dropped, and the individual means of the time-varying
#'   regressors are added (`cre = TRUE` by default; the lag is not
#'   averaged). The second element of `index` must be a numeric time
#'   variable; a lag is only defined when the previous wave `t - 1` is
#'   observed, other rows are dropped. Factor and logical outcomes (ordered
#'   and binary models) give factor or logical lags, so their partial
#'   effects are discrete changes. With `model = "random"` the coefficient
#'   of the lag measures true state dependence net of unobserved
#'   heterogeneity; [partialeffects()] gives it on the probability or mean
#'   scale. Available for `model = "pooling"` and `model = "random"`.
#' @param random one-sided formula for the random effects of
#'   `model = "random"`. The default `~ 1` is the random intercept. A
#'   formula with variables, e.g. `~ time`, adds correlated random slopes:
#'   `g(E[y_it | b_i]) = x_it' beta + z_it' b_i` with `z_it = (1, time)`
#'   and `b_i ~ N(0, Sigma)`, `Sigma` unstructured (Cholesky
#'   parameterized), the model of `lme4::lmer(y ~ x + (1 + time | id))`.
#'   The slope variables usually also appear in `formula` (their average
#'   slope). Available for `family = "gaussian"` (exact maximum likelihood,
#'   any number of slopes), and for `"poisson"`, `"negbin"` (NB2, the
#'   model of `glmmTMB::nbinom2()`, with `theta` stored as `negbin_theta`),
#'   `"gamma"` (log link, the model of `glmmTMB` with `Gamma(link = "log")`,
#'   shape stored as `shape`) and `"binomial"` (logit or probit), with any
#'   number of slopes, by adaptive Gauss-Hermite product quadrature with
#'   `R` nodes per dimension, `R^q` nodes for `q` random effects; `R = 1`
#'   is the Laplace approximation of `lme4::glmer()` and `glmmTMB`.
#'   With random slopes the random effects are always normal on the link
#'   scale, so for `"poisson"` and `"negbin"` the multiplicative effect
#'   `exp(z_it' b_i)` is lognormal. These are different models from the
#'   random-intercept fits of `random = ~ 1`: the random-intercept
#'   `"poisson"` model uses gamma mixing (the conjugate model of Hausman,
#'   Hall and Griliches, whose likelihood is in closed form, as Stata's
#'   `xtpoisson, re`) and the random-intercept `"negbin"` model is the
#'   beta-mixed negative binomial of Hausman, Hall and Griliches (Stata's
#'   `xtnbreg, re`), whereas with random slopes `"negbin"` is NB2 with a
#'   lognormal effect, as `glmmTMB::nbinom2()`. Adding a slope whose
#'   variance is estimated at zero therefore does not reproduce the
#'   `random = ~ 1` fit for these two families: the slope coefficients
#'   keep their conditional (rate ratio) meaning, but the intercept
#'   (`E[exp(b_i)] = exp(sigma^2 / 2)` under lognormal mixing against 1
#'   under gamma mixing), the variance parameters and the log-likelihood
#'   differ. For `"binomial"` and `"gamma"` the random-intercept models are
#'   already normal on the link scale and are the zero-slope special case.
#'   The fit stores `varcomp` (the
#'   covariance matrix `Sigma`), `ranef` (posterior modes, the BLUPs in
#'   the Gaussian model, one row per individual) and, for the Gaussian
#'   model, the residual variance `sigma_v2`. Weights, `dynamic = TRUE`
#'   and the other families are not supported with random slopes;
#'   `cre = TRUE` is. Response predictions and [partialeffects()] are
#'   population averages over the random effects.
#' @param R number of adaptive Gauss-Hermite quadrature nodes for the
#'   random-effects models whose likelihood has no closed form: binomial
#'   (logit, probit), gamma, ordered, beta and Tobit. The default `R = 21`
#'   reproduces `lme4::glmer(nAGQ = 21)` and `ordinal::clmm(nAGQ = 21)` to
#'   about 1e-5 in the coefficients and the log-likelihood (for a probit
#'   model with a large random-intercept spread, say `sigma > 1.5`, raise
#'   `R` to 41 or more for that accuracy). The nodes are
#'   centred at the mode of each individual's integrand and scaled by its
#'   curvature, so `R = 1` is the Laplace approximation (with the observed
#'   curvature, except for the beta model, which uses the expected one).
#'   `R` is ignored by the closed-form random-intercept Gaussian, Poisson
#'   and negative binomial models. With random slopes, `R` is the number of
#'   nodes per dimension of the adaptive product rule; when it is not
#'   given it is 7 for one slope, 5 for two, 3 for three to five and 1
#'   (Laplace) beyond, so that `R^q` stays moderate, and a warning is given
#'   when `R^q` exceeds 2000.
#' @param maxit maximum IRLS/Newton iterations
#' @param tol convergence tolerance
#' @param method estimator of the Gaussian random-intercept model
#'   (`model = "random"`, `family = "gaussian"`, `random = ~ 1`): `"swar"`
#'   (default) is Swamy-Arora feasible GLS, as `plm(model = "random")`;
#'   `"ml"` and `"reml"` are maximum likelihood and restricted maximum
#'   likelihood, as `lme4::lmer(REML = FALSE)` and `lmer(REML = TRUE)`:
#'   the variance ratio `sigma_mu2 / sigma_v2` is found by a profile
#'   likelihood search (boundary 0 included), the coefficients are its GLS
#'   estimate and `vcov()` is `sigma_v2 (X' V^-1 X)^-1`. `logLik()` is then
#'   the exact (restricted) log-likelihood. The ML value can be compared by
#'   a likelihood ratio test with a random-slopes fit (`random = ~ time`,
#'   always ML), or with a fit with other fixed effects; REML values can
#'   only be compared between fits with the same fixed effects. The
#'   log-likelihood of `"swar"` is the Gaussian likelihood evaluated at the
#'   Swamy-Arora estimates, slightly below the ML value. Weighted and
#'   random-slopes Gaussian fits are always ML (`"reml"` is not available
#'   for them); other models and families accept `"swar"` only. The
#'   estimator used is stored as `fit$method`.
#' @return an object of class `"panglm"` (with the additional class
#'   `"panordered"` for the ordered families): a list with `coefficients`,
#'   `vcov`, `vcov_type`, `fitted.values`, `linear.predictors`, `loglik`, the
#'   variance components of random-effects fits (`sigma_mu2`, `sigma_v2`,
#'   `theta`), the panel structure, `nobs`, `n_groups`, `call` and `formula`.
#'   Methods: `print`, `summary`, `coef`, `vcov`, `confint`, `predict`,
#'   `fitted`, `residuals`, `logLik`, `nobs`, `model.matrix`, `plot`,
#'   [partialeffects()], [effectcurve()], `tidy` and `glance`.
#' @family panel models
#' @seealso [panglm-families] for the outcome families, [summary.panglm()],
#'   [vcov.panglm()], [predict.panglm()] and [partialeffects()] for the fitted
#'   model, [tidy-methods] for `tidy()` and `glance()`.
#' @section Validation:
#' Numerical accuracy is checked in the package tests and in the validation
#' suite; see the validation article on the package website.
#' @examples
#' data(copd)
#'
#' # pooled OLS on lung function (ignores the panel structure)
#' fit_pool <- panglm(fev1 ~ treatment + age + smoker + crp, data = copd,
#'                     index = c("id", "visit"), model = "pooling", family = "gaussian")
#' summary(fit_pool)
#'
#' # fixed-effects ("within") estimator: only the time-varying regressor
#' # (crp) survives demeaning; time-invariant covariates like treatment
#' # or age are not identified by a fixed-effects estimator
#' fit_fe <- panglm(fev1 ~ crp, data = copd,
#'                   index = c("id", "visit"), model = "within", family = "gaussian")
#' coef(fit_fe)
#'
#' # random-effects (Swamy-Arora) estimator
#' fit_re <- panglm(fev1 ~ treatment + age + smoker + crp, data = copd,
#'                   index = c("id", "visit"), model = "random", family = "gaussian")
#' coef(fit_re)
#'
#' # the same model by maximum likelihood, and a likelihood ratio test of a
#' # random slope of visit (variance on the boundary: 50:50 chi-square mixture)
#' fit_ml <- panglm(fev1 ~ visit + treatment, data = copd, index = c("id", "visit"),
#'                  model = "random", method = "ml")
#' fit_rs1 <- panglm(fev1 ~ visit + treatment, data = copd, index = c("id", "visit"),
#'                   model = "random", random = ~ visit)
#' lr <- as.numeric(2 * (logLik(fit_rs1) - logLik(fit_ml)))
#' c(lr = lr, p = 0.5 * pchisq(lr, 1, lower.tail = FALSE) +
#'     0.5 * pchisq(lr, 2, lower.tail = FALSE))
#'
#' # pooled Poisson rate model with a log follow-up offset
#' copd$years <- 0.5 + copd$visit / 2
#' fit_rate <- panglm(exacerbations ~ treatment + smoker, data = copd,
#'                    index = c("id", "visit"), family = "poisson",
#'                    offset = log(copd$years), vcov = "cluster")
#' exp(coef(fit_rate))
#'
#' # fixed-effects Poisson on exacerbation counts
#' fit_pois <- panglm(exacerbations ~ crp, data = copd,
#'                     index = c("id", "visit"), model = "within", family = "poisson")
#' coef(fit_pois)
#'
#' # correlated random effects (Mundlak) probit for hospitalization
#' fit_cre <- panglm(hospitalized ~ treatment + age + crp, data = copd,
#'                   index = c("id", "visit"), model = "random",
#'                   family = "probit", cre = TRUE)
#' summary(fit_cre)
#'
#' # patient trajectories: random intercept and random slope of FEV1
#' # decline per visit, correlated
#' fit_rs <- panglm(fev1 ~ visit + treatment + age + smoker, data = copd,
#'                  index = c("id", "visit"), model = "random",
#'                  random = ~ visit)
#' summary(fit_rs)
#' fit_rs$varcomp
#'
#' # two-way conditional logit: smoking across survey waves, with year
#' # shocks (e.g. a tobacco tax) absorbed by the time effects
#' set.seed(1)
#' smk <- expand.grid(wave = 1:5, id = 1:200)
#' smk$price <- rnorm(nrow(smk)) + 0.2 * smk$wave
#' smk$smoking <- rbinom(nrow(smk), 1, plogis(rnorm(200)[smk$id] - 0.5 * smk$price +
#'                                                c(0, 0.2, -0.3, -0.6, -0.8)[smk$wave]))
#' fit_2w <- panglm(smoking ~ price, data = smk, index = c("id", "wave"),
#'                  model = "within", family = "binomial", effect = "twoways",
#'                  vcov = "cluster")
#' summary(fit_2w)
#' fit_2w$time_effects
#'
#' # nonlinear effect through a natural spline: linearity test and curve
#' fit_ns <- panglm(fev1 ~ splines::ns(crp, 3), data = copd,
#'                  index = c("id", "visit"), model = "within", vcov = "cluster")
#' lineartest(fit_ns, "crp")
#' plot(effectcurve(fit_ns, "crp"))
#' @export
panglm <- function(formula, data, index,
                    model = c("pooling", "within", "random", "between"),
                    family = "gaussian",
                    weights = NULL, offset = NULL,
                    na.action = stats::na.omit,
                    effect = c("individual", "twoways"),
                    vcov = c("classical", "HC1", "cluster", "HC3"),
                    cre = dynamic, dynamic = FALSE, random = ~ 1,
                    R = 21, maxit = 100, tol = 1e-10, method = c("swar", "ml", "reml")) {
  model <- match.arg(model)
  method <- match.arg(method)
  effect <- match.arg(effect)
  vcov <- match.arg(vcov)
  family <- resolve_family(family)
  if (method != "swar" && (model != "random" || family$family != "gaussian")) {
    stop("method = '", method, "' applies to model = 'random' with family = 'gaussian'",
         call. = FALSE)
  }
  weights <- data_column(weights, data, "weights")
  offset_arg <- offset
  offset <- data_column(offset, data, "offset")
  slopes <- random_slopes_requested(random)
  if (method == "reml" && slopes) {
    stop("method = 'reml' is available for the unweighted random intercept (random = ~ 1)",
         call. = FALSE)
  }
  if (slopes) {
    if (model != "random") {
      stop("'random' with slope variables applies to model = 'random'", call. = FALSE)
    }
    if (!family$family %in% c("gaussian", "poisson", "negbin", "gamma", "binomial")) {
      stop("random slopes are available for family = 'gaussian', 'poisson', 'negbin', ",
           "'gamma' and 'binomial' only", call. = FALSE)
    }
    if (!is.null(weights)) {
      stop("observation weights are not supported with random slopes", call. = FALSE)
    }
    if (isTRUE(dynamic)) {
      stop("dynamic = TRUE is not supported with random slopes", call. = FALSE)
    }
    if (missing(R)) {
      R <- NULL # chosen from the number of random effects
    } else {
      if (!is.numeric(R) || length(R) != 1L || R < 1) {
        stop("'R' must be a positive integer", call. = FALSE)
      }
      R <- as.integer(R)
    }
  }
  is_ordered <- identical(family$family, "ordered")
  log_binomial <- family$family == "binomial" && family$link == "log"
  if (log_binomial && model != "pooling") {
    stop("the log-binomial model (binomialfamily(\"log\")) is available for model = 'pooling' ",
         "only; for risk ratios in panels use family = 'poisson' with vcov = 'cluster'",
         call. = FALSE)
  }
  if (is_ordered && model == "within" && family$link != "logit") {
    stop("the fixed-effects ordered model is available for the logit link only ",
         "(blow-up and cluster); use model = 'random' with cre = TRUE for the probit",
         call. = FALSE)
  }
  if (family$family == "binomial" && model == "within" && family$link != "logit") {
    stop("the fixed-effects binomial model is the conditional logit; there is no ",
         "consistent fixed-effects probit, use model = 'random' with cre = TRUE",
         call. = FALSE)
  }
  if (family$family == "beta" && model == "within") {
    stop("there is no fixed-effects beta regression; use model = 'random' with ",
         "cre = TRUE", call. = FALSE)
  }
  if (family$family == "tobit" && !model %in% c("pooling", "random")) {
    stop("the Tobit model is available for model = 'pooling' and model = 'random'; ",
         "there is no consistent fixed-effects Tobit, use model = 'random' with cre = TRUE",
         call. = FALSE)
  }
  if (family$family == "tobit" && effect != "individual") {
    stop("the Tobit model uses effect = 'individual'", call. = FALSE)
  }
  if (model == "between") {
    if (family$family != "gaussian") {
      stop("model = 'between' is available for family = 'gaussian' only", call. = FALSE)
    }
    if (isTRUE(dynamic) || isTRUE(cre)) {
      stop("model = 'between' cannot be combined with dynamic or cre", call. = FALSE)
    }
    if (effect != "individual") {
      stop("model = 'between' uses individual means; effect must be 'individual'",
           call. = FALSE)
    }
    if (!is.null(weights)) {
      stop("observation weights are not supported for model = 'between'", call. = FALSE)
    }
  }
  if (!is.logical(dynamic) || length(dynamic) != 1L || is.na(dynamic)) {
    stop("'dynamic' must be TRUE or FALSE", call. = FALSE)
  }
  if (dynamic && model == "within") {
    stop("dynamic = TRUE applies to model = 'pooling' or 'random': the within ",
         "estimator of a dynamic model is inconsistent for short panels (Nickell ",
         "bias); use a GMM estimator such as plm::pgmm() instead", call. = FALSE)
  }
  if (!is.logical(cre) || length(cre) != 1L || is.na(cre)) {
    stop("'cre' must be TRUE or FALSE", call. = FALSE)
  }
  if (cre && model == "within") {
    stop("cre = TRUE applies to model = 'pooling' or 'random'; the within ",
         "estimator already removes the individual effect", call. = FALSE)
  }

  if (missing(index)) stop("'index' is required, e.g. index = c(\"id\", \"time\")", call. = FALSE)
  if (!is.character(index) || !length(index) %in% 1:2 || anyDuplicated(index)) {
    stop("'index' must contain one or two distinct column names", call. = FALSE)
  }
  missing_index <- setdiff(index, names(data))
  if (length(missing_index)) {
    stop("index column(s) not found in data: ", paste(missing_index, collapse = ", "),
         call. = FALSE)
  }
  if (effect == "twoways" &&
      !(model == "within" && family$family %in% c("gaussian", "poisson", "negbin", "binomial"))) {
    stop("effect = 'twoways' is currently only implemented for ",
         "model = 'within', family = 'gaussian', 'poisson', 'negbin', or 'binomial'",
         call. = FALSE)
  }
  if (effect == "twoways" && family$family == "binomial" && family$link != "logit") {
    stop("effect = 'twoways' with family = 'binomial' is the conditional logit and ",
         "is only implemented for the logit link", call. = FALSE)
  }

  formula <- panel_guard_formula(formula)
  dynamic_info <- NULL
  frame_data <- data
  frame_rows <- NULL
  if (dynamic) {
    dyn <- dynamic_panel_data(formula, data, index, weights, offset)
    formula <- dyn$formula; data <- dyn$data; weights <- dyn$weights; offset <- dyn$offset
    dynamic_info <- dyn$info
    frame_data <- dyn$full
    frame_rows <- dyn$keep
  }

  panel_calls <- has_panel_calls(formula)
  # lag(), lead() and diff() are taken within individuals on all rows
  mf <- panel_model_frame(formula, frame_data, index, na.action = na.action,
                          rows = frame_rows)
  # Rows of data used by the model frame. Without lag()/lead()/diff() calls
  # or dynamic = TRUE the model frame keeps the rows of data in order, less
  # those dropped by na.action, so the positions follow from the na.action
  # attribute; matching the row names is the general (slower) route.
  dropped_rows <- attr(mf, "na.action")
  model_rows <- if (!dynamic && !panel_calls &&
                    nrow(mf) + length(dropped_rows) == nrow(data)) {
    all_rows <- seq_len(nrow(data))
    if (length(dropped_rows)) all_rows[-as.integer(dropped_rows)] else all_rows
  } else {
    match(rownames(mf), rownames(data))
  }
  if (anyNA(model_rows)) stop("could not align model-frame rows with data", call. = FALSE)

  used_weights <- NULL
  if (!is.null(weights)) {
    if (!is.numeric(weights) || length(weights) != nrow(data) ||
        any(!is.finite(weights)) || any(weights < 0)) {
      stop("'weights' must be a column name or a finite nonnegative numeric vector with nrow(data) values",
           call. = FALSE)
    }
    used_weights <- weights[model_rows]
    if (all(used_weights == 1)) {
      used_weights <- NULL
    } else if (model == "within" || (model == "random" && !weighted_random_ok(family))) {
      stop("nontrivial observation weights are only supported for model = 'pooling'",
           " and model = 'random'", call. = FALSE)
    } else if (!any(used_weights > 0)) {
      stop("at least one observation weight must be positive", call. = FALSE)
    }
  }
  if (method == "reml" && !is.null(used_weights)) {
    stop("method = 'reml' is available for the unweighted random intercept (random = ~ 1)",
         call. = FALSE)
  }
  formula_offset <- stats::model.offset(mf)
  if (!is.null(offset)) {
    if (!is.numeric(offset) || length(offset) != nrow(data) || any(!is.finite(offset))) {
      stop("'offset' must be a column name or a finite numeric vector with nrow(data) values",
           call. = FALSE)
    }
    formula_offset <- (formula_offset %||% 0) + offset[model_rows]
  }
  if (!is.null(formula_offset) && all(formula_offset == 0)) formula_offset <- NULL
  if (!is.null(formula_offset) && (!(model == "pooling" || (model == "random" && slopes)) ||
      !family$family %in% c("gaussian", "poisson", "binomial", "negbin", "gamma"))) {
    stop("nonzero offsets are supported for model = 'pooling', and for model = 'random' with ",
         "random slopes, with family = 'gaussian', 'poisson', 'binomial', 'negbin' or 'gamma' only",
         call. = FALSE)
  }
  y <- stats::model.response(mf)
  ordered_levels <- NULL
  if (is_ordered) {
    coded <- ordered_response(y)
    y <- coded$code
    ordered_levels <- coded$levels
  }
  if (family$family == "binomial") y <- binomial_response_to_numeric(y)
  if (!is.numeric(y) || any(!is.finite(y))) {
    stop("the response must be finite and numeric", call. = FALSE)
  }
  if (family$family %in% c("poisson", "negbin") && any(y < 0)) {
    stop("count-family responses must be nonnegative", call. = FALSE)
  }
  if (family$family == "gamma" && any(y[if (is.null(used_weights)) TRUE else used_weights > 0] <= 0)) {
    stop("family = 'gamma' requires a strictly positive response", call. = FALSE)
  }
  if (family$family == "beta" && any(y <= 0 | y >= 1)) {
    stop("family = 'beta' requires a response strictly between 0 and 1; ",
         "transform boundary values first, e.g. (y * (n - 1) + 0.5) / n", call. = FALSE)
  }
  X_full <- stats::model.matrix(formula, data = mf)
  terms_object <- stats::terms(mf)
  dynamic_columns <- if (dynamic) {
    involved <- attr(terms_object, "factors")[dynamic_info$lag, ] > 0
    colnames(X_full)[attr(X_full, "assign") %in% which(involved)]
  } else character(0)
  xlevels <- stats::.getXlevels(terms_object, mf)
  contrasts <- attr(X_full, "contrasts")

  all_data_rows <- length(model_rows) == nrow(data) && !is.unsorted(model_rows)
  panel_cols <- if (all_data_rows) data[index] else data[model_rows, index, drop = FALSE]
  if (anyNA(panel_cols)) stop("panel index columns must not contain missing values", call. = FALSE)
  panel <- build_panel_index(cbind(panel_cols, .panglm_row = seq_len(nrow(mf))), index)
  ord <- panel$data$.panglm_row

  if (is.unsorted(ord)) {
    y <- y[ord]
    X_full <- X_full[ord, , drop = FALSE]
  } else {
    # rows already in panel order: no copy, but drop the attributes that
    # the subset would have dropped
    attr(X_full, "assign") <- NULL
    attr(X_full, "contrasts") <- NULL
  }
  if (slopes) stop_panel_calls(random, what = "the 'random' formula")
  Z_random <- if (slopes) slopes_z(random, data[model_rows[ord], , drop = FALSE]) else NULL
  prior_weights <- if (is.null(used_weights)) NULL else used_weights[ord]
  group_start <- panel$group_start
  group_size <- panel$group_size
  time_id <- if (length(index) > 1) panel$data[[index[2]]] else NULL

  has_intercept <- "(Intercept)" %in% colnames(X_full)
  X_noint <- if (has_intercept) X_full[, setdiff(colnames(X_full), "(Intercept)"), drop = FALSE] else X_full

  cre_columns <- character(0)
  if (cre) {
    # the lagged outcome is not averaged (Wooldridge 2005)
    cre_means <- cre_mean_columns(X_noint[, setdiff(colnames(X_noint), dynamic_columns),
                                          drop = FALSE], group_start, group_size)
    cre_columns <- colnames(cre_means)
    X_full <- cbind(X_full, cre_means)
  }
  if (is_ordered && model != "within") {
    # the cutpoints play the role of the intercept
    X_full <- X_full[, setdiff(colnames(X_full), "(Intercept)"), drop = FALSE]
  }

  candidate_X <- if (model %in% c("pooling", "random", "between")) X_full else X_noint
  # The two-way Gaussian fit demeans y and X once; the same demeaned X serves
  # the estimability check, instead of a second demeaning of X alone.
  twoway_dm <- if (!is_ordered && model == "within" && effect == "twoways" &&
                   family$family == "gaussian" && !is.null(time_id) && ncol(X_noint)) {
    demean_twoway(X_noint, y, group_start, group_size, time_id, tol = tol)
  }
  estimable <- if (is_ordered && model != "within") {
    setdiff(panglm_estimable_columns(cbind(`(Intercept)` = 1, candidate_X), model, effect,
                                     group_start, group_size, time_id), 1L) - 1L
  } else {
    panglm_estimable_columns(candidate_X, model, effect, group_start, group_size, time_id,
                             transformed = twoway_dm$X)
  }
  if (!length(estimable)) stop("the model contains no estimable covariates", call. = FALSE)
  aliased <- setdiff(colnames(candidate_X), colnames(candidate_X)[estimable])
  if (length(aliased)) {
    warning("rank-deficient model matrix: dropping unidentified column(s): ",
            paste(aliased, collapse = ", "), call. = FALSE)
  }
  # the copies are skipped when every column is kept
  if (model %in% c("pooling", "random", "between")) {
    if (length(estimable) < ncol(X_full)) X_full <- X_full[, estimable, drop = FALSE]
  } else {
    if (length(estimable) < ncol(X_noint)) X_noint <- X_noint[, estimable, drop = FALSE]
  }

  fit <- if (is_ordered) {
    fit_ordered(if (model == "within") X_noint else X_full, y, ordered_levels, family$link,
                model, group_start, group_size, prior_weights, R, maxit, tol)
  } else if (family$family == "beta") {
    fit_beta(X_full, y, family, model, group_start, group_size, prior_weights, R, maxit, tol)
  } else if (family$family == "tobit") {
    fit_tobit(X_full, y, family, model, group_start, group_size, prior_weights, R, maxit, tol)
  } else switch(model,
    pooling = if (is.null(formula_offset) && !log_binomial) {
      fit_pooled(X_full, y, family, maxit, tol, prior_weights)
    } else {
      fit_pooled_r(X_full, y, family, (formula_offset %||% numeric(length(y)))[ord], prior_weights,
                   maxit, tol)
    },
    between = fit_between(X_full, y, group_start, group_size),
    within  = if (effect == "twoways" && family$family == "gaussian") {
      fit_within_twoways_gaussian(X_noint, y, group_start, group_size, time_id, maxit, tol,
                                  dm = twoway_dm)
    } else if (effect == "twoways" && family$family == "poisson") {
      fit_within_twoways_poisson(X_noint, y, group_start, group_size, time_id, maxit, tol)
    } else if (effect == "twoways" && family$family == "negbin") {
      fit_within_twoways_negbin(X_noint, y, group_start, group_size, time_id, maxit, tol)
    } else if (effect == "twoways" && family$family == "binomial") {
      fit_within_twoways_binomial(X_noint, y, group_start, group_size, time_id, maxit, tol)
    } else {
      fit_within(X_noint, y, family, group_start, group_size, maxit, tol)
    },
    random  = if (slopes) {
      fit_random_slopes(X_full, y, Z_random, family, group_size, R, maxit, tol,
                        if (!is.null(formula_offset)) formula_offset[ord])
    } else if (is.null(prior_weights) && method != "swar") {
      fit_random_gaussian_lik(X_full, y, group_start, group_size, method == "reml")
    } else if (is.null(prior_weights)) {
      fit_random(X_full, y, family, group_start, group_size, R, maxit, tol)
    } else {
      fit_random_weighted(X_full, y, family, group_start, group_size, R, maxit, tol,
                          prior_weights)
    }
  )

  fit$X <- if (model %in% c("pooling", "random", "between")) X_full else X_noint
  fit$y <- y
  fit$weights <- prior_weights
  if (model == "random" && family$family == "gaussian") {
    fit$method <- if (method == "swar" && (slopes || !is.null(prior_weights))) "ml" else method
  }
  fit$offset <- if (!is.null(formula_offset)) formula_offset[ord]
  # NA: an offset vector, which cannot be rebuilt for newdata
  fit$offset_column <- if (!is.null(formula_offset) && !is.null(offset_arg)) {
    if (is.character(offset_arg)) offset_arg else NA_character_
  }
  fit$cre <- cre
  fit$dynamic <- dynamic_info
  fit$cre_columns <- intersect(cre_columns, colnames(fit$X))
  data_vars <- unique(c(intersect(c(all.vars(terms_object), all.vars(random)), names(data)),
                        index))
  if (slopes) {
    fit$random <- random
    fit$Z <- Z_random
    rownames(fit$ranef) <- as.character(panel$group_id)
  }
  fit$data <- if (all_data_rows && !is.unsorted(ord)) {
    data[data_vars]
  } else {
    data[model_rows[ord], data_vars, drop = FALSE]
  }
  if (panel_calls) {
    fit$panel_history <- frame_data[, intersect(data_vars, names(frame_data)), drop = FALSE]
  }
  fit$group_start <- group_start
  fit$group_size <- group_size
  fit$time_id <- time_id
  fit$cluster_id <- rep(panel$group_id, group_size)
  fit$group_levels <- panel$group_id
  fit$time_levels <- if (is.null(time_id)) NULL else sort(unique(time_id))
  fit$panel_order <- ord
  fit$inverse_order <- order(ord)
  fit$terms <- terms_object
  fit$xlevels <- xlevels
  fit$contrasts <- contrasts
  fit$aliased <- aliased
  fit$na.action <- attr(mf, "na.action")
  if (!is.null(fit$individual_effects)) {
    effect_index <- if (!is.null(names(fit$individual_effects))) {
      suppressWarnings(as.integer(names(fit$individual_effects)))
    } else {
      seq_along(fit$individual_effects)
    }
    if (all(is.finite(effect_index)) && all(effect_index %in% seq_along(panel$group_id))) {
      names(fit$individual_effects) <- as.character(panel$group_id[effect_index])
    }
  }
  if (!is.null(fit$time_effects) && length(fit$time_effects) == length(fit$time_levels)) {
    names(fit$time_effects) <- as.character(fit$time_levels)
  }
  if (is.null(fit$linear.predictors)) {
    fit$linear.predictors <- if (model == "random") {
      as.numeric(X_full %*% fit$coefficients) + (fit$offset %||% 0)
    } else if (family$family == "gaussian") {
      fit$fitted.values
    } else if (!is.null(fit$fitted.values)) {
      linkfun_r(fit$fitted.values, family$link_id)
    } else {
      NULL
    }
  }
  fit$call <- match.call()
  fit$formula <- formula
  fit$model <- model
  fit$effect <- effect
  fit$family <- family
  fit$index <- index
  fit$nobs <- length(y)
  fit$n_groups <- panel$n_groups
  fit$npar <- fit$npar %||% panglm_parameter_count(
    fit, model, family$family, effect, panel$n_groups,
    if (is.null(time_id)) 0L else length(unique(time_id))
  )
  fit$nobs_likelihood <- if (!is.null(fit$keep_rows)) sum(fit$keep_rows) else length(y)
  fit$vcov_type <- "classical"
  class(fit) <- c(if (is_ordered) "panordered", "panglm")

  # The model-based covariance is kept so that vcov(fit, type = "classical")
  # stays available after a robust covariance replaces fit$vcov.
  fit$vcov_classical <- fit$vcov
  if (is_ordered && model == "within" && vcov == "classical") vcov <- "cluster"
  if (vcov != "classical") {
    fit$vcov <- stats::vcov(fit, type = vcov)
    fit$vcov_type <- vcov
  }
  fit
}

panglm_estimable_columns <- function(X, model, effect, group_start, group_size, time,
                                     transformed = NULL) {
  if (!ncol(X)) stop("the model contains no estimable covariates", call. = FALSE)
  # transformed: X already transformed by the caller (two-way demeaning)
  if (is.null(transformed)) transformed <- if (model == "between") {
    group_means_cpp(X, rep(0, nrow(X)), group_start, group_size)$Xbar
  } else if (model != "within") {
    X
  } else if (effect == "twoways") {
    demean_twoway(X, rep(0, nrow(X)), group_start, group_size, time)$X
  } else {
    within_demean_cpp(X, rep(0, nrow(X)), group_start, group_size)$X
  }
  # A column removed by the transformation up to rounding (e.g. a time
  # trend under two-way demeaning) keeps a norm of order 1e-13 and would
  # pass qr()'s test, which is relative to the transformed column itself,
  # so the norm is first compared with that of the original column.
  raw_norm <- sqrt(colSums(X^2))
  kept_norm <- sqrt(colSums(transformed^2))
  candidate <- which(kept_norm > 1e-7 * raw_norm)
  if (!length(candidate)) {
    stop("the model contains no covariates identified by the requested estimator",
         call. = FALSE)
  }
  # The same idea applies to linear combinations: each transformed column
  # is scaled by the norm of its original column, and a combination whose
  # norm is below 1e-7 on that scale is treated as an exact dependency.
  # qr()'s column-by-column test misses such combinations when the rounding
  # error sits in a large-valued column (e.g. an age stored in single
  # precision that rises one per year, next to year dummies and their
  # Mundlak means) and the fit then returns huge offsetting coefficients.
  kept <- independent_columns(transformed[, candidate, drop = FALSE], raw_norm[candidate])
  candidate[kept]
}

#' Columns of a column-scaled matrix that are numerically independent
#'
#' The matrix is `S` with column `j` divided by `scale[j]`; the scaling is
#' applied to the triangular factor (the QR factor of `S D^-1` is
#' `R D^-1` up to pivoting), so `S` is not copied. The numerical rank
#' counts the singular values above `tol`. When some are
#' below, the columns dropped are, as in lm(), the last ones (in column
#' order) involved in the near dependencies: the near null space is scanned
#' backwards and a column is dropped when it adds a direction to it. Exact
#' dependencies therefore lose the same columns as lm().
#'
#' @keywords internal
#' @noRd
independent_columns <- function(S, scale = rep(1, ncol(S)), tol = 1e-7) {
  keep <- seq_len(ncol(S))
  repeat {
    decomposition <- qr(if (length(keep) < ncol(S)) S[, keep, drop = FALSE] else S, tol = 0)
    R <- sweep(qr.R(decomposition), 2L, scale[keep][decomposition$pivot], "/")
    sv <- svd(R, nu = 0L, nv = length(keep))
    # a wide matrix has length(keep) - nrow(S) zero singular values
    d <- c(sv$d, numeric(length(keep) - length(sv$d)))
    small <- which(d <= tol)
    if (!length(small)) break
    if (length(small) == length(keep)) {
      stop("the model contains no covariates identified by the requested estimator",
           call. = FALSE)
    }
    null_space <- sv$v[order(decomposition$pivot), small, drop = FALSE]
    basis <- matrix(0, 0L, ncol(null_space))
    drop <- integer(0)
    for (j in rev(seq_along(keep))) {
      row <- null_space[j, ]
      if (nrow(basis)) row <- row - as.numeric(crossprod(basis %*% row, basis))
      size <- sqrt(sum(row^2))
      if (size > 1e-3) {
        basis <- rbind(basis, row / size)
        drop <- c(drop, j)
        if (length(drop) == length(small)) break
      }
    }
    if (!length(drop)) drop <- length(keep)
    keep <- keep[-drop]
  }
  keep
}

panglm_parameter_count <- function(fit, model, family, effect, n_groups, n_time) {
  k <- length(fit$coefficients)
  if (model == "pooling") {
    return(k + as.integer(family %in% c("gaussian", "negbin", "gamma")))
  }
  if (model == "between") return(k + 1L)
  if (model == "random") {
    extra <- switch(family, gaussian = 2L, poisson = 1L, negbin = 2L,
                    binomial = 1L, gamma = 2L, 0L)
    return(k + extra)
  }
  if (effect == "twoways") {
    fixed_effect_rank <- n_groups + n_time - 1L
    return(k + fixed_effect_rank + as.integer(family %in% c("gaussian", "negbin")))
  }
  if (family %in% c("poisson", "binomial")) return(k)
  used_groups <- fit$n_used_groups %||% n_groups
  k + used_groups + as.integer(family %in% c("gaussian", "negbin", "gamma"))
}

#' Between estimator: least squares on the individual means
#'
#' One row per individual (unweighted, as in plm). The log-likelihood is the
#' Gaussian likelihood of the means regression; residuals and fitted values
#' are returned at the observation level for predict() and residuals().
#'
#' @keywords internal
#' @noRd
fit_between <- function(X, y, group_start, group_size) {
  gm <- group_means_cpp(X, y, group_start, group_size)
  Xb <- gm$Xbar
  yb <- as.numeric(gm$ybar)
  colnames(Xb) <- colnames(X)
  G <- nrow(Xb); k <- ncol(Xb)
  if (G <= k) stop("model = 'between' needs more individuals than coefficients", call. = FALSE)
  decomposition <- qr(Xb)
  coefs <- as.numeric(qr.coef(decomposition, yb))
  names(coefs) <- colnames(X)
  resid_means <- yb - as.numeric(Xb %*% coefs)
  rss <- sum(resid_means^2)
  sigma2 <- rss / (G - k)
  bread <- chol2inv(qr.R(decomposition))
  bread <- bread[order(decomposition$pivot), order(decomposition$pivot), drop = FALSE]
  dimnames(bread) <- list(colnames(X), colnames(X))
  fitted <- as.numeric(X %*% coefs)
  list(coefficients = coefs, vcov = bread * sigma2, bread = bread,
       fitted.values = fitted, linear.predictors = fitted,
       loglik = -0.5 * G * (log(2 * pi) + log(rss / G) + 1),
       dispersion = sigma2, df.residual = G - k, iterations = 1L,
       between_X = Xb, between_resid = resid_means)
}

fit_pooled <- function(X, y, family, maxit, tol, weights = NULL) {
  n_pos <- if (is.null(weights)) nrow(X) else sum(weights > 0)
  if (family$family == "negbin") {
    res <- negbin_irls_fit_cpp(X, y, maxit, tol, weights)
    coefs <- as.numeric(res$coefficients)
    names(coefs) <- colnames(X)
    vcov <- res$vcov_unscaled
    dimnames(vcov) <- list(colnames(X), colnames(X))
    fitted <- as.numeric(exp(X %*% res$coefficients))
    return(list(coefficients = coefs, vcov = vcov, bread = vcov, fitted.values = fitted,
                loglik = res$loglik, theta = res$theta, dispersion = 1,
                df.residual = n_pos - ncol(X) - 1, iterations = res$iterations))
  }
  res <- irls_fit_cpp(X, y, family$family_id, family$link_id, maxit, tol, weights)
  vcov <- res$vcov_unscaled * res$dispersion
  bread <- res$vcov_unscaled
  coefs <- as.numeric(res$coefficients)
  names(coefs) <- colnames(X)
  dimnames(vcov) <- dimnames(bread) <- list(colnames(X), colnames(X))
  fitted <- as.numeric(res$fitted.values)
  loglik <- res$loglik
  if (family$family == "gamma") loglik <- gamma_loglik(y, fitted, weights)
  list(coefficients = coefs, vcov = vcov, bread = bread, fitted.values = fitted,
       loglik = loglik, dispersion = res$dispersion, df.residual = n_pos - ncol(X),
       iterations = res$iterations)
}

#' Gamma log-likelihood with the shape estimated from the deviance
#'
#' Uses the convention of `stats::Gamma()$aic`: dispersion = deviance / sum(w),
#' so that logLik() and AIC() agree with `stats::glm(family = Gamma)`.
#'
#' @keywords internal
#' @noRd
gamma_loglik <- function(y, mu, weights = NULL) {
  w <- if (is.null(weights)) rep(1, length(y)) else weights
  keep <- w > 0 & is.finite(mu)
  y <- y[keep]; mu <- mu[keep]; w <- w[keep]
  dev <- 2 * sum(w * (-log(y / mu) + (y - mu) / mu))
  disp <- dev / sum(w)
  sum(w * stats::dgamma(y, shape = 1 / disp, scale = mu * disp, log = TRUE))
}

#' Individual means of the time-varying columns (Mundlak device)
#'
#' @keywords internal
#' @noRd
cre_mean_columns <- function(X, group_start, group_size) {
  if (!ncol(X)) stop("cre = TRUE needs at least one regressor", call. = FALSE)
  deviation <- within_demean_cpp(X, rep(0, nrow(X)), group_start, group_size)$X
  scale <- pmax(1, apply(abs(X), 2, max))
  varying <- apply(abs(deviation), 2, max) > 1e-8 * scale
  if (!any(varying)) {
    stop("cre = TRUE needs at least one regressor that varies within individuals",
         call. = FALSE)
  }
  means <- X[, varying, drop = FALSE] - deviation[, varying, drop = FALSE]
  colnames(means) <- paste0("mean_", colnames(X)[varying])
  means
}

fit_within <- function(X, y, family, group_start, group_size, maxit, tol) {
  if (family$family == "gaussian") {
    dm <- within_demean_cpp(X, y, group_start, group_size)
    res <- irls_fit_cpp(dm$X, dm$y, family$family_id, family$link_id, maxit, tol)
    n <- nrow(X); k <- ncol(X); G <- length(group_start)
    df_resid <- n - G - k
    resid <- dm$y - dm$X %*% res$coefficients
    sigma2 <- sum(resid^2) / max(1, df_resid)
    vcov <- res$vcov_unscaled * sigma2
    bread <- res$vcov_unscaled
    coefs <- as.numeric(res$coefficients)
    names(coefs) <- colnames(X)
    dimnames(vcov) <- dimnames(bread) <- list(colnames(X), colnames(X))
    gm <- group_means_cpp(X, y, group_start, group_size)
    alpha_i <- gm$ybar - as.numeric(gm$Xbar %*% res$coefficients)
    alpha_obs <- rep(alpha_i, group_size)
    fitted <- alpha_obs + as.numeric(X %*% res$coefficients)

    ## By the Frisch-Waugh-Lovell theorem, the within-demeaned residuals
    ## (`resid` above) are algebraically identical to the residuals of the
    ## full least-squares-dummy-variable regression (y on X plus one
    ## intercept per group) - so the Gaussian log-likelihood of that full
    ## model (npar = k regressors + G group intercepts + 1 residual
    ## variance, exactly what panglm_parameter_count() already reports for
    ## this branch) is the standard OLS ML log-likelihood evaluated on
    ## `resid` at n = total observations, not the demeaned df:
    ##   logLik = -n/2 * (log(2*pi) + log(RSS/n) + 1)
    ## (same formula as stats:::logLik.lm()). Recomputed here from
    ## `fitted`/`y` directly rather than assumed, so it is exact even if
    ## `resid` and the LSDV residual ever diverge numerically.
    full_resid <- y - fitted
    rss <- sum(full_resid^2)
    loglik <- if (rss > 0) -0.5 * n * (log(2 * pi) + log(rss / n) + 1) else NA_real_

    return(list(coefficients = coefs, vcov = vcov, bread = bread, fitted.values = fitted,
                individual_effects = alpha_i,
                loglik = loglik, dispersion = sigma2, df.residual = df_resid,
                iterations = res$iterations))
  }
  if (family$family == "poisson") {
    scale <- apply(X, 2, function(col) { s <- stats::sd(col); if (s > 0) s else 1 })
    Xs <- sweep(X, 2, scale, "/")
    res <- within_poisson_fit_cpp(Xs, y, group_start, group_size, maxit, tol)
    coefs <- as.numeric(res$coefficients) / scale
    names(coefs) <- colnames(X)
    vcov <- res$vcov_unscaled / outer(scale, scale)
    dimnames(vcov) <- list(colnames(X), colnames(X))

    # Closed-form group intercept for the conditional Poisson MLE:
    # alpha_i = log(sum(y_i) / sum(exp(x_it'beta))), so mu_it = (Yi/Li) * exp(x_it'beta).
    eta <- as.numeric(X %*% coefs)
    lit <- exp(eta)
    group <- rep(seq_along(group_size), group_size)
    Li <- as.numeric(rowsum(lit, group))
    Yi <- as.numeric(rowsum(y, group))
    fitted <- (Yi / Li)[group] * lit
    alpha_i <- log(Yi / Li)

    return(list(coefficients = coefs, vcov = vcov, bread = vcov, fitted.values = fitted,
                individual_effects = alpha_i,
                loglik = res$loglik, dispersion = 1, df.residual = nrow(X) - ncol(X) - length(group_start),
                iterations = res$iterations))
  }
  if (family$family == "negbin") return(fit_within_negbin_dummy(X, y, group_start, group_size, maxit, tol))
  if (family$family == "binomial") return(fit_within_binomial(X, y, group_start, group_size, maxit, tol))
  if (family$family == "gamma") return(fit_within_gamma(X, y, group_start, group_size, maxit, tol))
  stop("model = 'within' is not yet implemented for family '", family$family, "'", call. = FALSE)
}

#' Unconditional dummy-variable fixed-effects negative binomial
#'
#' Augments the design matrix with one dummy column per panel individual
#' and jointly estimates (covariate slopes, individual intercepts, NB2
#' dispersion) by NB2 maximum likelihood. This is the unconditional
#' dummy-variable specification discussed by Allison and Waterman (2002),
#' not the Hausman-Hall-Griliches conditional negative binomial model. It
#' represents individual heterogeneity through explicit intercepts, but it
#' remains a nonlinear fixed-effects estimator. With short panels, finite-T
#' incidental-parameter bias can therefore be relevant. The augmented
#' design also grows with the number of individuals, so the estimator is
#' intended for small-to-moderate panels.
#'
#' @keywords internal
#' @noRd
fit_within_negbin_dummy <- function(X, y, group_start, group_size, maxit, tol) {
  n0 <- nrow(X); k <- ncol(X); G0 <- length(group_size)
  group <- rep(seq_along(group_size), group_size)
  colnames_X <- colnames(X)

  # Groups with an all-zero outcome have an unbounded dummy-variable MLE
  # (the intercept diverges to -Inf under the log link), the same boundary
  # case fit_within_binomial() screens out for the conditional logit. Left
  # in, the divergent direction can contaminate the shared beta via the
  # joint Newton/IRLS solve, not just that group's own intercept.
  zero_group <- vapply(seq_len(G0), function(g) all(y[group == g] == 0), logical(1))
  n_dropped <- sum(zero_group)
  kept_groups <- which(!zero_group)
  keep_rows <- !zero_group[group]
  if (n_dropped > 0) {
    message(n_dropped, " group(s) with all-zero outcomes dropped -- their fixed effect ",
            "is unbounded under the dummy-variable NB2 MLE and carries no information ",
            "about the shared slope.")
    X <- X[keep_rows, , drop = FALSE]
    y <- y[keep_rows]
    group <- match(group[keep_rows], kept_groups)
  }
  n <- length(y); G <- length(kept_groups)

  dummies <- matrix(0, n, G)
  dummies[cbind(seq_len(n), group)] <- 1
  X_aug <- cbind(X, dummies)

  res <- negbin_irls_fit_cpp(X_aug, y, maxit, tol)
  coefs <- as.numeric(res$coefficients[seq_len(k)])
  alpha_i <- as.numeric(res$coefficients[k + seq_len(G)])
  names(coefs) <- colnames_X

  vcov_full <- res$vcov_unscaled
  vcov <- vcov_full[seq_len(k), seq_len(k), drop = FALSE]
  dimnames(vcov) <- list(colnames_X, colnames_X)

  # Pad back to the original (pre-screening) row count with NA for dropped
  # rows, so fitted.values stays aligned with the full-length y stored on
  # the panglm object (residuals.panglm() does object$y - fitted.values).
  fitted <- rep(NA_real_, n0)
  fitted[keep_rows] <- as.numeric(exp(X_aug %*% res$coefficients))

  list(coefficients = coefs, vcov = vcov, bread = vcov, fitted.values = fitted,
       loglik = res$loglik, theta = res$theta, dispersion = 1,
       individual_effects = stats::setNames(alpha_i, kept_groups),
       n_used_groups = G, n_dropped_groups = n_dropped,
       # Kept for robust/cluster vcov (see robust_vcov_within_negbin() in
       # vcov.R): the full (k+G)-parameter augmented design/bread, and
       # keep_rows to align a full-length cluster/offset vector to it.
       X_aug = X_aug, keep_rows = keep_rows, vcov_full_aug = vcov_full,
       df.residual = n - k - G - 1, iterations = res$iterations)
}

fit_within_binomial <- function(X, y, group_start, group_size, maxit, tol) {
  nr <- conditional_logit_newton(X, y, group_start, group_size, maxit, tol)
  opt <- list(par = nr$beta, value = -nr$loglik, hessian = -nr$hessian,
              counts = c(nr$iterations, NA), convergence = nr$convergence)

  info <- conditional_logit_loglik_grad_cpp(opt$par, X, y, group_start, group_size)
  n_dropped <- length(group_size) - info$n_used_groups
  if (n_dropped > 0) {
    message(n_dropped, " group(s) with no within-group outcome variation dropped ",
            "(all-0 or all-1) -- they carry no information for the conditional likelihood.")
  }

  coefs <- as.numeric(opt$par)
  names(coefs) <- colnames(X)
  vcov <- tryCatch(solve(opt$hessian), error = function(e) matrix(NA_real_, ncol(X), ncol(X)))
  bread <- vcov
  dimnames(vcov) <- dimnames(bread) <- list(colnames(X), colnames(X))

  # df.residual isn't well-defined for conditional logistic regression (the
  # per-group fixed effects are never estimated, only conditioned out), so
  # it's left NA; see n_used_groups/n_dropped_groups instead.
  conditional_fitted <- y - as.numeric(info$score_eta)
  list(coefficients = coefs, vcov = vcov, bread = bread,
       fitted.values = conditional_fitted,
       loglik = -opt$value, dispersion = 1, df.residual = NA_real_,
       n_used_groups = info$n_used_groups, n_dropped_groups = n_dropped,
       iterations = opt$counts[[1]], convergence = opt$convergence)
}

# Newton-Raphson for the conditional (FE) logit with the analytic gradient
# and Hessian of the exact conditional likelihood (the recursion of
# survival::clogit(method = "exact")), with step halving. The likelihood is
# concave in beta, so Newton from zero converges in a handful of steps; the
# fit stops once the largest Newton step is below 1e-10 (relative), which
# after quadratic convergence leaves the coefficients at machine precision.
conditional_logit_newton <- function(X, y, group_start, group_size, maxit, tol,
                                     beta = rep(0, ncol(X))) {
  k <- ncol(X)
  cur <- conditional_logit_hessian_cpp(beta, X, y, group_start, group_size)
  convergence <- 1L
  it <- 0L
  for (it in seq_len(max(maxit, 1L))) {
    H <- -cur$hessian
    step <- tryCatch(solve(H, cur$gradient), error = function(e) {
      tryCatch(qr.solve(H + diag(1e-8 * max(1, max(abs(diag(H)))), k), cur$gradient),
               error = function(e2) cur$gradient)
    })
    h <- 1
    repeat {
      cand <- beta + h * step
      new <- conditional_logit_hessian_cpp(cand, X, y, group_start, group_size)
      if (is.finite(new$loglik) && new$loglik >= cur$loglik - 1e-12 * (abs(cur$loglik) + 1)) break
      h <- h / 2
      if (h < 1e-10) break
    }
    if (h < 1e-10) { convergence <- 0L; break }
    beta <- cand
    cur <- new
    if (max(abs(h * step)) <= 1e-10 * (1 + max(abs(beta)))) { convergence <- 0L; break }
  }
  if (convergence != 0L) {
    warning("conditional logit Newton-Raphson did not converge in ", maxit,
            " iterations", call. = FALSE)
  }
  list(beta = as.numeric(beta), loglik = cur$loglik, gradient = cur$gradient,
       hessian = cur$hessian, iterations = it, convergence = convergence)
}

fit_random <- function(X, y, family, group_start, group_size, R, maxit, tol) {
  if (family$family == "gaussian") return(fit_random_gaussian(X, y, group_start, group_size, maxit, tol))
  if (family$family == "poisson") {
    scale <- apply(X, 2, function(col) { s <- stats::sd(col); if (s > 0) s else 1 })
    Xs <- sweep(X, 2, scale, "/")

    # Better starting values than zeros/1: pooled Poisson MLE for beta (on
    # the scaled design, matching the units random_poisson_fit_cpp works
    # in), and a method-of-moments dispersion from the pooled residual
    # over/under-dispersion. Both are cheap and make the Newton path much
    # less likely to wander into a near-singular Hessian region on sparse
    # or skewed panels.
    pooled <- irls_fit_cpp(Xs, y, 1L, 1L, maxit, tol)
    beta_start <- as.numeric(pooled$coefficients)
    mu_pooled <- as.numeric(pooled$fitted.values)
    resid_var <- mean((y - mu_pooled)^2)
    mu_bar <- mean(mu_pooled)
    d_start <- if (resid_var > mu_bar && mu_bar > 0) mu_bar^2 / (resid_var - mu_bar) else 1.0
    if (!is.finite(d_start) || d_start <= 0) d_start <- 1.0

    res <- random_poisson_fit_cpp(Xs, y, group_start, group_size, maxit, tol, beta_start, d_start)
    if (!is.null(res$damping_used) && res$damping_used > 0) {
      warning("random-effects Poisson fit: the Hessian was ill-conditioned and ",
              "required Levenberg-Marquardt damping (max ridge = ",
              format(res$damping_used, digits = 3), "); standard errors may be ",
              "less reliable than usual -- check for sparse or highly skewed panels.",
              call. = FALSE)
    }
    coefs <- as.numeric(res$coefficients) / scale
    names(coefs) <- colnames(X)
    scale_full <- c(scale, 1) # dispersion parameter is unscaled
    vcov_full <- res$vcov_unscaled / outer(scale_full, scale_full)
    vcov <- vcov_full[seq_len(ncol(X)), seq_len(ncol(X)), drop = FALSE]
    dimnames(vcov) <- list(colnames(X), colnames(X))
    fitted <- as.numeric(exp(X %*% coefs))
    return(list(coefficients = coefs, vcov = vcov, fitted.values = fitted,
                loglik = res$loglik, dispersion_param = res$dispersion_param,
                damping_used = res$damping_used,
                df.residual = nrow(X) - ncol(X) - 1, iterations = res$iterations))
  }
  if (family$family == "negbin") {
    scale <- apply(X, 2, function(col) { s <- stats::sd(col); if (s > 0) s else 1 })
    Xs <- sweep(X, 2, scale, "/")
    res <- tryCatch(random_negbin_fit_cpp(Xs, y, group_start, group_size, maxit, tol),
                    error = function(e) NULL)
    if (is.null(res) || !is.finite(res$loglik) || any(!is.finite(res$vcov_unscaled))) {
      # the compiled Newton iteration can fail on strongly overdispersed
      # panels; maximize the same likelihood with the generic optimizer
      return(fit_random_weighted(X, y, family, group_start, group_size, R, maxit, tol,
                                 rep(1, nrow(X)), compiled_start = FALSE))
    }
    coefs <- as.numeric(res$coefficients) / scale
    names(coefs) <- colnames(X)
    scale_full <- c(scale, 1, 1) # a, b are unscaled
    vcov_full <- res$vcov_unscaled / outer(scale_full, scale_full)
    vcov <- vcov_full[seq_len(ncol(X)), seq_len(ncol(X)), drop = FALSE]
    dimnames(vcov) <- list(colnames(X), colnames(X))
    negbin_random_warning(res$a, vcov_full)
    mean_multiplier <- if (res$a > 1) res$b / (res$a - 1) else NA_real_
    fitted <- mean_multiplier * as.numeric(exp(X %*% coefs))
    return(list(coefficients = coefs, vcov = vcov, fitted.values = fitted,
                loglik = res$loglik, negbin_a = res$a, negbin_b = res$b,
                marginal_mean_multiplier = mean_multiplier,
                df.residual = nrow(X) - ncol(X) - 2, iterations = res$iterations))
  }
  if (family$family == "binomial") return(fit_random_binomial(X, y, family, group_start, group_size, R, maxit, tol))
  if (family$family == "gamma") return(fit_random_gamma(X, y, group_start, group_size, R, maxit, tol))
  stop("model = 'random' is not yet implemented for family '", family$family, "'", call. = FALSE)
}

#' Warn about a random-effects negative binomial fit at the boundary
#'
#' In the beta-negative-binomial model of Hausman, Hall and Griliches
#' (1984) the counts given the individual effect are Poisson when
#' `a -> Inf` with `exp(intercept) / a` fixed: the model then reduces to
#' the random-effects Poisson with a gamma effect, the slopes are those of
#' `family = "poisson"` and the intercept and `a` are not separately
#' identified (their joint Hessian is singular). Warns in that case, and
#' whenever the Hessian is not negative definite.
#'
#' @keywords internal
#' @noRd
negbin_random_warning <- function(a, vcov) {
  v <- diag(vcov)
  bad_vcov <- any(!is.finite(vcov)) || any(v <= 0)
  if (is.finite(a) && a > 1e4) {
    warning("random-effects negative binomial: the estimate of 'a' diverges (a = ",
            format(a, digits = 3), "), so the counts show no overdispersion beyond ",
            "the individual effect. The model reduces to the random-effects Poisson ",
            "(family = \"poisson\"), whose slopes it reproduces; the intercept is not ",
            "identified and its standard error is not reliable", call. = FALSE)
  } else if (bad_vcov) {
    warning("random-effects negative binomial: the Hessian is not negative definite, ",
            "so some standard errors are not available", call. = FALSE)
  }
  invisible(NULL)
}

fit_random_gaussian <- function(X, y, group_start, group_size, maxit, tol) {
  has_intercept <- "(Intercept)" %in% colnames(X)
  Xk <- if (has_intercept) X[, setdiff(colnames(X), "(Intercept)"), drop = FALSE] else X
  k <- ncol(Xk); n <- nrow(X); G <- length(group_start)
  Ti <- group_size

  # The within (FE) and between (BW) regressions below only feed the
  # Swamy-Arora variance-component estimate (sigma_v2, sigma_mu2), not the
  # final reported coefficients. They're exactly rank-deficient at common
  # panel shapes: a time-invariant covariate (e.g. baseline sex alongside a
  # pre/post indicator) demeans to a column of zeros in the within
  # regression, and a balanced/deterministic covariate (e.g. a 0/1 time
  # indicator present in every group) has an identical group mean
  # everywhere - collinear with the intercept - in the between regression.
  # stats::lm.fit() handles rank deficiency the same way lm() does (QR with
  # pivoting, aliased coefficients dropped), giving correct residuals
  # without hitting a near-singular arma::solve() in irls_fit_cpp().
  dm <- within_demean_cpp(Xk, y, group_start, group_size)
  fe <- stats::lm.fit(dm$X, dm$y)
  df_fe <- n - G - fe$rank
  sigma_v2 <- sum(fe$residuals^2) / max(1, df_fe)

  gm <- group_means_cpp(X, y, group_start, group_size)
  if (length(unique(Ti)) == 1L) {
    # balanced panel: between regression on the N individual means, and
    # sigma_mu2 = s2_between - sigma_v2 / T (plm dfcor = 2)
    bw <- stats::lm.fit(gm$Xbar, gm$ybar)
    df_bw <- G - bw$rank
    sigma_1_2 <- sum(bw$residuals^2) / max(1, df_bw)
    sigma_mu2 <- sigma_1_2 - sigma_v2 / Ti[1L]
  } else {
    # unbalanced panel: plm's Swamy-Arora estimator (dfcor = 3), the same
    # one as paniv(model = "random"). The between regression is run at the
    # observation level (each individual weighted by T_i), its quadratic
    # form is q_b = sum_i T_i ebar_i^2, and
    #   E(q_b) = (N - K - 1) sigma_v2 + (n - tr[(Xb'W Xb)^-1 Xb'W^2 Xb]) sigma_mu2
    # with W = diag(T_i) and K the number of slopes.
    bw <- stats::lm.wfit(gm$Xbar, gm$ybar, w = Ti)
    q_b <- sum(Ti * bw$residuals^2)
    K <- ncol(X) - has_intercept
    m_nu <- G - K - 1
    piv <- bw$qr$pivot[seq_len(bw$rank)]
    Xb <- gm$Xbar[, piv, drop = FALSE]
    m_eta <- n - sum(diag(solve(crossprod(Xb * Ti, Xb), crossprod(Xb * Ti^2, Xb))))
    sigma_mu2 <- (q_b - m_nu * sigma_v2) / m_eta
  }
  if (!is.finite(sigma_mu2) || sigma_mu2 < 0) {
    warning("random effects: the Swamy-Arora estimate of the individual-effect variance ",
            "is negative (", format(sigma_mu2, digits = 4), ") and is set to 0; the ",
            "estimator then reduces to pooled least squares", call. = FALSE)
    sigma_mu2 <- 0
  }
  theta <- 1 - sqrt(sigma_v2 / (Ti * sigma_mu2 + sigma_v2))

  qd <- quasi_demean_cpp(X, y, group_start, group_size, theta)
  res <- irls_fit_cpp(qd$X, qd$y, 0L, 0L, maxit, tol)

  coefs <- as.numeric(res$coefficients)
  names(coefs) <- colnames(X)
  df_resid <- n - ncol(X)
  resid_final <- qd$y - qd$X %*% res$coefficients
  sigma2 <- sum(resid_final^2) / max(1, df_resid)
  vcov <- res$vcov_unscaled * sigma2
  dimnames(vcov) <- list(colnames(X), colnames(X))

  ## Closed-form Gaussian log-likelihood of the random-intercept model
  ## y_it = x_it'beta + u_i + e_it, u_i ~ N(0, sigma_mu2), e_it ~ N(0,
  ## sigma_v2), evaluated at the GLS coefficients and the Swamy-Arora
  ## variance-component estimates already computed above (sigma_v2,
  ## sigma_mu2). The within-group covariance is Omega_i = sigma_v2 * I_Ti +
  ## sigma_mu2 * J_Ti (J = all-ones), so det(Omega_i) and the quadratic form
  ## e_i' Omega_i^{-1} e_i both have closed forms via the Sherman-Morrison
  ## identity (standard panel-data result, e.g. Baltagi, *Econometric
  ## Analysis of Panel Data*, ch. 2): with e_i the raw (non-demeaned)
  ## residuals for group i of size Ti,
  ##   log det(Omega_i)   = (Ti - 1) log(sigma_v2) + log(sigma_v2 + Ti * sigma_mu2)
  ##   e_i' Omega_i^{-1} e_i = [sum(e_i^2) - (sigma_mu2 / (sigma_v2 + Ti * sigma_mu2)) * sum(e_i)^2] / sigma_v2
  ## Summed over groups this gives the exact (not REML) log-likelihood at
  ## the fitted beta/variance components; used for AIC/BIC via logLik.panglm().
  resid_raw <- as.numeric(y - X %*% coefs)
  loglik <- if (sigma_v2 > 0) {
    idx <- 1L
    ll <- 0
    for (g in seq_along(group_size)) {
      Ti <- group_size[g]
      ei <- resid_raw[idx:(idx + Ti - 1L)]
      quad <- (sum(ei^2) - (sigma_mu2 / (sigma_v2 + Ti * sigma_mu2)) * sum(ei)^2) / sigma_v2
      logdet <- (Ti - 1) * log(sigma_v2) + log(sigma_v2 + Ti * sigma_mu2)
      ll <- ll - 0.5 * (Ti * log(2 * pi) + logdet + quad)
      idx <- idx + Ti
    }
    ll
  } else {
    NA_real_
  }

  list(coefficients = coefs, vcov = vcov, fitted.values = as.numeric(X %*% res$coefficients),
       loglik = loglik, dispersion = sigma2,
       sigma_v2 = sigma_v2, sigma_mu2 = sigma_mu2, theta = theta,
       df.residual = df_resid, iterations = res$iterations)
}

fit_random_binomial <- function(X, y, family, group_start, group_size, R, maxit, tol) {
  k <- ncol(X)
  start <- irls_fit_cpp(X, y, 2L, family$link_id, maxit, tol)
  theta0 <- c(as.numeric(start$coefficients), log(0.5))
  contrib <- agq_contrib(agq_kind(family), X, y, group_start, group_size, R)
  # BHHH warm-up; dropped when it drifts towards a zero or infinite
  # variance, where the quasi-Newton search handles the boundary as before
  warm <- ml_bhhh(theta0, contrib, rep(1, length(group_size)))
  if (abs(warm[k + 1L]) < 5) theta0 <- warm
  res <- ml_optimize(theta0, contrib, rep(1, length(group_size)), maxit, tol,
                     scaling = ml_design_scaling(X, k + 1L),
                     what = "the random-effects binomial fit")

  coefs <- res$theta[seq_len(k)]
  names(coefs) <- colnames(X)
  sigma <- exp(res$theta[k + 1L])
  vcov <- res$vcov[seq_len(k), seq_len(k), drop = FALSE]
  dimnames(vcov) <- list(colnames(X), colnames(X))

  eta <- as.numeric(X %*% coefs)
  fitted <- random_binomial_marginal_mean(eta, sigma, family, R)
  list(coefficients = coefs, vcov = vcov, fitted.values = fitted,
       loglik = res$loglik, sigma = sigma, dispersion = 1,
       quadrature_nodes = R,
       df.residual = nrow(X) - k - 1, iterations = res$iterations, convergence = res$convergence)
}

random_binomial_marginal_mean <- function(eta, sigma, family, quadrature = 21L) {
  gh <- if (is.list(quadrature)) quadrature else marginal_quadrature(quadrature)
  shifts <- sqrt(2) * sigma * gh$nodes
  as.numeric(linkinv_r(outer(eta, shifts, "+"), family$link_id) %*% gh$weights)
}

weighted_random_ok <- function(family) {
  family$family %in% c("ordered", "gaussian", "poisson", "negbin", "binomial", "gamma", "beta", "tobit")
}

#' Build the lagged and initial outcomes of a dynamic panel model
#'
#' @keywords internal
#' @noRd
dynamic_panel_data <- function(formula, data, index, weights, offset) {
  if (length(index) != 2L) {
    stop("dynamic = TRUE needs index = c(<individual>, <time>)", call. = FALSE)
  }
  lhs <- if (length(formula) == 3L) formula[[2L]] else NULL
  if (!is.name(lhs)) {
    stop("dynamic = TRUE needs the response to be a single column of data", call. = FALSE)
  }
  yname <- as.character(lhs)
  if (!yname %in% names(data)) stop("response '", yname, "' not found in data", call. = FALSE)
  time <- data[[index[2]]]
  if (!is.numeric(time)) {
    stop("dynamic = TRUE needs a numeric time index (consecutive waves differ by 1)",
         call. = FALSE)
  }
  id <- data[[index[1]]]
  if (panel_pairs_duplicated(id, time)) {
    stop("dynamic = TRUE needs one row per individual and time period", call. = FALSE)
  }
  y <- data[[yname]]
  lag_name <- paste0("lag_", yname)
  initial_name <- paste0("initial_", yname)
  o <- order(as.character(id), time)
  ys <- y[o]; ids <- as.character(id)[o]; ts <- time[o]
  n <- length(o)
  previous <- c(NA, seq_len(n - 1L))
  ok <- !is.na(previous) & c(FALSE, ids[-1] == ids[-n]) & c(FALSE, ts[-1] - ts[-n] == 1)
  first <- !duplicated(ids)
  first_row <- match(ids, ids[first])
  if (is.character(ys)) ys <- factor(ys)
  if (is.ordered(ys)) ys <- factor(ys, levels = levels(ys), ordered = FALSE)
  lag <- ys[previous]
  lag[!ok] <- NA
  initial <- ys[first][first_row]
  # undo the sort
  back <- order(o)
  data[[lag_name]] <- lag[back]
  data[[initial_name]] <- initial[back]
  keep <- ok[back] & !first[back]
  if (!any(keep)) stop("no row has an observed previous wave", call. = FALSE)
  term_labels <- attr(stats::terms(formula), "term.labels")
  new_formula <- stats::reformulate(c(term_labels, lag_name, initial_name), response = yname,
                                    intercept = attr(stats::terms(formula), "intercept") == 1L)
  environment(new_formula) <- environment(formula)
  list(formula = new_formula, data = data[keep, , drop = FALSE], full = data, keep = keep,
       weights = if (is.null(weights)) NULL else weights[keep],
       offset = if (is.null(offset)) NULL else offset[keep],
       info = list(response = yname, lag = lag_name, initial = initial_name,
                   dropped = sum(!keep)))
}
