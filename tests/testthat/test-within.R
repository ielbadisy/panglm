test_that("within gaussian matches plm()", {
  skip_if_missing("plm")
  data(Grunfeld, package = "plm")
  f <- panglm(inv ~ value + capital, data = Grunfeld, index = c("firm", "year"), model = "within", family = "gaussian")
  p <- plm::plm(inv ~ value + capital, data = Grunfeld, index = c("firm", "year"), model = "within")
  expect_equal(unname(coef(f)), unname(coef(p)), tolerance = 1e-6)
})

test_that("within poisson matches pglm() conditional MLE", {
  # pglm()'s match.call()/parent.frame() NSE chain is fragile inside
  # testthat::local() frames (reproducibly fails there even though the
  # same call works from a plain script), so the reference coefficients
  # below were captured from a direct (non-testthat) comparison run
  # rather than calling pglm() live here.
  skip_if_missing("plm")
  Grunfeld <- .panglm_test_data$Grunfeld_poisson
  f <- panglm(count ~ value + capital, data = Grunfeld, index = c("firm", "year"), model = "within", family = "poisson")
  pglm_ref <- c(value = -2.805996e-05, capital = 2.672633e-04)
  expect_equal(unname(coef(f)), unname(pglm_ref), tolerance = 1e-4)
})

test_that("two-way FE poisson (outer-IRLS/inner-weighted-FWL) matches fixest::feglm exactly", {
  skip_if_missing("plm")
  skip_if_missing("fixest")
  data(Grunfeld, package = "plm")
  set.seed(1)
  Grunfeld$count <- rpois(nrow(Grunfeld), lambda = exp(0.5 + 0.0001 * Grunfeld$value))

  f <- panglm(count ~ value + capital, data = Grunfeld, index = c("firm", "year"),
              model = "within", family = "poisson", effect = "twoways")
  fx <- fixest::feglm(count ~ value + capital | firm + year, data = Grunfeld, family = poisson())

  expect_equal(unname(coef(f)), unname(coef(fx)), tolerance = 1e-6)
  expect_equal(f$loglik, as.numeric(stats::logLik(fx)), tolerance = 1e-6)
  # panglm's classical SE is the raw (uncorrected) Fisher-information
  # convention, matching glm()/the rest of the package; fixest's default
  # applies an additional (n-1)/(n-K) small-sample correction on top, so
  # compare against fixest's uncorrected variant specifically.
  se_fixest_raw <- sqrt(diag(stats::vcov(fx, type = "iid", ssc = fixest::ssc(adj = FALSE))))
  expect_equal(unname(sqrt(diag(vcov(f)))), unname(se_fixest_raw), tolerance = 1e-4)
})

test_that("two-way FE negbin matches fixest::fenegbin exactly", {
  skip_if_missing("MASS")
  skip_if_missing("fixest")
  set.seed(3)
  N <- 40; Tt <- 8
  d <- data.frame(id = rep(1:N, each = Tt), time = rep(1:Tt, N))
  d$x1 <- rnorm(N * Tt)
  a_i <- rep(rnorm(N, sd = 0.6), each = Tt)
  g_t <- rep(rnorm(Tt, sd = 0.3), N)
  d$y <- MASS::rnegbin(N * Tt, mu = exp(0.4 + 0.5 * d$x1 + a_i + g_t), theta = 4)

  f <- panglm(y ~ x1, data = d, index = c("id", "time"), model = "within",
              family = "negbin", effect = "twoways")
  fx <- fixest::fenegbin(y ~ x1 | id + time, data = d)

  expect_equal(unname(coef(f)), unname(coef(fx)), tolerance = 1e-4)
  expect_equal(unname(f$theta), unname(fx$theta), tolerance = 1e-3)
})

test_that("two-way NB2 on Poisson counts: exact loglik at the theta bound, fepois optimum", {
  skip_if_missing("fixest")
  set.seed(3)
  N <- 300; Tt <- 8
  d <- data.frame(id = rep(1:N, each = Tt), time = rep(1:Tt, N))
  d$x1 <- rnorm(N * Tt)
  d$y <- rpois(N * Tt, exp(1 + 0.5 * d$x1 + rep(rnorm(N, sd = 0.6), each = Tt) +
                             rep(rnorm(Tt, sd = 0.3), N)))
  f <- suppressWarnings(panglm(y ~ x1, data = d, index = c("id", "time"), model = "within",
                               family = "negbin", effect = "twoways"))
  fx <- fixest::fepois(y ~ x1 | id + time, data = d)
  th <- f$theta; mu <- fitted(f); y <- d$y
  ex <- sum(vapply(y, function(v) sum(log(th + seq_len(v) - 1)), 0) - lgamma(y + 1) -
              th * log1p(mu / th) + y * log(mu / (th + mu)))
  # before 1.7.10 lgamma cancellation added 5e-6 here
  expect_lt(abs(f$loglik - ex), 1e-8)
  expect_lt(f$loglik - as.numeric(logLik(fx)), 1e-6)
  expect_gt(f$loglik - as.numeric(logLik(fx)), -0.05)
  expect_equal(unname(coef(f)), unname(coef(fx)), tolerance = 1e-5)
})

test_that("within binomial (conditional logit) matches survival::clogit exactly", {
  skip_if_missing("survival")
  skip_if_missing("pglm")
  suppressMessages(library(survival))
  data(UnionWage, package = "pglm")
  UnionWage$union01 <- as.numeric(UnionWage$union) - 1

  f <- suppressMessages(panglm(union ~ wage + exper + rural, data = UnionWage,
                                index = c("id", "year"), model = "within", family = "binomial"))
  cl <- clogit(union01 ~ wage + exper + rural + strata(id), data = UnionWage, method = "exact")

  expect_equal(unname(coef(f)), unname(coef(cl)), tolerance = 1e-8)
  expect_equal(unname(sqrt(diag(vcov(f)))), unname(sqrt(diag(vcov(cl)))), tolerance = 1e-8)
  expect_equal(f$loglik, unname(cl$loglik[2]), tolerance = 1e-6)
  expect_equal(f$n_used_groups + f$n_dropped_groups, length(unique(UnionWage$id)))
})

test_that("conditional logit analytic Hessian matches numerical derivatives", {
  set.seed(11)
  n <- 60; tt <- 7
  X <- cbind(rnorm(n * tt), rnorm(n * tt))
  y <- rbinom(n * tt, 1, 0.6)
  gs <- as.integer(seq(0, by = tt, length.out = n)); gz <- rep(tt, n)
  b <- c(0.3, -0.2)
  h <- conditional_logit_hessian_cpp(b, X, y, gs, gz)
  g <- conditional_logit_loglik_grad_cpp(b, X, y, gs, gz)
  expect_equal(h$loglik, g$loglik, tolerance = 1e-12)
  expect_equal(h$gradient, as.numeric(g$gradient), tolerance = 1e-10)
  # central differences of the analytic gradient
  nh <- sapply(seq_along(b), function(j) {
    e <- replace(numeric(length(b)), j, 1e-5)
    (as.numeric(conditional_logit_loglik_grad_cpp(b + e, X, y, gs, gz)$gradient) -
       as.numeric(conditional_logit_loglik_grad_cpp(b - e, X, y, gs, gz)$gradient)) / 2e-5
  })
  expect_equal(h$hessian, nh, tolerance = 1e-7)
})

test_that("within binomial drops all-0/all-1 groups and messages about it", {
  skip_if_missing("pglm")
  data(UnionWage, package = "pglm")
  expect_message(
    panglm(union ~ wage + exper + rural, data = UnionWage, index = c("id", "year"),
           model = "within", family = "binomial"),
    "no within-group outcome variation"
  )
})

test_that("fixed-effects probit is rejected instead of fitting a logit", {
  data(copd)
  expect_error(panglm(hospitalized ~ crp, data = copd, index = c("id", "visit"),
                      model = "within", family = "probit"), "conditional logit")
})

test_that("two-way demeaning warns when it stops at the iteration limit", {
  set.seed(1)
  d <- expand.grid(t = 1:6, id = 1:40)
  d <- d[!(d$id %% 3 == 0 & d$t > 4) & !(d$id %% 5 == 0 & d$t == 1), ]
  x <- matrix(rnorm(nrow(d)), ncol = 1)
  y <- rnorm(nrow(d))
  gz <- as.integer(table(d$id))
  gs <- as.integer(cumsum(c(0L, gz))[seq_along(gz)])
  expect_warning(panglm:::demean_twoway(x, y, gs, gz, d$t, maxit = 1),
                 "did not converge")
  dm <- expect_silent(panglm:::demean_twoway(x, y, gs, gz, d$t))
  expect_gt(dm$iterations, 1)
  # the converged values have zero individual and time means
  expect_lt(max(abs(tapply(dm$y, d$id, mean))), 1e-8)
  expect_lt(max(abs(tapply(dm$y, d$t, mean))), 1e-8)
})
