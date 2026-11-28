rate_data <- function() {
  set.seed(21)
  d <- data.frame(id = rep(1:80, each = 3), t = rep(1:3, 80))
  d$x <- rnorm(240); d$g <- factor(sample(c("a", "b", "c"), 240, TRUE))
  d$py <- runif(240, 0.2, 3)
  d$n <- rpois(240, d$py * exp(-0.5 + 0.4 * d$x + 0.3 * (d$g == "b")))
  d$lpy <- log(d$py)
  d
}
ctl <- stats::glm.control(epsilon = 1e-14, maxit = 100)

test_that("pooled Poisson rate model with an offset matches glm()", {
  d <- rate_data()
  ref <- glm(n ~ x + g, poisson, d, offset = log(py), control = ctl)
  fits <- list(panglm(n ~ x + g, d, index = c("id", "t"), family = "poisson", offset = "lpy"),
               panglm(n ~ x + g, d, index = c("id", "t"), family = "poisson", offset = d$lpy),
               panglm(n ~ x + g + offset(log(py)), d, index = c("id", "t"), family = "poisson"))
  for (f in fits) {
    expect_equal(coef(f), coef(ref), tolerance = 1e-8)
    expect_equal(vcov(f), vcov(ref), tolerance = 1e-8)
    expect_equal(as.numeric(logLik(f)), as.numeric(logLik(ref)), tolerance = 1e-10)
    expect_equal(unname(fitted(f)), unname(fitted(ref)), tolerance = 1e-8)
    expect_equal(unname(predict(f)), unname(predict(ref)), tolerance = 1e-8)
  }
  nd <- d[c(5, 50, 100), ]
  for (f in fits[-2]) {
    expect_equal(unname(predict(f, newdata = nd, type = "response")),
                 unname(predict(ref, nd, type = "response")), tolerance = 1e-8)
  }
  expect_error(predict(fits[[2]], newdata = nd), "numeric vector")
  skip_if_missing("sandwich")
  h <- panglm(n ~ x + g, d, index = c("id", "t"), family = "poisson", offset = "lpy",
              vcov = "HC1")
  expect_equal(vcov(h), sandwich::vcovHC(ref, type = "HC1"), tolerance = 1e-8)
  cl <- panglm(n ~ x + g, d, index = c("id", "t"), family = "poisson", offset = "lpy",
               vcov = "cluster")
  expect_equal(unname(vcov(cl)), unname(sandwich::vcovCL(ref, cluster = d$id, type = "HC1")),
               tolerance = 1e-8)
})

test_that("offsets match glm() for the gaussian, binomial and gamma families", {
  d <- rate_data(); d$o <- d$x / 3
  d$yb <- rbinom(240, 1, plogis(0.2 + d$x)); d$yg <- rgamma(240, 2, 2 / exp(1 + 0.2 * d$x))
  d$yn <- 2 + d$x + rnorm(240)
  cases <- list(list("gaussian", gaussian(), "yn"), list("binomial", binomial(), "yb"),
                list("probit", binomial("probit"), "yb"), list("gamma", Gamma("log"), "yg"))
  for (cs in cases) {
    f <- reformulate(c("x", "g"), cs[[3]])
    a <- panglm(f, d, index = c("id", "t"), family = cs[[1]], offset = "o")
    b <- glm(f, cs[[2]], d, offset = o, control = ctl)
    expect_equal(coef(a), coef(b), tolerance = 1e-7, info = cs[[1]])
    expect_equal(vcov(a), vcov(b), tolerance = 1e-6, info = cs[[1]])
    expect_equal(as.numeric(logLik(a)), as.numeric(logLik(b)), tolerance = 1e-8, info = cs[[1]])
  }
})

test_that("negative binomial with an offset matches MASS::glm.nb()", {
  skip_if_missing("MASS")
  d <- rate_data()
  d$n <- MASS::rnegbin(240, d$py * exp(-0.5 + 0.4 * d$x), theta = 1.5)
  ref <- MASS::glm.nb(n ~ x + g + offset(lpy), d, control = glm.control(1e-14, 100))
  a <- panglm(n ~ x + g, d, index = c("id", "t"), family = "negbin", offset = "lpy")
  # glm.nb estimates theta to about 1e-4 (theta.ml's default tolerance)
  expect_equal(coef(a), coef(ref), tolerance = 1e-5)
  expect_equal(a$theta, ref$theta, tolerance = 1e-4)
  expect_gte(as.numeric(logLik(a)), as.numeric(logLik(ref)) - 1e-8)
  expect_equal(as.numeric(logLik(a)), as.numeric(logLik(ref)), tolerance = 1e-8)
})

test_that("partial effects of an offset model hold the offset", {
  d <- rate_data()
  f <- panglm(n ~ x + g, d, index = c("id", "t"), family = "poisson", offset = "lpy")
  ref <- glm(n ~ x + g, poisson, d, offset = lpy, control = ctl)
  ape <- partialeffects(f)
  expect_equal(ape$estimate[ape$term == "x"], coef(ref)[["x"]] * mean(fitted(ref)),
               tolerance = 1e-6)
})

test_that("a zero offset leaves the compiled fit unchanged", {
  d <- rate_data(); d$z <- 0
  a <- panglm(n ~ x, d, index = c("id", "t"), family = "poisson", offset = "z")
  b <- panglm(n ~ x, d, index = c("id", "t"), family = "poisson")
  expect_identical(coef(a), coef(b)); expect_null(a$offset)
})

test_that("random slopes with an offset match glmmTMB and the gaussian shifted response", {
  skip_if_missing("glmmTMB")
  set.seed(7)
  d <- data.frame(id = rep(1:40, each = 6), t = rep(0:5, 40))
  b <- MASS::mvrnorm(40, c(0, 0), matrix(c(0.3, 0.02, 0.02, 0.01), 2))
  d$lp <- log(runif(240, 50, 500)) + rep(rnorm(40, 0, 0.3), each = 6)
  eta <- -3 + 0.05 * d$t + b[d$id, 1] + b[d$id, 2] * d$t + d$lp
  d$n <- MASS::rnegbin(240, exp(eta), theta = 20)
  d$y <- eta + rnorm(240, 0, 0.2)
  for (cs in list(list("negbin", glmmTMB::nbinom2(), "n"), list("poisson", poisson(), "n"))) {
    f <- reformulate("t", cs[[3]])
    a <- panglm(f, d, index = c("id", "t"), model = "random", family = cs[[1]], random = ~t,
                offset = "lp", R = 15)
    g <- glmmTMB::glmmTMB(update(f, . ~ . + (1 + t | id)), d, family = cs[[2]], offset = lp)
    expect_equal(coef(a), glmmTMB::fixef(g)$cond, tolerance = 1e-4, info = cs[[1]])
    expect_equal(unname(sqrt(diag(vcov(a)))), unname(sqrt(diag(vcov(g)$cond))), tolerance = 1e-2,
                 info = cs[[1]])
    o <- panglm(update(f, . ~ . + offset(lp)), d, index = c("id", "t"), model = "random",
                family = cs[[1]], random = ~t, R = 15)
    expect_equal(coef(o), coef(a), tolerance = 1e-8)
    nd <- d[c(3, 100), ]
    expect_equal(unname(predict(a, newdata = nd, type = "link")),
                 as.numeric(cbind(1, nd$t) %*% coef(a)) + nd$lp, tolerance = 1e-10)
  }
  a <- panglm(y ~ t, d, index = c("id", "t"), model = "random", random = ~t, offset = "lp")
  s <- panglm(I(y - lp) ~ t, d, index = c("id", "t"), model = "random", random = ~t)
  expect_equal(coef(a), coef(s), tolerance = 1e-10)
  expect_equal(unname(fitted(a)), unname(fitted(s)) + d$lp, tolerance = 1e-8)
  expect_error(panglm(n ~ t, d, index = c("id", "t"), model = "random", family = "poisson",
                      offset = "lp"), "random slopes")
})

poisson_panel <- function(s) {
  set.seed(s)
  d <- expand.grid(t = -6:0, id = 1:50); d <- d[runif(nrow(d)) > 0.25, ]
  a <- rnorm(50); b <- rnorm(50, 0, 0.015); d$pop <- exp(rnorm(50, 13, 0.8))[d$id]
  d$y <- rpois(nrow(d), exp(-8.5 + a[d$id] + (0.06 + b[d$id]) * d$t) * d$pop)
  d$lp <- log(d$pop)
  d
}

test_that("NB2 observation terms stay finite at extreme linear predictors", {
  obs <- panglm:::slopes_obs_terms(list(family = "negbin"), rep(5, 5))
  o <- obs(c(-800, -50, 0, 50, 800), 2L, 25)
  for (v in o) expect_false(any(is.nan(v)))
  y <- c(0, 3, 40); eta <- log(c(2, 5, 30)); al <- 1.3; th <- exp(al); mu <- exp(eta)
  o <- panglm:::slopes_obs_terms(list(family = "negbin"), y)(eta, 2L, al)
  expect_equal(o$ll, dnbinom(y, size = th, mu = mu, log = TRUE), tolerance = 1e-12)
  expect_equal(o$d1, th * (y - mu) / (th + mu), tolerance = 1e-12)
  expect_equal(o$w, th * mu * (th + y) / (th + mu)^2, tolerance = 1e-12)
})

test_that("NB2 random slopes on near-Poisson counts do not stall on the large-theta plateau", {
  skip_if_missing("glmmTMB")
  d <- poisson_panel(1)
  f <- suppressWarnings(panglm(y ~ t, d, index = c("id", "t"), model = "random", family = "negbin",
                               random = ~t, offset = "lp"))
  # theta runs to the plateau here too; the glmmTMB NB2 fit is fragile there (NA logLik on some
  # builds), so the Poisson GLMM is the reference
  g <- glmmTMB::glmmTMB(y ~ t + (1 + t | id), d, family = poisson, offset = lp)
  expect_lt(abs(f$loglik - as.numeric(logLik(g))), 0.01)
  expect_equal(unname(coef(f)), unname(glmmTMB::fixef(g)$cond), tolerance = 1e-3)
  # pure Poisson data: theta runs to the boundary, so the fit is the Poisson GLMM (the glmmTMB NB2
  # fit can stop short of it on this plateau, so the Poisson fit is the reference)
  d <- poisson_panel(2)
  f <- suppressWarnings(panglm(y ~ t, d, index = c("id", "t"), model = "random", family = "negbin",
                               random = ~t, offset = "lp", R = 1))
  g <- glmmTMB::glmmTMB(y ~ t + (1 + t | id), d, family = poisson, offset = lp)
  expect_lt(abs(f$loglik - as.numeric(logLik(g))), 0.01)
  expect_equal(unname(coef(f)), unname(glmmTMB::fixef(g)$cond), tolerance = 1e-3)
  expect_gt(f$negbin_theta, 1e5)
})
