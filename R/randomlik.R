#' Individual-level log-likelihoods of the random-effects models
#'
#' One contribution per individual, written in R with the parameterization
#' of the compiled estimators: `theta = (beta, log d)` for Poisson-gamma,
#' `(beta, log a, log b)` for the beta-negative-binomial, `(beta, log sigma)`
#' for the binomial, `(beta, log sigma, log shape)` for the gamma and
#' `(beta, log sigma_e, log sigma_u)` for the Gaussian model. They drive
#' weighted random-effects fits (sum over individuals of `w_i * ll_i`) and
#' cluster-robust covariances (individual scores by central differences).
#'
#' @keywords internal
#' @noRd
random_contrib <- function(family, X, y, group, R = 21L) {
  k <- ncol(X)
  Ti <- tabulate(group)
  switch(family$family,
    poisson = {
      base <- y * 0 - lgamma(y + 1)
      Yi <- as.numeric(rowsum(y, group))
      function(theta, score) {
        eta <- as.numeric(X %*% theta[seq_len(k)])
        d <- exp(theta[k + 1L])
        Li <- as.numeric(rowsum(exp(eta), group))
        lnA <- as.numeric(rowsum(y * eta + base, group))
        # exact near the Poisson limit (large d), where the direct lgamma difference cancels
        list(ll = lnA + nb_lgdiff(Yi, d) - d * log1p(Li / d) - Yi * log(Li + d))
      }
    },
    negbin = {
      Yi <- as.numeric(rowsum(y, group))
      lfy <- lgamma(y + 1)
      function(theta, score) {
        l <- exp(as.numeric(X %*% theta[seq_len(k)]))
        a <- exp(theta[k + 1L]); b <- exp(theta[k + 2L])
        Li <- as.numeric(rowsum(l, group))
        lnA <- as.numeric(rowsum(lgamma(l + y) - lgamma(l) - lfy, group))
        # lbeta stays accurate when a and b are large (near the Poisson limit)
        list(ll = lnA + lbeta(a + Li, b + Yi) - lbeta(a, b))
      }
    },
    binomial = {
      size <- tabulate(group)
      agq_contrib(agq_kind(family), X, y, c(0L, cumsum(size)[-length(size)]), size, R)
    },
    gamma = random_gamma_contrib(X, y, group, R),
    gaussian = {
      function(theta, score) {
        e <- y - as.numeric(X %*% theta[seq_len(k)])
        s2e <- exp(2 * theta[k + 1L]); s2u <- exp(2 * theta[k + 2L])
        se <- as.numeric(rowsum(e, group)); see <- as.numeric(rowsum(e^2, group))
        quad <- (see - s2u / (s2e + Ti * s2u) * se^2) / s2e
        logdet <- (Ti - 1) * log(s2e) + log(s2e + Ti * s2u)
        list(ll = -0.5 * (Ti * log(2 * pi) + logdet + quad))
      }
    },
    stop("no individual likelihood for family '", family$family, "'", call. = FALSE)
  )
}

#' Adaptive Gauss-Hermite contributions of a random-intercept model
#'
#' Binomial (logit, probit) and ordered (logit, probit) random-intercept
#' likelihoods by adaptive Gauss-Hermite quadrature with `R` nodes centred
#' at each individual's mode and scaled by the observed curvature there
#' (`R = 1` is the Laplace approximation), computed in C++
#' (`random_agq_cpp()`), with the exact gradient of the approximation.
#' `theta = (beta, cutpoint parameters, log sigma)`; with `m > 0`
#' cutpoint parameters they are the first cutpoint and the log increments
#' (`ordered_cuts()`), and `y` holds the category codes `1, ..., m + 1`.
#'
#' @keywords internal
#' @noRd
agq_contrib <- function(kind, X, y, group_start, group_size, R, m = 0L) {
  k <- ncol(X)
  gh <- gauss_hermite_quadrature(R)
  X <- unname(as.matrix(X)); storage.mode(X) <- "double"
  y <- as.numeric(y)
  group_start <- as.integer(group_start); group_size <- as.integer(group_size)
  G <- length(group_size)
  modes <- agq_mode_cache(G)
  function(theta, score) {
    # sigma below 1e-11 or above 7e10: no fit lives there, and the mode
    # search at such values (the first quasi-Newton steps can go there)
    # costs hundreds of likelihood evaluations
    ls <- theta[k + m + 1L]
    if (!is.finite(ls) || abs(ls) > 25) {
      return(list(ll = rep(-Inf, G), score = matrix(0, G, length(theta))))
    }
    cp <- theta[k + seq_len(m)]
    cuts <- if (m) ordered_cuts(cp) else numeric(0)
    if (m > 1L && any(diff(cuts) <= 0)) stop("cutpoints are not increasing", call. = FALSE)
    res <- random_agq_cpp(theta[seq_len(k)], cuts, exp(ls), X, y,
                          group_start, group_size, gh$nodes, gh$weights, kind,
                          start_mode = modes$get())
    modes$set(res)
    out <- list(ll = res$ll)
    if (score) {
      sc <- res$score
      if (m) sc[, k + seq_len(m)] <- sc[, k + seq_len(m), drop = FALSE] %*% ordered_cut_jacobian(cp)
      out$score <- sc
    }
    out
  }
}

#' Modes of the previous adaptive quadrature call, the next call's start
#'
#' Kept only when every contribution is finite, so that a call at extreme
#' parameter values does not leave far-away starting points.
#'
#' @keywords internal
#' @noRd
agq_mode_cache <- function(G) {
  env <- new.env(parent = emptyenv())
  env$mode <- numeric(0)
  list(get = function() env$mode,
       set = function(res) {
         if (all(is.finite(res$ll)) && length(res$mode) == G) env$mode <- res$mode
       })
}

agq_kind <- function(family, ordered = FALSE) {
  link <- if (is.list(family)) family$link else family
  base <- if (ordered) 2L else 0L
  base + switch(link, logit = 0L, probit = 1L,
                stop("adaptive quadrature needs a logit or probit link", call. = FALSE))
}

#' Quadrature rule for population-averaged (marginal) means
#'
#' The marginal mean integrates a smooth function of the random intercept
#' against its normal density, which non-adaptive Gauss-Hermite handles
#' well with enough nodes; at least 21 are used whatever the number of
#' adaptive nodes of the fit (with `R = 1` the fit is a Laplace fit, but
#' the marginal mean still has to average over the intercept).
#'
#' @keywords internal
#' @noRd
marginal_quadrature <- function(R) gauss_hermite_quadrature(max(as.integer(R), 21L))

log_row_sum_exp <- function(L) {
  top <- apply(L, 1, max)
  top + log(rowSums(exp(L - top)))
}

#' Gamma random-intercept contributions by adaptive Gauss-Hermite quadrature
#'
#' @keywords internal
#' @noRd
random_gamma_contrib <- function(X, y, group, R) {
  k <- ncol(X); G <- max(group)
  gh <- gauss_hermite_quadrature(R)
  log_w <- log(gh$weights * sqrt(pi)) + gh$nodes^2
  Ti <- tabulate(group)
  slogy <- as.numeric(rowsum(log(y), group))
  function(theta, score) {
    beta <- theta[seq_len(k)]
    sigma <- exp(theta[k + 1L])
    nu <- exp(theta[k + 2L])
    eta <- as.numeric(X %*% beta)
    seta <- as.numeric(rowsum(eta, group))
    sy <- as.numeric(rowsum(y * exp(-eta), group))
    h <- function(u) {
      Ti * (nu * log(nu) - lgamma(nu)) + (nu - 1) * slogy -
        nu * (seta + Ti * u) - nu * sy * exp(-u) +
        stats::dnorm(u, 0, sigma, log = TRUE)
    }
    u <- rep(0, G)
    for (step in seq_len(100L)) {
      g1 <- -nu * Ti + nu * sy * exp(-u) - u / sigma^2
      g2 <- -nu * sy * exp(-u) - 1 / sigma^2
      delta <- pmax(-5, pmin(5, g1 / g2))
      if (anyNA(delta)) return(list(ll = rep(-Inf, G)))
      u <- u - delta
      if (max(abs(delta)) < 1e-10) break
    }
    tau <- 1 / sqrt(nu * sy * exp(-u) + 1 / sigma^2)
    terms <- vapply(seq_along(gh$nodes), function(q) {
      log_w[q] + h(u + sqrt(2) * tau * gh$nodes[q])
    }, numeric(G))
    if (!is.matrix(terms)) terms <- matrix(terms, nrow = G)
    list(ll = log(sqrt(2) * tau) + log_row_sum_exp(terms))
  }
}

#' Natural-scale parameter vector of a fitted random-effects model
#'
#' @keywords internal
#' @noRd
random_theta <- function(fit, family) {
  b <- unname(fit$coefficients)
  switch(family$family,
    poisson = c(b, log(fit$dispersion_param)),
    negbin = c(b, log(fit$negbin_a), log(fit$negbin_b)),
    binomial = c(b, log(fit$sigma)),
    gamma = c(b, log(fit$sigma), log(fit$shape)),
    gaussian = c(b, 0.5 * log(fit$sigma_v2), 0.5 * log(max(fit$sigma_mu2, 1e-8)))
  )
}

#' Generic starting values: pooled GLM slopes and moderate variance components
#'
#' @keywords internal
#' @noRd
random_default_theta <- function(X, y, family, maxit, tol) {
  fam_id <- switch(family$family, poisson = 1L, negbin = 1L, binomial = 2L, gamma = 3L, 0L)
  link_id <- if (fam_id == 0L) 0L else if (fam_id == 2L) family$link_id else 1L
  b <- as.numeric(irls_fit_cpp(X, y, fam_id, link_id, maxit, tol)$coefficients)
  switch(family$family,
    poisson = c(b, 0),
    negbin = c(b, log(2), 0),
    binomial = c(b, log(0.5)),
    gamma = c(b, log(0.5), 0),
    gaussian = c(b, rep(0.5 * log(stats::var(y) / 2), 2))
  )
}

#' Weighted random-effects fit: maximize sum_i w_i ll_i
#'
#' Starts from the unweighted estimate. The Gaussian model is estimated by
#' maximum likelihood here (the unweighted fit uses Swamy-Arora FGLS).
#'
#' @keywords internal
#' @noRd
fit_random_weighted <- function(X, y, family, group_start, group_size, R, maxit, tol, weights,
                                compiled_start = TRUE) {
  w <- individual_weights(weights, group_size)
  # individuals with zero weight carry no information: estimate without them
  keep_ind <- w > 0
  keep_obs <- rep(keep_ind, group_size)
  Xk <- X[keep_obs, , drop = FALSE]; yk <- y[keep_obs]
  size_k <- group_size[keep_ind]
  start_k <- c(0L, cumsum(size_k)[-length(size_k)])
  group <- rep(seq_along(size_k), size_k)
  start <- if (compiled_start) {
    # only a starting value: its warnings are repeated, if they still
    # apply, by the weighted fit
    tryCatch(random_theta(suppressWarnings(fit_random(Xk, yk, family, start_k, size_k, R,
                                                      maxit, tol)), family),
             error = function(e) NULL)
  }
  if (is.null(start) || any(!is.finite(start))) start <- random_default_theta(Xk, yk, family, maxit, tol)
  contrib <- random_contrib(family, Xk, yk, group, R)
  res <- ml_optimize(start, contrib, w[keep_ind], maxit, tol,
                     warn = family$family != "negbin",
                     what = paste0("the random-effects ", family$family, " fit"))
  score <- matrix(0, length(w), length(res$theta))
  score[keep_ind, ] <- res$score
  res$score <- score
  k <- ncol(X)
  coefs <- res$theta[seq_len(k)]
  names(coefs) <- colnames(X)
  vcov <- res$vcov[seq_len(k), seq_len(k), drop = FALSE]
  dimnames(vcov) <- list(colnames(X), colnames(X))
  eta <- as.numeric(X %*% coefs)
  extra <- res$theta[-seq_len(k)]
  out <- list(coefficients = coefs, vcov = vcov, loglik = res$loglik, theta = res$theta,
              theta_vcov = res$vcov, theta_score = res$score, unit_weights = w,
              df.residual = sum(w > 0) - length(res$theta), iterations = res$iterations,
              convergence = res$convergence, quadrature_nodes = R)
  switch(family$family,
    poisson = {
      out$dispersion_param <- exp(extra[1])
      out$fitted.values <- exp(eta)
    },
    negbin = {
      a <- exp(extra[1]); b <- exp(extra[2])
      negbin_random_warning(a, res$vcov)
      out$negbin_a <- a; out$negbin_b <- b
      out$marginal_mean_multiplier <- if (a > 1) b / (a - 1) else NA_real_
      out$fitted.values <- out$marginal_mean_multiplier * exp(eta)
    },
    binomial = {
      out$sigma <- exp(extra[1]); out$dispersion <- 1
      out$fitted.values <- random_binomial_marginal_mean(eta, out$sigma, family, R)
    },
    gamma = {
      out$sigma <- exp(extra[1]); out$shape <- exp(extra[2]); out$dispersion <- 1 / out$shape
      out$fitted.values <- exp(eta + out$sigma^2 / 2)
    },
    gaussian = {
      out$sigma_v2 <- exp(2 * extra[1]); out$sigma_mu2 <- exp(2 * extra[2])
      out$dispersion <- out$sigma_v2
      out$fitted.values <- eta
    }
  )
  out
}

#' Cluster-robust covariance for a random-effects panglm fit
#'
#' Likelihood fits: sandwich of the individual scores of the integrated
#' likelihood (clusters must contain whole individuals), with the small-sample
#' factor G / (G - 1). The unweighted Gaussian (Swamy-Arora) fit uses the
#' cluster sandwich of the quasi-demeaned regression, as in Stata's
#' `xtreg, re vce(cluster)`.
#'
#' @keywords internal
#' @noRd
robust_vcov_random <- function(object, cluster) {
  if (!is.null(object$varcomp)) return(robust_vcov_slopes(object, cluster))
  cl_obs <- panglm_cluster_vector(object, cluster)
  cl <- individual_clusters(cl_obs, object$group_size)
  k <- length(object$coefficients)
  weighted <- !is.null(object$unit_weights)
  if (object$family$family == "gaussian" && !weighted) {
    qd <- quasi_demean_cpp(object$X, object$y, object$group_start, object$group_size,
                           object$theta)
    bread <- solve(crossprod(qd$X))
    resid <- as.numeric(qd$y - qd$X %*% object$coefficients)
    group <- rep(seq_along(object$group_size), object$group_size)
    score <- rowsum(resid * qd$X, group)
    v <- ml_sandwich(bread, score, rep(1, nrow(score)), cl, clusters_only = TRUE)
    dimnames(v) <- dimnames(object$vcov)
    return(v)
  }
  group <- rep(seq_along(object$group_size), object$group_size)
  if (weighted) {
    w <- object$unit_weights
    score <- object$theta_score
    bread <- object$theta_vcov
  } else {
    w <- rep(1, length(object$group_size))
    contrib <- random_contrib(object$family, object$X, object$y, group,
                              object$quadrature_nodes %||% 21L)
    theta <- random_theta(object, object$family)
    score <- ml_scores(contrib, theta)
    bread <- solve(-ml_hessian(contrib, theta, w))
  }
  v <- ml_sandwich(bread, score, w, cl, clusters_only = TRUE)
  v <- v[seq_len(k), seq_len(k), drop = FALSE]
  dimnames(v) <- dimnames(object$vcov)
  v
}

#' Gaussian random intercept by maximum likelihood or REML
#'
#' With `lambda = sigma_mu2 / sigma_v2`, `beta` is the GLS estimate of the
#' quasi-demeaned regression and `sigma_v2` its residual sum of squares over
#' `n` (ML) or `n - p` (REML), so the (restricted) log-likelihood is
#' profiled to a function of `lambda` alone, maximized on the scale of
#' `sqrt(lambda)` (the relative standard deviation of `lme4::lmer()`),
#' boundary 0 included. The covariance is `sigma_v2 (X' V^-1 X)^-1`, as in
#' `vcov()` of an `lmer()` fit.
#'
#' @keywords internal
#' @noRd
fit_random_gaussian_lik <- function(X, y, group_start, group_size, reml) {
  n <- nrow(X); p <- ncol(X); Ti <- group_size; m <- n - reml * p
  prof <- function(s) {
    th <- 1 - 1 / sqrt(1 + Ti * s^2)
    qd <- quasi_demean_cpp(X, y, group_start, group_size, th)
    R <- chol(crossprod(qd$X))
    b <- backsolve(R, forwardsolve(t(R), crossprod(qd$X, qd$y)))
    rss <- sum((qd$y - qd$X %*% b)^2)
    list(ll = -0.5 * (sum(log1p(Ti * s^2)) + m * (1 + log(2 * pi * rss / m)) +
                        reml * 2 * sum(log(diag(R)))),
         b = as.numeric(b), R = R, rss = rss, th = th)
  }
  opt <- stats::optimize(function(l) prof(exp(l))$ll, c(-15, 8), maximum = TRUE, tol = 1e-12)
  s <- if (prof(0)$ll > opt$objective) 0 else exp(opt$maximum)
  f <- prof(s)
  sigma_v2 <- f$rss / m
  vcov <- sigma_v2 * chol2inv(f$R)
  names(f$b) <- colnames(X)
  dimnames(vcov) <- list(colnames(X), colnames(X))
  list(coefficients = f$b, vcov = vcov, fitted.values = as.numeric(X %*% f$b), loglik = f$ll,
       dispersion = sigma_v2, sigma_v2 = sigma_v2, sigma_mu2 = s^2 * sigma_v2, theta = f$th,
       df.residual = n - p, iterations = NA_integer_)
}
