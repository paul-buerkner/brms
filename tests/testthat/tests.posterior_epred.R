context("Tests for posterior_epred helper functions")

# to reduce testing time on CRAN
skip_on_cran()

test_that("posterior_epred helper functions run without errors", {
  # actually run posterior_epred.brmsfit that call the helper functions
  fit <- brms:::rename_pars(brms:::brmsfit_example1)
  add_dummy_draws <- brms:::add_dummy_draws
  fit <- add_dummy_draws(fit, "shape", dist = "exp")
  fit <- add_dummy_draws(fit, "alpha", dist = "norm")
  fit <- add_dummy_draws(fit, "hu", dist = "beta", shape1 = 1, shape2 = 1)
  fit <- add_dummy_draws(fit, "phi", dist = "beta", shape1 = 1, shape2 = 1)
  fit <- add_dummy_draws(fit, "zi", dist = "beta", shape1 = 1, shape2 = 1)
  fit <- add_dummy_draws(fit, "quantile", dist = "beta", shape1 = 2, shape2 = 1)
  fit <- add_dummy_draws(fit, "xi", dist = "unif", min = -1, max = 0.5)
  fit <- add_dummy_draws(fit, "ndt", dist = "exp")
  fit$formula$formula <- update(fit$formula$formula, .~. - arma(visit, patient))
  prep <- brms:::prepare_predictions(fit)
  prep$dpars$mu <- brms:::get_dpar(prep, "mu")
  prep$dpars$sigma <- brms:::get_dpar(prep, "sigma")
  prep$dpars$nu <- brms:::get_dpar(prep, "nu")
  ndraws <- ndraws(fit)
  nobs <- nobs(fit)

  # test preparation of truncated models
  prep$data$lb <- 0
  prep$data$ub <- 200
  mu <- brms:::posterior_epred_trunc(prep)
  expect_equal(dim(mu), c(ndraws, nobs))

  # pseudo log-normal model
  fit$family <- fit$formula$family <- lognormal()
  expect_equal(dim(posterior_epred(fit, summary = FALSE)),
               c(ndraws, nobs))

  # pseudo shifted log-normal model
  fit$family <- fit$formula$family <- shifted_lognormal()
  expect_equal(dim(posterior_epred(fit, summary = FALSE)),
               c(ndraws, nobs))

  # pseudo skew-normal model
  fit$family <- fit$formula$family <- skew_normal()
  expect_equal(dim(posterior_epred(fit, summary = FALSE)),
               c(ndraws, nobs))

  # pseudo asym_laplace model
  fit$family <- fit$formula$family <- asym_laplace()
  expect_equal(dim(posterior_epred(fit, summary = FALSE)),
               c(ndraws, nobs))

  # pseudo zero_inflated_asym_laplace model
  fit$family <- fit$formula$family <- brmsfamily("zero_inflated_asym_laplace")
  expect_equal(dim(posterior_epred(fit, summary = FALSE)),
               c(ndraws, nobs))

  # pseudo gen_extreme_value model
  fit$family <- fit$formula$family <- gen_extreme_value()
  expect_equal(dim(posterior_epred(fit, summary = FALSE)),
               c(ndraws, nobs))

  # pseudo weibull model
  fit$formula$pforms <- NULL
  fit$family <- fit$formula$family <- weibull()
  expect_equal(dim(SW(posterior_epred(fit, summary = FALSE))), c(ndraws, nobs))

  # pseudo binomial model
  old_formula <- fit$formula$formula
  fit$formula$formula <- update(fit$formula$formula, . | trials(100) ~ .)
  fit$autocor <- brms:::cor_empty()
  fit$family <- fit$formula$family <- binomial()
  expect_equal(dim(SW(posterior_epred(fit, summary = FALSE))), c(ndraws, nobs))

  # pseudo beta-binomial model
  fit$family <- fit$formula$family <- beta_binomial()
  expect_equal(dim(SW(posterior_epred(fit, summary = FALSE))), c(ndraws, nobs))

  # pseudo zero inflated binomial model
  fit$family <- fit$formula$family <- zero_inflated_binomial()
  expect_equal(dim(SW(posterior_epred(fit, summary = FALSE))), c(ndraws, nobs))

  # pseudo zero inflated beta binomial model
  fit$family <- fit$formula$family <- zero_inflated_beta_binomial()
  expect_equal(dim(SW(posterior_epred(fit, summary = FALSE))), c(ndraws, nobs))

  # pseudo hurdle poisson model
  fit$formula$formula <- old_formula
  fit$family <- fit$formula$family <- hurdle_poisson()
  fit$formula <- bf(count ~ Trt*Age + mo(Exp) + offset(Age) + (1+Trt|visit),
                    family = family(fit))
  expect_equal(dim(posterior_epred(fit, summary = FALSE)), c(ndraws, nobs))

  # pseudo zero-inflated poisson model
  fit$family <- fit$formula$family <- zero_inflated_poisson()
  expect_equal(dim(posterior_epred(fit, summary = FALSE)), c(ndraws, nobs))

  # pseudo custom model
  posterior_epred_test <- function(prep) {
    prep$dpars$mu
  }
  fit$family <- fit$formula$family <- custom_family(
    "test", dpars = "mu", links = c("logit"),
    type = "int", vars = "trials[n]"
  )
  expect_equal(dim(posterior_epred(fit, summary = FALSE)), c(ndraws, nobs))

  # truncated continuous models
  prep$dpars$shape <- c(as.matrix(fit, variable = "shape"))
  mu <- brms:::posterior_epred_trunc_gaussian(prep, lb = 0, ub = 10)
  expect_equal(dim(mu), c(ndraws, nobs))

  mu <- brms:::posterior_epred_trunc_student(prep, lb = -Inf, ub = 15)
  expect_equal(dim(mu), c(ndraws, nobs))

  mu <- brms:::posterior_epred_trunc_lognormal(prep, lb = 2, ub = 15)
  expect_equal(dim(mu), c(ndraws, nobs))

  prep$dpars$mu <- exp(prep$dpars$mu)
  mu <- brms:::posterior_epred_trunc_gamma(prep, lb = 1, ub = 7)
  expect_equal(dim(mu), c(ndraws, nobs))

  mu <- brms:::posterior_epred_trunc_exponential(prep, lb = 0, ub = Inf)
  expect_equal(dim(mu), c(ndraws, nobs))

  mu <- SW(brms:::posterior_epred_trunc_weibull(prep, lb = -Inf, ub = Inf))
  expect_equal(dim(mu), c(ndraws, nobs))

  # truncated discrete models
  data <- list(Y = sample(100, 10), trials = 1:10, N = 10)
  lb <- matrix(0, nrow = ndraws, ncol = nobs)
  ub <- matrix(100, nrow = ndraws, ncol = nobs)
  mu <- brms:::posterior_epred_trunc_poisson(prep, lb = lb, ub = ub)
  expect_equal(dim(mu), c(ndraws, nobs))

  mu <- brms:::posterior_epred_trunc_negbinomial(prep, lb = lb, ub = ub)
  expect_equal(dim(mu), c(ndraws, nobs))

  mu <- brms:::posterior_epred_trunc_negbinomial2(prep, lb = lb, ub = ub)
  expect_equal(dim(mu), c(ndraws, nobs))

  mu <- brms:::posterior_epred_trunc_geometric(prep, lb = lb, ub = ub)
  expect_equal(dim(mu), c(ndraws, nobs))

  prep$data$trials <- 120
  lb <- matrix(-Inf, nrow = ndraws, ncol = nobs)
  prep$dpars$mu <- brms:::inv_link(prep$dpars$mu, "logit")
  mu <- brms:::posterior_epred_trunc_binomial(prep, lb = lb, ub = ub)
  expect_equal(dim(mu), c(ndraws, nobs))
})

test_that("posterior_epred_lagsar runs without errors", {
  prep <- list(
    dpars = list(mu = matrix(rnorm(30), nrow = 3)),
    ac = list(
      lagsar = matrix(c(0.3, 0.5, 0.7)),
      Msar = matrix(1:100, 10, 10)
    ),
    ndraws = 3,
    nobs = 10,
    family = gaussian()
  )
  mu_new <- brms:::posterior_epred_lagsar(prep)
  expect_equal(dim(mu_new), dim(prep$dpars$mu))
  expect_true(!identical(mu_new, prep$dpars$mu))
})

test_that("posterior_epred for advanced count data distributions runs without errors", {
  ns <- 15
  nobs <- 5
  ncat <- 3
  prep <- structure(list(ndraws = ns, nobs = nobs), class = "brmsprep")
  prep$dpars <- list(
    mu = array(rbeta(ns*nobs, 2, 2), dim = c(ns, nobs)),
    shape = array(rexp(ns*nobs, 3), dim = c(ns, nobs))
  )
  prep$family <- brmsfamily("discrete_weibull")
  pred <- suppressWarnings(brms:::posterior_epred_discrete_weibull(prep))
  expect_equal(dim(pred), c(ns, nobs))

  prep$family <- brmsfamily("com_poisson")
  pred <- suppressWarnings(brms:::posterior_epred_com_poisson(prep))
  expect_equal(dim(pred), c(ns, nobs))
})

test_that("posterior_epred for multinomial, dirichlet_multinomial and dirichlet models runs without errors", {
  ns <- 15
  nobs <- 8
  ncat <- 3
  prep <- structure(list(ndraws = ns, nobs = nobs), class = "brmsprep")
  prep$dpars <- list(
    mu1 = array(rnorm(ns*nobs), dim = c(ns, nobs)),
    mu2 = array(rnorm(ns*nobs), dim = c(ns, nobs))
  )
  prep$data <- list(ncat = ncat, trials = sample(1:20, nobs))
  prep$refcat <- 1

  prep$family <- multinomial()
  pred <- brms:::posterior_epred_multinomial(prep = prep)
  expect_equal(dim(pred), c(ns, nobs, ncat))

  prep$family <- dirichlet_multinomial()
  pred <- brms:::posterior_epred_dirichlet_multinomial(prep = prep)
  expect_equal(dim(pred), c(ns, nobs, ncat))

  prep$family <- dirichlet()
  pred <- brms:::posterior_epred_dirichlet(prep = prep)
  expect_equal(dim(pred), c(ns, nobs, ncat))

  prep$family <- brmsfamily("dirichlet2")
  prep$dpars$mu1 <- array(rexp(ns*nobs, 1), dim = c(ns, nobs))
  prep$dpars$mu2 <- array(rexp(ns*nobs, 1), dim = c(ns, nobs))
  prep$dpars$mu3 <- array(rexp(ns*nobs, 1), dim = c(ns, nobs))
  pred <- brms:::posterior_epred_dirichlet2(prep = prep)
  expect_equal(dim(pred), c(ns, nobs, ncat))
})

test_that("posterior_epred_xbeta runs without errors", {
  ns <- 50
  nobs <- 8
  prep <- structure(list(ndraws = ns, nobs = nobs), class = "brmsprep")
  prep$dpars <- list(
    mu = matrix(rbeta(ns * nobs, 1.2, 2.3), ncol = nobs),
    phi = rexp(ns, 0.01),
    kappa = rexp(ns, 2)
  )
  prep$data <- list(Y = rbeta(nobs, 2, 3))
  mu_new <- brms:::posterior_epred_xbeta(prep)
  expect_equal(dim(mu_new), dim(prep$dpars$mu))
  expect_true(!identical(mu_new, prep$dpars$mu))
})

test_that("posterior_epred_ordbeta runs without errors", {
  ns <- 50
  nobs <- 8
  prep <- structure(list(ndraws = ns, nobs = nobs), class = "brmsprep")
  # mu should be on response scale (0, 1) for ordbeta
  # kappa is positive (distance from xi to coi)
  prep$dpars <- list(
    mu = matrix(plogis(rnorm(ns * nobs)), ncol = nobs),
    phi = matrix(rexp(ns * nobs, 0.1), ncol = nobs),
    xi = matrix(rnorm(ns * nobs, -1, 0.5), ncol = nobs),
    kappa = matrix(rexp(ns * nobs, 0.5), ncol = nobs)
  )
  prep$family <- list(link = "logit")
  prep$data <- list(Y = c(0, 0.3, 0.5, 0.7, 1, 0.2, 0.8, 0.4))
  mu_new <- brms:::posterior_epred_ordbeta(prep)
  expect_equal(dim(mu_new), dim(prep$dpars$mu))
  expect_true(all(mu_new >= 0 & mu_new <= 1))
})

test_that("posterior_epred can be reproduced by using d<family>()", {
  fit4 <- rename_pars(brms:::brmsfit_example4)
  epred4 <- posterior_epred(fit4)

  eta4 <- posterior_linpred(fit4)
  bprep4 <- prepare_predictions(fit4)
  thres4 <- bprep4$thres$thres
  disc4 <- bprep4$dpars$disc$fe$b %*% t(bprep4$dpars$disc$fe$X)
  disc4 <- exp(disc4)
  epred4_ch <- aperm(sapply(seq_len(dim(eta4)[2]), function(i) {
    dsratio(seq_len(ncol(thres4) + 1), eta4[, i, ], thres4, disc4[, i])
  }, simplify = "array"), perm = c(1, 3, 2))

  expect_equivalent(epred4, epred4_ch)
})

test_that("truncated discrete posterior_epred keeps the lower bound", {
  # the mean is taken over lb:ub and normalized by F(ub) - F(lb - 1), as in
  # the generated Stan code and in log_lik; see #1923
  epred_prep <- function(mu, family, ...) {
    prep <- structure(list(ndraws = 2L, nobs = 1L), class = "brmsprep")
    prep$dpars <- c(list(mu = matrix(mu, nrow = 2, ncol = 1)), list(...))
    prep$family <- family
    prep
  }
  bnd <- function(x) matrix(x, nrow = 2, ncol = 1)
  lambda <- 3

  got <- suppressMessages(brms:::posterior_epred_trunc_poisson(
    epred_prep(lambda, poisson()), lb = bnd(2), ub = bnd(6)
  ))
  expect_equal(
    got[1],
    sum((2:6) * dpois(2:6, lambda)) /
      (ppois(6, lambda) - ppois(1, lambda))
  )

  # a lower bound at the edge of the support sends lb - 1 outside it
  got <- suppressMessages(brms:::posterior_epred_trunc_poisson(
    epred_prep(lambda, poisson()), lb = bnd(0), ub = bnd(6)
  ))
  expect_equal(
    got[1],
    sum((0:6) * dpois(0:6, lambda)) / ppois(6, lambda)
  )

  # a non-integer bound rounds to the support it admits, as in log_lik.
  # min_lb is a grid origin shared by all observations, so one fractional
  # bound would otherwise zero every column
  got <- suppressMessages(brms:::posterior_epred_trunc_poisson(
    epred_prep(lambda, poisson()), lb = bnd(2.5), ub = bnd(6)
  ))
  expect_equal(
    got[1],
    sum((3:6) * dpois(3:6, lambda)) /
      (ppois(6, lambda) - ppois(2, lambda))
  )

  # negbinomial covers the other cdf shape in the affected set
  got <- suppressMessages(brms:::posterior_epred_trunc_negbinomial(
    epred_prep(lambda, negbinomial(), shape = matrix(2, nrow = 2, ncol = 1)),
    lb = bnd(2), ub = bnd(6)
  ))
  expect_equal(
    got[1],
    sum((2:6) * dnbinom(2:6, size = 2, mu = lambda)) /
      (pnbinom(6, size = 2, mu = lambda) - pnbinom(1, size = 2, mu = lambda))
  )
})

test_that("truncated gaussian and student posterior_epred include 'se'", {
  # truncation at the mean 0: the means are sqrt(2 / pi) * SD for the normal
  # and E|T| * scale for the Student-t distribution
  nu <- 5
  prep <- structure(
    list(dpars = list(mu = matrix(0, 2, 3), sigma = c(0.1, 0.2),
                      nu = rep(nu, 2)),
         data = list(), ndraws = 2, nobs = 3),
    class = "brmsprep"
  )
  t_mean <- 2 * sqrt(nu) * gamma((nu + 1) / 2) /
    ((nu - 1) * sqrt(pi) * gamma(nu / 2))
  for (se in list(NULL, c(1, 2, 3))) {
    prep$data$se <- se
    se2 <- if (is.null(se)) rep(0, 3) else se^2
    sd <- sqrt(outer(prep$dpars$sigma^2, se2, "+"))
    expect_equal(brms:::posterior_epred_trunc_gaussian(prep, lb = 0, ub = Inf),
                 sqrt(2 / pi) * sd)
    expect_equal(brms:::posterior_epred_trunc_student(prep, lb = 0, ub = Inf),
                 t_mean * sd)
  }
})

test_that("truncated gaussian posterior_epred is finite in the tails", {
  # lower bounds 50 and 100 SDs above the mean
  prep <- structure(
    list(dpars = list(mu = matrix(0, 2, 3), sigma = c(0.02, 0.01)),
         data = list(), ndraws = 2, nobs = 3),
    class = "brmsprep"
  )
  lb <- matrix(1, 2, 3)
  ub <- matrix(Inf, 2, 3)
  mu <- brms:::posterior_epred_trunc_gaussian(prep, lb = lb, ub = ub)
  expect_true(all(is.finite(mu)))
  expect_equal(mu, prep$dpars$sigma *
                 brms:::trunc_mean_std_normal(lb / prep$dpars$sigma, ub))
})

test_that("posterior_epred for cox models integrates the survival function", {
  skip_if_not_installed("splines2")
  skip_if_not_installed("statmod")
  set.seed(1234)
  ns <- 3
  basis <- brms:::bhaz_basis_matrix(
    rexp(50) + 0.2, args = list(df = 5, intercept = TRUE)
  )
  upper_knot <- attr(basis, "Boundary.knots")[2]
  sbhaz <- lapply(1:2, function(g) {
    x <- matrix(runif(ns * 5), ns, 5)
    x / rowSums(x)
  })
  mu <- matrix(exp(rnorm(ns * 2)), ns, 2)
  # the survival function of this draw falls fast
  mu[1, 1] <- 1e3
  prep <- structure(list(ndraws = ns, nobs = 2), class = "brmsprep")
  prep$dpars <- list(mu = mu)
  # the first observation is in the second group of the baseline hazard
  prep$bhaz <- list(basis = basis, sbhaz = sbhaz, Jgrbhaz = c(2, 1))
  for (tail in c("constant", "loglinear")) {
    prep$bhaz$tail <- tail
    for (horizon in c(upper_knot / 2, 2 * upper_knot, Inf)) {
      prep$bhaz$horizon <- horizon
      if (horizon > upper_knot) {
        expect_message(
          epred <- brms:::posterior_epred_cox(prep),
          paste0("extrapolation of the baseline hazard (tail = '", tail, "')"),
          fixed = TRUE
        )
      } else {
        expect_silent(epred <- brms:::posterior_epred_cox(prep))
      }
      for (i in 1:2) {
        sbhaz_i <- sbhaz[[prep$bhaz$Jgrbhaz[i]]]
        for (s in seq_len(ns)) {
          surv <- function(t) {
            exp(-mu[s, i] * cbhaz_cox_ref(t, sbhaz_i[s, ], basis, tail))
          }
          rmst <- integrate(
            surv, 0, min(horizon, upper_knot), rel.tol = 1e-10
          )$value
          if (horizon > upper_knot) {
            # after the last knot, integrate over log time
            surv_log <- function(u) {
              out <- surv(exp(u)) * exp(u)
              out[!is.finite(out)] <- 0
              out
            }
            rmst <- rmst + integrate(
              surv_log, log(upper_knot), log(horizon), rel.tol = 1e-10
            )$value
          }
          expect_equal(epred[s, i], rmst, tolerance = 1e-8)
        }
      }
    }
  }
  # before the first knot, the survival function is one
  prep$bhaz$horizon <- attr(basis, "Boundary.knots")[1] / 2
  expect_equal(
    brms:::posterior_epred_cox(prep), matrix(prep$bhaz$horizon, ns, 2)
  )
  # new data can lack a group of the baseline hazard
  prep$bhaz$horizon <- upper_knot
  epred <- brms:::posterior_epred_cox(prep)
  prep$bhaz$Jgrbhaz <- c(1, 1)
  prep$dpars$mu <- mu[, c(2, 2)]
  expect_equal(brms:::posterior_epred_cox(prep), epred[, c(2, 2)])
  # fewer nodes are less accurate
  prep$bhaz$nnodes <- 2L
  epred2 <- brms:::posterior_epred_cox(prep)
  expect_false(isTRUE(all.equal(epred2, epred[, c(2, 2)], tolerance = 1e-8)))
})

# integral of the survival function of a truncated cox model from 'lb' to
# 'to', conditional on the bounds, by numerical integration over log time
int_surv_trunc_cox_ref <- function(lb, ub, to, mu, sb, basis, tail) {
  H_lb <- cbhaz_cox_ref(lb, sb, basis, tail)
  surv_rel <- function(t) exp(-mu * (cbhaz_cox_ref(t, sb, basis, tail) - H_lb))
  surv_rel_ub <- if (is.finite(ub)) surv_rel(ub) else 0
  integrand <- function(u) {
    out <- (surv_rel(exp(u)) - surv_rel_ub) / (1 - surv_rel_ub) * exp(u)
    out[!is.finite(out)] <- 0
    out
  }
  integrate(integrand, log(lb), log(to), rel.tol = 1e-10)$value
}

test_that("posterior_epred for truncated cox models conditions on the bounds", {
  skip_if_not_installed("splines2")
  skip_if_not_installed("statmod")
  set.seed(1234)
  ns <- 3
  basis <- brms:::bhaz_basis_matrix(
    rexp(50) + 0.2, args = list(df = 5, intercept = TRUE)
  )
  lower_knot <- attr(basis, "Boundary.knots")[1]
  upper_knot <- attr(basis, "Boundary.knots")[2]
  sbhaz <- matrix(runif(ns * 5), ns, 5)
  sbhaz <- sbhaz / rowSums(sbhaz)
  # the first draw has a high risk, so the survival at 'lb' can underflow
  mu <- c(1e3, exp(rnorm(ns - 1)))
  # truncation bounds inside, before and after the boundary knots
  lbs <- c(
    upper_knot / 4, lower_knot / 2, 1.2 * upper_knot, upper_knot / 10,
    lower_knot / 2, 1.2 * upper_knot
  )
  ubs <- c(Inf, Inf, Inf, 1.5 * upper_knot, upper_knot / 2, 2 * upper_knot)
  # the bounds of observations 4 and 5 again, without the high risk, so that
  # these observations use 32 nodes close to the limit of 100
  lbs <- c(lbs, lbs[4:5])
  ubs <- c(ubs, ubs[4:5])
  nobs <- length(lbs)
  mu <- matrix(mu, ns, nobs)
  mu[1, 7:8] <- 90
  prep <- structure(list(ndraws = ns, nobs = nobs), class = "brmsprep")
  prep$family <- brmsfamily("cox")
  prep$dpars <- list(mu = mu)
  prep$data <- list(lb = lbs, ub = ubs)
  for (tail in c("constant", "loglinear")) {
    cbhaz_at <- function(t) {
      if (!is.finite(t)) {
        return(rep(Inf, ns))
      }
      sapply(seq_len(ns), function(s) cbhaz_cox_ref(t, sbhaz[s, ], basis, tail))
    }
    prep$bhaz <- list(
      basis = basis, sbhaz = list(sbhaz / 2, sbhaz), Jgrbhaz = rep(2, nobs),
      tail = tail, cbhaz_lb = sapply(lbs, cbhaz_at),
      cbhaz_ub = sapply(ubs, cbhaz_at)
    )
    for (horizon in c(upper_knot / 2, 1.5 * upper_knot, Inf)) {
      prep$bhaz$horizon <- horizon
      if (horizon > upper_knot) {
        expect_message(
          epred <- brms:::posterior_epred_trunc(prep),
          "extrapolation of the baseline hazard"
        )
      } else {
        expect_silent(epred <- brms:::posterior_epred_trunc(prep))
      }
      for (i in seq_len(nobs)) {
        if (horizon <= lbs[i]) {
          # all event times are after the horizon
          expect_equal(epred[, i], rep(horizon, ns))
          next
        }
        for (s in seq_len(ns)) {
          int_surv <- int_surv_trunc_cox_ref(
            lbs[i], ubs[i], min(horizon, ubs[i]), mu[s, i], sbhaz[s, ], basis,
            tail
          )
          expect_equal(epred[s, i] - lbs[i], int_surv, tolerance = 1e-8)
        }
      }
    }
  }
  prep_obs <- function(i, horizon) {
    prep$nobs <- 1
    prep$dpars$mu <- mu[, i, drop = FALSE]
    prep$data <- list(lb = lbs[i], ub = ubs[i])
    prep$bhaz$cbhaz_lb <- prep$bhaz$cbhaz_lb[, i, drop = FALSE]
    prep$bhaz$cbhaz_ub <- prep$bhaz$cbhaz_ub[, i, drop = FALSE]
    prep$bhaz$horizon <- horizon
    prep
  }
  # no message if 'ub' is before the last knot or 'lb' is after the horizon
  expect_silent(brms:::posterior_epred_trunc(prep_obs(5, horizon = Inf)))
  expect_silent(
    brms:::posterior_epred_trunc(prep_obs(3, horizon = 1.1 * upper_knot))
  )
  # models with only a lower bound have no 'cbhaz_ub'
  prep1 <- prep_obs(1, horizon = upper_knot)
  epred1 <- brms:::posterior_epred_trunc(prep1)
  prep1$bhaz$cbhaz_ub <- NULL
  expect_equal(brms:::posterior_epred_trunc(prep1), epred1)
  # fewer nodes are less accurate
  prep1$bhaz$nnodes <- 2L
  epred2 <- brms:::posterior_epred_trunc(prep1)
  expect_false(isTRUE(all.equal(epred2, epred1, tolerance = 1e-8)))
})
