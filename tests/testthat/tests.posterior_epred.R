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

test_that("truncated discrete posterior_epred works with one draw", {
  # one draw, one observation and one support value (lb = ub) are the cases
  # in which an S x N result can lose a dimension
  epred_prep <- function(mu, family, ...) {
    prep <- structure(list(ndraws = nrow(mu), nobs = ncol(mu)),
                      class = "brmsprep")
    prep$dpars <- c(list(mu = mu), list(...))
    prep$family <- family
    prep
  }
  # a bound has one value or one value per observation
  bnd <- function(x, mu) matrix(x, nrow(mu), ncol(mu), byrow = TRUE)
  epred_pois <- function(mu, lb, ub) {
    brms:::posterior_epred_trunc_poisson(
      epred_prep(mu, poisson()), lb = bnd(lb, mu), ub = bnd(ub, mu)
    )
  }
  # truncated mean by direct summation, with an infinite 'ub' cut at 1e5
  trunc_mean <- function(lb, ub, dens) {
    x <- lb:min(ub, 1e5)
    sum(x * dens(x)) / sum(dens(x))
  }
  mu <- matrix(c(2, 4, 3, 5), nrow = 2)
  for (ub in c(6, 2)) {
    for (nobs in 1:2) {
      mu_n <- mu[, seq_len(nobs), drop = FALSE]
      two <- epred_pois(mu_n, lb = 2, ub = ub)
      one <- epred_pois(mu_n[1, , drop = FALSE], lb = 2, ub = ub)
      expect_equal(dim(one), c(1, nobs))
      expect_equal(one[1, ], two[1, ])
    }
  }
  # with lb = ub = 2 the truncated mean is 2
  expect_equal(c(epred_pois(mu[1, 1, drop = FALSE], lb = 2, ub = 2)), 2)

  # an infinite upper bound with a small mean
  for (lambda in c(0.5, 1)) {
    expect_equal(
      c(epred_pois(matrix(lambda), lb = 2, ub = Inf)),
      trunc_mean(2, Inf, function(x) dpois(x, lambda))
    )
  }
  # the result of a draw does not depend on the other draws
  mu_big <- matrix(c(1, 1000), nrow = 2)
  expect_equal(
    epred_pois(mu_big[1, , drop = FALSE], lb = 2, ub = Inf)[1, ],
    epred_pois(mu_big, lb = 2, ub = Inf)[1, ]
  )
  # bounds that differ between observations
  expect_equal(
    c(epred_pois(matrix(c(2, 3), nrow = 1), lb = c(1, 2), ub = c(5, Inf))),
    c(trunc_mean(1, 5, function(x) dpois(x, 2)),
      trunc_mean(2, Inf, function(x) dpois(x, 3)))
  )

  # a constant shape is a vector of draws, not a matrix
  epred_nb <- function(mu, shape, ub) {
    brms:::posterior_epred_trunc_negbinomial(
      epred_prep(mu, negbinomial(), shape = shape),
      lb = bnd(2, mu), ub = bnd(ub, mu)
    )
  }
  two <- epred_nb(mu[, 1, drop = FALSE], shape = c(2, 3), ub = 6)
  one <- epred_nb(mu[1, 1, drop = FALSE], shape = 2, ub = 6)
  expect_equal(dim(one), c(1, 1))
  expect_equal(one[1, ], two[1, ])
  expect_equal(
    c(one), trunc_mean(2, 6, function(x) dnbinom(x, size = 2, mu = 2))
  )
  # a heavy tail with an infinite upper bound
  expect_equal(
    c(epred_nb(matrix(10), shape = 0.5, ub = Inf)),
    trunc_mean(2, Inf, function(x) dnbinom(x, size = 0.5, mu = 10))
  )
})

test_that("truncated discrete posterior_epred matches direct summation", {
  epred <- function(family, mu, lb, ub, ..., trials = NULL) {
    prep <- structure(list(ndraws = nrow(mu), nobs = ncol(mu)),
                      class = "brmsprep")
    prep$dpars <- c(list(mu = mu), list(...))
    prep$family <- family
    prep$data <- list(trials = trials)
    fun <- paste0("posterior_epred_trunc_", family$family)
    fun <- get(fun, asNamespace("brms"))
    fun(prep, lb = matrix(lb, nrow(mu), ncol(mu)),
        ub = matrix(ub, nrow(mu), ncol(mu)))
  }
  # truncated mean over lb:ub on the log scale, with an infinite 'ub' cut at
  # lb + 1e5
  trunc_mean <- function(lb, ub, log_dens) {
    lse <- function(v) max(v) + log(sum(exp(v - max(v))))
    x <- lb:min(ub, lb + 1e5)
    ld <- log_dens(x)
    exp(lse(log(x[x > 0]) + ld[x > 0]) - lse(ld))
  }
  # one draw and one observation, with bounds far in the upper tail
  m <- matrix
  expect_equal(
    c(epred(poisson(), m(0.5), lb = 50, ub = Inf)),
    trunc_mean(50, Inf, function(x) dpois(x, 0.5, log = TRUE)),
    tolerance = 1e-10
  )
  expect_equal(c(epred(poisson(), m(0.5), lb = 200, ub = 200)), 200,
               tolerance = 1e-10)
  expect_equal(
    c(epred(poisson(), m(100), lb = 300, ub = 320)),
    trunc_mean(300, 320, function(x) dpois(x, 100, log = TRUE)),
    tolerance = 1e-10
  )
  for (shape in c(0.5, 2)) {
    expect_equal(
      c(epred(negbinomial(), m(10), lb = 200, ub = Inf, shape = shape)),
      trunc_mean(200, Inf, function(x) {
        dnbinom(x, size = shape, mu = 10, log = TRUE)
      }),
      tolerance = 1e-10
    )
  }
  # sigma is 1 / shape
  expect_equal(
    c(epred(negbinomial2(), m(3), lb = 100, ub = Inf, sigma = 0.4)),
    trunc_mean(100, Inf, function(x) {
      dnbinom(x, size = 2.5, mu = 3, log = TRUE)
    }),
    tolerance = 1e-10
  )
  expect_equal(
    c(epred(geometric(), m(2), lb = 150, ub = Inf)),
    trunc_mean(150, Inf, function(x) dnbinom(x, size = 1, mu = 2, log = TRUE)),
    tolerance = 1e-10
  )
  expect_equal(c(epred(geometric(), m(2), lb = 3, ub = 3)), 3)
  expect_equal(
    c(epred(binomial(), m(0.1), lb = 80, ub = Inf, trials = 100)),
    trunc_mean(80, 100, function(x) dbinom(x, 100, 0.1, log = TRUE)),
    tolerance = 1e-10
  )
  # the data of one observation has 'trials' as a 1-d array
  expect_equal(
    c(epred(binomial(), m(0.9), lb = 0, ub = 20, trials = array(100))),
    trunc_mean(0, 20, function(x) dbinom(x, 100, 0.9, log = TRUE)),
    tolerance = 1e-10
  )

  # zero-truncated models with small means, 10 draws and one observation
  mu <- m(seq(0.2, 0.6, length.out = 10))
  got <- epred(poisson(), mu, lb = 1, ub = Inf)
  expect_equal(dim(got), c(10, 1))
  expect_equal(c(got), c(mu / (1 - exp(-mu))))
  shape <- seq(1, 3, length.out = 10)
  got <- epred(negbinomial(), mu, lb = 1, ub = Inf, shape = shape)
  expect_equal(dim(got), c(10, 1))
  expect_equal(c(got), c(mu / (1 - (shape / (shape + mu))^shape)))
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
  knots <- attr(basis, "Boundary.knots")
  sbhaz <- matrix(runif(ns * 5), ns, 5)
  sbhaz <- sbhaz / rowSums(sbhaz)
  # the survival function of the first draw falls fast
  mu <- c(1e3, 0.5, 2)
  prep_trunc <- function(lb, ub, tail, horizon = Inf) {
    prep <- structure(list(ndraws = ns, nobs = length(lb)), class = "brmsprep")
    prep$family <- brmsfamily("cox")
    prep$dpars <- list(mu = matrix(mu, ns, length(lb)))
    prep$data <- list(lb = lb, ub = ub)
    cbhaz_at <- function(times) {
      sapply(times, function(t) cbhaz_cox_ref(rep(t, ns), sbhaz, basis, tail))
    }
    prep$bhaz <- list(
      basis = basis, sbhaz = list(sbhaz / 2, sbhaz),
      Jgrbhaz = rep(2, length(lb)), tail = tail, horizon = horizon,
      cbhaz_lb = cbhaz_at(lb), cbhaz_ub = cbhaz_at(ub)
    )
    prep
  }
  # bounds before, between, and after the boundary knots
  lb <- c(knots[1] / 2, knots[2] * c(0.1, 0.25, 1.2))
  ub <- c(knots[2] * c(0.5, 1.5), Inf, Inf)
  for (tail in c("constant", "loglinear")) {
    for (horizon in c(knots[2] / 2, Inf)) {
      prep <- prep_trunc(lb, ub, tail, horizon)
      epred <- suppressMessages(brms:::posterior_epred_trunc(prep))
      for (i in seq_along(lb)) {
        to <- min(horizon, ub[i])
        ref <- if (to > lb[i]) {
          sapply(seq_len(ns), function(s) int_surv_trunc_cox_ref(
            lb[i], ub[i], to, mu[s], sbhaz[s, ], basis, tail
          ))
        } else {
          rep(horizon - lb[i], ns)
        }
        expect_equal(epred[, i] - lb[i], ref, tolerance = 1e-8)
      }
    }
  }
  # a message only if the integral extends after the last knot
  prep <- prep_trunc(lb[3], ub[3], "constant")
  expect_message(
    epred <- brms:::posterior_epred_trunc(prep),
    "extrapolation of the baseline hazard"
  )
  # models with only a lower bound have no 'cbhaz_ub'
  prep$bhaz$cbhaz_ub <- NULL
  expect_equal(suppressMessages(brms:::posterior_epred_trunc(prep)), epred)
  prep <- prep_trunc(lb[1], ub[1], "constant")
  expect_silent(epred <- brms:::posterior_epred_trunc(prep))
  # fewer nodes are less accurate
  prep$bhaz$nnodes <- 2L
  epred2 <- brms:::posterior_epred_trunc(prep)
  expect_false(isTRUE(all.equal(epred2, epred, tolerance = 1e-8)))
})
