context("Tests for posterior_predict helper functions")

test_that("posterior_predict for location shift models runs without errors", {
  ns <- 30
  nobs <- 10
  prep <- structure(list(ndraws = ns), class = "brmsprep")
  prep$dpars <- list(
    mu = matrix(rnorm(ns * nobs), ncol = nobs),
    sigma = rchisq(ns, 3), nu = rgamma(ns, 4)
  )
  i <- sample(nobs, 1)

  pred <- brms:::posterior_predict_gaussian(i, prep = prep)
  expect_equal(length(pred), ns)

  pred <- brms:::posterior_predict_student(i, prep = prep)
  expect_equal(length(pred), ns)
})

test_that("posterior_predict for various skewed models runs without errors", {
  ns <- 50
  nobs <- 2
  prep <- structure(list(ndraws = ns), class = "brmsprep")
  prep$dpars <- list(
    sigma = rchisq(ns, 3), beta = rchisq(ns, 3),
    mu = matrix(rnorm(ns * nobs), ncol = nobs),
    alpha = rnorm(ns), ndt = 1
  )
  pred <- brms:::posterior_predict_lognormal(1, prep = prep)
  expect_equal(length(pred), ns)
  pred <- brms:::posterior_predict_shifted_lognormal(1, prep = prep)
  expect_equal(length(pred), ns)
  pred <- brms:::posterior_predict_exgaussian(1, prep = prep)
  expect_equal(length(pred), ns)
  pred <- brms:::posterior_predict_skew_normal(1, prep = prep)
  expect_equal(length(pred), ns)
})

test_that("posterior_predict for aysm_laplace models runs without errors", {
  ns <- 50
  prep <- structure(list(ndraws = ns), class = "brmsprep")
  prep$dpars <- list(
    sigma = rchisq(ns, 3),
    quantile = rbeta(ns, 2, 1),
    mu = matrix(rnorm(ns*2), ncol = 2),
    zi = rbeta(ns, 10, 10)
  )
  pred <- brms:::posterior_predict_asym_laplace(1, prep = prep)
  expect_equal(length(pred), ns)
  pred <- brms:::posterior_predict_zero_inflated_asym_laplace(1, prep = prep)
  expect_equal(length(pred), ns)
})

test_that("posterior_predict for multivariate linear models runs without errors", {
  ns <- 10
  nvars <- 3
  ncols <- 4
  nobs <- nvars * ncols
  Sigma = array(cov(matrix(rnorm(300), ncol = 3)), dim = c(3, 3, 10))
  prep <- structure(list(ndraws = ns), class = "mvbrmsprep")
  prep$mvpars <- list(
    Mu = array(rnorm(ns*nobs*nvars), dim = c(ns, nobs, nvars)),
    Sigma = aperm(Sigma, c(3, 1, 2))
  )
  prep$dpars <- list(nu = rgamma(ns, 5))
  prep$data <- list(N = nobs, N_trait = ncols)

  pred <- brms:::posterior_predict_gaussian_mv(1, prep = prep)
  expect_equal(dim(pred), c(ns, nvars))

  pred <- brms:::posterior_predict_student_mv(2, prep = prep)
  expect_equal(dim(pred), c(ns, nvars))
})

test_that("posterior_predict for ARMA covariance models runs without errors", {
  ns <- 20
  nobs <- 15
  prep <- structure(list(ndraws = ns), class = "brmsprep")
  prep$dpars <- list(
    mu = matrix(rnorm(ns*nobs), ncol = nobs),
    sigma = rchisq(ns, 3),
    nu = rgamma(ns, 5)
  )
  prep$ac <- list(
    ar = matrix(rbeta(ns, 0.5, 0.5), ncol = 1),
    ma = matrix(rnorm(ns, 0.2, 1), ncol = 1),
    begin_tg = c(1, 5, 12), end_tg = c(4, 11, 15)
  )
  prep$data <- list(se = rgamma(ns, 10))

  prep$family$fun <- "gaussian_time"
  pred <- brms:::posterior_predict_gaussian_time(1, prep = prep)
  expect_equal(length(pred), ns * 4)

  prep$family$fun <- "student_time"
  pred <- brms:::posterior_predict_student_time(2, prep = prep)
  expect_equal(length(pred), ns * 7)
})

test_that("loglik for SAR models runs without errors", {
  ns = 3
  prep <- structure(list(ndraws = ns, nobs = 10), class = "brmsprep")
  prep$dpars <- list(
    mu = matrix(rnorm(30), nrow = ns),
    nu = rep(2, ns),
    sigma = rep(10, ns)
  )
  prep$ac <- list(lagsar = matrix(c(0.3, 0.5, 0.7)), Msar = diag(10))

  pred <- brms:::posterior_predict_gaussian_lagsar(1, prep = prep)
  expect_equal(dim(pred), c(3, 10))
  pred <- brms:::posterior_predict_student_lagsar(1, prep = prep)
  expect_equal(dim(pred), c(3, 10))

  prep$ac$errorsar <- prep$ac$lagsar
  prep$ac$lagsar <- NULL
  pred <- brms:::posterior_predict_gaussian_errorsar(1, prep = prep)
  expect_equal(dim(pred), c(3, 10))
  pred <- brms:::posterior_predict_student_errorsar(1, prep = prep)
  expect_equal(dim(pred), c(3, 10))
})

test_that("posterior_predict for FCOR models runs without errors", {
  ns <- 3
  nobs <- 10
  prep <- structure(list(ndraws = ns, nobs = nobs), class = "brmsprep")
  prep$dpars <- list(
    mu = matrix(rnorm(nobs * ns), nrow = ns),
    sigma = rep(1, ns), nu = rep(2, ns)
  )
  prep$ac <- list(Mfcor = diag(nobs))
  pred <- brms:::posterior_predict_gaussian_fcor(1, prep = prep)
  expect_equal(dim(pred), c(ns, nobs))
  pred <- brms:::posterior_predict_student_fcor(1, prep = prep)
  expect_equal(dim(pred), c(ns, nobs))
})

test_that("posterior_predict for count and survival models runs without errors", {
  ns <- 25
  nobs <- 10
  trials <- sample(10:30, nobs, replace = TRUE)
  prep <- structure(list(ndraws = ns, nobs = nobs), class = "brmsprep")
  prep$dpars <- list(
    eta = matrix(rnorm(ns * nobs), ncol = nobs),
    shape = rgamma(ns, 4), xi = 0, phi = rgamma(ns, 1)
  )
  prep$dpars$nu <- prep$dpars$sigma <- prep$dpars$shape + 1
  prep$data <- list(trials = trials)
  i <- sample(nobs, 1)

  prep$dpars$mu <- brms:::inv_cloglog(prep$dpars$eta)
  pred <- brms:::posterior_predict_binomial(i, prep = prep)
  expect_equal(length(pred), ns)

  pred <- brms:::posterior_predict_beta_binomial(i, prep = prep)
  expect_equal(length(pred), ns)

  pred <- brms:::posterior_predict_discrete_weibull(i, prep = prep)
  expect_equal(length(pred), ns)

  prep$dpars$mu <- exp(prep$dpars$eta)
  pred <- brms:::posterior_predict_poisson(i, prep = prep)
  expect_equal(length(pred), ns)

  pred <- brms:::posterior_predict_negbinomial(i, prep = prep)
  expect_equal(length(pred), ns)

  pred <- brms:::posterior_predict_negbinomial2(i, prep = prep)
  expect_equal(length(pred), ns)

  pred <- brms:::posterior_predict_geometric(i, prep = prep)
  expect_equal(length(pred), ns)

  pred <- brms:::posterior_predict_com_poisson(i, prep = prep)
  expect_equal(length(pred), ns)

  pred <- brms:::posterior_predict_exponential(i, prep = prep)
  expect_equal(length(pred), ns)

  pred <- brms:::posterior_predict_gamma(i, prep = prep)
  expect_equal(length(pred), ns)

  pred <- brms:::posterior_predict_frechet(i, prep = prep)
  expect_equal(length(pred), ns)

  pred <- brms:::posterior_predict_inverse.gaussian(i, prep = prep)
  expect_equal(length(pred), ns)

  pred <- brms:::posterior_predict_gen_extreme_value(i, prep = prep)
  expect_equal(length(pred), ns)

  prep$family$link <- "log"
  pred <- brms:::posterior_predict_weibull(i, prep = prep)
  expect_equal(length(pred), ns)
})

test_that("posterior_predict for bernoulli and beta models works correctly", {
  ns <- 17
  nobs <- 10
  prep <- structure(list(ndraws = ns, nobs = nobs), class = "brmsprep")
  prep$dpars <- list(
    mu = brms:::inv_logit(matrix(rnorm(ns * nobs * 2), ncol = 2 * nobs)),
    phi = rgamma(ns, 4)
  )
  i <- sample(1:nobs, 1)

  pred <- brms:::posterior_predict_bernoulli(i, prep = prep)
  expect_equal(length(pred), ns)

  pred <- brms:::posterior_predict_beta(i, prep = prep)
  expect_equal(length(pred), ns)
})

test_that("posterior_predict for xbeta models works correctly", {
  skip_if_not_installed("betareg")

  ns <- 17
  nobs <- 10
  prep <- structure(list(ndraws = ns, nobs = nobs), class = "brmsprep")
  prep$dpars <- list(
    mu = brms:::inv_logit(matrix(rnorm(ns * nobs * 2), ncol = 2 * nobs)),
    phi = rgamma(ns, 4),
    kappa = rexp(ns, 5)
  )
  i <- sample(1:nobs, 1)

  pred <- brms:::posterior_predict_xbeta(i, prep = prep)
  expect_equal(length(pred), ns)

  pred <- brms:::posterior_predict_xbeta(i, prep = prep)
  expect_equal(length(pred), ns)
})

test_that("posterior_predict for ordbeta models works correctly", {
  ns <- 17
  nobs <- 10
  prep <- structure(list(ndraws = ns, nobs = nobs), class = "brmsprep")
  # mu should be on response scale (0, 1) for ordbeta
  # kappa is positive (distance from xi to coi)
  prep$dpars <- list(
    mu = matrix(plogis(rnorm(ns * nobs * 2)), ncol = 2 * nobs),
    phi = rgamma(ns, 4),
    xi = matrix(rnorm(ns * nobs * 2, -1, 0.5), ncol = 2 * nobs),
    kappa = matrix(rexp(ns * nobs * 2, 0.5), ncol = 2 * nobs)
  )
  prep$family <- list(link = "logit")
  i <- sample(1:nobs, 1)

  pred <- brms:::posterior_predict_ordbeta(i, prep = prep)
  expect_equal(length(pred), ns)
  expect_true(all(pred >= 0 & pred <= 1))

  # other outputs are not implemented and must not give random draws
  expect_error(
    brms:::posterior_predict_ordbeta(i, prep = prep, output = "pit"),
    "not yet implemented for family 'ordbeta'"
  )
  prep$family$fun <- "ordbeta"
  expect_error(
    posterior_predict(prep, output = "pit"),
    "not yet implemented for family 'ordbeta'"
  )
})

test_that("posterior_predict for circular models runs without errors", {
  ns <- 15
  nobs <- 10
  prep <- structure(list(ndraws = ns, nobs = nobs), class = "brmsprep")
  prep$dpars <- list(
    mu = 2 * atan(matrix(rnorm(ns * nobs * 2), ncol = nobs * 2)),
    kappa = rgamma(ns, 4)
  )
  i <- sample(seq_len(nobs), 1)
  pred <- brms:::posterior_predict_von_mises(i, prep = prep)
  expect_equal(length(pred), ns)
})

test_that("posterior_predict for zero-inflated and hurdle models runs without erros", {
  ns <- 50
  nobs <- 8
  trials <- sample(10:30, nobs, replace = TRUE)
  prep <- structure(list(ndraws = ns, nobs = nobs), class = "brmsprep")
  prep$dpars <- list(
    eta = matrix(rnorm(ns * nobs * 2), ncol = nobs * 2),
    shape = rgamma(ns, 4), phi = rgamma(ns, 1),
    zi = rbeta(ns, 1, 1), coi = rbeta(ns, 5, 7)
  )
  prep$dpars$hu <- prep$dpars$zoi <- prep$dpars$zi
  prep$data <- list(trials = trials)

  prep$dpars$mu <- exp(prep$dpars$eta)
  pred <- brms:::posterior_predict_hurdle_poisson(1, prep = prep)
  expect_equal(length(pred), ns)

  pred <- brms:::posterior_predict_hurdle_negbinomial(2, prep = prep)
  expect_equal(length(pred), ns)

  pred <- brms:::posterior_predict_hurdle_gamma(5, prep = prep)
  expect_equal(length(pred), ns)

  pred <- brms:::posterior_predict_zero_inflated_poisson(3, prep = prep)
  expect_equal(length(pred), ns)

  pred <- brms:::posterior_predict_zero_inflated_negbinomial(6, prep = prep)
  expect_equal(length(pred), ns)

  prep$dpars$mu <- brms:::inv_logit(prep$dpars$eta)
  pred <- brms:::posterior_predict_zero_inflated_binomial(4, prep = prep)
  expect_equal(length(pred), ns)

  pred <- brms:::posterior_predict_zero_inflated_beta_binomial(6, prep = prep)
  expect_equal(length(pred), ns)

  pred <- brms:::posterior_predict_zero_inflated_beta(8, prep = prep)
  expect_equal(length(pred), ns)

  pred <- brms:::posterior_predict_zero_one_inflated_beta(7, prep = prep)
  expect_equal(length(pred), ns)
})

test_that("posterior_predict for ordinal models runs without errors", {
  ns <- 50
  nobs <- 8
  nthres <- 3
  ncat <- nthres + 1
  prep <- structure(list(ndraws = ns, nobs = nobs), class = "brmsprep")
  prep$dpars <- list(
    mu = array(rnorm(ns * nobs), dim = c(ns, nobs)),
    disc = rexp(ns),
    hu = rbeta(ns, 1, 1)
  )
  prep$thres$thres <- array(0, dim = c(ns, nthres))
  prep$data <- list(Y = rep(1:ncat, 2), ncat = ncat)
  prep$family$link <- "logit"

  prep$family$family <- "cumulative"
  pred <- sapply(1:nobs, brms:::posterior_predict_cumulative, prep = prep)
  expect_equal(dim(pred), c(ns, nobs))

  prep$family$family <- "sratio"
  pred <- sapply(1:nobs, brms:::posterior_predict_sratio, prep = prep)
  expect_equal(dim(pred), c(ns, nobs))

  prep$family$family <- "cratio"
  pred <- sapply(1:nobs, brms:::posterior_predict_cratio, prep = prep)
  expect_equal(dim(pred), c(ns, nobs))

  prep$family$family <- "acat"
  pred <- sapply(1:nobs, brms:::posterior_predict_acat, prep = prep)
  expect_equal(dim(pred), c(ns, nobs))

  prep$family$link <- "probit"
  pred <- sapply(1:nobs, brms:::posterior_predict_acat, prep = prep)
  expect_equal(dim(pred), c(ns, nobs))

  prep$family$family <- "hurdle_cumulative"
  pred <- sapply(1:nobs, brms:::posterior_predict_hurdle_cumulative, prep = prep)
  expect_equal(dim(pred), c(ns, nobs))
})

test_that("posterior_predict for categorical and related models runs without erros", {
  set.seed(1234)
  ns <- 50
  nobs <- 8
  ncat <- 3
  prep <- structure(list(ndraws = ns, nobs = nobs), class = "brmsprep")
  prep$dpars <- list(
    mu1 = array(rnorm(ns*nobs, 0, 0.1), dim = c(ns, nobs)),
    mu2 = array(rnorm(ns*nobs, 0, 0.1), dim = c(ns, nobs))
  )
  prep$data <- list(Y = rep(1:ncat, 2), ncat = ncat)
  prep$family <- categorical()
  prep$refcat <- 1
  pred <- sapply(1:nobs, brms:::posterior_predict_categorical, prep = prep)
  expect_equal(dim(pred), c(ns, nobs))

  prep$data$trials <- sample(1:20, nobs)
  prep$family <- multinomial()
  pred <- brms:::posterior_predict_multinomial(i = sample(1:nobs, 1), prep = prep)
  expect_equal(dim(pred), c(ns, ncat))

  prep$data$trials <- sample(1:20, nobs)
  prep$dpars$phi <- rexp(ns, 1)
  prep$family <- dirichlet_multinomial()
  pred <- brms:::posterior_predict_dirichlet_multinomial(i = sample(1:nobs, 1), prep = prep)
  expect_equal(dim(pred), c(ns, ncat))

  prep$dpars$phi <- rexp(ns, 1)
  prep$family <- dirichlet()
  pred <- brms:::posterior_predict_dirichlet(i = sample(1:nobs, 1), prep = prep)
  expect_equal(dim(pred), c(ns, ncat))
  expect_equal(rowSums(pred), rep(1, nrow(pred)))

  prep$family <- brmsfamily("dirichlet2")
  prep$dpars$mu1 <- rexp(ns, 10)
  prep$dpars$mu2 <- rexp(ns, 10)
  prep$dpars$mu3 <- rexp(ns, 10)
  pred <- brms:::posterior_predict_dirichlet2(i = sample(1:nobs, 1), prep = prep)
  expect_equal(dim(pred), c(ns, ncat))
  expect_equal(rowSums(pred), rep(1, nrow(pred)))

  prep$family <- brmsfamily("logistic_normal")
  prep$dpars <- list(
    mu2 = rnorm(ns),
    mu3 = rnorm(ns),
    sigma2 = rexp(ns, 10),
    sigma3 = rexp(ns, 10)
  )
  prep$lncor <- rbeta(ns, 2, 1)
  pred <- brms:::posterior_predict_logistic_normal(i = sample(1:nobs, 1), prep = prep)
  expect_equal(dim(pred), c(ns, ncat))
  expect_equal(rowSums(pred), rep(1, nrow(pred)))
})

test_that("truncated posterior_predict run without errors", {
  ns <- 30
  nobs <- 15
  prep <- structure(list(ndraws = ns, nobs = nobs), class = "brmsprep")
  prep$dpars <- list(
    mu = matrix(rnorm(ns * nobs), ncol = nobs),
    sigma = rchisq(ns, 3)
  )
  prep$refcat <- 1

  prep$data <- list(lb = sample(-(4:7), nobs, TRUE))
  pred <- sapply(1:nobs, brms:::posterior_predict_gaussian, prep = prep)
  expect_equal(dim(pred), c(ns, nobs))

  prep$dpars$mu <- exp(prep$dpars$mu)
  prep$data <- list(ub = sample(70:80, nobs, TRUE))
  pred <- sapply(1:nobs, brms:::posterior_predict_poisson, prep = prep)
  expect_equal(dim(pred), c(ns, nobs))

  prep$data <- list(lb = rep(0, nobs), ub = sample(70:75, nobs, TRUE))
  pred <- sapply(1:nobs, brms:::posterior_predict_poisson, prep = prep)
  expect_equal(dim(pred), c(ns, nobs))
})

test_that("posterior_predict for the wiener diffusion model runs without errors", {
  skip("skip as long as RWiener fails on R-devel for 3.6.0")
  ns <- 5
  nobs <- 3
  prep <- structure(list(ndraws = ns, nobs = nobs), class = "brmsprep")
  prep$dpars <- list(
    mu = matrix(rnorm(ns * nobs), ncol = nobs),
    bs = rchisq(ns, 3), ndt = rep(0.5, ns),
    bias = rbeta(ns, 1, 1)
  )
  prep$data <- list(Y = abs(rnorm(ns)) + 0.5, dec = c(1, 0, 1))
  i <- sample(1:nobs, 1)
  expect_equal(nrow(brms:::posterior_predict_wiener(i, prep)), ns)
})

# hand-made 'brmsprep' object of a cox model with two observations, each in
# its own 'bhaz' group
# @param ns number of draws
# @return a 'brmsprep' object with the constant tail rule
prep_cox_example <- function(ns) {
  basis <- brms:::bhaz_basis_matrix(
    rexp(50), args = list(df = 5, intercept = TRUE)
  )
  sb1 <- c(0.1, 0.3, 0.2, 0.3, 0.1)
  sb2 <- c(0.4, 0.1, 0.1, 0.1, 0.3)
  # the draws of the first group alternate between two spline coefficients
  sbhaz <- list(
    rbind(sb1, sb2)[rep(1:2, ns / 2), ],
    matrix(sb2, ns, 5, byrow = TRUE)
  )
  prep <- structure(list(ndraws = ns, nobs = 2), class = "brmsprep")
  prep$dpars <- list(mu = cbind(exp(rnorm(ns, log(0.5), 0.5)), 2))
  prep$data <- list()
  prep$bhaz <- list(
    basis = basis, sbhaz = sbhaz, Jgrbhaz = c(1, 2), tail = "constant"
  )
  prep
}

test_that("posterior_predict for cox models matches the survival function", {
  skip_if_not_installed("splines2")
  set.seed(1234)
  ns <- 10000
  prep <- prep_cox_example(ns)
  basis <- prep$bhaz$basis
  sbhaz <- prep$bhaz$sbhaz
  mu <- prep$dpars$mu
  upper_knot <- attr(basis, "Boundary.knots")[2]
  cbhaz <- function(t, sb) cbhaz_cox_ref(t, sb, basis, tail = "constant")
  times <- upper_knot * c(0.2, 0.5, 0.9, 1.2, 2)
  for (i in 1:2) {
    set.seed(i)
    target <- -log(runif(ns)) / mu[, i]
    set.seed(i)
    pred <- brms:::posterior_predict_cox(i, prep = prep)
    expect_equal(length(pred), ns)
    expect_equal(cbhaz(pred, sbhaz[[i]]), target, tolerance = 1e-8)
    surv <- sapply(times, function(t)
      mean(exp(-mu[, i] * cbhaz(rep(t, ns), sbhaz[[i]])))
    )
    expect_lt(max(abs(colMeans(outer(pred, times, ">")) - surv)), 0.02)
  }

  # CDF and density inside and after the spline domain for both tail rules
  pp <- function(...) brms:::posterior_predict_cox(1, prep = prep, ...)
  h <- 1e-5 * upper_knot
  for (tail in c("constant", "loglinear")) {
    prep$bhaz$tail <- tail
    for (tt in upper_knot * c(0.5, 1.5)) {
      cbhaz_tt <- cbhaz_cox_ref(rep(tt, ns), sbhaz[[1]], basis, tail)
      cdf <- 1 - exp(-mu[, 1] * cbhaz_tt)
      expect_equal(pp(output = "pit", q = tt), cdf)
      expect_equal(
        pp(output = "probability", q = tt, lower.tail = FALSE, log.p = TRUE),
        log1p(-cdf)
      )
      dens <- (pp(output = "pit", q = tt + h) -
        pp(output = "pit", q = tt - h)) / (2 * h)
      expect_equal(pp(output = "density", q = tt), dens, tolerance = 1e-5)
    }
  }
  prep$bhaz$tail <- "constant"
  expect_true(all(pp(output = "pit", q = -1) == 0))
  expect_true(all(pp(output = "density", q = -1) == 0))
  quant <- pp(output = "quantile", p = 0.3)
  expect_equal(
    cbhaz(quant, sbhaz[[1]]) * mu[, 1], rep(-log(0.7), ns), tolerance = 1e-8
  )
  expect_equal(
    pp(output = "quantile", p = log(0.7), lower.tail = FALSE, log.p = TRUE),
    quant
  )
  expect_true(all(pp(output = "quantile", p = 0, log.p = TRUE) == Inf))
  prep$data$Y <- c(upper_knot / 2, upper_knot)
  expect_equal(pp(output = "pit"), pp(output = "pit", q = upper_knot / 2))
  prep$data$Y[1] <- NA
  expect_true(all(is.na(pp(output = "pit"))))
})

test_that("posterior_predict for truncated cox models conditions on bounds", {
  skip_if_not_installed("splines2")
  set.seed(1234)
  ns <- 10000
  prep <- prep_cox_example(ns)
  basis <- prep$bhaz$basis
  sbhaz <- prep$bhaz$sbhaz
  mu <- prep$dpars$mu
  upper_knot <- attr(basis, "Boundary.knots")[2]
  pp <- function(...) brms:::posterior_predict_cox(1, prep = prep, ...)
  lb <- upper_knot / 4
  ub <- upper_knot * 1.2
  prep$data$lb <- rep(lb, 2)
  prep$data$ub <- rep(ub, 2)
  h <- 1e-5 * upper_knot
  for (tail in c("constant", "loglinear")) {
    prep$bhaz$tail <- tail
    cbhaz_at <- function(tt) {
      sapply(sbhaz, function(sb) cbhaz_cox_ref(rep(tt, ns), sb, basis, tail))
    }
    prep$bhaz$cbhaz_lb <- cbhaz_at(lb)
    prep$bhaz$cbhaz_ub <- cbhaz_at(ub)
    surv <- function(tt) {
      exp(-mu[, 1] * cbhaz_cox_ref(rep(tt, ns), sbhaz[[1]], basis, tail))
    }
    cdf <- (surv(lb) - surv(upper_knot / 2)) / (surv(lb) - surv(ub))
    expect_equal(pp(output = "pit", q = upper_knot / 2), cdf)
    # a time between the upper boundary knot and the upper truncation bound
    cdf_after <- (surv(lb) - surv(1.1 * upper_knot)) / (surv(lb) - surv(ub))
    expect_equal(pp(output = "pit", q = 1.1 * upper_knot), cdf_after)
    pred <- pp()
    expect_true(all(pred >= lb & pred <= ub))
    expect_lt(abs(mean(pred <= upper_knot / 2) - mean(cdf)), 0.02)
    quant <- pp(output = "quantile", p = 0.3)
    expect_equal(
      pp(output = "pit", q = quant), rep(0.3, ns), tolerance = 1e-6
    )
    # some of the high quantiles are after the upper boundary knot
    quant <- pp(output = "quantile", p = 0.99)
    expect_true(any(quant > upper_knot))
    cbhaz_quant <- cbhaz_cox_ref(quant, sbhaz[[1]], basis, tail)
    cdf_quant <- (surv(lb) - exp(-mu[, 1] * cbhaz_quant)) /
      (surv(lb) - surv(ub))
    expect_equal(cdf_quant, rep(0.99, ns), tolerance = 1e-6)
    dens <- (pp(output = "pit", q = upper_knot / 2 + h) -
      pp(output = "pit", q = upper_knot / 2 - h)) / (2 * h)
    expect_equal(
      pp(output = "density", q = upper_knot / 2), dens, tolerance = 1e-5
    )
    expect_true(all(pp(output = "pit", q = 2 * upper_knot) == 1))
    expect_true(all(pp(output = "density", q = lb / 2) == 0))
  }
})

test_that("prepare_predictions of cox models evaluates the bounds", {
  skip_if_not_installed("splines2")
  set.seed(1234)
  data <- data.frame(
    y = rexp(30) + 1, x = rnorm(30), g = rep(c("a", "b"), 15)
  )
  data$lb <- data$y / 2
  data$y2 <- data$y + 1
  data$cens <- rep(c(0, 2), 15)
  bform <- bf(
    y | cens(cens, y2) + trunc(lb = lb) + bhaz(gr = g) ~ x,
    family = brmsfamily("cox")
  )
  fit <- brm(bform, data = data, empty = TRUE)
  bframe <- brms:::brmsframe(fit$formula, data = fit$data)
  sdata <- standata(fit)
  K <- sdata$Kbhaz
  sbhaz <- list(a = matrix(runif(4 * K), 4), b = matrix(runif(4 * K), 4))
  draws <- cbind(sbhaz$a, sbhaz$b)
  colnames(draws) <- c(
    paste0("sbhaz[a,", 1:K, "]"), paste0("sbhaz[b,", 1:K, "]")
  )
  draws <- posterior::as_draws_matrix(draws)
  prep <- brms:::prepare_predictions_bhaz(bframe$dpars$mu, draws, sdata)
  for (b in c("lb", "rcens")) {
    Zcbhaz_b <- sdata[[paste0("Zcbhaz_", b)]]
    cbhaz_b <- matrix(NA_real_, 4, nrow(data))
    for (k in names(sbhaz)) {
      take <- data$g == k
      cbhaz_b[, take] <- sbhaz[[k]] %*% t(Zcbhaz_b[take, ])
    }
    expect_equal(prep[[paste0("cbhaz_", b)]], cbhaz_b)
  }
  expect_null(prep$cbhaz_ub)

  # bounds of new data after the upper boundary knot follow the tail rule
  bform <- bf(
    y | trunc(lb = lb) + bhaz(tail = "loglinear") ~ x,
    family = brmsfamily("cox")
  )
  fit <- brm(bform, data = data, empty = TRUE)
  sdata <- standata(fit)
  upper_knot <- attr(sdata$Zbhaz, "Boundary.knots")[2]
  newdata <- data.frame(y = 2 * upper_knot, x = 0, lb = 1.5 * upper_knot)
  sdata_new <- standata(fit, newdata = newdata)
  draws <- sbhaz$a
  colnames(draws) <- paste0("sbhaz[", 1:K, "]")
  draws <- posterior::as_draws_matrix(draws)
  bframe <- brms:::brmsframe(fit$formula, data = fit$data)
  prep <- brms:::prepare_predictions_bhaz(bframe$dpars$mu, draws, sdata_new)
  Zbhaz_knot <- brms:::bhaz_basis_matrix(upper_knot, basis = sdata$Zbhaz)
  Zcbhaz_knot <- brms:::bhaz_basis_matrix(
    upper_knot, integrate = TRUE, basis = sdata$Zbhaz
  )
  h_knot <- as.vector(sbhaz$a %*% t(Zbhaz_knot))
  H_knot <- as.vector(sbhaz$a %*% t(Zcbhaz_knot))
  k <- upper_knot * h_knot / H_knot
  expect_equal(unname(prep$cbhaz_lb[, 1]), H_knot * 1.5^k)
  expect_equal(unname(prep$cbhaz[, 1]), H_knot * 2^k)
})

test_that("cox models use the tail rule after the upper boundary knot", {
  skip_if_not_installed("splines2")
  set.seed(1234)
  data <- data.frame(y = rexp(30), x = rnorm(30))
  fit <- brm(y | bhaz(tail = "loglinear") ~ x, data = data,
             family = brmsfamily("cox"), empty = TRUE)
  expect_equal(fit$formula$family$bhaz$tail, "loglinear")
  expect_null(fit$formula$family$bhaz$args$tail)
  expect_error(
    brm(y | bhaz(tail = "none") ~ x, data = data,
        family = brmsfamily("cox"), empty = TRUE),
    "should be one of"
  )

  # new data after the upper boundary knot
  sdata <- standata(fit)
  upper_knot <- attr(sdata$Zbhaz, "Boundary.knots")[2]
  newdata <- data.frame(y = c(upper_knot / 2, 2 * upper_knot), x = 0)
  sdata_new <- standata(fit, newdata = newdata)
  K <- sdata$Kbhaz
  sbhaz <- matrix(runif(2 * K), 2)
  sbhaz <- sbhaz / rowSums(sbhaz)
  draws <- sbhaz
  colnames(draws) <- paste0("sbhaz[", 1:K, "]")
  draws <- posterior::as_draws_matrix(draws)
  bframe <- brms:::brmsframe(fit$formula, data = fit$data)
  prep <- brms:::prepare_predictions_bhaz(bframe$dpars$mu, draws, sdata_new)
  expect_error(
    brms:::prepare_predictions_bhaz(
      bframe$dpars$mu, draws, sdata_new, horizon = -1
    ),
    "Argument 'horizon' must be positive"
  )
  expect_error(
    brms:::prepare_predictions_bhaz(
      bframe$dpars$mu, draws, sdata_new, nnodes = 0
    ),
    "Argument 'nnodes' must be a positive integer"
  )
  expect_error(
    brms:::prepare_predictions_bhaz(
      bframe$dpars$mu, draws, sdata_new, nnodes = 2.5
    ),
    "Argument 'nnodes' must be a positive integer"
  )
  expect_error(
    brms:::prepare_predictions_bhaz(
      bframe$dpars$mu, draws, sdata_new, tail = "none"
    ),
    "Argument 'tail' must be 'constant' or 'loglinear'"
  )
  # argument 'tail' replaces the rule of the model
  prep_constant <- brms:::prepare_predictions_bhaz(
    bframe$dpars$mu, draws, sdata_new, tail = "constant"
  )
  expect_equal(prep_constant$tail, "constant")
  expect_equal(
    unname(prep_constant$cbhaz), unname(sbhaz %*% t(sdata_new$Zcbhaz))
  )
  Zbhaz_knot <- brms:::bhaz_basis_matrix(upper_knot, basis = sdata$Zbhaz)
  Zcbhaz_knot <- brms:::bhaz_basis_matrix(
    upper_knot, integrate = TRUE, basis = sdata$Zbhaz
  )
  h_knot <- as.vector(sbhaz %*% t(Zbhaz_knot))
  H_knot <- as.vector(sbhaz %*% t(Zcbhaz_knot))
  k <- upper_knot * h_knot / H_knot
  expect_equal(unname(prep$cbhaz[, 2]), H_knot * 2^k)
  expect_equal(unname(prep$bhaz[, 2]), k * H_knot * 2^k / (2 * upper_knot))

  # quantiles after the upper boundary knot invert the tail rule
  mu <- c(0.5, 2)
  quant <- brms:::qcox(0.99, mu, sbhaz, sdata$Zbhaz, tail = "loglinear")
  expect_true(all(quant > upper_knot))
  expect_equal(-mu * H_knot * (quant / upper_knot)^k, rep(log(0.01), 2))
})

test_that("cox predictions work for one new observation in a bhaz group", {
  skip_if_not_installed("splines2")
  set.seed(1234)
  data <- data.frame(y = rexp(30), x = rnorm(30), g = rep(c("a", "b"), 15))
  fit <- brm(y | bhaz(gr = g) ~ x, data = data,
             family = brmsfamily("cox"), empty = TRUE)
  K <- standata(fit)$Kbhaz
  sbhaz <- list(a = matrix(runif(4 * K), 4), b = matrix(runif(4 * K), 4))
  draws <- cbind(sbhaz$a, sbhaz$b)
  colnames(draws) <- c(
    paste0("sbhaz[a,", 1:K, "]"), paste0("sbhaz[b,", 1:K, "]")
  )
  draws <- posterior::as_draws_matrix(draws)
  bframe <- brms:::brmsframe(fit$formula, data = fit$data)
  newdata <- data.frame(y = c(0.5, 1, 1.5), x = 0, g = c("a", "b", "a"))
  sdata_new <- standata(fit, newdata = newdata)
  prep <- brms:::prepare_predictions_bhaz(bframe$dpars$mu, draws, sdata_new)
  expect_equal(
    unname(prep$bhaz[, 2]), as.vector(sbhaz$b %*% sdata_new$Zbhaz[2, ])
  )
  expect_equal(
    unname(prep$cbhaz[, 2]), as.vector(sbhaz$b %*% sdata_new$Zcbhaz[2, ])
  )
})

test_that("posterior_predict_custom runs without errors", {
  ns <- 15
  nobs <- 10
  prep <- structure(list(ndraws = ns, nobs = nobs), class = "brmsprep")
  prep$dpars <- list(
    mu = matrix(rbeta(ns * nobs * 2, 1, 1), ncol = nobs * 2)
  )
  prep$data <- list(trials = rep(1, nobs))
  prep$family <- custom_family(
    "beta_binomial2", dpars = c("mu", "tau"),
    links = c("logit", "log"), lb = c(NA, 0),
    type = "int", vars = "trials[n]"
  )
  posterior_predict_beta_binomial2 <- function(i, prep) {
    mu <- prep$dpars$mu[, i]
    rbinom(prep$ndraws, size = prep$data$trials[i], prob = mu)
  }
  expect_equal(length(brms:::posterior_predict_custom(sample(1:nobs, 1), prep)), ns)
})

test_that("posterior_predict_custom does not let p partially match prep", {
  # Regression: p = NULL forwarded via ... used to partially match the prep
  # formal of old-style custom methods (function(i, prep, ...)), so prep
  # became NULL before positional matching ran.
  ns <- 15
  nobs <- 8
  prep <- structure(list(ndraws = ns, nobs = nobs), class = "brmsprep")
  prep$dpars <- list(
    mu = matrix(rbeta(ns * nobs, 1, 1), ncol = nobs)
  )
  prep$data <- list(trials = rep(1, nobs))
  prep$family <- custom_family(
    "beta_binomial2", dpars = c("mu", "tau"),
    links = c("logit", "log"), lb = c(NA, 0),
    type = "int", vars = "trials[n]"
  )
  posterior_predict_beta_binomial2 <- function(i, prep, ...) {
    stopifnot(is.brmsprep(prep))
    mu <- prep$dpars$mu[, i]
    rbinom(prep$ndraws, size = prep$data$trials[i], prob = mu)
  }
  out <- brms:::posterior_predict_custom(
    1L, prep, output = "random", p = NULL, ntrys = 5
  )
  expect_equal(length(out), ns)
})

test_that("posterior_predict_mixture does not let p partially match prep", {
  # Regression: p = NULL forwarded via ... used to partially match the prep
  # formal of component methods when called as pp_fun(i, tmp_prep, ...).
  fit <- brms:::rename_pars(brms:::brmsfit_example5)
  pred <- predict(fit)
  expect_equal(dim(pred), c(nobs(fit), 4))
  draws <- posterior_predict(fit, ndraws = 10)
  expect_equal(dim(draws), c(10, nobs(fit)))
})

# ---------------------------------------------------------------------------
# Tests for the posterior_predict() output API
# (probability / pit / density / quantile, plus pp_cdf helpers)
# ---------------------------------------------------------------------------

test_that("pp_cdf returns correct CDF for non-truncated distributions", {
  # Non-truncated, non-randomized: raw CDF F(q)
  q <- 3
  out <- brms:::pp_cdf(q = q, distribution = "pois", lb = NULL, ub = NULL,
  randomized = FALSE, lambda = 5)
  expect_equal(out, ppois(q, lambda = 5))

  q <- 2
  out <- brms:::pp_cdf(q = q, distribution = "binom", lb = NULL, ub = NULL,
  randomized = FALSE, size = 10, prob = 0.5)
  expect_equal(out, pbinom(q, size = 10, prob = 0.5))
})

test_that("pp_cdf with randomized = TRUE returns value in [F(q-1), F(q)]", {
  # Randomized PIT: F(y-1) + V * [F(y) - F(y-1)] with V ~ Unif(0,1)
  set.seed(42)
  q <- 5
  Fq <- ppois(q, lambda = 3)
  Fqm1 <- ppois(q - 1, lambda = 3)

  out <- brms:::pp_cdf(q = q, distribution = "pois", lb = NULL, ub = NULL, 
                            randomized = TRUE, lambda = 3)
  expect_true(out >= Fqm1)
  expect_true(out <= Fq)
})

test_that("pp_cdf with randomized = TRUE and truncation returns value in 
valid range", {
  set.seed(123)
  q <- 4
  lb <- 2
  ub <- 7
  denom <- ppois(ub, lambda = 5) - ppois(lb, lambda = 5)
  Fq <- (ppois(q, lambda = 5) - ppois(lb, lambda = 5)) / denom
  Fqm1 <- (ppois(q - 1, lambda = 5) - ppois(lb, lambda = 5)) / denom

  out <- brms:::pp_cdf(q = q, distribution = "pois", lb = lb, ub = ub, 
                            randomized = TRUE, lambda = 5)
  expect_true(out >= Fqm1)
  expect_true(out <= Fq)
  expect_true(out >= 0 && out <= 1)
})

test_that("pp_cdf errors when truncation bounds yield a zero denominator", {
  expect_error(
    brms:::pp_cdf(
      q = 3, distribution = "pois", lb = 1, ub = 1,
      randomized = FALSE, lambda = 2
    ),
    "Invalid truncation bounds"
  )
})


test_that("pp_cdf respects lower.tail and log.p", {
  q <- 0.4
  mu <- 0.1
  sd <- 1.7

  base <- brms:::pp_cdf(
    q = q, distribution = "norm", lb = NULL, ub = NULL, randomized = FALSE,
    lower.tail = TRUE, log.p = FALSE,
    mean = mu, sd = sd
  )

  upper <- brms:::pp_cdf(
    q = q, distribution = "norm", lb = NULL, ub = NULL, randomized = FALSE,
    lower.tail = FALSE, log.p = FALSE,
    mean = mu, sd = sd
  )

  log_base <- brms:::pp_cdf(
    q = q, distribution = "norm", lb = NULL, ub = NULL, randomized = FALSE,
    lower.tail = TRUE, log.p = TRUE,
    mean = mu, sd = sd
  )

  log_upper <- brms:::pp_cdf(
    q = q, distribution = "norm", lb = NULL, ub = NULL, randomized = FALSE,
    lower.tail = FALSE, log.p = TRUE,
    mean = mu, sd = sd
  )

  expected <- pnorm(q, mean = mu, sd = sd)

  expect_equal(base, expected)
  expect_equal(upper, 1 - expected)
  expect_equal(log_base, log(expected))
  expect_equal(log_upper, log(1 - expected))
})

test_that("posterior_predict forwards lower.tail and log.p correctly", {
  fit <- brms:::rename_pars(brms:::brmsfit_example3)
  q_ref <- 15

  p_lower <- posterior_predict(fit, output = "probability", q = q_ref,
    lower.tail = TRUE, log.p = FALSE)

  p_upper <- posterior_predict(fit, output = "probability", q = q_ref,
    lower.tail = FALSE, log.p = FALSE)

  log_lower <- posterior_predict(fit, output = "probability", q = q_ref,
    lower.tail = TRUE, log.p = TRUE)

  log_upper <- posterior_predict(fit, output = "probability", q = q_ref,
    lower.tail = FALSE, log.p = TRUE)
  
  expect_equal(dim(p_lower), dim(p_upper))
  expect_equal(p_upper, 1 - p_lower)
  expect_equal(log_lower, log(p_lower))
  expect_equal(log_upper, log(p_upper))
})

test_that("pp_cdf keeps the precision of probabilities close to 0", {
  mu <- c(0, 1)
  sd <- c(1, 2)
  # 1 - F(q) rounds to 0, and P(Y <= -q) of the first draw is below the
  # smallest double
  q <- 40
  log_upper <- brms:::pp_cdf(
    q = q, distribution = "norm", lb = NULL, ub = NULL, randomized = FALSE,
    lower.tail = FALSE, log.p = TRUE, mean = mu, sd = sd
  )
  expect_equal(log_upper,
               pnorm(q, mu, sd, lower.tail = FALSE, log.p = TRUE))
  log_lower <- brms:::pp_cdf(
    q = -q, distribution = "norm", lb = NULL, ub = NULL, randomized = FALSE,
    lower.tail = TRUE, log.p = TRUE, mean = mu, sd = sd
  )
  expect_equal(log_lower, pnorm(-q, mu, sd, log.p = TRUE))
  # a discrete distribution function of brms
  lambda <- c(2, 3)
  hu <- c(0.3, 0.5)
  log_upper <- brms:::pp_cdf(
    q = q, distribution = "hurdle_poisson", lb = NULL, ub = NULL,
    randomized = FALSE, int_response = TRUE, lower.tail = FALSE,
    log.p = TRUE, lambda = lambda, hu = hu
  )
  expected <- log(1 - hu) +
    ppois(q, lambda, lower.tail = FALSE, log.p = TRUE) -
    log1p(-exp(-lambda))
  expect_equal(log_upper, expected)

  fit <- brms:::rename_pars(brms:::brmsfit_example3)
  log_upper <- posterior_predict(fit, output = "probability", q = 1e3,
                                 lower.tail = FALSE, log.p = TRUE,
                                 draw_ids = 1:5)
  expect_true(all(is.finite(log_upper) & log_upper < log(1e-16)))
})

test_that("posterior_predict forwards p for quantile output without matching probs", {
  # Regression: argument p used to be partially matched to probs in
  # posterior_predict.brmsprep, so output = "quantile" always saw p = NULL.
  fit <- brms:::rename_pars(brms:::brmsfit_example3)

  expect_error(
    posterior_predict(fit, output = "quantile", ndraws = 5),
    "p' must be specified when output = 'quantile'"
  )

  qs <- posterior_predict(fit, output = "quantile", p = 0.5, ndraws = 5)
  expect_equal(dim(qs), c(5, nobs(fit)))
  expect_true(all(is.finite(qs)))

  # same draws: lower quantile should not exceed upper quantile
  draw_ids <- seq_len(5)
  qs_lo <- posterior_predict(
    fit, output = "quantile", p = 0.25, draw_ids = draw_ids
  )
  qs_hi <- posterior_predict(
    fit, output = "quantile", p = 0.75, draw_ids = draw_ids
  )
  expect_true(all(qs_lo <= qs_hi))
})

test_that("predict passes the arguments of the non-random outputs", {
  fit <- brms:::rename_pars(brms:::brmsfit_example3)
  draw_ids <- seq_len(5)
  args_list <- list(
    list(output = "probability", q = 15),
    list(output = "probability", q = 15, lower.tail = FALSE, log.p = TRUE),
    list(output = "density", q = 15, log = TRUE),
    list(output = "quantile", p = 0.25)
  )
  for (args in args_list) {
    args <- c(list(fit, draw_ids = draw_ids), args)
    expect_equal(
      do.call(predict, c(args, summary = FALSE)),
      do.call(posterior_predict, args)
    )
  }
  # the summary of the quantiles
  pred <- predict(fit, output = "quantile", p = 0.5, draw_ids = draw_ids)
  expect_equal(dim(pred), c(nobs(fit), 4))
  quant <- posterior_predict(
    fit, output = "quantile", p = 0.5, draw_ids = draw_ids
  )
  expect_equal(unname(pred[, "Estimate"]), unname(colMeans(quant)))
})

test_that("predict summarizes the non-category outputs of ordinal models", {
  fit <- brms:::rename_pars(brms:::brmsfit_example4)
  draw_ids <- seq_len(10)
  cols <- c("Estimate", "Est.Error", "Q2.5", "Q97.5")
  for (output in c("probability", "density")) {
    pred <- predict(fit, output = output, q = 2, draw_ids = draw_ids)
    expect_equal(colnames(pred), cols)
    draws <- posterior_predict(fit, output = output, q = 2,
                               draw_ids = draw_ids)
    expect_equal(unname(pred[, "Estimate"]), unname(colMeans(draws)))
  }
  # random draws and quantiles are categories
  pred_random <- predict(fit, draw_ids = draw_ids)
  pred <- predict(fit, output = "quantile", p = 0.5, draw_ids = draw_ids)
  expect_equal(colnames(pred), colnames(pred_random))
  expect_equal(unname(rowSums(pred)), rep(1, nobs(fit)))

  # a categorical model with draws made by hand
  set.seed(1234)
  ns <- 20
  nobs <- 4
  prep <- structure(list(ndraws = ns, nobs = nobs), class = "brmsprep")
  prep$dpars <- list(
    mu1 = array(rnorm(ns * nobs, 0, 0.1), dim = c(ns, nobs)),
    mu2 = array(rnorm(ns * nobs, 0, 0.1), dim = c(ns, nobs))
  )
  prep$data <- list(Y = rep(1:2, 2), ncat = 3)
  prep$family <- categorical()
  prep$family$fun <- "categorical"
  prep$refcat <- 1
  prep$cats <- c("a", "b", "c")
  for (output in c("probability", "pit", "density")) {
    set.seed(1)
    pred <- posterior_predict(prep, output = output, q = 2, summary = TRUE)
    set.seed(1)
    draws <- posterior_predict(prep, output = output, q = 2)
    expect_equal(colnames(pred), cols)
    expect_equal(unname(pred[, "Estimate"]), unname(colMeans(draws)))
  }
  pred <- posterior_predict(prep, output = "quantile", p = 0.5,
                            summary = TRUE)
  expect_equal(colnames(pred), paste0("P(Y = ", prep$cats, ")"))
})

test_that("the summary of hurdle_cumulative models has the extra category", {
  set.seed(1234)
  ns <- 50
  nobs <- 4
  nthres <- 3
  prep <- structure(list(ndraws = ns, nobs = nobs), class = "brmsprep")
  prep$dpars <- list(
    mu = array(rnorm(ns * nobs), dim = c(ns, nobs)),
    disc = rep(1, ns),
    hu = rep(0.5, ns)
  )
  prep$thres$thres <- matrix(c(-1, 0, 1), ns, nthres, byrow = TRUE)
  prep$data <- list(Y = 0:3, nthres = nthres)
  prep$family <- brmsfamily("hurdle_cumulative")
  prep$family$fun <- "hurdle_cumulative"
  prep$cats <- c("none", "lo", "mid", "hi", "top")
  set.seed(1)
  draws <- posterior_predict(prep)
  set.seed(1)
  pred <- posterior_predict(prep, summary = TRUE)
  expect_equal(colnames(pred), paste0("P(Y = ", prep$cats, ")"))
  expect_equal(unname(pred[, "P(Y = none)"]), unname(colMeans(draws == 0)))
  expect_equal(unname(rowSums(pred)), rep(1, nobs))
  # with hu = 0.5, the quantile at p = 0.3 is the extra category
  pred <- posterior_predict(prep, output = "quantile", p = 0.3,
                            summary = TRUE)
  expect_equal(unname(pred[, "P(Y = none)"]), rep(1, nobs))
})

test_that("posterior_predict errors for unsupported non-random outputs", {
  # helper rejects random-only families; random and supported families are allowed
  expect_error(
    brms:::validate_pp_output_support("wiener", "probability"),
    "not yet implemented for family 'wiener'"
  )
  expect_silent(brms:::validate_pp_output_support("wiener", "random"))
  expect_silent(brms:::validate_pp_output_support("gaussian", "probability"))

  # public path errors before silently returning random draws
  prep <- structure(
    list(
      family = list(fun = "wiener", family = "wiener"),
      ndraws = 2, nobs = 1,
      dpars = list(), data = list()
    ),
    class = "brmsprep"
  )
  expect_error(
    posterior_predict(prep, output = "probability"),
    "not yet implemented for family 'wiener'"
  )
})

test_that("posterior_predict outputs match analytical d/p/q for registered families", {
  entries <- pp_test_entries()
  expect_gt(length(entries), 0L)
  for (entry in entries) {
    expect_pp_output_matches_dist(entry, i = 1L)
  }
})

test_that("PP PIT contract: continuous identity, discrete randomized", {
  entries <- pp_test_entries()
  expect_gt(length(entries), 0L)
  for (entry in entries) {
    expect_pp_pit_contract(entry, i = 1L, seed = 99)
  }
})

test_that("PP truncation matches truncated d/p/q formulas", {
  entries <- pp_test_entries(truncation = TRUE)
  expect_gt(length(entries), 0L)
  for (entry in entries) {
    expect_pp_truncation(entry, i = 1L)
  }
})

test_that("PP respects lower.tail, log.p, and log flags", {
  entries <- pp_test_entries()
  expect_gt(length(entries), 0L)
  for (entry in entries) {
    expect_pp_log_tail_flags(entry, i = 1L)
  }
})

test_that("randomized PIT is reproducible with the same seed", {
  entry <- dist_registry_get("pois")[[1]]
  prep <- entry$prep_builder(ns = 50, nobs = 3, seed = 1)
  set.seed(123)
  pit1 <- entry$pp_fun(1L, prep = prep, output = "pit", q = 3)
  set.seed(123)
  pit2 <- entry$pp_fun(1L, prep = prep, output = "pit", q = 3)
  expect_equal(pit1, pit2)
  set.seed(456)
  pit3 <- entry$pp_fun(1L, prep = prep, output = "pit", q = 3)
  expect_true(any(pit1 != pit3))
})

test_that("truncated discrete pp_* helpers keep the lower bound", {
  # lb is inclusive for integer responses, as in the Stan code, log_lik and
  # posterior_epred. The references come from stats:: rather than from brms,
  # so these pin the convention inside the three helpers; the call sites that
  # pass int_response are covered by expect_pp_truncation() and by the pit
  # and rounding tests below. See #1923
  lam <- 3
  lb <- 2
  ub <- 6
  Z <- ppois(ub, lam) - ppois(lb - 1, lam)

  dens <- sapply(lb:ub, function(y) {
    brms:::pp_density(y, "pois", lb = lb, ub = ub,
                      int_response = TRUE, lambda = lam)
  })
  expect_equal(sum(dens), 1)
  expect_equal(dens, dpois(lb:ub, lam) / Z)

  cdf <- sapply(lb:ub, function(y) {
    brms:::pp_cdf(y, "pois", lb = lb, ub = ub, randomized = FALSE,
                  int_response = TRUE, lambda = lam)
  })
  expect_equal(cdf, (ppois(lb:ub, lam) - ppois(lb - 1, lam)) / Z)
  expect_equal(cdf[length(cdf)], 1)

  # lb must be attainable, which it is not under the exclusive convention
  expect_equal(
    brms:::pp_quantile(0.001, "pois", lb = lb, ub = ub,
                       int_response = TRUE, lambda = lam),
    lb
  )

  # continuous responses are untouched
  expect_equal(
    brms:::pp_density(0.5, "norm", lb = 0, ub = 1, mean = 0, sd = 1),
    dnorm(0.5) / (pnorm(1) - pnorm(0))
  )
})

test_that("randomized PIT respects the lower bound for truncated counts", {
  # under the exclusive convention the PIT at y = lb is negative, and
  # expect_pp_truncation() never exercises output = "pit"; see #1923
  lam <- 3
  prep <- structure(list(ndraws = 200L, nobs = 1L), class = "brmsprep")
  prep$dpars <- list(mu = matrix(rep(lam, 200), ncol = 1))
  prep$family <- poisson()
  prep$data <- list(Y = 2, lb = 2, ub = 6)
  set.seed(1234)
  pit <- brms:::posterior_predict_poisson(1, prep, output = "pit")
  expect_true(all(pit >= 0 & pit <= 1))

  # the per-value intervals [F(y-1), F(y)] must tile [0, 1]
  set.seed(1234)
  cdf <- sapply(1:6, function(y) {
    brms:::pp_cdf(y, "pois", lb = 2, ub = 6, randomized = FALSE,
                  int_response = TRUE, lambda = lam)
  })
  expect_equal(cdf[1], 0)
  expect_equal(cdf[6], 1)
})

test_that("non-random posterior_predict outputs are not rounded", {
  # check_discrete_trunc_bounds() rounds predicted responses, which would
  # collapse probabilities and densities to 0 or 1; see #1923
  prep <- structure(list(ndraws = 4L, nobs = 2L), class = "brmsprep")
  prep$dpars <- list(mu = matrix(3, nrow = 4, ncol = 2))
  prep$family <- poisson()
  prep$family$fun <- "poisson"
  prep$data <- list(Y = c(2, 3), lb = c(2, 2), ub = c(6, 6))
  dens <- brms:::posterior_predict.brmsprep(prep, output = "density")
  expect_false(all(dens %in% c(0, 1)))
  expect_equal(
    dens[1, 1],
    dpois(2, 3) / (ppois(6, 3) - ppois(1, 3))
  )
})
