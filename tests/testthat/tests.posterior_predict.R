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

test_that("posterior_predict for cox models matches the survival function", {
  skip_if_not_installed("splines2")
  set.seed(1234)
  ns <- 20
  basis <- brms:::bhaz_basis_matrix(
    rexp(50), args = list(df = 5, intercept = TRUE)
  )
  upper_knot <- attr(basis, "Boundary.knots")[2]
  sbhaz <- matrix(runif(ns * 5), ns, 5)
  mu <- exp(rnorm(ns, log(0.5), 0.5))
  prep <- structure(list(ndraws = ns, nobs = 2), class = "brmsprep")
  prep$dpars <- list(mu = cbind(mu, mu))
  # the first observation is in the second group of the baseline hazard
  prep$bhaz <- list(
    basis = basis, sbhaz = list(sbhaz / 2, sbhaz), Jgrbhaz = c(2, 1)
  )
  pp <- function(..., i = 1) {
    brms:::posterior_predict_cox(i, prep = prep, ...)
  }
  h <- 1e-5 * upper_knot
  for (tail in c("constant", "loglinear")) {
    prep$bhaz$tail <- tail
    surv <- function(t) exp(-mu * cbhaz_cox_ref(t, sbhaz, basis, tail))
    # the survival probabilities of the random draws are uniform
    set.seed(1)
    unif <- runif(ns)
    set.seed(1)
    pred <- pp()
    expect_true(any(pred > upper_knot))
    expect_equal(surv(pred), unif, tolerance = 1e-8)
    quant <- pp(output = "quantile", p = 0.3)
    expect_equal(surv(quant), rep(0.7, ns), tolerance = 1e-8)
    expect_equal(
      pp(output = "quantile", p = log(0.7), lower.tail = FALSE, log.p = TRUE),
      quant
    )
    # times before and after the last knot
    for (k in c(0.5, 1.5)) {
      time <- rep(k * upper_knot, ns)
      expect_equal(pp(output = "probability", q = time), 1 - surv(time))
      dens <- (surv(time - h) - surv(time + h)) / (2 * h)
      expect_equal(pp(output = "density", q = time), dens, tolerance = 1e-5)
    }
  }
  expect_true(all(pp(output = "density", q = -1) == 0))
  # the default of 'q' is the observed time
  prep$data$Y <- c(upper_knot, NA)
  expect_equal(pp(output = "pit"), pp(output = "pit", q = upper_knot))
  expect_true(all(is.na(pp(output = "pit", i = 2))))
})

test_that("posterior_predict for truncated cox models conditions on bounds", {
  skip_if_not_installed("splines2")
  set.seed(1234)
  ns <- 20
  basis <- brms:::bhaz_basis_matrix(
    rexp(50), args = list(df = 5, intercept = TRUE)
  )
  upper_knot <- attr(basis, "Boundary.knots")[2]
  sbhaz <- matrix(runif(ns * 5), ns, 5)
  mu <- exp(rnorm(ns, log(0.5), 0.5))
  lb <- upper_knot / 4
  ub <- upper_knot * 1.2
  prep <- structure(list(ndraws = ns, nobs = 1), class = "brmsprep")
  prep$dpars <- list(mu = cbind(mu))
  prep$data <- list(lb = lb, ub = ub)
  prep$bhaz <- list(basis = basis, sbhaz = list(sbhaz), Jgrbhaz = 1)
  pp <- function(...) brms:::posterior_predict_cox(1, prep = prep, ...)
  h <- 1e-5 * upper_knot
  for (tail in c("constant", "loglinear")) {
    prep$bhaz$tail <- tail
    cbhaz <- function(t) cbhaz_cox_ref(rep_len(t, ns), sbhaz, basis, tail)
    prep$bhaz$cbhaz_lb <- cbind(cbhaz(lb))
    prep$bhaz$cbhaz_ub <- cbind(cbhaz(ub))
    surv <- function(t) exp(-mu * cbhaz(t))
    cdf <- function(t) (surv(lb) - surv(t)) / (surv(lb) - surv(ub))
    # the CDF values of the random draws are uniform
    set.seed(1)
    unif <- runif(ns)
    set.seed(1)
    expect_equal(cdf(pp()), unif, tolerance = 1e-6)
    quant <- pp(output = "quantile", p = 0.99)
    expect_true(any(quant > upper_knot))
    expect_equal(cdf(quant), rep(0.99, ns), tolerance = 1e-6)
    expect_equal(
      pp(output = "quantile", p = log(0.01), lower.tail = FALSE, log.p = TRUE),
      quant
    )
    # times before and after the last knot
    for (time in upper_knot * c(0.5, 1.1)) {
      expect_equal(pp(output = "probability", q = time), cdf(time))
      expect_equal(
        pp(output = "probability", q = time, lower.tail = FALSE, log.p = TRUE),
        log1p(-cdf(time))
      )
      ldens <- log((cdf(time + h) - cdf(time - h)) / (2 * h))
      dens <- pp(output = "density", q = time)
      expect_equal(log(dens), ldens, tolerance = 1e-5)
      expect_equal(pp(output = "density", q = time, log = TRUE), log(dens))
    }
  }
  # times outside the bounds
  expect_true(all(pp(output = "pit", q = lb / 2) == 0))
  expect_true(all(pp(output = "pit", q = 2 * ub) == 1))
  expect_true(all(pp(output = "density", q = lb / 2) == 0))
  expect_true(all(pp(output = "density", q = 2 * ub) == 0))
  # only a lower bound
  prep$data$ub <- Inf
  prep$bhaz$cbhaz_ub <- NULL
  expect_equal(pp(output = "pit", q = ub), 1 - surv(ub) / surv(lb))
})

test_that("prepare_predictions of cox models evaluates the bounds", {
  skip_if_not_installed("splines2")
  set.seed(1234)
  data <- data.frame(y = rexp(30) + 1, x = 0, g = rep(c("a", "b"), 15))
  data$y2 <- data$y + 1
  data$cens <- rep(c(0, 2), 15)
  bform <- bf(
    y | cens(cens, y2) + trunc(lb = y / 2, ub = y + 2) +
      bhaz(gr = g, tail = "loglinear") ~ x,
    family = brmsfamily("cox")
  )
  fit <- brm(bform, data = data, empty = TRUE)
  basis <- standata(fit)$Zbhaz
  K <- ncol(basis)
  sbhaz <- list(a = matrix(runif(4 * K), 4), b = matrix(runif(4 * K), 4))
  draws <- cbind(sbhaz$a, sbhaz$b)
  colnames(draws) <- c(
    paste0("sbhaz[a,", 1:K, "]"), paste0("sbhaz[b,", 1:K, "]")
  )
  # observations in the second group, with bounds before and after the last knot
  y <- attr(basis, "Boundary.knots")[2] * c(0.5, 3)
  newdata <- data.frame(y, y2 = 1.1 * y, cens = 2, x = 0, g = "b")
  sdata <- standata(fit, newdata = newdata)
  bframe <- brms:::brmsframe(fit$formula, data = fit$data)
  prep <- brms:::prepare_predictions_bhaz(
    bframe$dpars$mu, posterior::as_draws_matrix(draws), sdata
  )
  for (b in c("lb", "ub", "rcens")) {
    for (i in 1:2) {
      cbhaz <- cbhaz_cox_ref(
        rep(sdata[[b]][i], 4), sbhaz$b, basis, "loglinear"
      )
      expect_equivalent(prep[[paste0("cbhaz_", b)]][, i], cbhaz)
    }
  }
})

test_that("cox predictions use the groups and the tail rule of 'bhaz'", {
  skip_if_not_installed("splines2")
  set.seed(1234)
  data <- data.frame(y = rexp(30), x = rnorm(30), g = rep(c("a", "b"), 15))
  fit <- brm(y | bhaz(gr = g, tail = "loglinear") ~ x, data = data,
             family = brmsfamily("cox"), empty = TRUE)
  basis <- standata(fit)$Zbhaz
  K <- ncol(basis)
  sbhaz <- list(a = matrix(runif(4 * K), 4), b = matrix(runif(4 * K), 4))
  draws <- cbind(sbhaz$a, sbhaz$b)
  colnames(draws) <- c(
    paste0("sbhaz[a,", 1:K, "]"), paste0("sbhaz[b,", 1:K, "]")
  )
  draws <- posterior::as_draws_matrix(draws)
  # one new observation in group 'b', after the last knot
  time <- 2 * attr(basis, "Boundary.knots")[2]
  newdata <- data.frame(y = c(0.5, time, 1.5), x = 0, g = c("a", "b", "a"))
  sdata <- standata(fit, newdata = newdata)
  bframe <- brms:::brmsframe(fit$formula, data = fit$data)
  prep_bhaz <- function(...) {
    brms:::prepare_predictions_bhaz(bframe$dpars$mu, draws, sdata, ...)
  }
  cbhaz <- function(tail, t = time) {
    cbhaz_cox_ref(rep(t, 4), sbhaz$b, basis, tail)
  }
  expect_equivalent(prep_bhaz()$cbhaz[, 2], cbhaz("loglinear"))
  h <- 1e-5 * time
  bhaz <- (cbhaz("loglinear", time + h) - cbhaz("loglinear", time - h)) / (2 * h)
  expect_equivalent(prep_bhaz()$bhaz[, 2], bhaz, tolerance = 1e-5)
  # argument 'tail' replaces the rule of 'bhaz'
  expect_equivalent(prep_bhaz(tail = "constant")$cbhaz[, 2], cbhaz("constant"))
  expect_error(prep_bhaz(tail = "none"), "should be one of")
  expect_error(prep_bhaz(horizon = -1), "Argument 'horizon' must be positive")
  expect_error(prep_bhaz(nnodes = 0), "Argument 'nnodes' must be positive")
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

test_that("posterior_predict uses one value of q per observation", {
  skip_on_cran()
  fit1 <- brms:::rename_pars(brms:::brmsfit_example1)
  fit3 <- brms:::rename_pars(brms:::brmsfit_example3)
  fit6 <- brms:::rename_pars(brms:::brmsfit_example6)

  # q gives the same results as a model with q as its response
  preps <- list(
    prepare_predictions(fit3), prepare_predictions(fit6, resp = "volume")
  )
  for (prep in preps) {
    prep_q <- prep
    prep_q$data$Y <- rev(prep$data$Y)
    for (output in c("probability", "density")) {
      expect_equal(
        posterior_predict(prep, output = output, q = prep_q$data$Y),
        posterior_predict(prep_q, output = output)
      )
    }
  }

  # autocorrelation terms sort the observations internally
  newdata <- fit1$data[c(21:40, 1:20), ]
  prep <- prepare_predictions(fit1, newdata = newdata)
  for (sort in c(FALSE, TRUE)) {
    expect_equal(
      posterior_predict(prep, output = "density", q = newdata$count,
                        sort = sort),
      posterior_predict(prep, output = "density", sort = sort)
    )
  }

  # with more than one response, only a single value is accepted
  q <- rep(2, nobs(fit6))
  expect_equivalent(
    posterior_predict(fit6, output = "probability", q = 2)[, , "count"],
    posterior_predict(fit6, output = "probability", q = q, resp = "count")
  )
  expect_error(
    posterior_predict(fit6, output = "density", q = q),
    "Argument 'q' must be a single value in models with more than one"
  )
  expect_error(
    posterior_predict(fit3, output = "pit", q = 1:3),
    "Argument 'q' must have length 1 or length 30"
  )
  # outputs other than probabilities and densities ignore q
  set.seed(1234)
  pp_q <- posterior_predict(fit6, output = "random", q = q)
  set.seed(1234)
  expect_equal(pp_q, posterior_predict(fit6, output = "random"))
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

test_that("mixed families randomize PIT only at their point masses", {
  cases <- list(
    hurdle_gamma = 0,
    hurdle_lognormal = 0,
    xbeta = c(0, 1),
    zero_inflated_beta = 0,
    zero_one_inflated_beta = c(0, 1),
    zero_inflated_asym_laplace = 0
  )
  for (name in names(cases)) {
    atoms <- cases[[name]]
    y <- c(atoms, 0.4)
    prep <- make_prep_location(
      ns = 3L, nobs = length(y), mu = 0.5, sigma = 0.6, Y = y,
      extra = list(
        shape = rep(2, 3), phi = rep(5, 3), kappa = rep(0.2, 3),
        quantile = rep(0.4, 3), hu = c(0.1, 0.2, 0.3),
        zi = c(0.1, 0.2, 0.3), zoi = c(0.2, 0.4, 0.6),
        coi = c(0.4, 0.5, 0.6)
      )
    )
    prep$family <- brmsfamily(name)
    prep$family$fun <- name
    prep$dpars <- prep$dpars[prep$family$dpars]

    set.seed(2018)
    cdf <- posterior_predict(prep, output = "probability", cores = 1)
    set.seed(2019)
    expect_identical(
      posterior_predict(prep, output = "probability", cores = 1),
      cdf, info = name
    )
    atom_idx <- seq_along(atoms)
    mass <- posterior_predict(prep, output = "density", cores = 1)
    mass <- mass[, atom_idx, drop = FALSE]
    expect_true(all(mass > 0), info = name)

    set.seed(2019)
    v <- runif(length(atoms))
    expected <- cdf
    expected[, atom_idx] <- cdf[, atom_idx, drop = FALSE] - mass +
      sweep(mass, 2, v, "*")

    set.seed(2019)
    pit <- posterior_predict(prep, output = "pit", cores = 1)
    expect_equal(pit, expected, info = name)
    expect_identical(pit[, length(y)], cdf[, length(y)], info = name)

    set.seed(2019)
    upper_log <- posterior_predict(
      prep, output = "pit", lower.tail = FALSE, log.p = TRUE, cores = 1
    )
    expect_equal(upper_log, log1p(-expected), info = name)
  }
})

test_that("randomized mixed PIT respects the truncation interval", {
  prep <- make_prep_location(
    ns = 3L, nobs = 3L, mu = 0.5, sigma = 0.6, Y = rep(0, 3),
    extra = list(zi = c(0.1, 0.2, 0.3), quantile = rep(0.4, 3))
  )
  prep$family <- zero_inflated_asym_laplace()
  prep$family$fun <- "zero_inflated_asym_laplace"
  prep$data$lb <- c(-1, 0, -1)
  prep$data$ub <- c(1, 1, 0)

  cdf <- posterior_predict(prep, output = "probability", cores = 1)
  expect_equal(cdf[, 2], rep(0, 3))
  expect_equal(cdf[, 3], rep(1, 3))
  keep <- c(1L, 3L)
  mass <- posterior_predict(prep, output = "density", cores = 1)[, keep]
  set.seed(2019)
  expected <- cdf
  expected[, keep] <- cdf[, keep] - mass + sweep(mass, 2, runif(2), "*")

  set.seed(2019)
  pit <- posterior_predict(prep, output = "pit", cores = 1)
  expect_equal(pit, expected)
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

test_that("cox models select the draws of sbhaz by response and group", {
  skip_if_not_installed("splines2")
  set.seed(1234)
  # as patterns, 'y' matches 'y2', and 'a{2}' matches 'aa'
  data <- data.frame(y = rexp(20), y2 = 0.2 + rexp(20), g = c("a{2}", "aa"))
  bform <- bf(y ~ 1, family = brmsfamily("cox")) +
    bf(y2 | bhaz(gr = g) + trunc(lb = 0.1) ~ 1, family = brmsfamily("cox")) +
    set_rescor(FALSE)
  # brm() adds the group levels to the family
  fit <- brm(bform, data = data, empty = TRUE)
  sdata <- standata(fit)
  bframe <- brms:::brmsframe(fit$formula, data = fit$data)
  draws <- matrix(runif(30), nrow = 2)
  colnames(draws) <- c(
    paste0("sbhaz_y[", 1:5, "]"), paste0("sbhaz_y2[a{2},", 1:5, "]"),
    paste0("sbhaz_y2[aa,", 1:5, "]")
  )
  prep <- lapply(bframe$terms, function(x) {
    brms:::prepare_predictions_bhaz(
      x$dpars$mu, posterior::as_draws_matrix(draws), sdata
    )
  })
  expect_equivalent(prep$y$bhaz, tcrossprod(draws[, 1:5], sdata$Zbhaz_y))
  expect_equivalent(prep$y$cbhaz, tcrossprod(draws[, 1:5], sdata$Zcbhaz_y))
  expect_true(any(sdata$Zcbhaz_lb_y2 > 0))
  aa <- data$g == "aa"
  for (v in c("bhaz", "cbhaz", "cbhaz_lb")) {
    Z <- sdata[[paste0("Z", v, "_y2")]]
    expect_equivalent(prep$y2[[v]][, !aa], tcrossprod(draws[, 6:10], Z[!aa, ]))
    expect_equivalent(prep$y2[[v]][, aa], tcrossprod(draws[, 11:15], Z[aa, ]))
  }
})
