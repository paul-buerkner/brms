test_that("left and right censoring respect truncation on the same side", {
  prep <- structure(
    list(ndraws = 1, nobs = 4, family = gaussian()), class = "brmsprep"
  )
  prep$dpars <- list(mu = matrix(0, ncol = 4), sigma = 1)
  prep$data <- list(
    Y = rep(1, 4), cens = c(1, -1, 1, -1),
    lb = c(-5, 0.5, 0.5, -Inf), ub = c(2, 5, Inf, 2),
    weights = c(2, 1, 1, 1)
  )
  numerator <- c(
    pnorm(2) - pnorm(1), pnorm(1) - pnorm(0.5),
    pnorm(1, lower.tail = FALSE), pnorm(1)
  )
  denominator <- pnorm(prep$data$ub) - pnorm(prep$data$lb)
  expect_equal(
    vapply(1:4, log_lik_gaussian, numeric(1), prep = prep),
    prep$data$weights * log(numerator / denominator)
  )
})

test_that("censored count likelihoods keep the inclusive lower truncation bound", {
  prep <- structure(
    list(ndraws = 1, nobs = 3, family = poisson()), class = "brmsprep"
  )
  prep$dpars <- list(mu = matrix(2, nrow = 1, ncol = 3))
  prep$data <- list(Y = c(1, 1, 2), cens = c(-1, 1, 1), lb = c(1, 0, 0), ub = rep(2, 3))
  expect_equal(
    vapply(1:3, log_lik_poisson, numeric(1), prep = prep),
    log(c(dpois(1, 2) / sum(dpois(1:2, 2)), dpois(2, 2) / ppois(2, 2), 0))
  )
})

test_that("censored mixture likelihoods intersect each component with truncation", {
  prep <- structure(
    list(ndraws = 1, nobs = 2, family = mixture(gaussian, gaussian)),
    class = "brmsprep"
  )
  prep$dpars <- list(
    mu1 = matrix(-1, nrow = 1, ncol = 2), mu2 = matrix(1, nrow = 1, ncol = 2),
    sigma1 = 1, sigma2 = 1, theta = matrix(c(0.3, 0.7), nrow = 1)
  )
  prep$data <- list(
    Y = c(1, 1), cens = c(1, -1), lb = c(0.5, 0.5), ub = c(2, 2), weights = c(2, 1)
  )
  prob <- function(mu) {
    p <- pnorm(c(0.5, 1, 2), mean = mu)
    rev(diff(p)) / (p[3] - p[1])
  }
  expect_equal(
    vapply(1:2, log_lik_mixture, numeric(1), prep = prep),
    prep$data$weights * log(0.3 * prob(-1) + 0.7 * prob(1))
  )
})
