context("Tests for numeric helper functions")

test_that("log1m_exp is accurate for arguments close to zero", {
  # the naive log1p(-exp(x)) returns -Inf for all of these, because exp(x)
  # rounds to exactly 1 and log1p(-1) is -Inf
  x <- c(-1e-18, -1e-40, -5.489115e-85)
  expect_true(all(is.infinite(log1p(-exp(x)))))
  # for |x| this small, log(1 - exp(x)) equals log(-x) to full double precision
  expect_equal(brms:::log1m_exp(x), log(-x))
})

test_that("log1m_exp matches the naive form where the naive form is valid", {
  x <- c(-0.05, -0.5, -1, -5, -30)
  expect_equal(brms:::log1m_exp(x), log(1 - exp(x)))
})

test_that("log1m_exp follows the domain conventions of Stan", {
  # Stan's log1m_exp returns NaN for arguments >= 0
  expect_true(is.nan(brms:::log1m_exp(0)))
  expect_true(is.nan(brms:::log1m_exp(1)))
  expect_true(is.na(brms:::log1m_exp(NA)))
  # the shape of the input is preserved
  m <- matrix(c(-0.1, -2, -0.5, -3), nrow = 2)
  expect_equal(dim(brms:::log1m_exp(m)), c(2L, 2L))
})

test_that("log_diff_exp survives underflow of both arguments", {
  # exp() of either argument underflows to 0, so log(exp(x) - exp(y)) is -Inf
  expect_equal(log(exp(-800) - exp(-900)), -Inf)
  expect_equal(brms:::log_diff_exp(-800, -900), -800)
  expect_equal(brms:::log_diff_exp(-1e5, -2e5), -1e5)
  # a difference that is resolvable is still resolved
  expect_equal(brms:::log_diff_exp(-800, -800.5), -800 + log1p(-exp(-0.5)))
})

test_that("log_diff_exp matches the naive form where the naive form is valid", {
  x <- c(2, 0, -3, 10)
  y <- c(1, -1, -4, 9)
  expect_equal(brms:::log_diff_exp(x, y), log(exp(x) - exp(y)))
})

test_that("log_diff_exp follows the edge cases of Stan", {
  # equal arguments give log(0) rather than NaN
  expect_equal(brms:::log_diff_exp(3, 3), -Inf)
  expect_equal(brms:::log_diff_exp(-Inf, -Inf), -Inf)
  # a negative difference is undefined
  expect_true(is.nan(brms:::log_diff_exp(1, 2)))
  expect_true(is.nan(brms:::log_diff_exp(Inf, Inf)))
  expect_equal(brms:::log_diff_exp(0, -Inf), 0)
})

test_that("the log-scale helpers stay exact in the tails", {
  # each formed a probability or exp() before taking the log
  expect_equal(brms:::log_inv_logit(-800), -800)
  expect_equal(brms:::log1m_inv_logit(800), -800)
  expect_equal(brms:::log_inv_cloglog(-800), -800)
  expect_equal(brms:::log_inv_softit(-800), -800)
  x <- matrix(c(0, 800, 801), nrow = 1)
  expect_equal(brms:::log_softmax(x), x - 801 - log1p(exp(-1)))
})

test_that("trunc_mean_std_normal stays finite for bounds in the tails", {
  trunc_mean <- brms:::trunc_mean_std_normal
  expect_equal(trunc_mean(-1, 2),
               (dnorm(-1) - dnorm(2)) / (pnorm(2) - pnorm(-1)))
  # asymptotic series of the mean above 'a' for large 'a'
  a <- 30
  expect_equal(trunc_mean(c(a, -Inf), c(Inf, -a)),
               c(1, -1) * (a + 1 / a - 2 / a^3 + 10 / a^5), tolerance = 1e-8)
  expect_equal(trunc_mean(10, 12), -trunc_mean(-12, -10))
  expect_true(is.finite(trunc_mean(10, 12)))
  # matrices with bounds in both tails keep their dimensions
  lb <- matrix(c(-1, 5, 40, -Inf), 2)
  ub <- matrix(c(2, Inf, Inf, -40), 2)
  out <- trunc_mean(lb, ub)
  expect_equal(dim(out), c(2, 2))
  expect_equal(c(out), mapply(trunc_mean, c(lb), c(ub)))
})
