test_that("bayes_factor warns about unmatched flat coefficient priors", {
  dat <- data.frame(y = c(1, 4, 2, 3), x = 1:4, z = c(0, 0, 1, 1))
  fit <- function(formula, prior = NULL) {
    out <- brm(formula, data = dat, prior = prior, empty = TRUE)
    out$criteria$marglik <- structure(list(logml = -5), class = "bridge")
    out
  }

  null <- fit(y ~ 1)
  flat <- fit(y ~ x)
  proper <- set_prior("normal(0, 1)", class = "b")
  warning_text <- "different coefficients with improper flat priors"
  expect_warning(out <- bayes_factor(flat, null), warning_text)
  expect_equal(out$bf, 1)
  expect_no_warning(bayes_factor(flat, flat))
  expect_no_warning(bayes_factor(fit(y ~ x + z, proper), null))
  expect_no_warning(bayes_factor(fit(y ~ x, set_prior("", lb = 0, ub = 1)), null))

  partial <- fit(y ~ x + z, set_prior("normal(0, 1)", coef = "z"))
  expect_no_warning(bayes_factor(partial, flat))
  expect_warning(bayes_factor(partial, null), warning_text)
  expect_warning(
    bayes_factor(fit(y ~ x, set_prior("", lb = 0)), null), warning_text
  )

  sigma_formula <- bf(y ~ 1, sigma ~ x)
  expect_warning(bayes_factor(fit(sigma_formula), flat), warning_text)
  sigma_prior <- set_prior("normal(0, 1)", dpar = "sigma")
  expect_no_warning(bayes_factor(fit(sigma_formula, sigma_prior), null))
  expect_warning(
    bayes_factor(fit(y ~ x, set_prior("", lb = -Inf, ub = Inf)), null), warning_text
  )
})
