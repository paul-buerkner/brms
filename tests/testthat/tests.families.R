context("Tests for family functions")

test_that("family functions returns expected results", {
  expect_equal(student(identity)$link, "identity")
  expect_equal(student()$link, "identity")
  expect_equal(bernoulli(logit)$link, "logit")
  expect_error(bernoulli("sqrt"), "bernoulli")
  expect_equal(negbinomial(sqrt)$link, "sqrt")
  expect_error(negbinomial(inverse), "inverse")
  expect_equal(geometric(identity)$link, "identity")
  expect_error(geometric("inv"), "geometric")
  expect_equal(exponential(log)$link, "log")
  expect_error(exponential("cloglog"), "exponential")
  expect_equal(weibull()$family, "weibull")
  expect_error(weibull(sqrt), "weibull")
  expect_equal(Beta("probit")$link, "probit")
  expect_error(Beta("1/mu^2"), "beta")
  expect_equal(hurdle_poisson()$link, "log")
  expect_equal(hurdle_negbinomial(log)$link, "log")
  expect_error(hurdle_negbinomial("inverse"), "hurdle_negbinomial")
  expect_equal(hurdle_gamma()$family, "hurdle_gamma")
  expect_error(hurdle_gamma(sqrt), "hurdle_gamma")
  expect_equal(zero_inflated_poisson(log)$link, "log")
  expect_error(zero_inflated_poisson(list(1)), "zero_inflated_poisson")
  expect_equal(zero_inflated_negbinomial("log")$link, "log")
  expect_error(zero_inflated_negbinomial("logit"),
               "zero_inflated_negbinomial")
  expect_equal(zero_inflated_beta(logit)$family,
               "zero_inflated_beta")
  expect_equivalent(zero_inflated_binomial()$link_zi, "logit")
  expect_error(zero_inflated_binomial(y~x), "zero_inflated_binomial")
  expect_equal(categorical()$link, "logit")
  expect_error(categorical(probit), "probit")
  expect_equal(cumulative(cauchit)$family, "cumulative")
  expect_equal(sratio(probit_approx)$link, "probit_approx")
  expect_equal(cratio("cloglog")$family, "cratio")
  expect_equal(acat(cloglog)$link, "cloglog")
  expect_equal(brmsfamily("gaussian", inverse)$link, "inverse")
  expect_equal(brmsfamily("geometric", "identity")$family, "geometric")
  expect_equal(brmsfamily("zi_poisson")$link_zi, "logit")

  expect_error(weibull(link_shape = "logit"),
               "'logit' is not a supported link for parameter 'shape'")
  expect_error(weibull(link_shape = c("log", "logit")),
               "Cannot coerce 'alink' to a single character value")

  expect_equal(beta_binomial()$link, "logit")
  expect_equal(beta_binomial('probit')$link, "probit")
  expect_equal(beta_binomial()$link_phi, "log")
  expect_error(beta_binomial('log'))
  expect_error(beta_binomial(link_phi = 'logit'))
  expect_equal(zero_inflated_beta_binomial()$link, "logit")
  expect_equal(zero_inflated_beta_binomial('probit')$link, "probit")
  expect_equal(zero_inflated_beta_binomial()$link_phi, "log")
  expect_equal(zero_inflated_beta_binomial()$link_zi, "logit")
  expect_equal(zero_inflated_beta_binomial(link_zi = "identity")$link_zi, "identity")
  expect_error(zero_inflated_beta_binomial('sqrt'))
  expect_error(zero_inflated_beta_binomial(link_phi = 'logit'))
  expect_error(zero_inflated_beta_binomial(link_zi = 'log'))
  expect_equal(hurdle_cumulative()$link, "logit")
  expect_equal(hurdle_cumulative('probit')$link, "probit")
  expect_equal(hurdle_cumulative('cauchit')$link, "cauchit")
  expect_equal(hurdle_cumulative()$link_hu, "logit")
  expect_equal(hurdle_cumulative()$link_disc, "log")
  expect_error(hurdle_cumulative(link = "log")$link)
  expect_error(hurdle_cumulative(link_hu = "probit")$link_hu)
  expect_error(hurdle_cumulative(link_disc = "logit")$link_disc)
  expect_equal(xbeta()$link, "logit")
  expect_equal(xbeta("probit")$link, "probit")
  expect_equal(xbeta("cloglog")$link, "cloglog")
  expect_error(xbeta("1/mu"), "xbeta")
  expect_equal(xbeta(link_phi = "log")$link_phi, "log")
  expect_equal(xbeta(link_phi = "softplus")$link_phi, "softplus")
  expect_error(xbeta(link_phi = "sqrt")$link_phi, "sqrt")
  expect_equal(xbeta(link_kappa = "identity")$link_kappa, "identity")
  expect_equal(xbeta(link_kappa = "log")$link_kappa, "log")
  expect_equal(ordbeta()$link, "logit")
  expect_equal(ordbeta("logit")$link, "logit")
  expect_equal(ordbeta("probit")$link, "probit")
  expect_error(ordbeta("1/mu"), "ordbeta")
  expect_equal(ordbeta(link_phi = "log")$link_phi, "log")

  expect_equal(split_student()$family, "split_student")
  expect_equal(split_student()$link, "identity")
  expect_equal(split_student(log)$link, "log")
  expect_equal(split_student()$link_sigma, "log")
  expect_equal(split_student()$link_alpha, "identity")
  expect_equal(split_student()$link_nu, "logm1")
  expect_error(split_student("sqrt"), "split_student")
  expect_error(split_student(link_nu = "logit"))
})

test_that("print brmsfamily works correctly", {
    expect_output(print(weibull()), "Family: weibull \nLink function: log")
    expect_output(print(xbeta()), "Family: xbeta \nLink function: logit")
    expect_output(print(ordbeta()), "Family: ordbeta \nLink function: logit")
    expect_output(print(split_student()), "Family: split_student \nLink function: identity")
})

test_that("mixture returns expected results and errors", {
  mix <- mixture(gaussian, nmix = 3)
  expect_equal(brms:::family_names(mix), rep("gaussian", 3))
  mix <- mixture(gaussian, student, weibull, nmix = 3:1)
  expect_equal(
    brms:::family_names(mix),
    c(rep("gaussian", 3), rep("student", 2), "weibull")
  )
  expect_error(mixture(gaussian, "x"),
               "x is not a supported family")
  expect_error(mixture(poisson(), categorical()),
               "Some of the families are not allowed in mixture models")
  expect_error(mixture(cox, weibull),
               "Some of the families are not allowed in mixture models")
  expect_error(mixture(poisson, "cumulative"),
               "Cannot mix ordinal and non-ordinal families")
  expect_error(mixture(lognormal, exgaussian, poisson()),
               "Cannot mix families with real and integer support")
  expect_error(mixture(lognormal),
               "Expecting at least 2 mixture components")
  expect_error(mixture(poisson, binomial, order = "x"),
               "Argument 'order' is invalid")
  expect_true(is.na(mixture(gaussian, gaussian, refcat = NA)$refcat))
  expect_null(mixture(gaussian, gaussian)$refcat)
  expect_error(mixture(gaussian, gaussian, refcat = 1),
               "'refcat' can only be NULL or NA")
})

test_that("response interval is defined correctly", {
    expect_equal(xbeta()$closed, rep(TRUE, 2))
    expect_equal(xbeta()$ybounds, c(0, 1))
    expect_equal(xbeta()$type, "real")
    expect_equal(ordbeta()$closed, rep(TRUE, 2))
    expect_equal(ordbeta()$ybounds, c(0, 1))
    expect_equal(ordbeta()$type, "real")
    expect_equal(split_student()$closed, rep(NA, 2))
    expect_equal(split_student()$ybounds, c(-Inf, Inf))
    expect_equal(split_student()$type, "real")
})

test_that("distributional parameters are as expected", {
    expect_identical(xbeta()$dpars, c("mu", "phi", "kappa"))
    expect_identical(ordbeta()$dpars, c("mu", "phi", "xi", "kappa"))
    expect_identical(split_student()$dpars, c("mu", "sigma", "alpha", "nu"))
})

test_that("default priors are as expected", {
    expect_output(print(xbeta()$prior), "gamma\\(0.01, 0.01\\)")
    expect_output(print(xbeta()$prior), "student\\_t\\(3, 0, 2.5\\)")
})

test_that("correct stan code is used for advanced beta families", {
    expect_equal(xbeta()$include, "fun_xbeta.stan")
    expect_equal(ordbeta()$include, "fun_ordbeta.stan")
    expect_equal(split_student()$include, c("fun_logm1.stan", "fun_split_student.stan"))
})

