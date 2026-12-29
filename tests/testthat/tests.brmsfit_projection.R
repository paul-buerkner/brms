context("Tests for as_brmsfit() of projpred objects")

skip_on_cran()
skip_if_not_installed("projpred", "3.1.0")

SM <- suppressMessages
SW <- suppressWarnings

set.seed(1234)
N <- 60
dat <- data.frame(
  y = rnorm(N), count = rpois(N, 2), prop = rbinom(N, 5, 0.5),
  bin = rbinom(N, 1, 0.5), time = rexp(N) + 0.1,
  ord = factor(sample(1:3, N, TRUE), ordered = TRUE),
  cat = factor(sample(c("a", "b", "c"), N, TRUE)),
  x1 = rnorm(N), x2 = rnorm(N), z = runif(N), m = sample(0:3, N, TRUE),
  size = rep(5:6, length.out = N), w = runif(N, 0.5, 2),
  censored = rep(0:1, length.out = N),
  f = factor(rep(c("u", "v w, x"), length.out = N)),
  g = factor(rep(c("a b", "c, d", "e", "f"), each = N / 4))
)
newdat <- dat[c(2, 20, 40), ]

# create a reference model without running Stan
# the draws are random, because the tests only compare brms with projpred
ref_fit <- function(formula, family = gaussian(), ndraws = 200) {
  fit <- SW(brm(formula, data = dat, family = family, empty = TRUE))
  pars <- unlist(brms:::projection_pars(fit), use.names = FALSE)
  pars <- gsub(" ", ".", pars)
  draws <- matrix(runif(ndraws * length(pars), 0.2, 0.6), nrow = ndraws)
  colnames(draws) <- pars
  for (simplex in c("^simo_", "^sbhaz")) {
    take <- grepl(simplex, pars)
    draws[, take] <- draws[, take] / rowSums(draws[, take, drop = FALSE])
  }
  if (is_ordinal(family(fit))) {
    draws[, "b_Intercept[2]"] <- draws[, "b_Intercept[1]"] + 1
    draws <- cbind(draws, disc = 1)
  }
  fit$fit <- brms:::projection_stanfit(
    draws, chain = rep(1:2, each = ndraws / 2), approach = "reference"
  )
  fit
}

# project the reference model onto a submodel
# @param lost extra variation of latent projections, which brms does not have
project <- function(fit, terms, ndraws = 20, lost = "none", ...) {
  old_options <- options(projpred.latent_lost = lost)
  on.exit(options(old_options))
  SW(SM(projpred::project(
    fit, predictor_terms = terms, ndraws = ndraws, seed = 1, ...
  )))
}

# expect the same results from brms and projpred
expect_projpred_results <- function(fit, prj, newdata = NULL, info = NULL) {
  expect_is(fit, "brmsfit_projection")
  pred <- SM(projpred::proj_linpred(prj, transform = TRUE, integrated = FALSE))
  expect_equivalent(log_lik(fit), unclass(pred$lpd), info = info)
  epred <- SM(projpred::proj_epred(prj, newdata = newdata))
  expect_equivalent(
    as.vector(posterior_epred(fit, newdata = newdata)), as.vector(epred),
    info = info
  )
}

test_that("as_brmsfit() works for traditional projections", {
  fits <- list(
    gaussian = ref_fit(y | weights(w) ~ x1 * f + x2),
    bernoulli = ref_fit(bin ~ x1 + I(x1^2) + x2, bernoulli()),
    poisson = ref_fit(count ~ x1 + x2 + offset(log(w)), poisson()),
    negbinomial = ref_fit(count ~ x1 + x2, negbinomial("sqrt"))
  )
  terms <- list(gaussian = c("x1", "f", "x1:f"), bernoulli = c("x1", "I(x1^2)"))
  for (i in names(fits)) {
    prj <- project(fits[[i]], terms[[i]] %||% "x1")
    fit <- SW(as_brmsfit(prj))
    expect_projpred_results(fit, prj, info = i)
    expect_projpred_results(fit, prj, newdata = newdat, info = i)
  }

  # brms predicts the number of successes and projpred the proportion
  prj <- project(ref_fit(prop | trials(size) ~ x1 + x2, binomial()), "x1")
  fit <- SW(as_brmsfit(prj))
  expect_equivalent(
    posterior_epred(fit) / rep(dat$size, each = 20),
    unclass(projpred::proj_epred(prj))
  )
  expect_output(print(fit), "projection(traditional)", fixed = TRUE)
})

test_that("as_brmsfit() works for latent projections", {
  fits <- list(
    gaussian = ref_fit(time | trunc(lb = 0) ~ x1 + x2),
    se = ref_fit(y | se(w, sigma = FALSE) ~ x1 + x2),
    bernoulli = ref_fit(bin ~ x1 + x2, bernoulli()),
    poisson = ref_fit(count ~ x1 + x2 + offset(log(w)), poisson()),
    hurdle_negbinomial = ref_fit(count ~ x1 + x2, hurdle_negbinomial()),
    zero_inflated_poisson = ref_fit(count ~ x1 + x2, zero_inflated_poisson()),
    # the reference model has no draws of a fixed 'shape'
    negbinomial = ref_fit(bf(count ~ x1 + x2, shape = 3), negbinomial()),
    lognormal = ref_fit(time | cens(censored) ~ x1 + x2, lognormal()),
    weibull = ref_fit(time | cens(censored) ~ x1 + x2, weibull()),
    cumulative = ref_fit(ord ~ x1 + x2, cumulative())
  )
  for (i in names(fits)) {
    prj <- project(fits[[i]], "x1", latent = TRUE)
    fit <- SW(as_brmsfit(prj))
    expect_projpred_results(fit, prj, info = i)
  }
  expect_output(print(fit), "projection(latent)", fixed = TRUE)

  # compare only the log likelihood, because projpred has no comparable mean
  # predictions for these models
  fits <- list(
    binomial = ref_fit(prop | trials(size) ~ x1 + x2, beta_binomial()),
    cox = ref_fit(time | cens(censored) ~ x1 + x2, cox())
  )
  # change the stored baseline hazard, which the submodel has to use
  fits$cox$basis$bhaz$basis_matrix <- splines2::mSpline(
    dat$time, df = 5, intercept = TRUE, Boundary.knots = c(0, 10)
  )
  for (i in names(fits)) {
    prj <- project(fits[[i]], "x1", latent = TRUE)
    fit <- SW(as_brmsfit(prj))
    lpd <- projpred::proj_linpred(prj, transform = TRUE, integrated = FALSE)$lpd
    expect_equivalent(log_lik(fit), unclass(lpd), info = i)
  }
})

test_that("as_brmsfit() mentions the extra variation of projpred", {
  fit_ref <- ref_fit(count ~ x1 + x2, poisson())
  prj <- project(fit_ref, "x1", latent = TRUE, lost = "draws")
  expect_message(as_brmsfit(prj, loo = FALSE), "projpred adds extra variation")
})

test_that("as_brmsfit() works for special terms", {
  # the levels of 'f' and 'g' have special characters
  fit_ref <- ref_fit(y ~ x1 + s(z, k = 5) + (f | g))
  # change the signs of the spline basis, as another machine can do
  trans <- fit_ref$basis$dpars$mu$sm[[1]]$re[[1]]$trans.U
  fit_ref$basis$dpars$mu$sm[[1]]$re[[1]]$trans.U <- -trans
  prj <- project(fit_ref, c("s(z, k = 5)", "(f | g)"))
  fit <- SW(as_brmsfit(prj))
  expect_projpred_results(fit, prj)
  expect_projpred_results(fit, prj, newdata = newdat)
  pars <- c("sds_sz_1", "sd_g__fvwx", "cor_g__Intercept__fvwx",
            "r_g[a.b,Intercept]", "r_g[c,.d,fvwx]")
  expect_true(all(pars %in% variables(fit)))

  fit_ref <- ref_fit(y ~ mo(m) * x1 + x2)
  prj <- project(fit_ref, c("mo(m)", "mo(m):x1"))
  fit <- SW(as_brmsfit(prj))
  expect_projpred_results(fit, prj)
  expect_projpred_results(fit, prj, newdata = newdat)
  expect_equivalent(
    rowSums(as.matrix(fit, variable = "^simo_mom1", regex = TRUE)), rep(1, 20)
  )

  fit_ref <- ref_fit(ord ~ x1 + x2 + (1 | f), cumulative())
  prj <- project(fit_ref, c("x1", "(1 | f)"), ndraws = 4)
  expect_projpred_results(as_brmsfit(prj, loo = FALSE), prj)

  fit_ref <- ref_fit(cat ~ x1 + x2 + (1 | f), categorical())
  prj <- project(fit_ref, c("x1", "(1 | f)"), ndraws = 4)
  fit <- as_brmsfit(prj, loo = FALSE)
  expect_projpred_results(fit, prj)
  # the terms of all categories are correlated
  expect_true("cor_f__mub_Intercept__muc_Intercept" %in% variables(fit))
})

test_that("as_brmsfit() keeps the chains of the reference model", {
  fit_ref <- ref_fit(y ~ x1 + x2)
  prj <- project(fit_ref, "x1", ndraws = 21)
  fit <- SW(as_brmsfit(prj))
  expect_equal(nchains(fit), 2)
  expect_equal(ndraws(fit), 20)
  # the first 10 projected draws belong to the first chain
  expect_equivalent(as.array(fit)[, 1, "b_x1"], as.matrix(prj)[1:10, "b_x1"])
})

test_that("as_brmsfit() works for the output of varsel()", {
  fit_ref <- ref_fit(y ~ x1 + x2)
  vs <- SW(projpred::varsel(fit_ref, verbose = FALSE, seed = 1))
  fit <- SW(as_brmsfit(vs, nterms = 1))
  expect_equal(ndraws(fit), ndraws(fit_ref))
  expect_equal(labels(terms(formula(fit)$formula)), vs$predictor_ranking[1])
  fit <- SW(as_brmsfit(vs, nterms = 1, ndraws = 40))
  expect_equal(ndraws(fit), 40)

  # the submodel with all terms is the reference model
  expect_message(fit <- SW(as_brmsfit(vs, nterms = 2)),
                 "returns the reference model")
  expect_equal(as_draws_matrix(fit), as_draws_matrix(fit_ref))
})

test_that("loo() of a brmsfit_projection uses the reference model weights", {
  fit_ref <- ref_fit(y ~ x1 + x2)
  prj <- project(fit_ref, "x1", ndraws = 50)
  fit <- SW(as_brmsfit(prj))
  loo <- loo(fit)
  ll_ref <- log_lik(fit_ref, draw_ids = which(!is.na(prj$cl_ref)))
  r_eff <- SW(loo::relative_eff(exp(ll_ref), chain_id = rep(1:2, each = 25)))
  psis <- SW(loo::psis(-ll_ref, r_eff = r_eff))
  lw <- weights(psis)
  elpd <- log(colSums(exp(log_lik(fit) + lw)))
  expect_equivalent(loo$pointwise[, "elpd_loo"], elpd)
  expect_equivalent(
    SW(SM(loo_epred(fit)))[, 1], colSums(posterior_epred(fit) * exp(lw))
  )
  expect_output(print(loo), "does not account for the selection")

  # compare the reference model with the submodel
  loos <- SW(loo(fit_ref, fit))
  expect_equal(loos$loos$fit$pointwise, loo$pointwise)
  expect_equal(names(model_weights(fit_ref, fit, weights = "loo")),
               c("fit_ref", "fit"))
})

test_that("functions that need posterior draws stop for a brmsfit_projection", {
  fit_ref <- ref_fit(y ~ x1 + x2)
  fit <- SW(as_brmsfit(project(fit_ref, "x1")))
  msg <- "not available for projected draws"
  expect_error(loo(fit, newdata = newdat), msg)
  expect_error(loo_subsample(fit), msg)
  expect_error(model_weights(fit_ref, fit), msg)
  expect_error(kfold(fit), msg)
  expect_error(update(fit), msg)
  expect_error(bridge_sampler(fit), msg)
  expect_error(projpred::get_refmodel(fit), msg)
})

test_that("as_brmsfit() stops for unsupported projections", {
  fit_ref <- ref_fit(y ~ x1 + x2)
  prj <- project(fit_ref, "x1", nclusters = 5)
  expect_error(as_brmsfit(prj), "Clustered projections are not supported")
  vs <- structure(list(refmodel = prj$refmodel), class = "vsel")
  expect_error(as_brmsfit(vs, nclusters = 5), "'ndraws' instead of 'nclusters'")
  prj <- project(fit_ref, "x1", ndraws = 1)
  expect_error(as_brmsfit(prj), "at least one projected draw")
  prj$refmodel$fit <- NULL
  expect_error(as_brmsfit(prj), "has to be a 'brmsfit'")
  prj$refmodel$fit <- SW(brm(mvbind(y, time) ~ x1, dat, empty = TRUE))
  expect_error(as_brmsfit(prj), "Multivariate models are not supported")
  prj$refmodel$fit <- brm(y ~ x1, dat, student(), empty = TRUE)
  expect_error(as_brmsfit(prj), "Family 'student' is not supported")
  prj$refmodel$fit <- brm(y | cens(censored) ~ x1, dat, empty = TRUE)
  expect_error(as_brmsfit(prj), "'cens' are not supported")

  # brms and projpred use different names for the levels of 'f:g'
  prj <- project(ref_fit(y ~ x1 + (1 | f:g)), "(1 | f:g)")
  expect_error(as_brmsfit(prj), "Some terms of the submodel are not supported")
})
