context("Tests for as_brmsfit() of projpred objects")

skip_on_cran()
skip_if_not_installed("projpred", "3.1.0")

SM <- suppressMessages
SW <- suppressWarnings

# Most latent tests compare the result with projpred's predictions without
# the lost signal. teardown() restores the option at the end of the file,
# also after an error.
old_opts_lost <- options(projpred.latent_lost = "none")
teardown(options(old_opts_lost))

# evaluate 'expr' with the option 'projpred.latent_lost' set to 'value'
with_latent_lost <- function(value, expr) {
  old_opts <- options(projpred.latent_lost = value)
  on.exit(options(old_opts))
  expr
}

# Reference model fit without Stan: an empty brmsfit with draws from the
# normal approximation of a GLM fit, in 'nchains' chains. The projections of
# the tests are GLM projections, so these tests do not compile a model.
# @param glm_formula formula of the GLM if it differs from 'formula'
# @param glm_weights name of the weights variable of the GLM
ref_fit_glm <- function(formula, data, family, ndraws = 400, nchains = 2,
                        seed = 1, glm_formula = formula, glm_weights = NULL) {
  set.seed(seed)
  fit <- SW(brm(formula, data = data, family = family, empty = TRUE))
  fam <- family(fit)$family
  glm_fam <- switch(fam,
    gaussian = gaussian(), poisson = poisson(), bernoulli = binomial(),
    binomial = binomial()
  )
  # glm() looks up 'weights' in 'data' first
  w <- if (is.null(glm_weights)) rep(1, nrow(data)) else data[[glm_weights]]
  data$.glm_weights <- w
  fit_glm <- glm(glm_formula, data = data, family = glm_fam,
                 weights = .glm_weights)
  cf <- coef(fit_glm)
  z <- matrix(rnorm(ndraws * length(cf)), ndraws)
  draws <- z %*% chol(vcov(fit_glm)) + rep(cf, each = ndraws)
  nms <- sub("^\\(Intercept\\)$", "Intercept", names(cf))
  colnames(draws) <- paste0("b_", brms:::rename(nms))
  if (fam == "gaussian") {
    df <- df.residual(fit_glm)
    sigma <- sqrt(sum(w * residuals(fit_glm)^2) / rchisq(ndraws, df))
    draws <- cbind(draws, sigma = sigma)
  }
  par_nms <- brms:::projection_par_names(fit)
  stopifnot(setequal(par_nms, colnames(draws)))
  fit$fit <- brms:::stanfit_from_draws(
    draws[, par_nms, drop = FALSE],
    chain = rep(seq_len(nchains), each = ndraws / nchains),
    model_name = "reference"
  )
  fit
}

# Reference model fit without Stan for families that glm() does not fit. The
# draws of 'cf' are normal with SD 0.1 around the given values, the draws of
# 'aux' log-normal. The tests compare the conversion with projpred, so the
# draws need not fit the data.
ref_fit_draws <- function(formula, data, family, cf, aux = NULL,
                          ndraws = 400, nchains = 2, seed = 1) {
  set.seed(seed)
  fit <- SW(brm(formula, data = data, family = family, empty = TRUE))
  draws <- vapply(cf, function(m) rnorm(ndraws, m, 0.1), numeric(ndraws))
  for (a in names(aux)) {
    draws <- cbind(draws, exp(rnorm(ndraws, log(aux[[a]]), 0.1)))
    colnames(draws)[ncol(draws)] <- a
  }
  par_nms <- brms:::projection_par_names(fit)
  stopifnot(setequal(par_nms, colnames(draws)))
  if (family(fit)$family == "cumulative") {
    # brms fits of ordinal models have the constant 'disc' draws
    draws <- cbind(draws, disc = 1)
    par_nms <- c(par_nms, "disc")
  }
  fit$fit <- brms:::stanfit_from_draws(
    draws[, par_nms, drop = FALSE],
    chain = rep(seq_len(nchains), each = ndraws / nchains),
    model_name = "reference"
  )
  fit
}

# rows 'keep' of the output of a projpred prediction function
sub_rows <- function(p, keep) {
  unname(unclass(p)[keep, , drop = FALSE])
}

# class of the LOO without validated search of a submodel
FIXED_TERMS_LOO_CLASS <- c("projpred_loo_fixed_terms", "psis_loo",
                           "importance_sampling_loo", "loo")

set.seed(201)
n <- 40
dat <- data.frame(
  x1 = rnorm(n), x2 = rnorm(n), x3 = rnorm(n),
  f = factor(sample(c("a", "b", "c"), n, replace = TRUE)),
  expo = runif(n, 0.5, 3), tr = sample(5:10, n, replace = TRUE),
  w = runif(n, 0.5, 2)
)
dat$y <- 1 + 0.8 * dat$x1 - 0.5 * dat$x2 + 0.6 * (dat$f == "b") + rnorm(n)
dat$cnt <- rpois(n, dat$expo * exp(0.2 + 0.5 * dat$x1))
dat$yb <- rbinom(n, 1, plogis(0.2 + 0.9 * dat$x1))
dat$ybin <- rbinom(n, dat$tr, plogis(0.5 * dat$x1))
dat$yo <- factor(cut(dat$x1 + rnorm(n), c(-Inf, -0.5, 0.5, Inf),
                     labels = FALSE), ordered = TRUE)
dat$ypos <- exp(0.3 + 0.5 * dat$x1 + rnorm(n, 0, 0.4))
dat$cc <- rep(c(0, 0, 1), length.out = n)
nd <- dat[1:7, ]
nd$x1 <- nd$x1 + 1
nd$expo <- nd$expo * 2

fit_gauss <- ref_fit_glm(y ~ x1 + x2 + x3 + f, dat, gaussian())
ndraws_chain <- ndraws(fit_gauss) / nchains(fit_gauss)

test_that("stanfit_from_draws() keeps the draws and chains", {
  m <- cbind(a = rnorm(20), b = rnorm(20))
  chain <- rep(1:2, each = 10)
  sf <- brms:::stanfit_from_draws(m, chain = chain)
  arr <- rstan::extract(sf, permuted = FALSE)
  expect_equal(dim(arr), c(10, 2, 2))
  expect_equal(unname(arr[, 1, "a"]), unname(m[chain == 1, "a"]))
  expect_equal(unname(arr[, 2, "b"]), unname(m[chain == 2, "b"]))
})

test_that("as_brmsfit() of a projection gives the projected draws", {
  prj <- projpred::project(fit_gauss, predictor_terms = c("f", "x1"),
                           ndraws = 100, seed = 1)
  fit_prj <- SW(as_brmsfit(prj))
  expect_s3_class(fit_prj, c("brmsfit_projection", "brmsfit"), exact = TRUE)
  expect_true(is.brmsfit_projection(fit_prj))
  expect_false(is.brmsfit_projection(fit_gauss))
  expect_equal(
    sort(variables(fit_prj)),
    sort(c("b_Intercept", "b_fb", "b_fc", "b_x1", "sigma"))
  )
  expect_equal(fit_prj$projpred$predictor_terms, c("f", "x1"))
  # print() shows the data name of the reference model fit
  prj_dn <- prj
  attr(prj_dn$refmodel$fit$data, "data_name") <- "dat"
  pr_dn <- capture.output(print(SW(as_brmsfit(prj_dn, loo = FALSE))))
  expect_true(any(grepl("Data: dat ", pr_dn, fixed = TRUE)))
  # the reference draw of each projected draw, from projpred
  keep <- fit_prj$projpred$draw_ids_prj
  ids_ref <- fit_prj$projpred$draw_ids_ref
  expect_equal(ids_ref, vapply(keep, function(j) which(prj$cl_ref == j), 1L))
  # each projected draw keeps the chain of its reference draw
  expect_equal(nchains(fit_prj), 2)
  expect_equal(as_draws_df(fit_prj)$.chain,
               (ids_ref - 1) %/% ndraws_chain + 1)

  expect_equal(unname(posterior_epred(fit_prj)),
               sub_rows(projpred::proj_epred(prj), keep))
  expect_equal(
    unname(log_lik(fit_prj)),
    sub_rows(projpred::proj_linpred(prj, integrated = FALSE)$lpd, keep)
  )
  expect_equal(unname(posterior_epred(fit_prj, newdata = nd)),
               sub_rows(projpred::proj_epred(prj, newdata = nd), keep))

  sm <- capture.output(print(summary(fit_prj)))
  expect_true(any(grepl(
    "Draws were projected from the reference model (traditional projection).",
    sm, fixed = TRUE
  )))
  expect_true(any(grepl("^For each parameter, Bulk_ESS and Tail_ESS", sm)))
})

test_that("as_brmsfit() of a projection keeps the offset of the reference", {
  fit_pois <- ref_fit_glm(cnt ~ x1 + x2 + offset(log(expo)), dat, poisson())
  prj <- projpred::project(fit_pois, predictor_terms = "x1", ndraws = 100,
                           seed = 2)
  fit_prj <- SW(as_brmsfit(prj))
  expect_match(deparse1(formula(fit_prj)$formula), "offset(log(expo))",
               fixed = TRUE)
  keep <- fit_prj$projpred$draw_ids_prj
  expect_equal(unname(posterior_epred(fit_prj)),
               sub_rows(projpred::proj_epred(prj), keep))
  expect_equal(
    unname(posterior_linpred(fit_prj)),
    sub_rows(projpred::proj_linpred(prj, transform = FALSE)$pred, keep)
  )
  expect_equal(unname(posterior_epred(fit_prj, newdata = nd)),
               sub_rows(projpred::proj_epred(prj, newdata = nd), keep))
})

test_that("as_brmsfit() supports trials(), weights() and special terms", {
  fit_bin <- ref_fit_glm(ybin | trials(tr) ~ x1 + x2, dat, binomial(),
                         glm_formula = cbind(ybin, tr - ybin) ~ x1 + x2)
  prj <- projpred::project(fit_bin, predictor_terms = "x1", ndraws = 100,
                           seed = 3)
  fit_prj <- SW(as_brmsfit(prj))
  keep <- fit_prj$projpred$draw_ids_prj
  # brms gives the expected number of successes, projpred the proportion
  expect_equal(unname(sweep(posterior_epred(fit_prj), 2, dat$tr, "/")),
               sub_rows(projpred::proj_epred(prj), keep))
  expect_equal(
    unname(log_lik(fit_prj)),
    sub_rows(projpred::proj_linpred(prj, integrated = FALSE)$lpd, keep)
  )

  fit_w <- ref_fit_glm(y | weights(w) ~ x1 + x2 + x3, dat, gaussian(),
                       glm_formula = y ~ x1 + x2 + x3, glm_weights = "w")
  prj <- projpred::project(fit_w, predictor_terms = c("x1", "x2"),
                           ndraws = 100, seed = 4)
  fit_prj <- SW(as_brmsfit(prj))
  expect_match(deparse1(formula(fit_prj)$formula), "weights(w)",
               fixed = TRUE)
  keep <- fit_prj$projpred$draw_ids_prj
  expect_equal(unname(posterior_epred(fit_prj)),
               sub_rows(projpred::proj_epred(prj), keep))
  expect_equal(
    unname(log_lik(fit_prj)),
    sub_rows(projpred::proj_linpred(prj, integrated = FALSE)$lpd, keep)
  )

  fit_sp <- ref_fit_glm(y ~ x1 + x2 + I(x1^2) + x1:x2, dat, gaussian())
  terms_sp <- c("x1", "x2", "I(x1^2)", "x1:x2")
  prj <- projpred::project(fit_sp, predictor_terms = terms_sp, ndraws = 100,
                           seed = 5)
  fit_prj <- SW(as_brmsfit(prj))
  expect_true(all(c("b_Ix1E2", "b_x1:x2") %in% variables(fit_prj)))
  keep <- fit_prj$projpred$draw_ids_prj
  expect_equal(unname(posterior_epred(fit_prj, newdata = nd)),
               sub_rows(projpred::proj_epred(prj, newdata = nd), keep))
})

test_that("the stored LOO of a projection uses the reference ratios", {
  prj <- projpred::project(fit_gauss, predictor_terms = c("x1", "x2"),
                           ndraws = 100, seed = 6)
  fit_prj <- SW(as_brmsfit(prj))
  lo <- loo(fit_prj)
  expect_s3_class(lo, FIXED_TERMS_LOO_CLASS, exact = TRUE)
  expect_identical(lo, fit_prj$criteria$loo)
  expect_visible(loo(fit_prj))
  # independent computation with loo::E_loo() and the reference draws
  ll_sub <- log_lik(fit_prj)
  ll_ref <- log_lik(fit_gauss, draw_ids = fit_prj$projpred$draw_ids_ref)
  ps <- SW(loo::psis(-ll_ref, r_eff = 1))
  e <- SW(loo::E_loo(exp(ll_sub), ps, type = "mean",
                     log_ratios = -ll_ref))$value
  expect_equal(unname(lo$pointwise[, "elpd_loo"]), log(e))
  # the effective sample sizes use the relative efficiency of the chains
  chain <- as_draws_df(fit_prj)$.chain
  r_eff <- loo::relative_eff(exp(ll_ref), chain_id = chain)
  expect_equal(lo$diagnostics$r_eff, r_eff)
  # loo_epred() uses the same ratios
  ep <- SW(loo::E_loo(posterior_epred(fit_prj), ps, type = "mean",
                      log_ratios = -ll_ref))$value
  expect_equal(as.vector(SW(loo_epred(fit_prj))), as.vector(ep))

  expect_error(loo(fit_prj, ndraws = 10), "the stored LOO uses all draws")
  fit_prj0 <- SW(as_brmsfit(prj, loo = FALSE))
  expect_null(fit_prj0$criteria$loo)
  expect_error(loo(fit_prj0), "No stored LOO")
})

test_that("as_brmsfit() gives all chains the same number of draws", {
  prj <- projpred::project(fit_gauss, predictor_terms = "x1", ndraws = 101,
                           seed = 7)
  expect_message(fit_prj <- SW(as_brmsfit(prj)), "Dropped 1 projected draw")
  expect_equal(nchains(fit_prj), 2)
  expect_equal(ndraws(fit_prj), 100)

  # too few draws in a chain: one chain
  prj <- projpred::project(fit_gauss, predictor_terms = "x1", ndraws = 3,
                           seed = 7)
  msgs <- capture_messages(fit_prj <- SW(as_brmsfit(prj)))
  expect_true(any(grepl("fewer than 2 projected draws", msgs)))
  expect_equal(nchains(fit_prj), 1)
  expect_equal(ndraws(fit_prj), 3)

  # few draws: standard importance sampling, no LOO predictions
  prj <- projpred::project(fit_gauss, predictor_terms = "x1", ndraws = 20,
                           seed = 7)
  expect_message(fit_prj <- SW(as_brmsfit(prj)),
                 "standard importance sampling")
  expect_s3_class(loo(fit_prj), "sis_loo")
  # the header names the SIS weights and no Pareto k values
  pr_sis <- capture.output(print(loo(fit_prj)))
  expect_true(any(grepl(
    "The importance weights are the SIS weights of the reference model.",
    pr_sis, fixed = TRUE
  )))
  expect_true(!any(grepl("Pareto k values are from", pr_sis, fixed = TRUE)))
  expect_true(!any(grepl("projpred_loo_fixed_terms", pr_sis, fixed = TRUE)))
  expect_error(SW(loo_epred(fit_prj)), "Use more projected draws")
})

test_that("as_brmsfit() refuses unsupported projections", {
  fit_bern <- ref_fit_glm(yb ~ x1 + x2, dat, bernoulli())
  prj_cl <- SW(projpred::project(fit_bern, predictor_terms = "x1",
                                 nclusters = 5, seed = 9))
  expect_error(as_brmsfit(prj_cl), "come from clustering")
  # one cluster gives constant weights, but the draws come from clustering
  prj_cl1 <- SW(projpred::project(fit_bern, predictor_terms = "x1",
                                  nclusters = 1, seed = 9))
  expect_error(as_brmsfit(prj_cl1), "come from clustering")

  prj <- projpred::project(fit_bern, predictor_terms = "x1", ndraws = 100,
                           seed = 10)
  prj_te <- prj
  prj_te$predictor_terms <- c("x1", "te(x2)")
  expect_error(as_brmsfit(prj_te), "te\\(\\)")
  # a family without support
  prj_fam <- prj
  prj_fam$refmodel$fit$formula$family <- student()
  expect_error(as_brmsfit(prj_fam), "Family 'student' is not supported.",
               fixed = TRUE)
  prj_lat <- SW(SM(projpred::project(fit_bern, latent = TRUE,
                                     predictor_terms = "x1", ndraws = 100,
                                     seed = 10)))
  prj_lat$refmodel$fit$formula$family <- student()
  expect_error(
    as_brmsfit(prj_lat),
    "Family 'student' is not supported with the latent projection.",
    fixed = TRUE
  )
  # the latent submodel of gaussian() needs the identity link
  expect_error(brms:::check_projection_family(gaussian("log"), latent = TRUE),
               "supported only with the identity link")
  expect_null(brms:::check_projection_family(lognormal(), latent = TRUE))
  # 'abs(x2)' contains "s(", but it is not a smooth term
  fit_abs <- ref_fit_glm(yb ~ x1 + abs(x2), dat, bernoulli())
  prj_abs <- projpred::project(fit_abs, predictor_terms = c("x1", "abs(x2)"),
                               ndraws = 100, seed = 11)
  expect_s3_class(SW(as_brmsfit(prj_abs)), "brmsfit_projection")
})

vs_gauss <- SW(projpred::varsel(fit_gauss, nterms_max = 2, seed = 5,
                                verbose = FALSE))

test_that("as_brmsfit() of a vsel gives the projection onto its ranking", {
  fit_vs <- SW(as_brmsfit(vs_gauss, nterms = 2, ndraws = 100))
  expect_equal(fit_vs$projpred$predictor_terms,
               vs_gauss$predictor_ranking[1:2])
  prj <- projpred::project(vs_gauss, nterms = 2, ndraws = 100)
  fit_prj <- SW(as_brmsfit(prj))
  expect_equal(as_draws_matrix(fit_vs), as_draws_matrix(fit_prj))
  expect_equal(loo(fit_vs)$pointwise, loo(fit_prj)$pointwise)
  # cv_varsel() with validated search: a message names the validated elpd
  vs_val <- SW(projpred::cv_varsel(fit_gauss, nterms_max = 1, nloo = 5,
                                   seed = 5, verbose = FALSE))
  msg <- "cv_varsel\\(\\) results gives the validated elpd"
  expect_message(SW(as_brmsfit(vs_val, nterms = 1, ndraws = 100)), msg)
  expect_no_message(SW(as_brmsfit(vs_val, nterms = 1, ndraws = 100,
                                  loo = FALSE)))
})

test_that("print() of the stored LOO starts with a header", {
  fit_vs <- SW(as_brmsfit(vs_gauss, nterms = 2, ndraws = 100))
  pr <- capture.output(print(loo(fit_vs)))
  i_head <- grep(paste0(
    "LOO-CV of the projpred submodel without validated search ",
    "(submodel size 2)."
  ), pr, fixed = TRUE)
  expect_length(i_head, 1)
  expect_identical(pr[i_head + 1:4], c(
    "The elpd does not include the selection of the predictor terms.",
    "The log likelihood uses the 100 projected draws.",
    "The importance weights are the PSIS-LOO weights of the reference model.",
    "The Pareto k values are from these weights."
  ))
  # the loo output follows, with the class of the loo package
  i_loo <- grep("Computed from 100", pr, fixed = TRUE)
  expect_length(i_loo, 1)
  expect_lt(i_head, i_loo)
  expect_true(!any(grepl("projpred_loo_fixed_terms", pr, fixed = TRUE)))
})

test_that("as_brmsfit() of a vsel refuses clustered projected draws", {
  expect_error(as_brmsfit(vs_gauss, nterms = 2, nclusters = 5), "nclusters")
  expect_error(as_brmsfit(vs_gauss, nterms = 2, latent = TRUE),
               "uses the approach of the search")
  expect_error(as_brmsfit(vs_gauss, nterms = 2, refit_prj = FALSE),
               "refit_prj")
  expect_error(SW(as_brmsfit(vs_gauss, nterms = 1:2)), "single value")
})

test_that("brmsfit_projection objects refuse invalid methods", {
  prj <- projpred::project(fit_gauss, predictor_terms = c("x1", "x2"),
                           ndraws = 100, seed = 12)
  fit_prj <- SW(as_brmsfit(prj))
  msg <- "is not available for a 'brmsfit_projection'"
  expect_error(update(fit_prj), msg)
  expect_error(waic(fit_prj), msg)
  expect_error(kfold(fit_prj), msg)
  expect_error(psis(fit_prj), msg)
  expect_error(reloo(fit_prj), msg)
  expect_error(loo_moment_match(fit_prj), msg)
  expect_error(loo_subsample(fit_prj), msg)
  expect_error(loo_R2(fit_prj), msg)
  expect_error(loo_model_weights(fit_prj), msg)
  expect_error(loo(fit_prj, moment_match = TRUE), msg)
  expect_error(loo(fit_prj, newdata = dat), msg)
  expect_error(loo(fit_prj, fit_gauss), "takes one model")
  expect_error(add_criterion(fit_prj, "waic"), msg)
  expect_error(add_criterion(fit_prj, "loo", overwrite = TRUE), msg)
  expect_identical(add_criterion(fit_prj, "loo"), fit_prj)
  fit_r2 <- add_criterion(fit_prj, "bayes_R2")
  expect_equal(dim(fit_r2$criteria$bayes_R2), c(ndraws(fit_prj), 1))
})

test_that("model_weights() uses only the stored LOO of a brmsfit_projection", {
  prj <- projpred::project(fit_gauss, predictor_terms = c("x1", "x2"),
                           ndraws = 100, seed = 12)
  fit_prj <- SW(as_brmsfit(prj))
  msg <- "is not available for a 'brmsfit_projection'"
  # model_weights() with weights = "loo" uses the stored LOO
  looic <- c(fit_prj$criteria$loo$estimates["looic", "Estimate"],
             SW(loo(fit_gauss))$estimates["looic", "Estimate"])
  w_exp <- exp(-(looic - min(looic)) / 2)
  w_exp <- setNames(w_exp / sum(w_exp), c("fit_prj", "fit_gauss"))
  expect_equal(SW(model_weights(fit_prj, fit_gauss, weights = "loo")), w_exp)
  expect_equal(SW(model_weights(fit_gauss, fit_prj, weights = "loo")),
               rev(w_exp))
  w_ab <- SW(model_weights(fit_prj, fit_gauss, weights = "loo",
                           model_names = c("a", "b")))
  expect_equal(w_ab, setNames(unname(w_exp), c("a", "b")))
  expect_error(model_weights(fit_prj, fit_gauss), msg)
  expect_error(model_weights(fit_prj, fit_gauss, weights = "waic"), msg)
  expect_error(SW(model_weights(fit_gauss, fit_prj)), msg)
  expect_error(SW(model_weights(fit_gauss, fit_prj, weights = "waic")), msg)
  expect_error(model_weights(fit_prj, fit_gauss, weights = "bma"), msg)
})

test_that("brmsfit_projection objects refuse bridge sampling", {
  prj <- projpred::project(fit_gauss, predictor_terms = c("x1", "x2"),
                           ndraws = 100, seed = 12)
  fit_prj <- SW(as_brmsfit(prj))
  msg <- "is not available for a 'brmsfit_projection'"
  # no marginal likelihood for projected draws
  msg_bs <- "Bridge sampling .* is not available"
  expect_error(bridge_sampler(fit_prj), msg_bs)
  expect_error(post_prob(fit_prj, fit_gauss), msg_bs)
  expect_error(bayes_factor(fit_prj, fit_gauss), msg_bs)
  expect_error(add_criterion(fit_prj, "marglik"), msg)
  # a stored marglik criterion avoids the bridge sampling of the first model
  fit_gm <- fit_gauss
  fit_gm$criteria$marglik <- structure(list(logml = -100), class = "bridge")
  expect_error(post_prob(fit_gm, fit_prj), msg_bs)
})

test_that("a brmsfit_projection is refused as a further model", {
  prj <- projpred::project(fit_gauss, predictor_terms = c("x1", "x2"),
                           ndraws = 100, seed = 12)
  fit_prj <- SW(as_brmsfit(prj))
  # loo() of a further model uses the stored LOO and stops only if it
  # must compute the LOO
  lo2 <- SW(loo(fit_gauss, fit_prj))
  expect_equal(lo2$loos[[2]]$pointwise, fit_prj$criteria$loo$pointwise)
  # 'save_psis' recomputes the LOO of the first model only
  msgs <- capture_messages(
    lo3 <- SW(loo(fit_gauss, fit_prj, save_psis = TRUE))
  )
  expect_equal(lo3$loos[[2]]$pointwise, fit_prj$criteria$loo$pointwise)
  expect_true(!any(grepl("Recomputing", msgs, fixed = TRUE)))
  fit_prj0 <- SW(as_brmsfit(prj, loo = FALSE))
  expect_error(SW(loo(fit_gauss, fit_prj0)), "loo\\(\\) of a further model")
  expect_error(SW(waic(fit_gauss, fit_prj)), "waic\\(\\) of a further model")
  # a stored K-fold criterion avoids the refit of the first model
  fit_gk <- fit_gauss
  fit_gk$criteria$kfold <- structure(list(), class = c("kfold", "loo"))
  expect_error(SW(kfold(fit_gk, fit_prj)), "kfold\\(\\) of a further model")
  expect_error(SW(loo_subsample(fit_gauss, fit_prj0, observations = 20)),
               "loo_subsample\\(\\) of a further model")
})

# latent projection with 'ndraws' projected draws
project_latent <- function(fit, terms, seed, ndraws = 100, ...) {
  SW(SM(projpred::project(
    fit, latent = TRUE, predictor_terms = terms, ndraws = ndraws,
    seed = seed, ...
  )))
}

# The response-scale log likelihood of projpred for the latent projection
# equals log_lik() of the result.
expect_lpd_oscale <- function(fit_prj, prj) {
  lpd <- SM(projpred::proj_linpred(
    prj, transform = TRUE, integrated = FALSE
  )$lpd)
  expect_false(all(is.na(lpd)))
  keep <- fit_prj$projpred$draw_ids_prj
  expect_equal(unname(log_lik(fit_prj)), sub_rows(lpd, keep))
}

fit_pois <- ref_fit_glm(cnt ~ x1 + x2 + offset(log(expo)), dat, poisson())

test_that("as_brmsfit() converts latent projections of projpred's families", {
  # projpred has the response-scale functions of these families, so the
  # predictions and the log likelihood of the result are those of projpred
  prj <- project_latent(fit_pois, "x1", seed = 13)
  fit_prj <- SW(as_brmsfit(prj))
  expect_setequal(variables(fit_prj), c("b_Intercept", "b_x1"))
  expect_equal(fit_prj$projpred$approach, "latent")
  sm <- capture.output(print(fit_prj))
  expect_true(any(grepl("(latent projection)", sm, fixed = TRUE)))
  expect_match(deparse1(formula(fit_prj)$formula), "offset(log(expo))",
               fixed = TRUE)
  keep <- fit_prj$projpred$draw_ids_prj
  pl <- projpred::proj_linpred(prj, transform = TRUE, integrated = FALSE)
  expect_equal(unname(posterior_epred(fit_prj)), sub_rows(pl$pred, keep))
  expect_equal(unname(log_lik(fit_prj)), sub_rows(pl$lpd, keep))
  pl_nd <- projpred::proj_linpred(prj, newdata = nd, transform = TRUE)
  expect_equal(unname(posterior_epred(fit_prj, newdata = nd)),
               sub_rows(pl_nd$pred, keep))
  expect_s3_class(fit_prj$criteria$loo, FIXED_TERMS_LOO_CLASS, exact = TRUE)

  # Bernoulli: projpred sets 'dis' to 1.6 for the logit link, but 'dis' is
  # not a parameter of the brms submodel
  fit_bern <- ref_fit_glm(yb ~ x1 + x2, dat, bernoulli())
  prj <- project_latent(fit_bern, "x1", seed = 14)
  expect_true("sigma" %in% colnames(as.matrix(prj)))
  fit_prj <- SW(as_brmsfit(prj))
  expect_setequal(variables(fit_prj), c("b_Intercept", "b_x1"))
  keep <- fit_prj$projpred$draw_ids_prj
  pl <- projpred::proj_linpred(prj, transform = TRUE, integrated = FALSE)
  expect_equal(unname(posterior_epred(fit_prj)), sub_rows(pl$pred, keep))
  expect_equal(unname(log_lik(fit_prj)), sub_rows(pl$lpd, keep))

  # cumulative: the thresholds are those of the reference draw minus the
  # projected intercept
  fit_cum <- ref_fit_draws(
    yo ~ x1 + x2, dat, cumulative(),
    cf = c(b_x1 = 1, b_x2 = 0, `b_Intercept[1]` = -0.5,
           `b_Intercept[2]` = 0.5)
  )
  prj <- project_latent(fit_cum, "x1", seed = 15)
  fit_prj <- SW(as_brmsfit(prj))
  thres_nms <- c("b_Intercept[1]", "b_Intercept[2]")
  expect_setequal(variables(fit_prj), c("b_x1", thres_nms))
  keep <- fit_prj$projpred$draw_ids_prj
  ids_ref <- fit_prj$projpred$draw_ids_ref
  thres_ref <- as.matrix(fit_cum, variable = thres_nms)[ids_ref, ]
  icpt <- as.matrix(prj)[keep, "b_Intercept"]
  expect_equal(as.vector(as.matrix(fit_prj, variable = thres_nms)),
               as.vector(thres_ref - icpt))
  ep <- projpred::proj_epred(prj)
  expect_equal(unname(posterior_epred(fit_prj)),
               unname(unclass(ep)[keep, , , drop = FALSE]))
  pl <- projpred::proj_linpred(prj, transform = TRUE, integrated = FALSE)
  expect_equal(unname(log_lik(fit_prj)), sub_rows(pl$lpd, keep))
  # the non-latent projection of a cumulative model is the augmented-data one
  prj_aug <- SW(projpred::project(fit_cum, predictor_terms = "x1",
                                  ndraws = 20, seed = 15))
  fit_aug <- SW(as_brmsfit(prj_aug, loo = FALSE))
  expect_equal(fit_aug$projpred$approach, "augmented-data")
})

test_that("as_brmsfit() converts latent projections of other families", {
  # negbinomial and weibull: 'shape' of the reference draw
  fit_nb <- ref_fit_draws(cnt ~ x1 + x2, dat, negbinomial(),
                          cf = c(b_Intercept = 0.5, b_x1 = 0.5, b_x2 = 0),
                          aux = list(shape = 3))
  fit_wb <- ref_fit_draws(ypos ~ x1 + x2, dat, weibull(),
                          cf = c(b_Intercept = 0.3, b_x1 = 0.5, b_x2 = 0),
                          aux = list(shape = 2))
  for (fit in list(fit_nb, fit_wb)) {
    prj <- project_latent(fit, "x1", seed = 16)
    fit_prj <- SW(as_brmsfit(prj))
    expect_setequal(variables(fit_prj), c("b_Intercept", "b_x1", "shape"))
    keep <- fit_prj$projpred$draw_ids_prj
    ids_ref <- fit_prj$projpred$draw_ids_ref
    expect_equal(as.vector(as.matrix(fit_prj, variable = "shape")),
                 as.vector(as.matrix(fit, variable = "shape"))[ids_ref])
    pl <- SM(projpred::proj_linpred(prj, transform = FALSE))
    expect_equal(unname(posterior_linpred(fit_prj)), sub_rows(pl$pred, keep))
    expect_lpd_oscale(fit_prj, prj)
  }
  # log likelihood from the projected coefficients and the reference
  # 'shape' draws, computed with the cl_ref of projpred
  prj <- project_latent(fit_nb, "x1", seed = 16)
  fit_prj <- SW(as_brmsfit(prj))
  keep <- fit_prj$projpred$draw_ids_prj
  ids_ref <- vapply(keep, function(j) which(prj$cl_ref == j), 1L)
  shape_ref <- as.vector(as.matrix(fit_nb, variable = "shape"))[ids_ref]
  b <- as.matrix(prj)[keep, c("b_Intercept", "b_x1")]
  mu <- exp(b[, 1] + outer(b[, 2], dat$x1))
  ll <- dnbinom(matrix(dat$cnt, nrow(mu), n, byrow = TRUE), size = shape_ref,
                mu = mu, log = TRUE)
  expect_equal(unname(log_lik(fit_prj)), ll)

  # lognormal and gaussian: 'sigma' is the projected 'dis'
  fit_ln <- ref_fit_draws(ypos ~ x1 + x2, dat, lognormal(),
                          cf = c(b_Intercept = 0.3, b_x1 = 0.5, b_x2 = 0),
                          aux = list(sigma = 0.4))
  for (fit in list(fit_ln, fit_gauss)) {
    # brms versions with response-scale functions pass 'sigma' as 'dis'
    prj <- project_latent(fit, "x1", seed = 17,
                          dis = rep(NA_real_, ndraws(fit)))
    expect_error(SW(as_brmsfit(prj)), "needs the projected dispersion")
    sigma_ref <- as.vector(as.matrix(fit, variable = "sigma"))
    prj <- project_latent(fit, "x1", seed = 17, dis = sigma_ref)
    fit_prj <- SW(as_brmsfit(prj))
    keep <- fit_prj$projpred$draw_ids_prj
    expect_equal(as.vector(as.matrix(fit_prj, variable = "sigma")),
                 unname(prj$dis[keep]))
    pl <- projpred::proj_linpred(prj, transform = FALSE)
    expect_equal(unname(posterior_linpred(fit_prj)), sub_rows(pl$pred, keep))
    expect_lpd_oscale(fit_prj, prj)
  }
})

test_that("as_brmsfit() converts latent projections of families with trials", {
  # 'phi' and 'zi' are those of the reference draw. The number of trials is
  # the same for all observations, as the response-scale functions of brms
  # require.
  dat_tr <- dat
  dat_tr$ytr <- rbinom(n, 10, plogis(0.3 + 0.5 * dat$x1))
  cases <- list(
    beta_binomial = list(family = beta_binomial(), aux = list(phi = 5)),
    zero_inflated_binomial = list(family = zero_inflated_binomial(),
                                  aux = list(zi = 0.2)),
    zero_inflated_beta_binomial = list(family = zero_inflated_beta_binomial(),
                                       aux = list(phi = 5, zi = 0.2))
  )
  expect_converted <- function(fit_prj, prj, info) {
    keep <- fit_prj$projpred$draw_ids_prj
    pl <- SM(projpred::proj_linpred(prj, transform = FALSE))
    expect_equal(unname(posterior_linpred(fit_prj)), sub_rows(pl$pred, keep),
                 info = info)
    # brms defines the response-scale log likelihood of these families
    lpd <- SM(projpred::proj_linpred(prj, transform = TRUE,
                                     integrated = FALSE)$lpd)
    expect_false(anyNA(lpd), info = info)
    expect_lpd_oscale(fit_prj, prj)
  }
  for (nm in names(cases)) {
    fit <- ref_fit_draws(ytr | trials(10) ~ x1 + x2, dat_tr,
                         cases[[nm]]$family,
                         cf = c(b_Intercept = 0.3, b_x1 = 0.5, b_x2 = 0),
                         aux = cases[[nm]]$aux)
    prj <- project_latent(fit, "x1", seed = 18)
    fit_prj <- SW(as_brmsfit(prj))
    aux_nms <- names(cases[[nm]]$aux)
    expect_setequal(variables(fit_prj), c("b_Intercept", "b_x1", aux_nms))
    ids_ref <- fit_prj$projpred$draw_ids_ref
    for (a in aux_nms) {
      expect_equal(as.vector(as.matrix(fit_prj, variable = a)),
                   as.vector(as.matrix(fit, variable = a))[ids_ref],
                   info = paste(nm, a))
    }
    expect_converted(fit_prj, prj, nm)
  }
  # a fixed 'phi' gives constant 'phi' draws of the submodel
  fit_fix <- SW(brm(bf(ytr | trials(10) ~ x1 + x2, phi = 5), data = dat_tr,
                    family = beta_binomial(), empty = TRUE))
  fit_bb <- ref_fit_draws(ytr | trials(10) ~ x1 + x2, dat_tr, beta_binomial(),
                          cf = c(b_Intercept = 0.3, b_x1 = 0.5, b_x2 = 0),
                          aux = list(phi = 5))
  b_fix <- as.matrix(fit_bb, variable = c("b_Intercept", "b_x1", "b_x2"))
  fit_fix$fit <- brms:::stanfit_from_draws(
    b_fix, chain = rep(1:2, each = nrow(b_fix) / 2), model_name = "reference"
  )
  prj_fix <- project_latent(fit_fix, "x1", seed = 18)
  fit_prj_fix <- SW(as_brmsfit(prj_fix))
  expect_equal(as.vector(as.matrix(fit_prj_fix, variable = "phi")),
               rep(5, ndraws(fit_prj_fix)))
  expect_converted(fit_prj_fix, prj_fix, "fixed phi")
})

test_that("as_brmsfit() converts a cumulative submodel without predictors", {
  fit_cum <- ref_fit_draws(
    yo ~ x1 + x2, dat, cumulative(),
    cf = c(b_x1 = 1, b_x2 = 0, `b_Intercept[1]` = -0.5,
           `b_Intercept[2]` = 0.5)
  )
  prj <- project_latent(fit_cum, character(0), seed = 29)
  fit_prj <- SW(as_brmsfit(prj, loo = FALSE))
  thres_nms <- c("b_Intercept[1]", "b_Intercept[2]")
  expect_setequal(variables(fit_prj), thres_nms)
  keep <- fit_prj$projpred$draw_ids_prj
  pl <- projpred::proj_linpred(prj, transform = TRUE, integrated = FALSE)
  expect_equal(unname(log_lik(fit_prj)), sub_rows(pl$lpd, keep))
})

# reference models of zero-inflated and hurdle count families, for the
# projections onto 'x1'
cf_counts <- c(b_Intercept = 0.5, b_x1 = 0.8, b_x2 = 0.3)
fit_zip <- ref_fit_draws(cnt ~ x1 + x2, dat, zero_inflated_poisson(),
                         cf = cf_counts, aux = list(zi = 0.2))
fit_hnb <- ref_fit_draws(cnt ~ x1 + x2, dat, hurdle_negbinomial(),
                         cf = cf_counts, aux = list(shape = 3, hu = 0.3))

test_that("as_brmsfit() converts latent projections of zi and hurdle models", {
  # 'zi', 'hu' and 'shape' are those of the reference draw
  cases <- list(
    zero_inflated_poisson = list(fit = fit_zip, aux = "zi"),
    hurdle_negbinomial = list(fit = fit_hnb, aux = c("shape", "hu"))
  )
  for (nm in names(cases)) {
    fit <- cases[[nm]]$fit
    prj <- project_latent(fit, "x1", seed = 19, ndraws = 20)
    fit_prj <- SW(as_brmsfit(prj, loo = FALSE))
    aux_nms <- cases[[nm]]$aux
    expect_setequal(variables(fit_prj), c("b_Intercept", "b_x1", aux_nms))
    ids_ref <- fit_prj$projpred$draw_ids_ref
    for (a in aux_nms) {
      expect_equal(as.vector(as.matrix(fit_prj, variable = a)),
                   as.vector(as.matrix(fit, variable = a))[ids_ref],
                   info = paste(nm, a))
    }
    keep <- fit_prj$projpred$draw_ids_prj
    pl <- SM(projpred::proj_linpred(prj, transform = TRUE,
                                    integrated = FALSE))
    expect_equal(unname(posterior_epred(fit_prj)), sub_rows(pl$pred, keep),
                 info = nm)
    expect_lpd_oscale(fit_prj, prj)
  }
})

# latent projection with the lost signal ("draws"). The other latent tests of
# this file use "none", as set by 'old_opts_lost'.
project_lost <- function(fit, terms, seed, ...) {
  with_latent_lost("draws", project_latent(fit, terms, seed = seed, ...))
}

test_that("as_brmsfit() says that the submodel has no lost signal", {
  msg <- "does not include the signal of the reference model"
  prj <- project_lost(fit_pois, "x1", seed = 31)
  expect_true(any(prj$lost_sd > 0))
  expect_message(fit_prj <- SW(as_brmsfit(prj, loo = FALSE)), msg)
  # the submodel has the family and the draws of the projection
  expect_equal(family(fit_prj)$family, "poisson")
  keep <- fit_prj$projpred$draw_ids_prj
  expect_equal(as.vector(as.matrix(fit_prj, variable = "b_x1")),
               unname(as.matrix(prj, nm_scheme = "brms")[keep, "b_x1"]))
  prj_none <- project_latent(fit_pois, "x1", seed = 31)
  expect_no_message(SW(as_brmsfit(prj_none, loo = FALSE)), message = msg)
  # gaussian: the projected 'sigma' holds the lost signal (projpred uses
  # "none" by default, so the test asks for "draws")
  refm_g <- SW(SM(projpred::get_refmodel(fit_gauss, latent = TRUE,
                                         latent_lost = "draws")))
  prj_g <- SW(SM(projpred::project(refm_g, predictor_terms = "x1",
                                   ndraws = 100, seed = 32)))
  expect_true(all(prj_g$lost_sd > 0))
  expect_no_message(fit_g <- SW(as_brmsfit(prj_g, loo = FALSE)),
                    message = msg)
  ids <- fit_g$projpred$draw_ids_prj
  expect_equal(as.vector(as.matrix(fit_g, variable = "sigma")),
               unname(prj_g$dis[ids]))
})

# Reference model fit without Stan for formulas with mo() terms: the draws of
# each 'simo' parameter are on the simplex, the other draws are normal with
# mean 'b' and SD 0.1. The draws of 'aux' are as in ref_fit_draws().
ref_fit_mo <- function(formula, data, family, aux = NULL, b = 0.4,
                       ndraws = 400, nchains = 2, seed = 1) {
  set.seed(seed)
  fit <- SW(brm(formula, data = data, family = family, empty = TRUE))
  par_nms <- setdiff(brms:::projection_par_names(fit), names(aux))
  draws <- matrix(rnorm(ndraws * length(par_nms), b, 0.1), ndraws,
                  dimnames = list(NULL, par_nms))
  simo_grp <- sub("\\[[0-9]+\\]$", "", par_nms)
  for (g in unique(simo_grp[startsWith(par_nms, "simo_")])) {
    cols <- which(simo_grp == g)
    z <- matrix(rgamma(ndraws * length(cols), 5), ndraws)
    draws[, cols] <- z / rowSums(z)
  }
  for (a in names(aux)) {
    draws <- cbind(draws, exp(rnorm(ndraws, log(aux[[a]]), 0.1)))
    colnames(draws)[ncol(draws)] <- a
  }
  fit$fit <- brms:::stanfit_from_draws(
    draws, chain = rep(seq_len(nchains), each = ndraws / nchains),
    model_name = "reference"
  )
  fit
}

set.seed(211)
dat_mo <- data.frame(
  x1 = rnorm(n), x2 = rnorm(n),
  f = factor(sample(c("a", "b", "c"), n, replace = TRUE)),
  xo = sample(0:3, n, replace = TRUE),
  fo = factor(sample(c("lo", "mid", "hi"), n, replace = TRUE),
              levels = c("lo", "mid", "hi"), ordered = TRUE),
  cc = rep(c(0, 0, 1), length.out = n),
  xo2 = sample(2:5, n, replace = TRUE),
  fs = factor(sample(c("low", "mid", "very high"), n, replace = TRUE),
              levels = c("low", "mid", "very high"), ordered = TRUE)
)
dat_mo$y <- 1 + 0.3 * dat_mo$xo + 0.5 * dat_mo$x1 + rnorm(n)
dat_mo$ypos <- exp(0.3 + 0.1 * dat_mo$xo + 0.3 * dat_mo$x1 +
                     rnorm(n, 0, 0.4))
nd_mo <- dat_mo[1:7, ]
nd_mo$x2 <- nd_mo$x2 + 1

test_that("as_brmsfit() converts the projections of mo() terms", {
  fit_mo <- ref_fit_mo(
    y ~ mo(xo) + mo(fo) + x1 + mo(xo):x2 + mo(xo):f, dat_mo,
    gaussian(), aux = list(sigma = 1)
  )
  # all terms but 'x1' (all terms would give the reference model)
  terms_mo <- c("mo(xo)", "mo(fo)", "mo(xo):x2", "mo(xo):f")
  prj <- SW(projpred::project(fit_mo, predictor_terms = terms_mo,
                              ndraws = 100, seed = 40))
  # the monotonic projection gives no message about the simplex
  expect_no_message(fit_prj <- SW(as_brmsfit(prj)), message = "simplex")
  expect_setequal(
    variables(fit_prj),
    c("b_Intercept", "bsp_moxo", "bsp_mofo", "bsp_moxo:x2",
      "bsp_moxo:fb", "bsp_moxo:fc", paste0("simo_moxo1[", 1:3, "]"),
      paste0("simo_mofo1[", 1:2, "]"),
      paste0("simo_moxo:x21[", 1:3, "]"), paste0("simo_moxo:fb1[", 1:3, "]"),
      paste0("simo_moxo:fc1[", 1:3, "]"), "sigma")
  )
  # the monotonic projection gives 'simo' on the simplex
  for (g in c("moxo1", "mofo1", "moxo:x21", "moxo:fb1", "moxo:fc1")) {
    simo <- as.matrix(fit_prj, variable = paste0("^simo_", g, "\\["),
                      regex = TRUE)
    expect_true(all(simo >= 0), info = g)
    expect_equal(unname(rowSums(simo)), rep(1, ndraws(fit_prj)), info = g)
  }
  keep <- fit_prj$projpred$draw_ids_prj
  expect_equal(unname(posterior_epred(fit_prj)),
               sub_rows(projpred::proj_epred(prj), keep))
  expect_equal(
    unname(log_lik(fit_prj)),
    sub_rows(projpred::proj_linpred(prj, integrated = FALSE)$lpd, keep)
  )
  expect_equal(unname(posterior_epred(fit_prj, newdata = nd_mo)),
               sub_rows(projpred::proj_epred(prj, newdata = nd_mo), keep))

  # without the monotonicity constraint: 'simo' can be outside the simplex,
  # and the predictions are still those of the projection
  opts <- options(projpred.mo_monotone = FALSE)
  on.exit(options(opts), add = TRUE)
  prj_u <- SW(projpred::project(fit_mo, predictor_terms = terms_mo,
                                ndraws = 100, seed = 40))
  expect_message(fit_u <- SW(as_brmsfit(prj_u)), "outside the simplex")
  simo_u <- as.matrix(fit_u, variable = "^simo_", regex = TRUE)
  expect_true(any(simo_u < 0))
  keep <- fit_u$projpred$draw_ids_prj
  expect_equal(unname(posterior_epred(fit_u, newdata = nd_mo)),
               sub_rows(projpred::proj_epred(prj_u, newdata = nd_mo), keep))

  # unsupported mo() terms
  prj_mm <- prj
  prj_mm$predictor_terms <- c("x1", "mo(xo):mo(fo)")
  expect_error(as_brmsfit(prj_mm), "more than one mo() call", fixed = TRUE)
  prj_ad <- prj
  prj_ad$refmodel$family$for_augdat <- TRUE
  expect_error(as_brmsfit(prj_ad), "augmented-data projection",
               fixed = TRUE)
})

test_that("as_brmsfit() gives the mo() parameters of projpred's mo_effects()", {
  # the names of mo_effects() must be those of brms: 'xo2' starts at 2, 'xo'
  # is a prefix of 'xo2', an interaction has 'mo(xo)' in the second place,
  # 'fs' has a level with a space, and two terms have spaces in their names
  fml <- y ~ mo(xo2, id = "a") + x1 + x2 + x2:mo(xo) + mo(xo) + mo(fs) +
    mo(xo):I(x2 * 2)
  # (clear effects, because projpred 3.1.0 gives no simplex for a draw with
  # all coefficients of a term 0)
  fit_mo <- ref_fit_mo(fml, dat_mo, gaussian(), aux = list(sigma = 1),
                       b = 0.8)
  terms_mo <- setdiff(labels(terms(fml)), "x1")
  prj <- SW(projpred::project(fit_mo, predictor_terms = terms_mo,
                              ndraws = 100, seed = 42))
  fit_prj <- SW(as_brmsfit(prj))
  keep <- fit_prj$projpred$draw_ids_prj
  expect_equal(unname(posterior_epred(fit_prj, newdata = nd_mo)),
               sub_rows(projpred::proj_epred(prj, newdata = nd_mo), keep))
  # the names of projpred's mo_effects() are those of brms, also for the
  # projpred term 'x2:mo(xo)' (brms puts the mo() call first)
  expect_true("x2:mo(xo)" %in% prj$predictor_terms)
  me <- unclass(projpred::mo_effects(prj))
  me <- me[keep, colnames(me) != ".log_weight", drop = FALSE]
  expect_setequal(grep("^(bsp|simo)_", variables(fit_prj), value = TRUE),
                  colnames(me))
  m_sp <- as.matrix(fit_prj, variable = colnames(me))
  expect_equal(dim(m_sp), dim(me))
  expect_equal(as.vector(m_sp), as.vector(me[, colnames(m_sp)]))

  # terms with the same 'id' share a simplex in brms, but not in projpred
  fit_id <- ref_fit_mo(y ~ mo(xo, id = "b") + mo(xo2, id = "b") + x1,
                       dat_mo, gaussian(), aux = list(sigma = 1))
  prj_id <- SW(projpred::project(
    fit_id, predictor_terms = c('mo(xo, id = "b")', 'mo(xo2, id = "b")'),
    ndraws = 100, seed = 43
  ))
  expect_error(as_brmsfit(prj_id), "the same 'id' are not supported")
})

test_that("projection_mo_draws() stops for mo() coefficients that sum to 0", {
  fit0 <- SW(brm(y ~ mo(xo) + x1, data = dat_mo, empty = TRUE))
  draws <- cbind(b_Intercept = 1, `b_mo(xo)1` = 1, `b_mo(xo)2` = -1,
                 `b_mo(xo)3` = 0, b_x1 = 2)
  # mo_effects() of projpred gives a simplex that is not finite for
  # coefficients that sum to 0 without being all 0 (in an unconstrained
  # projection; a real fit hardly gives an exact sum of 0)
  local_mocked_bindings(projection_mo_effects = function(prj, keep) {
    cbind(bsp_moxo = 0, `simo_moxo1[1]` = Inf, `simo_moxo1[2]` = -Inf,
          `simo_moxo1[3]` = NaN)
  })
  expect_error(brms:::projection_mo_draws(draws, NULL, 1L, fit0),
               "sum to zero")
})

test_that("as_brmsfit() converts latent projections with mo() terms", {
  # the case of a survival model: weibull with right censoring
  fit_wmo <- ref_fit_mo(ypos | cens(cc) ~ mo(xo) + mo(fo) + x1, dat_mo,
                        weibull(), aux = list(shape = 2), b = 0.2)
  prj <- project_latent(fit_wmo, c("mo(xo)", "x1"), seed = 41)
  fit_prj <- SW(as_brmsfit(prj))
  expect_setequal(variables(fit_prj),
                  c("b_Intercept", "b_x1", "bsp_moxo",
                    paste0("simo_moxo1[", 1:3, "]"), "shape"))
  keep <- fit_prj$projpred$draw_ids_prj
  pl <- SM(projpred::proj_linpred(prj, transform = FALSE))
  expect_equal(unname(posterior_linpred(fit_prj)), sub_rows(pl$pred, keep))
  expect_lpd_oscale(fit_prj, prj)
  # from a vsel
  # (search terms that make the submodel of size 2 contain a mo() term; the
  # default search terms of projpred with monotonic splines add the linear
  # term of 'xo')
  vs <- SW(SM(projpred::varsel(fit_wmo, latent = TRUE, nterms_max = 2,
                               search_terms = c("mo(xo)", "mo(fo)", "x1"),
                               seed = 41, verbose = FALSE)))
  fit_vs <- SW(SM(as_brmsfit(vs, nterms = 2, ndraws = 100)))
  expect_true(is.brmsfit_projection(fit_vs))
  expect_true(any(startsWith(variables(fit_vs), "bsp_")))
  prj_vs <- SW(SM(projpred::project(vs, nterms = 2, ndraws = 100)))
  keep <- fit_vs$projpred$draw_ids_prj
  pl <- SM(projpred::proj_linpred(prj_vs, transform = FALSE))
  expect_equal(unname(posterior_linpred(fit_vs)), sub_rows(pl$pred, keep))
})

test_that("as_brmsfit() refuses non-flexible cumulative thresholds", {
  # The guard checks the family of the reference model fit, so a gaussian
  # projection with a cumulative fit is enough (it is not a real projection).
  fit_eq <- SW(brm(yo ~ x1, data = dat,
                   family = cumulative(threshold = "equidistant"),
                   empty = TRUE))
  prj <- projpred::project(fit_gauss, predictor_terms = "x1", ndraws = 100,
                           seed = 21)
  prj$refmodel$fit <- fit_eq
  expect_error(as_brmsfit(prj), "Only flexible thresholds")
})

test_that("as_brmsfit() converts augmented-data projections of categorical()", {
  set.seed(311)
  dat_ct <- dat
  dat_ct$yct <- factor(sample(c("a", "b", "c"), n, replace = TRUE))
  fit0 <- SW(brm(yct ~ x1 + x2, data = dat_ct, family = categorical(),
                 empty = TRUE))
  nms <- brms:::projection_par_names(fit0)
  cf <- setNames(rep(c(0.2, 0.5, -0.4), length.out = length(nms)), nms)
  fit_ct <- ref_fit_draws(yct ~ x1 + x2, dat_ct, categorical(), cf = cf)
  prj <- SW(projpred::project(fit_ct, predictor_terms = "x1", ndraws = 20,
                              seed = 41))
  fit_prj <- SW(as_brmsfit(prj, loo = FALSE))
  expect_equal(fit_prj$projpred$approach, "augmented-data")
  keep <- fit_prj$projpred$draw_ids_prj
  expect_equal(unname(posterior_epred(fit_prj)),
               unname(unclass(projpred::proj_epred(prj))[keep, , ,
                                                         drop = FALSE]))
  # the log likelihood equals the lpd of projpred per draw
  expect_equal(
    unname(log_lik(fit_prj)),
    sub_rows(projpred::proj_linpred(prj, integrated = FALSE)$lpd, keep)
  )
})

test_that("as_brmsfit() converts categorical projections with group terms", {
  # the submodel has one ID per grouping factor, so that brms correlates the
  # group-level effects of all categories, as projpred does
  set.seed(312)
  dat_ct <- dat
  dat_ct$yct <- factor(sample(c("a", "b", "c"), n, replace = TRUE))
  fml <- yct ~ x1 + (1 | f)
  nms <- brms:::projection_par_names(
    SW(brm(fml, data = dat_ct, family = categorical(), empty = TRUE))
  )
  cf <- setNames(rep(c(0.2, 0.5, -0.4), length.out = length(nms)), nms)
  cf[startsWith(nms, "sd_")] <- 0.5
  fit_ct <- ref_fit_draws(fml, dat_ct, categorical(), cf = cf)
  prj <- SW(projpred::project(fit_ct, predictor_terms = c("x1", "(1 | f)"),
                              ndraws = 6, seed = 42))
  fit_prj <- SW(SM(as_brmsfit(prj, loo = FALSE)))
  expect_match(deparse1(formula(fit_prj)$formula), "(1 | p_f | f)",
               fixed = TRUE)
  expect_true(all(c("sd_f__mub_Intercept", "sd_f__muc_Intercept",
                    "cor_f__mub_Intercept__muc_Intercept",
                    "r_f__mub[a,Intercept]") %in% variables(fit_prj)))
  keep <- fit_prj$projpred$draw_ids_prj
  expect_equal(unname(posterior_epred(fit_prj)),
               unname(unclass(projpred::proj_epred(prj))[keep, , ,
                                                         drop = FALSE]))
  expect_equal(
    unname(log_lik(fit_prj)),
    sub_rows(projpred::proj_linpred(prj, integrated = FALSE)$lpd, keep)
  )
})

test_that("as_brmsfit() converts traditional projections of negbinomial()", {
  fit_nb <- ref_fit_draws(cnt ~ x1 + x2, dat, negbinomial(),
                          cf = c(b_Intercept = 0.5, b_x1 = 0.5, b_x2 = 0),
                          aux = list(shape = 3))
  # get_refmodel() passes the 'shape' draws as 'dis'
  refm <- projpred::get_refmodel(fit_nb)
  expect_equal(refm$dis, as.vector(as.matrix(fit_nb, variable = "shape")))
  # 101 draws: as_brmsfit() drops one so that both chains have 50 draws
  prj <- SW(projpred::project(refm, predictor_terms = "x1", ndraws = 101,
                              seed = 21))
  fit_prj <- SW(as_brmsfit(prj))
  expect_setequal(variables(fit_prj), c("b_Intercept", "b_x1", "shape"))
  expect_equal(fit_prj$projpred$approach, "traditional")
  keep <- fit_prj$projpred$draw_ids_prj
  expect_false(identical(keep, seq_along(keep)))
  # 'shape' is the projected shape, not the shape of the reference draw
  expect_equal(as.vector(as.matrix(fit_prj, variable = "shape")),
               unname(prj$dis[keep]))
  expect_equal(unname(posterior_epred(fit_prj)),
               sub_rows(projpred::proj_epred(prj), keep))
  expect_equal(
    unname(log_lik(fit_prj)),
    sub_rows(projpred::proj_linpred(prj, integrated = FALSE)$lpd, keep)
  )
  expect_s3_class(fit_prj$criteria$loo, FIXED_TERMS_LOO_CLASS, exact = TRUE)

  # sqrt link: the submodel has the link of the reference model
  fit_sq <- ref_fit_draws(cnt ~ x1 + x2, dat, negbinomial(link = "sqrt"),
                          cf = c(b_Intercept = 1.5, b_x1 = 0.3, b_x2 = 0),
                          aux = list(shape = 3))
  prj_sq <- SW(projpred::project(fit_sq, predictor_terms = "x1",
                                 ndraws = 100, seed = 23))
  fit_prj_sq <- SW(as_brmsfit(prj_sq))
  keep <- fit_prj_sq$projpred$draw_ids_prj
  expect_equal(unname(posterior_epred(fit_prj_sq)),
               sub_rows(projpred::proj_epred(prj_sq), keep))

  # a fixed 'shape' of the reference model gives constant 'dis', and the
  # submodel has the projected shape
  fit_fix <- SW(brm(bf(cnt ~ x1 + x2, shape = 3), data = dat,
                    family = negbinomial(), empty = TRUE))
  b_fix <- as.matrix(fit_nb, variable = c("b_Intercept", "b_x1", "b_x2"))
  fit_fix$fit <- brms:::stanfit_from_draws(
    b_fix, chain = rep(1:2, each = nrow(b_fix) / 2), model_name = "reference"
  )
  expect_equal(projpred::get_refmodel(fit_fix)$dis, rep(3, nrow(b_fix)))
  prj_fix <- SW(projpred::project(fit_fix, predictor_terms = "x1",
                                  ndraws = 100, seed = 24))
  fit_prj_fix <- SW(as_brmsfit(prj_fix))
  keep <- fit_prj_fix$projpred$draw_ids_prj
  expect_equal(as.vector(as.matrix(fit_prj_fix, variable = "shape")),
               unname(prj_fix$dis[keep]))
  expect_equal(unname(log_lik(fit_prj_fix)),
               sub_rows(projpred::proj_linpred(prj_fix,
                                               integrated = FALSE)$lpd, keep))
})

test_that("as_brmsfit() supports cens() with the latent projection", {
  # lognormal with right censoring (cc = 1) and the projected 'dis' as 'sigma'
  fit_lc <- ref_fit_draws(ypos | cens(cc) ~ x1 + x2, dat, lognormal(),
                          cf = c(b_Intercept = 0.3, b_x1 = 0.5, b_x2 = 0),
                          aux = list(sigma = 0.4))
  sigma_ref <- as.vector(as.matrix(fit_lc, variable = "sigma"))
  prj <- project_latent(fit_lc, "x1", seed = 30, dis = sigma_ref)
  fit_prj <- SW(as_brmsfit(prj))
  expect_match(deparse1(formula(fit_prj)$formula), "cens(cc)", fixed = TRUE)
  keep <- fit_prj$projpred$draw_ids_prj
  # log likelihood with the censoring, from the projected draws
  mu <- unname(posterior_linpred(fit_prj))
  sigma <- unname(prj$dis[keep])
  y <- matrix(dat$ypos, nrow(mu), n, byrow = TRUE)
  cens <- matrix(dat$cc == 1, nrow(mu), n, byrow = TRUE)
  ll <- ifelse(
    cens,
    plnorm(y, mu, sigma, lower.tail = FALSE, log.p = TRUE),
    dlnorm(y, mu, sigma, log = TRUE)
  )
  expect_equal(unname(log_lik(fit_prj)), ll)
  expect_lpd_oscale(fit_prj, prj)
  expect_s3_class(fit_prj$criteria$loo, FIXED_TERMS_LOO_CLASS, exact = TRUE)

  # weibull with right censoring
  fit_wc <- ref_fit_draws(ypos | cens(cc) ~ x1 + x2, dat, weibull(),
                          cf = c(b_Intercept = 0.3, b_x1 = 0.5, b_x2 = 0),
                          aux = list(shape = 2))
  prj <- project_latent(fit_wc, "x1", seed = 31)
  fit_prj <- SW(as_brmsfit(prj))
  expect_true("shape" %in% variables(fit_prj))
  # brms: scale = mu / gamma(1 + 1 / shape), mu = exp(linear predictor)
  mu <- exp(unname(posterior_linpred(fit_prj)))
  shape <- as.vector(as.matrix(fit_prj, variable = "shape"))
  scale <- mu / gamma(1 + 1 / shape)
  ll <- ifelse(
    cens,
    pweibull(y, shape, scale, lower.tail = FALSE, log.p = TRUE),
    dweibull(y, shape, scale, log = TRUE)
  )
  expect_equal(unname(log_lik(fit_prj)), ll)
  expect_lpd_oscale(fit_prj, prj)
})

# Cox reference model fit without Stan: normal draws of the coefficients
# around 'cf' (SD 0.1) and simplex draws of the coefficients 'sbhaz' of the
# baseline hazard (one simplex per group of 'bhaz(gr = )')
ref_fit_cox <- function(formula, data, family = cox(), cf, groups = NULL,
                        ndraws = 400, nchains = 2, seed = 1) {
  set.seed(seed)
  fit <- SW(brm(formula, data = data, family = family, empty = TRUE))
  K <- standata(fit)$Kbhaz
  draws <- vapply(cf, function(m) rnorm(ndraws, m, 0.1), numeric(ndraws))
  sb_nms <- paste0("sbhaz[", seq_len(K), "]")
  if (!is.null(groups)) {
    sb_nms <- paste0("sbhaz[", rep(groups, each = K), ",",
                     rep(seq_len(K), length(groups)), "]")
  }
  for (g in seq_len(max(1, length(groups)))) {
    sb <- matrix(exp(rnorm(ndraws * K, 0, 0.3)), ndraws)
    draws <- cbind(draws, sb / rowSums(sb))
  }
  colnames(draws) <- c(names(cf), sb_nms)
  fit$fit <- brms:::stanfit_from_draws(
    draws, chain = rep(seq_len(nchains), each = ndraws / nchains),
    model_name = "reference"
  )
  fit
}

# log likelihood of a Cox model with right censoring 'cc' and the default
# tail rule "constant" from the linear predictor 'eta' and the 'sbhaz' draws
# (draws x observations)
cox_ll_base <- function(fit, eta, sbhaz) {
  bs <- fit$basis$bhaz$basis_matrix
  t_knot <- pmin(dat$ypos, attr(bs, "Boundary.knots")[2])
  h <- tcrossprod(sbhaz, brms:::bhaz_basis_matrix(t_knot, basis = bs))
  H <- t(vapply(seq_len(nrow(sbhaz)), function(s) {
    cbhaz_cox_ref(dat$ypos, sbhaz[s, ], bs, tail = "constant")
  }, numeric(n)))
  cens <- matrix(dat$cc == 1, nrow(eta), n, byrow = TRUE)
  ifelse(cens, -exp(eta) * H, log(h) + eta - exp(eta) * H)
}

test_that("as_brmsfit() converts latent projections of cox models", {
  fit_cx <- ref_fit_cox(ypos | cens(cc) ~ x1 + x2, dat,
                        cf = c(b_Intercept = -1, b_x1 = 0.5, b_x2 = 0))
  prj <- project_latent(fit_cx, "x1", seed = 34)
  fit_prj <- SW(as_brmsfit(prj))
  ids_ref <- fit_prj$projpred$draw_ids_ref
  # the baseline hazard of the reference draws, with the reference basis
  sbhaz <- unname(as.matrix(fit_prj, variable = "^sbhaz\\[", regex = TRUE))
  sbhaz_ref <- as.matrix(fit_cx, variable = "^sbhaz\\[", regex = TRUE)
  expect_equal(as.vector(sbhaz), as.vector(sbhaz_ref[ids_ref, ]))
  eta <- unname(posterior_linpred(fit_prj))
  expect_equal(unname(log_lik(fit_prj)), cox_ll_base(fit_cx, eta, sbhaz))
  expect_lpd_oscale(fit_prj, prj)
  expect_s3_class(fit_prj$criteria$loo, FIXED_TERMS_LOO_CLASS, exact = TRUE)

  # the basis of the submodel gives the values of the basis 'bs' at other
  # times than those of the data (the rows of the two bases can differ)
  expect_bhaz_basis <- function(fit_prj, bs) {
    bs_prj <- fit_prj$basis$bhaz$basis_matrix
    expect_s3_class(bs_prj, "MSpline")
    bounds <- attr(bs, "Boundary.knots")
    t_new <- seq(bounds[1], bounds[2], length.out = 7)
    for (integrate in c(FALSE, TRUE)) {
      expect_equal(
        brms:::bhaz_basis_matrix(t_new, integrate = integrate, basis = bs_prj),
        brms:::bhaz_basis_matrix(t_new, integrate = integrate, basis = bs)
      )
    }
  }
  # the submodel uses the stored basis of the reference model, here with
  # other boundary knots than the basis of the data
  fit_kn <- fit_cx
  fit_kn$basis$bhaz$basis_matrix <- splines2::mSpline(
    dat$ypos, df = 5, intercept = TRUE,
    Boundary.knots = c(0, 2 * max(dat$ypos))
  )
  prj <- project_latent(fit_kn, "x1", seed = 34)
  fit_prj <- SW(as_brmsfit(prj, loo = FALSE))
  expect_bhaz_basis(fit_prj, fit_kn$basis$bhaz$basis_matrix)
  eta <- unname(posterior_linpred(fit_prj))
  expect_equal(unname(log_lik(fit_prj)), cox_ll_base(fit_kn, eta, sbhaz))
  # brms 2.23.0 stored the basis with the predictor terms
  fit_old <- fit_kn
  fit_old$basis$dpars$mu$bhaz <- fit_old$basis$bhaz
  fit_old$basis$bhaz <- NULL
  prj <- project_latent(fit_old, "x1", seed = 34)
  fit_prj <- SW(as_brmsfit(prj, loo = FALSE))
  expect_bhaz_basis(fit_prj, fit_kn$basis$bhaz$basis_matrix)
  # without a stored basis, the basis of the data of the reference model
  fit_old$basis$dpars$mu$bhaz <- NULL
  prj <- project_latent(fit_old, "x1", seed = 34)
  fit_prj <- SW(as_brmsfit(prj, loo = FALSE))
  expect_bhaz_basis(fit_prj, fit_cx$basis$bhaz$basis_matrix)
  # with the defaults of the brms version of the fit: before brms 2.23.2,
  # the knots came from all times, not only from the event times
  fit_old$version$brms <- package_version("2.23.0")
  prj <- project_latent(fit_old, "x1", seed = 34)
  fit_prj <- SW(as_brmsfit(prj, loo = FALSE))
  bs_old <- fit_prj$basis$bhaz$basis_matrix
  bs_all <- brms:::bhaz_basis_matrix(
    dat$ypos, args = list(df = 5, intercept = TRUE)
  )
  for (a in c("knots", "Boundary.knots")) {
    expect_equal(attr(bs_old, a), attr(bs_all, a))
  }
  expect_false(isTRUE(all.equal(attr(bs_old, "knots"),
                                attr(fit_cx$basis$bhaz$basis_matrix, "knots"))))

  # baseline hazards that vary between groups are not supported
  fit_gr <- ref_fit_cox(ypos | cens(cc) + bhaz(gr = f) ~ x1 + x2, dat,
                        cf = c(b_Intercept = -1, b_x1 = 0.5, b_x2 = 0),
                        groups = c("a", "b", "c"))
  prj <- project_latent(fit_gr, "x1", seed = 35)
  expect_error(SW(as_brmsfit(prj)), "vary between groups")
})

test_that("as_brmsfit() handles left and interval censoring", {
  # left (-1) and interval (2) censoring
  dat_i <- dat
  dat_i$cc2 <- rep(c(0, 1, -1, 2), length.out = n)
  dat_i$yup <- dat_i$ypos * 1.5
  fit_li <- ref_fit_draws(ypos | cens(cc2, yup) ~ x1 + x2, dat_i,
                          lognormal(),
                          cf = c(b_Intercept = 0.3, b_x1 = 0.5, b_x2 = 0),
                          aux = list(sigma = 0.4))
  sigma_ref <- as.vector(as.matrix(fit_li, variable = "sigma"))
  prj <- project_latent(fit_li, "x1", seed = 34, dis = sigma_ref)
  fit_prj <- SW(as_brmsfit(prj))
  keep <- fit_prj$projpred$draw_ids_prj
  mu <- unname(posterior_linpred(fit_prj))
  sigma <- unname(prj$dis[keep])
  y <- matrix(dat_i$ypos, nrow(mu), n, byrow = TRUE)
  yup <- matrix(dat_i$yup, nrow(mu), n, byrow = TRUE)
  cc2 <- matrix(dat_i$cc2, nrow(mu), n, byrow = TRUE)
  ll <- dlnorm(y, mu, sigma, log = TRUE)
  ll[cc2 == 1] <- plnorm(y, mu, sigma, lower.tail = FALSE,
                         log.p = TRUE)[cc2 == 1]
  ll[cc2 == -1] <- plnorm(y, mu, sigma, log.p = TRUE)[cc2 == -1]
  ll[cc2 == 2] <- log(plnorm(yup, mu, sigma) - plnorm(y, mu, sigma))[cc2 == 2]
  expect_equal(unname(log_lik(fit_prj)), ll)
  expect_s3_class(fit_prj$criteria$loo, FIXED_TERMS_LOO_CLASS, exact = TRUE)

})

test_that("as_brmsfit() refuses cens() with the traditional projection", {
  # the traditional projection ignores the censoring: refused
  fit_gc <- ref_fit_glm(y | cens(cc) ~ x1 + x2, dat, gaussian(),
                        glm_formula = y ~ x1 + x2)
  prj <- SW(projpred::project(fit_gc, predictor_terms = "x1", ndraws = 100,
                              seed = 32))
  expect_error(as_brmsfit(prj), "'cens' is supported only with the latent")
})

test_that("as_brmsfit() supports trunc() with the latent projection", {
  # gaussian truncated at 0 with the projected 'dis' as 'sigma'
  fit_gt <- ref_fit_glm(ypos | trunc(lb = 0) ~ x1 + x2, dat, gaussian(),
                        glm_formula = ypos ~ x1 + x2)
  sigma_ref <- as.vector(as.matrix(fit_gt, variable = "sigma"))
  prj <- project_latent(fit_gt, "x1", seed = 40, dis = sigma_ref)
  fit_prj <- SW(as_brmsfit(prj))
  expect_match(deparse1(formula(fit_prj)$formula), "trunc(lb = 0)",
               fixed = TRUE)
  keep <- fit_prj$projpred$draw_ids_prj
  # log likelihood with the truncation, from the projected draws
  mu <- unname(posterior_linpred(fit_prj))
  sigma <- unname(prj$dis[keep])
  y <- matrix(dat$ypos, nrow(mu), n, byrow = TRUE)
  ll <- dnorm(y, mu, sigma, log = TRUE) -
    pnorm(0, mu, sigma, lower.tail = FALSE, log.p = TRUE)
  expect_equal(unname(log_lik(fit_prj)), ll)
  expect_lpd_oscale(fit_prj, prj)
  expect_s3_class(fit_prj$criteria$loo, FIXED_TERMS_LOO_CLASS, exact = TRUE)
  expect_true(all(posterior_predict(fit_prj) >= 0))
  # the mean of the normal distribution truncated at 0
  expect_equal(unname(posterior_epred(fit_prj)),
               mu + sigma * dnorm(mu / sigma) / pnorm(mu / sigma))
})

test_that("as_brmsfit() refuses trunc() with the traditional projection", {
  fit_gt <- ref_fit_glm(ypos | trunc(lb = 0) ~ x1 + x2, dat, gaussian(),
                        glm_formula = ypos ~ x1 + x2)
  # the traditional projection ignores the truncation: refused
  prj_tr <- SW(projpred::project(fit_gt, predictor_terms = "x1",
                                 ndraws = 100, seed = 42))
  expect_error(as_brmsfit(prj_tr),
               "'trunc' is supported only with the latent")
  expect_error(
    brms:::check_projection_ad(bf(ypos | cens(cc) + trunc(lb = 0) ~ x1),
                               latent = FALSE),
    "'cens', 'trunc' are .* the censoring and the truncation"
  )
})

test_that("as_brmsfit() converts projections with smooth and group terms", {
  set.seed(301)
  n_sm <- 60
  dat_sm <- data.frame(x = runif(n_sm), v = rnorm(n_sm), x2 = rnorm(n_sm),
                       g = factor(rep(paste0("g", 1:6), length.out = n_sm)))
  eff_g <- c(-0.6, -0.3, 0, 0.2, 0.4, 0.5)[as.integer(dat_sm$g)]
  eta_sm <- sin(6 * dat_sm$x) + 0.5 * dat_sm$v + eff_g
  dat_sm$y <- eta_sm + rnorm(n_sm, 0, 0.3)
  dat_sm$yc <- rpois(n_sm, exp(eta_sm))
  # existing levels of g only: brms draws new levels at random
  nd_sm <- dat_sm[c(2, 9, 17, 30), ]
  nd_sm$x <- c(0.1, 0.4, 0.6, 0.9)
  # draws of the reference model: the SDs log-normal, the others normal
  ref_fit_gamm <- function(formula, family, seed) {
    fit0 <- SW(brm(formula, data = dat_sm, family = family, empty = TRUE))
    nms <- brms:::projection_par_names(fit0)
    is_aux <- grepl("^(sds?_|sigma$)", nms)
    cf <- setNames(rep(0, sum(!is_aux)), nms[!is_aux])
    cf[c("b_Intercept", "b_v", "b_x2")] <- c(0.2, 0.5, 0.7)
    cf[grepl("^bs_", names(cf))] <- 1
    is_s <- grepl("^s_", names(cf))
    cf[is_s] <- rep(c(0.8, -0.5), length.out = sum(is_s))
    cf[grepl("^r_g", names(cf))] <- c(-0.6, -0.3, 0, 0.2, 0.4, 0.5)
    aux <- as.list(setNames(rep(0.5, sum(is_aux)), nms[is_aux]))
    ref_fit_draws(formula, dat_sm, family, cf = cf, aux = aux, seed = seed)
  }
  # the projection gives the predictions and the group SD of projpred
  expect_prj_conversion <- function(prj, info) {
    fit_prj <- SW(as_brmsfit(prj, loo = FALSE))
    keep <- fit_prj$projpred$draw_ids_prj
    expect_equal(unname(posterior_epred(fit_prj)),
                 sub_rows(projpred::proj_epred(prj), keep), info = info)
    expect_equal(
      unname(log_lik(fit_prj)),
      sub_rows(projpred::proj_linpred(prj, integrated = FALSE)$lpd, keep),
      info = info
    )
    expect_equal(unname(posterior_epred(fit_prj, newdata = nd_sm)),
                 sub_rows(projpred::proj_epred(prj, newdata = nd_sm), keep),
                 info = info)
    # the group SD of the submodel fit of the first draw (projpred's own
    # multilevel fit, projpred's GAMM fit of all draws at once, an lme4 fit,
    # or the lme4 part of a gamm4 fit)
    fit_1 <- prj$outdmin[[keep[1]]]
    if (inherits(fit_1, c("projpred_mlvl", "projpred_gamm_fixed"))) {
      sd_1 <- fit_1$sd[["g"]]
    } else if (inherits(fit_1, c("gamm4", "merMod"))) {
      mer_1 <- if (inherits(fit_1, "gamm4")) fit_1$mer else fit_1
      sd_1 <- attr(lme4::VarCorr(mer_1)$g, "stddev")
    } else {
      stop("Unexpected class of the submodel fit: ", class(fit_1)[1])
    }
    expect_equal(as.matrix(fit_prj, variable = "sd_g__Intercept")[1, 1],
                 unname(sd_1), info = info)
    fit_prj
  }
  # (A Bernoulli GAMM projection of these data gives a singular gamm4 fit.)
  cases <- list(
    gaussian = list(formula = y ~ s(x) + v + x2 + (1 | g),
                    family = gaussian(), seed = 302),
    poisson = list(formula = yc ~ s(x) + v + x2 + (1 | g),
                   family = poisson(), seed = 303)
  )
  for (fam_nm in names(cases)) {
    cs <- cases[[fam_nm]]
    fit_sm <- ref_fit_gamm(cs$formula, cs$family, seed = cs$seed)
    # GLMM submodel
    prj_mm <- SW(SM(projpred::project(
      fit_sm, predictor_terms = c("v", "(1 | g)"), ndraws = 20, seed = 305
    )))
    expect_prj_conversion(prj_mm, info = paste(fam_nm, "GLMM"))
    # GAMM submodel. projpred fits the Gaussian GAMM submodels of all draws at
    # once. Option 'projpred.mlvl_fixed_basis = FALSE' gives the gamm4 fits of
    # each draw.
    fixed_vals <- if (fam_nm == "gaussian") c(TRUE, FALSE) else FALSE
    for (fixed in fixed_vals) {
      info_gamm <- paste(fam_nm, "GAMM", if (fixed) "default" else "gamm4")
      prj <- local({
        old_opts <- options(projpred.mlvl_fixed_basis = fixed)
        on.exit(options(old_opts))
        SW(SM(projpred::project(fit_sm,
                                predictor_terms = c("s(x)", "v", "(1 | g)"),
                                ndraws = 20, seed = 304)))
      })
      if (!fixed) {
        expect_s3_class(prj$outdmin[[1]], "gamm4")
      }
      fit_prj <- expect_prj_conversion(prj, info = info_gamm)
      expect_true(all(c("sds_sx_1", "sd_g__Intercept", "r_g[g1,Intercept]") %in%
                        variables(fit_prj)), info = info_gamm)
      expect_false(anyNA(as.matrix(fit_prj, variable = "sds_sx_1")),
                   info = info_gamm)
    }
  }
})

test_that(paste(
  "as_brmsfit() returns the reference model fit for the submodel with all",
  "terms, and projects all draws by default"
), {
  # more draws than the earlier default of 400:
  fit_small <- ref_fit_glm(y ~ x1 + x2, dat, gaussian(), ndraws = 600)
  vs_full <- SW(projpred::varsel(fit_small, seed = 5, verbose = FALSE))
  # a smaller submodel: by default, all reference model draws are projected
  fit_1 <- SW(as_brmsfit(vs_full, nterms = 1, loo = FALSE))
  expect_true(is.brmsfit_projection(fit_1))
  expect_equal(ndraws(fit_1), 600)
  expect_equal(nchains(fit_1), nchains(fit_small))
  expect_error(SW(as_brmsfit(vs_full, nterms = c(1, 2))), "single value")
  expect_true(vs_full$full_ref)
  msg_ref <- "returns the reference model fit"
  # (a fit with a 'file' is not saved)
  vs_file <- vs_full
  vs_file$refmodel$fit$file <- tempfile(fileext = ".rds")
  expect_null(vs_file$refmodel$fit$criteria$loo)
  expect_message(fit_full <- SW(as_brmsfit(vs_file, nterms = 2)), msg_ref)
  expect_false(file.exists(vs_file$refmodel$fit$file))
  expect_false(is.brmsfit_projection(fit_full))
  expect_equal(as_draws_matrix(fit_full), as_draws_matrix(fit_small))
  expect_s3_class(fit_full$criteria$loo, "psis_loo")
  # a stored 'loo_subsample' criterion is not the 'loo' criterion
  vs_ss <- vs_full
  vs_ss$refmodel$fit$criteria$loo_subsample <-
    structure(list(), class = c("psis_loo_ss", "psis_loo", "loo"))
  fit_full_ss <- SM(SW(as_brmsfit(vs_ss, nterms = 2)))
  expect_s3_class(fit_full_ss$criteria[["loo"]], "psis_loo", exact = FALSE)
  expect_false(inherits(fit_full_ss$criteria[["loo"]], "psis_loo_ss"))
  # the 'loo' criterion and the reference model results of projpred's LOO:
  cvvs <- SW(projpred::cv_varsel(fit_small, validate_search = FALSE,
                                 seed = 5, verbose = FALSE))
  expect_message(fit_cv <- SW(as_brmsfit(cvvs, nterms = 2)), msg_ref)
  # (brms uses the relative efficiency of the chains, projpred r_eff = 1)
  expect_equal(unname(fit_cv$criteria$loo$pointwise[, "elpd_loo"]),
               unname(cvvs$summaries$ref$lppd), tolerance = 1e-3)
  # guards: a reference model fit that is not a brmsfit, no suggested size
  vs_bad <- vs_full
  vs_bad$refmodel$fit <- unclass(fit_small)
  expect_error(as_brmsfit(vs_bad, nterms = 2), "must be a 'brmsfit'")
  local_mocked_bindings(suggest_size = function(...) NA, .package = "projpred")
  expect_error(as_brmsfit(vs_full), "gave no submodel size")
  expect_message(fit_noloo <- as_brmsfit(vs_full, nterms = 2, loo = FALSE),
                 msg_ref)
  expect_null(fit_noloo$criteria$loo)
  # a projection that holds reference model draws:
  prj <- SW(projpred::project(vs_full, nterms = 2, ndraws = 100))
  expect_message(fit_prj <- as_brmsfit(prj, loo = FALSE), msg_ref)
  expect_equal(as_draws_matrix(fit_prj), as_draws_matrix(fit_small))
})

test_that("as_brmsfit() renames levels as brms in group-level parameters", {
  # levels with whitespace and commas in the grouping factor 'g' and in the
  # factor 'f2' with group-level slopes
  set.seed(321)
  dat_lv <- expand.grid(g = c("a b", "c, d", "e", "f"), f2 = c("u", "v w, x"),
                        rep = 1:10)
  dat_lv$x1 <- rnorm(nrow(dat_lv))
  dat_lv$y <- rnorm(nrow(dat_lv))
  fml <- y ~ x1 + f2 + (f2 | g)
  nms <- brms:::projection_par_names(SW(brm(fml, data = dat_lv, empty = TRUE)))
  is_aux <- grepl("^(sd_|sigma$)", nms)
  cf <- setNames(rep(c(0.5, -0.4, 0.2), length.out = sum(!is_aux)),
                 nms[!is_aux])
  cf[startsWith(names(cf), "cor_")] <- 0
  aux <- as.list(setNames(rep(0.5, sum(is_aux)), nms[is_aux]))
  fit_lv <- ref_fit_draws(fml, dat_lv, gaussian(), cf = cf, aux = aux)
  prj <- SW(SM(projpred::project(fit_lv, predictor_terms = c("f2", "(f2 | g)"),
                                 ndraws = 10, seed = 45)))
  fit_prj <- SW(SM(as_brmsfit(prj, loo = FALSE)))
  expect_true(all(c("sd_g__f2vwx", "cor_g__Intercept__f2vwx",
                    "r_g[a.b,Intercept]", "r_g[c,.d,f2vwx]") %in%
                    variables(fit_prj)))
  keep <- fit_prj$projpred$draw_ids_prj
  expect_equal(unname(posterior_epred(fit_prj)),
               sub_rows(projpred::proj_epred(prj), keep))
})

test_that("the error for draws that do not match lists only non-empty sets", {
  msg_start <- paste("The projected draws do not match the parameters of",
                     "the brms submodel.")
  msg <- tryCatch(brms:::stop_draws_mismatch("sd_g__x", character(0)),
                  error = conditionMessage)
  expect_equal(msg, paste(msg_start, "Missing: 'sd_g__x'."))
  # a name with braces is not evaluated by glue
  msg <- tryCatch(brms:::stop_draws_mismatch(character(0), "b_{x}"),
                  error = conditionMessage)
  expect_equal(msg, paste(msg_start, "Not used: 'b_{x}'."))
})
