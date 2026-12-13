context("Tests for as_brmsfit() of projpred objects")

skip_on_cran()
skip_if_not_installed("projpred", "3.0.0")

SM <- suppressMessages
SW <- suppressWarnings

# Most latent tests compare the result with projpred's predictions without
# the lost signal. projpred versions without the lost signal ignore the option.
# teardown() restores the option at the end of the file, also after an error.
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

# elpd of submodel size 'k' from summary.vsel()
summary_elpd <- function(vs, k, col = "elpd") {
  ps <- summary(vs, stats = "elpd", deltas = FALSE)$perf_sub
  ps[ps$size == k, col]
}

# rows 'keep' of the output of a projpred prediction function
sub_rows <- function(p, keep) {
  unname(unclass(p)[keep, , drop = FALSE])
}

# class of the LOO without validated search of a submodel
FIXED_TERMS_LOO_CLASS <- c("projpred_loo_fixed_terms", "psis_loo",
                           "importance_sampling_loo", "loo")

# The tests compare with these elements of projpred objects (projpred
# 3.0.0): 'summaries$sub[[k + 1]]$lppd', its response-scale version
# 'summaries$sub[[k + 1]]$oscale$lppd' (latent projection), the same of
# 'summaries_fast', and 'loo_inds' of a vsel, 'cl_ref' of a projection.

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

vs_val <- SW(projpred::cv_varsel(fit_gauss, validate_search = TRUE,
                                 nterms_max = 2, seed = 5, verbose = FALSE))

test_that("as_brmsfit() of a vsel stores the validated LOO", {
  fit_prj <- SW(as_brmsfit(vs_val, nterms = 2, ndraws = 100))
  expect_equal(fit_prj$projpred$predictor_terms,
               vs_val$predictor_ranking[1:2])
  lo <- loo(fit_prj)
  expect_s3_class(lo, c("projpred_loo", "loo"), exact = TRUE)
  expect_equal(lo$estimates["elpd_loo", "Estimate"], summary_elpd(vs_val, 2))
  expect_equal(unname(lo$pointwise[, "elpd_loo"]),
               vs_val$summaries$sub[[3]]$lppd)
  # p_loo is the lpd of the projected draws minus the validated elpd
  lpd <- sum(apply(log_lik(fit_prj), 2, brms:::log_mean_exp))
  expect_equal(lo$estimates["p_loo", "Estimate"],
               lpd - summary_elpd(vs_val, 2))
  # the Pareto k values are those of the reference PSIS-LOO weights
  pk_ref <- loo::pareto_k_values(SW(loo::psis(-log_lik(fit_gauss),
                                              r_eff = 1)))
  expect_equal(lo$diagnostics$pareto_k, as.vector(pk_ref))
  pr <- capture.output(print(lo))
  expect_true(any(grepl("with validated search, submodel size 2", pr)))
  # loo(validated = FALSE) gives the LOO of the projection, with the
  # importance-sampling object of the 'loo' criterion
  lo_nv <- SW(loo(fit_prj, validated = FALSE))
  expect_s3_class(lo_nv, FIXED_TERMS_LOO_CLASS, exact = TRUE)
  expect_identical(lo_nv$psis_object, lo$psis_object)
  # the stored copy has no importance-sampling object
  expect_s3_class(fit_prj$projpred$loo, FIXED_TERMS_LOO_CLASS, exact = TRUE)
  expect_null(fit_prj$projpred$loo$psis_object)
  prj <- projpred::project(vs_val, nterms = 2, ndraws = 100)
  expect_equal(lo_nv$pointwise, SW(as_brmsfit(prj))$criteria$loo$pointwise)
  expect_identical(SW(loo(fit_prj, validated = TRUE)), lo)
  # with standard importance sampling (few draws), the stored copy is the
  # whole LOO object
  fit_sis <- SW(SM(as_brmsfit(vs_val, nterms = 2, ndraws = 20)))
  expect_true("sis_object" %in% names(fit_sis$projpred$loo))
  expect_false("psis_object" %in% names(fit_sis$projpred$loo))
  expect_identical(SW(loo(fit_sis, validated = FALSE)), fit_sis$projpred$loo)
  # no Pareto k line if no value is above the threshold
  lo_good <- lo
  lo_good$diagnostics$pareto_k[] <- 0
  pr_good <- capture.output(print(lo_good))
  expect_true(!any(grepl("Pareto k", pr_good, fixed = TRUE)))
  # the Pareto k threshold is at most 0.7, as in kfold()
  lo_big <- lo
  attr(lo_big, "dims")[1] <- 1e5
  n_k <- length(lo$diagnostics$pareto_k)
  lo_big$diagnostics$pareto_k[] <- c(NA, 1, rep(0, n_k - 2))
  pr_big <- capture.output(print(lo_big))
  expect_true(any(grepl("1 Pareto k values of the reference PSIS-LOO weights",
                        pr_big, fixed = TRUE)))
  expect_true(any(grepl("are > 0.7.", pr_big, fixed = TRUE)))
  # the same terms in another order keep the validated LOO
  fit_perm <- SW(as_brmsfit(
    vs_val, predictor_terms = rev(vs_val$predictor_ranking[1:2]),
    ndraws = 100
  ))
  expect_s3_class(fit_perm$criteria$loo, "projpred_loo")
})

test_that("the search overfit uses the first usable elpd source", {
  fit_prj <- SW(as_brmsfit(vs_val, nterms = 2, ndraws = 100))
  lo <- loo(fit_prj)
  lo_nv <- SW(loo(fit_prj, validated = FALSE))
  # the search overfit with the LOO without validated search as the source
  # (projpred versions that store 'summaries_fast' for full LOO-CV use it
  # first, so it is removed here): elpd without validated search minus
  # validated elpd, with the SE of the pointwise differences
  vs_loo <- vs_val
  vs_loo$summaries_fast <- NULL
  lo_l <- SW(loo(SW(as_brmsfit(vs_loo, nterms = 2, ndraws = 100))))
  expect_identical(attr(lo_l, "search_overfit_source"), "loo")
  overfit <- attr(lo_l, "search_overfit")
  expect_equal(overfit[["Estimate"]],
               lo_nv$estimates["elpd_loo", "Estimate"] -
                 lo$estimates["elpd_loo", "Estimate"])
  d <- lo_nv$pointwise[, "elpd_loo"] - lo$pointwise[, "elpd_loo"]
  expect_equal(overfit[["SE"]], sqrt(n) * sd(d))
  expect_equal(names(overfit), c("Estimate", "SE"))
  # with projpred's LOO-CV along the full-data predictor ranking, the search
  # overfit comes from these results (here the validated results plus 0.5)
  vs_fd <- vs_loo
  vs_fd$summaries_fulldata_path <- vs_val$summaries
  for (k in seq_along(vs_fd$summaries_fulldata_path$sub)) {
    vs_fd$summaries_fulldata_path$sub[[k]]$lppd <-
      vs_fd$summaries_fulldata_path$sub[[k]]$lppd + 0.5
  }
  fit_fd <- SW(as_brmsfit(vs_fd, nterms = 2, ndraws = 100))
  lo_fd <- SW(loo(fit_fd))
  expect_equal(attr(lo_fd, "search_overfit"), c(Estimate = 0.5 * n, SE = 0))
  # the print names the source and has fixed decimals (20.0, not 20)
  pr_fd <- capture.output(print(lo_fd))
  expect_true(any(grepl(
    "Search overfit (fold-wise projections): 20.0 (SE 0.0).", pr_fd,
    fixed = TRUE
  )))
  expect_true(any(grepl(
    "Search overfit = elpd without validated search minus validated elpd.",
    pr_fd, fixed = TRUE
  )))
  expect_true(any(grepl("Search overfit (no validated search): ",
                        capture.output(print(lo_l)), fixed = TRUE)))
  # projpred's results with NA for a validated observation: the next source
  # (here the LOO without validated search, because 'vs_loo' has no
  # 'summaries_fast'), with a message
  vs_fd$summaries_fulldata_path$sub[[3]]$lppd[1] <- NA
  expect_message(fit_fd_na <- SW(as_brmsfit(vs_fd, nterms = 2, ndraws = 100)),
                 "so the search overfit does not use them")
  expect_equal(attr(SW(loo(fit_fd_na)), "search_overfit"), overfit)
  expect_identical(attr(SW(loo(fit_fd_na)), "search_overfit_source"), "loo")
  # with projpred's fast PSIS-LOO along the full-data search path (here the
  # validated results plus 0.25)
  vs_ps <- vs_val
  vs_ps$summaries_fast <- vs_val$summaries
  for (k in seq_along(vs_ps$summaries_fast$sub)) {
    vs_ps$summaries_fast$sub[[k]]$lppd <-
      vs_ps$summaries_fast$sub[[k]]$lppd + 0.25
  }
  lo_ps <- SW(loo(SW(as_brmsfit(vs_ps, nterms = 2, ndraws = 100))))
  expect_equal(attr(lo_ps, "search_overfit"), c(Estimate = 0.25 * n, SE = 0))
  expect_identical(attr(lo_ps, "search_overfit_source"), "psis")
  expect_true(any(grepl(
    "Search overfit (one projection): ",
    capture.output(print(lo_ps)), fixed = TRUE
  )))
  # the source of 'lo' depends on the projpred version, so only the start of
  # the line is checked ('lo_fd', 'lo_l' and 'lo_ps' check the labels)
  pr <- capture.output(print(lo))
  expect_true(any(grepl("Search overfit (", pr, fixed = TRUE)))
})

test_that("loo_epred() and loo_compare() use the stored LOO of a vsel", {
  fit_prj <- SW(as_brmsfit(vs_val, nterms = 2, ndraws = 100))
  # LOO predictions use the ratios of the LOO without validated search
  ll_ref <- log_lik(fit_gauss, draw_ids = fit_prj$projpred$draw_ids_ref)
  ps <- SW(loo::psis(-ll_ref, r_eff = 1))
  ep <- SW(loo::E_loo(posterior_epred(fit_prj), ps, type = "mean",
                      log_ratios = -ll_ref))$value
  expect_equal(as.vector(SW(loo_epred(fit_prj))), as.vector(ep))

  # comparison of two submodel sizes and with the reference model
  fit_prj1 <- SW(as_brmsfit(vs_val, nterms = 1, ndraws = 100))
  lc <- SW(loo_compare(fit_prj, fit_prj1))
  expect_equal(max(abs(lc[, "elpd_diff"])),
               abs(summary_elpd(vs_val, 2) - summary_elpd(vs_val, 1)))
  fit_ref <- SW(add_criterion(fit_gauss, "loo"))
  expect_warning(lc_ref <- loo_compare(fit_ref, fit_prj), NA)
  expect_equal(nrow(lc_ref), 2)
})

test_that("as_brmsfit() of a vsel says when the LOO is not validated", {
  vs_nv <- SW(projpred::cv_varsel(fit_gauss, validate_search = FALSE,
                                  nterms_max = 2, seed = 5, verbose = FALSE))
  expect_message(fit_nv <- SW(as_brmsfit(vs_nv, nterms = 2, ndraws = 100)),
                 "no validated search results")
  expect_s3_class(fit_nv$criteria$loo, FIXED_TERMS_LOO_CLASS, exact = TRUE)
  # it is the LOO of the projection
  prj <- projpred::project(vs_nv, nterms = 2, ndraws = 100)
  fit_prj <- SW(as_brmsfit(prj))
  expect_equal(fit_nv$criteria$loo$pointwise, fit_prj$criteria$loo$pointwise)

  vs_vs <- SW(projpred::varsel(fit_gauss, nterms_max = 2, seed = 5,
                               verbose = FALSE))
  expect_message(fit_vs <- SW(as_brmsfit(vs_vs, nterms = 2, ndraws = 100)),
                 "varsel\\(\\) results")
  expect_s3_class(fit_vs$criteria$loo, FIXED_TERMS_LOO_CLASS, exact = TRUE)

  terms_other <- setdiff(c("x1", "x2", "x3", "f"),
                         vs_val$predictor_ranking[1])[1:2]
  expect_message(
    fit_other <- SW(as_brmsfit(vs_val, predictor_terms = terms_other,
                               ndraws = 100)),
    "not the first terms of the predictor ranking"
  )
  expect_s3_class(fit_other$criteria$loo, FIXED_TERMS_LOO_CLASS, exact = TRUE)

  # print() gives the projpred header with the reason, then the loo output
  pr_nv <- capture.output(print(loo(fit_nv)))
  i_head <- grep(paste0(
    "LOO-CV of the projpred submodel without validated search ",
    "(submodel size 2)."
  ), pr_nv, fixed = TRUE)
  expect_length(i_head, 1)
  expect_identical(paste(pr_nv[i_head + 1:2], collapse = " "), paste(
    "The elpd does not include the selection of the predictor terms",
    "(no validated search results)."
  ))
  expect_identical(pr_nv[i_head + 3],
                   "The log likelihood uses the 100 projected draws.")
  expect_identical(pr_nv[i_head + 4], paste(
    "The importance weights are the PSIS-LOO weights of the reference model."
  ))
  expect_identical(pr_nv[i_head + 5],
                   "The Pareto k values are from these weights.")
  expect_true(all(nchar(pr_nv[i_head:(i_head + 5)]) <= 80))
  # the loo output follows, with the class of the loo package
  i_loo <- grep("Computed from 100", pr_nv, fixed = TRUE)
  expect_length(i_loo, 1)
  expect_lt(i_head, i_loo)
  expect_true(!any(grepl("projpred_loo_fixed_terms", pr_nv, fixed = TRUE)))
  pr_other <- paste(capture.output(print(fit_other$criteria$loo)),
                    collapse = " ")
  expect_true(grepl("not the first terms of the predictor ranking",
                    pr_other, fixed = TRUE))
  # a projection object has no vsel, so the print gives no reason
  pr_prj <- capture.output(print(fit_prj$criteria$loo))
  expect_true(any(grepl(
    "The elpd does not include the selection of the predictor terms.",
    pr_prj, fixed = TRUE
  )))
})

test_that("as_brmsfit() gives the LOO warnings only for the stored LOO", {
  # a Pareto k warning of the LOO without validated search
  loo_orig <- brms:::projection_loo
  local_mocked_bindings(projection_loo = function(...) {
    warning("Some Pareto k diagnostic values are too high (test).")
    loo_orig(...)
  })
  pk <- "Pareto k diagnostic values are too high \\(test\\)"
  prj <- projpred::project(fit_gauss, predictor_terms = "x1", ndraws = 100,
                           seed = 22)
  expect_warning(fit_p <- SM(as_brmsfit(prj)), pk)
  # without validated elpd, the 'loo' criterion is the LOO without validated
  # search
  expect_identical(loo(fit_p, validated = FALSE), fit_p$criteria$loo)
  expect_error(loo(SW(as_brmsfit(prj, loo = FALSE)), validated = FALSE),
               "No stored LOO without validated search")
  # the 'loo' criterion is the validated elpd, so as_brmsfit() and loo() give
  # no warning. loo(validated = FALSE) gives the warning with the LOO without
  # validated search
  expect_no_warning(fit_v <- SM(as_brmsfit(vs_val, nterms = 2, ndraws = 100)))
  expect_no_warning(loo(fit_v))
  expect_warning(loo(fit_v, validated = FALSE), pk)
  # without validated search (the second term alone is not the first term
  # of the ranking): the warning
  expect_warning(
    SM(as_brmsfit(vs_val, ndraws = 100,
                  predictor_terms = vs_val$predictor_ranking[2])),
    pk
  )
  # K-fold: no 'loo' criterion (the LOO without validated search is not a
  # criterion), so no warning
  vs_kf <- vs_val
  vs_kf$cv_method <- "kfold"
  vs_kf$K <- 4
  expect_no_warning(
    fit_kf <- SM(as_brmsfit(vs_kf, nterms = 2, ndraws = 100))
  )
  expect_s3_class(fit_kf$criteria$kfold, "kfold")
  expect_null(fit_kf$criteria[["loo"]])
  # loo() gives the LOO without validated search with its warnings
  expect_warning(SM(loo(fit_kf)), pk)
  # other warnings are not held
  local_mocked_bindings(projection_loo = function(...) {
    warning("other test warning")
    loo_orig(...)
  })
  expect_warning(SM(as_brmsfit(vs_val, nterms = 2, ndraws = 100)),
                 "other test warning")
})

test_that("as_brmsfit() of a vsel refuses clustered projected draws", {
  expect_error(as_brmsfit(vs_val, nterms = 2, nclusters = 5), "nclusters")
  expect_error(as_brmsfit(vs_val, nterms = 2, refit_prj = FALSE),
               "refit_prj")
  expect_error(SW(as_brmsfit(vs_val, nterms = 1:2)), "single value")
})

test_that("as_brmsfit() of a subsampled vsel stores 'loo_subsample'", {
  nloo <- 15
  vs_ss <- SW(projpred::cv_varsel(fit_gauss, validate_search = TRUE,
                                  nterms_max = 2, nloo = nloo, seed = 5,
                                  verbose = FALSE))
  expect_message(fit_ss <- SW(as_brmsfit(vs_ss, nterms = 2, ndraws = 100)),
                 "validated elpd is the 'loo_subsample' criterion")
  ss <- fit_ss$criteria$loo_subsample
  expect_s3_class(ss, c("projpred_loo_ss", "psis_loo_ss", "psis_loo",
                        "importance_sampling_loo", "loo"), exact = TRUE)
  # print(): the projpred header as for LOO-CV and K-fold CV, then the
  # output of the loo package
  pr_ss <- capture.output(print(ss))
  i_head <- grep(
    "elpd from projpred (LOO-CV with validated search, submodel size 2).",
    pr_ss, fixed = TRUE
  )
  expect_length(i_head, 1)
  expect_true(any(grepl(
    paste(nloo, "of", n, "observations in the subsample"), pr_ss,
    fixed = TRUE
  )))
  expect_true(any(grepl("reference PSIS-LOO weights", pr_ss, fixed = TRUE)))
  # the lines of the projpred header have at most 80 characters
  expect_match(pr_ss[i_head + 7], "reference PSIS-LOO weights", fixed = TRUE)
  expect_true(all(nchar(pr_ss[i_head:(i_head + 7)]) <= 80))
  # the header of the estimates table of the loo package
  i_loo <- grep("Estimate +SE +subsampling SE", pr_ss)
  expect_length(i_loo, 1)
  expect_lt(i_head, i_loo)
  expect_false(identical(capture.output(print(ss, digits = 3)), pr_ss))
  # as a brmsfit after add_criterion(fit, "loo_subsample"), the result has no
  # 'loo' criterion. loo() gives the LOO without validated search with a
  # message
  expect_null(fit_ss$criteria[["loo"]])
  lo_nv <- fit_ss$projpred$loo
  expect_s3_class(lo_nv, FIXED_TERMS_LOO_CLASS, exact = TRUE)
  msg_nv <- paste0("does not include the selection .* stored ",
                   "'loo_subsample' criterion; loo_subsample\\(\\) returns it")
  # (SW(): the Pareto k warnings of this LOO with 100 draws)
  expect_message(lo <- SW(loo(fit_ss)), msg_nv)
  expect_identical(lo, lo_nv)
  expect_message(lo <- SW(loo(fit_ss, save_psis = TRUE)), NA)
  expect_identical(lo, lo_nv)
  expect_message(lo <- SW(loo(fit_ss, validated = FALSE)), NA)
  expect_identical(lo, lo_nv)
  # the search overfit uses projpred's fast PSIS-LOO along the full-data
  # search path (also the approximation of the subsampled LOO): it is the sum
  # of these values minus the validated estimate, with the SE and the
  # subsampling SE
  overfit <- attr(ss, "search_overfit")
  expect_identical(attr(ss, "search_overfit_source"), "psis")
  lppd_fast <- vs_ss$summaries_fast$sub[[3]]$lppd
  expect_equal(overfit[["Estimate"]],
               sum(lppd_fast) - ss$estimates["elpd_loo", "Estimate"])
  expect_equal(names(overfit), c("Estimate", "SE", "subsampling SE"))
  expect_true(all(is.finite(overfit)))
  # the approximation error of the difference is that of the validated elpd
  expect_equal(overfit[["subsampling SE"]],
               ss$estimates["elpd_loo", "subsampling SE"])
  expect_true(any(grepl("Search overfit .* subsampling SE", pr_ss)))
  # with projpred's LOO-CV along the full-data predictor ranking for the
  # subsample only (here the validated results plus 0.5), the estimate is the
  # sum of the subsample differences scaled to all observations
  vs_ss_fd <- vs_ss
  vs_ss_fd$summaries_fulldata_path <- vs_ss$summaries
  for (k in seq_along(vs_ss_fd$summaries_fulldata_path$sub)) {
    lppd_k <- vs_ss_fd$summaries_fulldata_path$sub[[k]]$lppd + 0.5
    lppd_k[-vs_ss$loo_inds] <- NA
    vs_ss_fd$summaries_fulldata_path$sub[[k]]$lppd <- lppd_k
  }
  fit_ss_fd <- SW(SM(as_brmsfit(vs_ss_fd, nterms = 2, ndraws = 100)))
  overfit_fd <- attr(fit_ss_fd$criteria$loo_subsample, "search_overfit")
  expect_equal(overfit_fd[["Estimate"]], 0.5 * n)
  expect_equal(unname(overfit_fd[c("SE", "subsampling SE")]), c(0, 0))
  expect_message(lo2 <- SW(loo(fit_gauss, fit_ss)), msg_nv)
  expect_equal(lo2$loos[[2]]$pointwise, lo_nv$pointwise)
  expect_message(SW(loo(fit_gauss, fit_ss, save_psis = TRUE)), msg_nv)
  # loo_subsample() returns the stored criterion ('ls2' and 'ls3' check it
  # with a further model)
  lss <- loo_subsample(fit_ss)
  expect_equal(lss$estimates, ss$estimates)
  expect_equal(lss$pointwise, ss$pointwise)
  # loo_compare() with criterion = "loo" stops
  expect_error(loo_compare(fit_ss, fit_gauss),
               "does not contain a precomputed 'loo' criterion")
  # add_criterion() with "loo" stores the LOO without validated search
  expect_message(fit_ss_loo <- SW(add_criterion(fit_ss, "loo")), msg_nv)
  expect_equal(fit_ss_loo$criteria$loo$pointwise, lo_nv$pointwise)
  expect_message(loo(fit_ss_loo), NA)
  expect_error(add_criterion(fit_ss, "kfold"),
               "add_criterion\\(\\) with 'kfold'")
  expect_error(kfold(fit_ss), "kfold\\(\\) other than the stored")
  expect_equal(nrow(ss$pointwise), nloo)
  expect_equal(unname(ss$pointwise[, "idx"]), sort(vs_ss$loo_inds))
  expect_equal(ss$estimates["elpd_loo", "Estimate"], summary_elpd(vs_ss, 2))
  se <- sqrt(ss$estimates["elpd_loo", "SE"]^2 +
               ss$estimates["elpd_loo", "subsampling SE"]^2)
  expect_equal(se, summary_elpd(vs_ss, 2, col = "elpd.se"))
  # the same subsample in the reference model
  fit_ref <- SW(add_criterion(fit_gauss, "loo_subsample", observations = ss))
  ss_ref <- fit_ref$criteria$loo_subsample
  expect_equal(ss_ref$pointwise[, "idx"], ss$pointwise[, "idx"])
  lc <- SW(loo::loo_compare(ss_ref, ss))
  expect_equal(nrow(lc), 2)
  # loo_subsample() of both fits uses both stored criteria, with the model
  # names of the call
  ls2 <- SW(loo_subsample(fit_ref, fit_ss))
  expect_equal(names(ls2$loos), c("fit_ref", "fit_ss"))
  expect_equal(ls2$loos$fit_ss$estimates, ss$estimates)
  expect_equal(nrow(ls2$diffs), 2)
  ls3 <- SW(loo_subsample(fit_ss, fit_ref))
  expect_equal(names(ls3$loos), c("fit_ss", "fit_ref"))
  # model_weights() with weights = "loo" uses the LOO without validated
  # search, with the message
  looic <- c(lo_nv$estimates["looic", "Estimate"],
             SW(loo(fit_gauss))$estimates["looic", "Estimate"])
  w_exp <- exp(-(looic - min(looic)) / 2)
  w_exp <- setNames(w_exp / sum(w_exp), c("fit_ss", "fit_gauss"))
  expect_message(w <- SW(model_weights(fit_ss, fit_gauss, weights = "loo")),
                 msg_nv)
  expect_equal(w, w_exp)
  expect_message(w <- SW(model_weights(fit_gauss, fit_ss, weights = "loo")),
                 msg_nv)
  expect_equal(w, rev(w_exp))
})

test_that("as_brmsfit() of a K-fold vsel stores 'kfold'", {
  K <- 4
  folds <- rep(seq_len(K), length.out = n)
  cvfits <- lapply(seq_len(K), function(k) {
    ref_fit_glm(y ~ x1 + x2 + x3 + f, dat[folds != k, ], gaussian(),
                seed = k + 10)
  })
  attr(cvfits, "folds") <- folds
  vs_kf <- SW(projpred::cv_varsel(fit_gauss, cv_method = "kfold",
                                  cvfits = cvfits, nterms_max = 2, seed = 5,
                                  verbose = FALSE))
  msgs <- capture_messages(fit_kf <- SW(as_brmsfit(vs_kf, nterms = 2,
                                                   ndraws = 100)))
  expect_true(any(grepl("validated elpd is the 'kfold' criterion", msgs)))
  expect_true(!any(grepl("folds", msgs)))
  kf <- fit_kf$criteria$kfold
  expect_s3_class(kf, c("projpred_loo", "kfold", "loo"), exact = TRUE)
  # as a brmsfit after add_criterion(fit, "kfold")
  expect_null(fit_kf$criteria[["loo"]])
  expect_s3_class(fit_kf$projpred$loo, FIXED_TERMS_LOO_CLASS, exact = TRUE)
  expect_message(SW(loo(fit_kf)),
                 "stored 'kfold' criterion; kfold\\(\\) returns")
  # loo(validated = FALSE) gives the same LOO without a message. K-fold CV
  # has no search overfit
  expect_message(lo_nv <- SW(loo(fit_kf, validated = FALSE)), NA)
  expect_identical(lo_nv, fit_kf$projpred$loo)
  expect_null(attr(kf, "search_overfit"))
  expect_true(!any(grepl("Search overfit", capture.output(print(kf)))))
  kf2 <- kfold(fit_kf)
  expect_equal(kf2$estimates, kf$estimates)
  expect_error(kfold(fit_kf, K = 2), "kfold\\(\\) other than the stored")
  expect_error(kfold(fit_kf, chains = 2), "kfold\\(\\) other than the stored")
  # the stored criteria of both fits, with the model names of the call
  fit_gk <- fit_gauss
  fit_gk$criteria$kfold <- kf
  kf3 <- kfold(fit_kf, fit_gk, compare = FALSE)
  expect_equal(names(kf3$loos), c("fit_kf", "fit_gk"))
  kf4 <- kfold(fit_gk, fit_kf, compare = FALSE)
  expect_equal(names(kf4$loos), c("fit_gk", "fit_kf"))
  expect_equal(kf4$loos$fit_kf$estimates, kf$estimates)
  expect_equal(nrow(SW(kfold(fit_kf, fit_gk))$diffs), 2)
  # model_weights() with weights = "kfold" stops in both orders
  msg <- "is not available for a 'brmsfit_projection'"
  expect_error(model_weights(fit_kf, fit_gk, weights = "kfold"), msg)
  expect_error(model_weights(fit_gk, fit_kf, weights = "kfold"), msg)
  expect_error(loo_subsample(fit_kf), "without a stored 'loo_subsample'")
  expect_error(loo_compare(fit_kf, fit_gauss), "precomputed 'loo' criterion")
  expect_equal(attr(kf, "K"), K)
  expect_equal(as.integer(attr(kf, "folds")), folds)
  expect_equal(kf$estimates["elpd_kfold", "Estimate"],
               summary_elpd(vs_kf, 2))
  pr <- capture.output(print(kf))
  expect_true(any(grepl("4-fold CV", pr, fixed = TRUE)))
  fit_kf1 <- SW(as_brmsfit(vs_kf, nterms = 1, ndraws = 100))
  lc <- SW(loo_compare(fit_kf, fit_kf1, criterion = "kfold"))
  expect_equal(max(abs(lc[, "elpd_diff"])),
               abs(summary_elpd(vs_kf, 2) - summary_elpd(vs_kf, 1)))

  # the folds of a stored 'kfold' criterion of the reference model fit
  vs_kf2 <- vs_kf
  vs_kf2$refmodel$fit$criteria$kfold <-
    structure(list(), folds = folds, class = c("kfold", "loo"))
  msgs <- capture_messages(SW(as_brmsfit(vs_kf2, nterms = 2, ndraws = 100)))
  expect_true(!any(grepl("folds", msgs)))
  vs_kf2$refmodel$fit$criteria$kfold <-
    structure(list(), folds = rev(folds), class = c("kfold", "loo"))
  expect_message(SW(as_brmsfit(vs_kf2, nterms = 2, ndraws = 100)),
                 "folds or fold labels of projpred::cv_varsel\\(\\) differ")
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
  # the validated LOO of a vsel
  fit_val <- SW(as_brmsfit(vs_val, nterms = 2, ndraws = 100))
  looic_val <- c(summary_elpd(vs_val, 2) * -2, looic[2])
  w_val <- exp(-(looic_val - min(looic_val)) / 2)
  expect_equal(unname(SW(model_weights(fit_val, fit_gauss, weights = "loo"))),
               w_val / sum(w_val))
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

# latent projection with 100 projected draws
project_latent <- function(fit, terms, seed, ...) {
  SW(SM(projpred::project(
    fit, latent = TRUE, predictor_terms = terms, ndraws = 100, seed = seed,
    ...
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
  # projpred versions without the latent projection of these families give
  # an error for them
  project_trials <- function(fit) {
    tryCatch(project_latent(fit, "x1", seed = 18), error = function(e) {
      if (!grepl("does not support the brms family", conditionMessage(e),
                 fixed = TRUE)) {
        stop(e)
      }
      NULL
    })
  }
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
    prj <- project_trials(fit)
    skip_if(is.null(prj), "projpred has no latent projection of these families")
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
  prj_fix <- project_trials(fit_fix)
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

# projpred with the lost signal of the latent projection
projpred_has_lost <- "latent_lost" %in% names(formals(projpred::extend_family))

# latent projection with the lost signal ("draws"). The other latent tests
# of this file use "none", as set by 'old_opts_lost'.
project_lost <- function(fit, terms, seed, ...) {
  with_latent_lost("draws", project_latent(fit, terms, seed = seed, ...))
}

# log of the mean over the draws of exp() of a log likelihood matrix
lpd_mean <- function(ll) {
  apply(ll, 2, function(x) max(x) + log(mean(exp(x - max(x)))))
}

# expect that the summed lpd of 'fit_prj' is within 'tol' of the integrated
# lpd of projpred
expect_lpd_lost <- function(fit_prj, prj, tol = 0.5) {
  keep <- fit_prj$projpred$draw_ids_prj
  pl <- SM(projpred::proj_linpred(prj, transform = TRUE, integrated = FALSE))
  expect_false(all(is.na(pl$lpd)))
  expect_lt(abs(sum(lpd_mean(log_lik(fit_prj))) -
                  sum(lpd_mean(sub_rows(pl$lpd, keep)))), tol)
}

# expect that p_loo (or p_kfold) of the stored criterion 'crit' of 'fit_prj'
# is the in-sample lpd of projpred (with the integral over the lost signal)
# minus the validated elpd. 'fit_prj' is as_brmsfit(vs, nterms = 1,
# ndraws = 100, seed = seed).
# @return the in-sample lpd of projpred of all observations
check_ploo_projpred <- function(fit_prj, vs, crit, seed) {
  prj <- SW(SM(projpred::project(vs, nterms = 1, ndraws = 100, seed = seed)))
  # the same projected draws as in as_brmsfit()
  expect_equal(fit_prj$projpred$draw_ids_ref,
               brms:::projection_chains(prj, vs$refmodel$fit)$ref_ids)
  keep <- fit_prj$projpred$draw_ids_prj
  pl <- SM(projpred::proj_linpred(prj, transform = TRUE))
  lpd <- lpd_mean(sub_rows(pl$lpd, keep))
  pw <- fit_prj$criteria[[crit]]$pointwise
  sfx <- if (crit == "kfold") "kfold" else "loo"
  idx <- if (crit == "loo_subsample") pw[, "idx"] else seq_len(nrow(pw))
  expect_equal(unname(pw[, paste0("p_", sfx)]),
               unname(lpd[idx] - pw[, paste0("elpd_", sfx)]),
               tolerance = 1e-8)
  invisible(lpd)
}

test_that("as_brmsfit() holds the lost signal of Poisson models", {
  skip_if_not(projpred_has_lost)
  # negbinomial with the mean exp(eta + d^2 / 2)
  prj <- project_lost(fit_pois, "x1", seed = 21)
  expect_message(fit_prj <- SW(as_brmsfit(prj, loo = FALSE)),
                 "family 'negbinomial' instead of 'poisson'")
  expect_equal(family(fit_prj)$family, "negbinomial")
  keep <- fit_prj$projpred$draw_ids_prj
  d <- unname(prj$lost_sd[keep])
  expect_true(all(d > 0))
  expect_equal(fit_prj$projpred$lost_signal$sd, d)
  expect_equal(fit_prj$projpred$family_ref$family, "poisson")
  b_prj <- as.matrix(prj)[keep, c("b_Intercept", "b_x1")]
  expect_equal(as.vector(as.matrix(fit_prj, variable = "b_Intercept")),
               unname(b_prj[, 1] + d^2 / 2))
  expect_equal(as.vector(as.matrix(fit_prj, variable = "b_x1")),
               unname(b_prj[, 2]))
  # the variance of the integrated Poisson-lognormal: 1 / shape = exp(d^2) - 1
  expect_equal(as.vector(as.matrix(fit_prj, variable = "shape")),
               1 / expm1(d^2))
  pl <- projpred::proj_linpred(prj, transform = TRUE, integrated = FALSE)
  expect_equal(unname(posterior_epred(fit_prj)), sub_rows(pl$pred, keep),
               tolerance = 1e-6)
  expect_lpd_lost(fit_prj, prj)
  # a draw without a lost signal gets the Poisson mean and almost no
  # overdispersion
  prj0 <- prj
  prj0$lost_sd[keep[1]] <- 0
  fit_0 <- SW(SM(as_brmsfit(prj0, loo = FALSE)))
  expect_equal(unname(as.matrix(fit_0, variable = "b_Intercept")[1]),
               unname(b_prj[1, 1]))
  expect_gt(as.matrix(fit_0, variable = "shape")[1], 1e9)
  expect_false(anyNA(log_lik(fit_0)))
})

test_that("as_brmsfit() holds the lost signal of negbinomial models", {
  skip_if_not(projpred_has_lost)
  fit_nb <- ref_fit_draws(cnt ~ x1 + x2, dat, negbinomial(),
                          cf = c(b_Intercept = 0.5, b_x1 = 0.5, b_x2 = 0.5),
                          aux = list(shape = 3))
  prj <- project_lost(fit_nb, "x1", seed = 30)
  fit_prj <- SW(SM(as_brmsfit(prj, loo = FALSE)))
  expect_equal(family(fit_prj)$family, "negbinomial")
  ids_ref <- fit_prj$projpred$draw_ids_ref
  shape_ref <- as.vector(as.matrix(fit_nb, variable = "shape"))[ids_ref]
  # 1 / shape' = (1 + 1 / shape) exp(d^2) - 1
  keep <- fit_prj$projpred$draw_ids_prj
  d <- unname(prj$lost_sd[keep])
  expect_equal(as.vector(as.matrix(fit_prj, variable = "shape")),
               1 / ((1 + 1 / shape_ref) * exp(d^2) - 1))
  # the lost signal adds overdispersion
  shape <- as.vector(as.matrix(fit_prj, variable = "shape"))
  expect_true(all(shape < shape_ref))
})

test_that("as_brmsfit() holds the lost signal with the probit link", {
  skip_if_not(projpred_has_lost)
  # the coefficients and thresholds times 1 / sqrt(1 + d^2) give the
  # integrated probabilities
  fit_bp <- ref_fit_draws(yb ~ x1 + x2, dat, bernoulli("probit"),
                          cf = c(b_Intercept = 0.2, b_x1 = 1, b_x2 = 0.8))
  prj <- project_lost(fit_bp, "x1", seed = 22)
  fit_prj <- SW(SM(as_brmsfit(prj, loo = FALSE)))
  expect_equal(family(fit_prj)$family, "bernoulli")
  keep <- fit_prj$projpred$draw_ids_prj
  cf <- 1 / sqrt(1 + prj$lost_sd[keep]^2)
  b_prj <- as.matrix(prj)[keep, c("b_Intercept", "b_x1")]
  expect_equal(
    as.vector(as.matrix(fit_prj, variable = c("b_Intercept", "b_x1"))),
    as.vector(b_prj * cf)
  )
  pl <- projpred::proj_linpred(prj, transform = TRUE, integrated = FALSE)
  expect_equal(unname(posterior_epred(fit_prj)), sub_rows(pl$pred, keep),
               tolerance = 1e-5)
  # a group term: the group-level effects and SDs are scaled, too
  fit_bg <- ref_fit_draws(
    yb ~ x1 + x2 + (1 | f), dat, bernoulli("probit"),
    cf = c(b_Intercept = 0.2, b_x1 = 1, b_x2 = 0.8,
           sd_f__Intercept = 0.5, `r_f[a,Intercept]` = -0.4,
           `r_f[b,Intercept]` = 0.5, `r_f[c,Intercept]` = 0)
  )
  prj <- project_lost(fit_bg, c("x1", "(1 | f)"), seed = 23)
  fit_prj <- SW(SM(as_brmsfit(prj, loo = FALSE)))
  keep <- fit_prj$projpred$draw_ids_prj
  pl <- projpred::proj_linpred(prj, transform = TRUE, integrated = FALSE)
  expect_equal(unname(posterior_epred(fit_prj)), sub_rows(pl$pred, keep),
               tolerance = 1e-5)
})

test_that("as_brmsfit() holds the lost signal of cumulative models", {
  skip_if_not(projpred_has_lost)
  cf <- c(b_x1 = 1, b_x2 = 0.8, `b_Intercept[1]` = -0.5,
          `b_Intercept[2]` = 0.5)
  fit_cp <- ref_fit_draws(yo ~ x1 + x2, dat, cumulative("probit"), cf = cf)
  prj <- project_lost(fit_cp, "x1", seed = 24)
  fit_prj <- SW(SM(as_brmsfit(prj, loo = FALSE)))
  keep <- fit_prj$projpred$draw_ids_prj
  ep <- projpred::proj_epred(prj)
  expect_equal(unname(posterior_epred(fit_prj)),
               unname(unclass(ep)[keep, , , drop = FALSE]), tolerance = 1e-5)
  # logit: the probit approximation of the logistic function
  fit_cl <- ref_fit_draws(yo ~ x1 + x2, dat, cumulative(), cf = cf)
  prj <- project_lost(fit_cl, "x1", seed = 24)
  fit_prj <- SW(SM(as_brmsfit(prj, loo = FALSE)))
  keep <- fit_prj$projpred$draw_ids_prj
  d <- unname(prj$lost_sd[keep])
  expect_equal(fit_prj$projpred$lost_signal$b, 1 / sqrt(1 + pi * d^2 / 8))
  ep <- unclass(projpred::proj_epred(prj))[keep, , , drop = FALSE]
  expect_lt(max(abs(posterior_epred(fit_prj) - ep)), 0.02)
  expect_lpd_lost(fit_prj, prj)
  # cloglog: no closed form, so (a, b) are fitted for each draw
  fit_cc <- ref_fit_draws(yo ~ x1 + x2, dat, cumulative("cloglog"), cf = cf)
  prj <- project_lost(fit_cc, "x1", seed = 24)
  fit_prj <- SW(SM(as_brmsfit(prj, loo = FALSE)))
  keep <- fit_prj$projpred$draw_ids_prj
  expect_true(all(fit_prj$projpred$lost_signal$b < 1))
  # (a and b of an asymmetric link fit the integrated probabilities less
  # well than for the logit link)
  ep <- unclass(projpred::proj_epred(prj))[keep, , , drop = FALSE]
  err <- abs(posterior_epred(fit_prj) - ep)
  expect_lt(mean(err), 0.01)
  expect_lt(max(err), 0.05)
  expect_lpd_lost(fit_prj, prj)
})

test_that("as_brmsfit() holds the lost signal with the logit link", {
  skip_if_not(projpred_has_lost)
  fit_bern <- ref_fit_glm(yb ~ x1 + x2, dat, bernoulli())
  prj <- project_lost(fit_bern, "x1", seed = 25)
  fit_prj <- SW(SM(as_brmsfit(prj, loo = FALSE)))
  keep <- fit_prj$projpred$draw_ids_prj
  # b is the probit approximation of the logistic function
  d <- unname(prj$lost_sd[keep])
  expect_equal(fit_prj$projpred$lost_signal$b, 1 / sqrt(1 + pi * d^2 / 8))
  expect_equal(fit_prj$projpred$lost_signal$a, rep(0, length(d)))
  pl <- projpred::proj_linpred(prj, transform = TRUE, integrated = FALSE)
  expect_lt(max(abs(posterior_epred(fit_prj) - sub_rows(pl$pred, keep))),
            0.02)
  expect_lpd_lost(fit_prj, prj)
  # with an offset, the probit closed form does not hold, so (a, b) are
  # fitted. The offset is not scaled, so the means differ more where the
  # offset is large
  dat_off <- dat
  dat_off$yb <- rbinom(n, 1, pnorm(0.2 + 0.9 * dat$x1 + log(dat$expo)))
  fit_po <- ref_fit_draws(
    yb ~ x1 + x2 + offset(log(expo)), dat_off, bernoulli("probit"),
    cf = c(b_Intercept = 0.2, b_x1 = 0.9, b_x2 = 0.5)
  )
  prj <- project_lost(fit_po, "x1", seed = 26)
  fit_prj <- SW(SM(as_brmsfit(prj, loo = FALSE)))
  keep <- fit_prj$projpred$draw_ids_prj
  pl <- projpred::proj_linpred(prj, transform = TRUE, integrated = FALSE)
  expect_lt(mean(abs(posterior_epred(fit_prj) - sub_rows(pl$pred, keep))),
            0.03)
  expect_lpd_lost(fit_prj, prj)
  # logit with an offset: (a, b) are fitted, not the probit approximation
  fit_lo <- ref_fit_draws(
    yb ~ x1 + x2 + offset(log(expo)), dat_off, bernoulli(),
    cf = c(b_Intercept = 0.3, b_x1 = 1.5, b_x2 = 0.8)
  )
  prj <- project_lost(fit_lo, "x1", seed = 26)
  fit_prj <- SW(SM(as_brmsfit(prj, loo = FALSE)))
  keep <- fit_prj$projpred$draw_ids_prj
  d <- unname(prj$lost_sd[keep])
  b_approx <- 1 / sqrt(1 + pi * d^2 / 8)
  expect_gt(max(abs(fit_prj$projpred$lost_signal$b - b_approx)), 1e-4)
  expect_true(any(fit_prj$projpred$lost_signal$a != 0))
  expect_lpd_lost(fit_prj, prj)
})

test_that("as_brmsfit() holds the lost signal of weibull models", {
  skip_if_not(projpred_has_lost)
  fit_wb <- ref_fit_draws(ypos ~ x1 + x2, dat, weibull(),
                          cf = c(b_Intercept = 0.3, b_x1 = 0.5, b_x2 = 0.5),
                          aux = list(shape = 2))
  prj <- project_lost(fit_wb, "x1", seed = 27)
  fit_prj <- SW(SM(as_brmsfit(prj, loo = FALSE)))
  ids_ref <- fit_prj$projpred$draw_ids_ref
  k <- as.vector(as.matrix(fit_wb, variable = "shape"))[ids_ref]
  # the lost signal makes log(y) more variable, so the shape is smaller
  expect_true(all(as.vector(as.matrix(fit_prj, variable = "shape")) < k))
  # (the draws of this test do not fit the data, so the in-sample lpd summed
  # over 40 observations can differ more than for a fitted model)
  expect_lpd_lost(fit_prj, prj, tol = 2)
  # no approximation for the identity link: the old draws, with a message
  fit_wi <- ref_fit_draws(ypos ~ x1 + x2, dat, weibull("identity"),
                          cf = c(b_Intercept = 1.5, b_x1 = 0.5, b_x2 = 0.3),
                          aux = list(shape = 2))
  prj <- project_lost(fit_wi, "x1", seed = 28)
  expect_message(fit_prj <- SW(as_brmsfit(prj, loo = FALSE)),
                 "family 'weibull' with link 'identity'")
  expect_null(fit_prj$projpred$lost_signal)
  ids_ref <- fit_prj$projpred$draw_ids_ref
  expect_equal(as.vector(as.matrix(fit_prj, variable = "shape")),
               as.vector(as.matrix(fit_wi, variable = "shape"))[ids_ref])
})

test_that("as_brmsfit() without a lost signal gives the old submodel", {
  skip_if_not(projpred_has_lost)
  prj <- project_lost(fit_pois, "x1", seed = 31)
  prj_none <- project_latent(fit_pois, "x1", seed = 31)
  fit_none <- SW(as_brmsfit(prj_none, loo = FALSE))
  expect_equal(family(fit_none)$family, "poisson")
  expect_null(fit_none$projpred$lost_signal)
  # a projection of projpred versions without the lost signal
  prj_old <- prj
  prj_old$lost_sd <- NULL
  fit_old <- SW(as_brmsfit(prj_old, loo = FALSE))
  expect_equal(family(fit_old)$family, "poisson")
  expect_equal(as.matrix(fit_old), as.matrix(fit_none))
  # gaussian: the projected 'sigma' holds the lost signal (projpred uses
  # "none" by default, so the test asks for "draws")
  sigma_ref <- as.vector(as.matrix(fit_gauss, variable = "sigma"))
  refm_g <- SW(SM(projpred::get_refmodel(fit_gauss, latent = TRUE,
                                         dis = sigma_ref,
                                         latent_lost = "draws")))
  prj_g <- SW(SM(projpred::project(refm_g, predictor_terms = "x1",
                                   ndraws = 100, seed = 32)))
  expect_true(all(prj_g$lost_sd > 0))
  expect_message(fit_g <- SW(as_brmsfit(prj_g, loo = FALSE)),
                 "the projected 'sigma' holds it already")
  expect_null(fit_g$projpred$lost_signal)
  ids <- fit_g$projpred$draw_ids_prj
  expect_equal(as.vector(as.matrix(fit_g, variable = "sigma")),
               unname(prj_g$dis[ids]))
})

test_that("lost_signal_disp() matches the variance that the lost signal adds", {
  gh <- brms:::gauss_hermite_normal()
  m <- c(2, 5, 10)
  nodes <- rep(list(m), length(gh$w))
  w1 <- rep(1, 3)
  # all nodes equal (no lost signal): the overdispersion of the reference
  expect_equal(
    brms:::lost_signal_disp("negbinomial", nodes, gh$w, disp_ref = 5,
                            wobs = w1, d = 0, log_link = FALSE),
    5
  )
  # a Poisson reference: (almost) no overdispersion
  expect_gt(
    brms:::lost_signal_disp("negbinomial", nodes, gh$w, disp_ref = NULL,
                            wobs = w1, d = 0, log_link = FALSE),
    1e6
  )
  pr <- c(0.2, 0.5, 0.7)
  expect_equal(
    brms:::lost_signal_disp("beta_binomial", rep(list(pr), length(gh$w)),
                            gh$w, disp_ref = 20, wobs = w1, d = 0,
                            log_link = FALSE),
    20
  )
  # the identity link of a count family: the variance of the means at the
  # nodes of a Gaussian lost signal is d^2
  nodes_id <- lapply(gh$x, function(x) m + 0.5 * x)
  expect_equal(
    1 / brms:::lost_signal_disp("negbinomial", nodes_id, gh$w,
                                disp_ref = NULL, wobs = w1, d = 0.5,
                                log_link = FALSE),
    sum(rep(0.25, 3)) / sum(m^2)
  )
  # the moment match with a lost signal, a reference dispersion and
  # different observation weights
  w3 <- c(1, 2, 0.5)
  c_id <- 0.7
  nodes_id <- lapply(gh$x, function(x) m + c_id * x)
  r <- sum(w3 * c_id^2) / sum(w3 * m^2)
  expect_equal(
    brms:::lost_signal_disp("negbinomial", nodes_id, gh$w, disp_ref = 5,
                            wobs = w3, d = 0.7, log_link = FALSE),
    1 / (1 / 5 + (1 + 1 / 5) * r)
  )
  expect_equal(
    brms:::lost_signal_disp("negbinomial", nodes_id, gh$w, disp_ref = 5,
                            wobs = w3, d = 0.7, log_link = TRUE),
    1 / (1 / 5 + (1 + 1 / 5) * expm1(0.7^2))
  )
  nodes_bb <- lapply(gh$x, function(x) pr + 0.05 * x)
  r <- sum(w3 * 0.05^2) / sum(w3 * pr * (1 - pr))
  rho <- 1 / 21 + (1 - 1 / 21) * r
  expect_equal(
    brms:::lost_signal_disp("beta_binomial", nodes_bb, gh$w, disp_ref = 20,
                            wobs = w3, d = 0.3, log_link = FALSE),
    1 / rho - 1
  )
  # unequal trials: the weights also have n * (n - 1), so the observation
  # with one trial has no weight
  tr3 <- c(1, 5, 30)
  wt3 <- w3 * tr3 * (tr3 - 1)
  r <- sum(wt3 * 0.05^2) / sum(wt3 * pr * (1 - pr))
  rho <- 1 / 21 + (1 - 1 / 21) * r
  expect_equal(
    brms:::lost_signal_disp("beta_binomial", nodes_bb, gh$w, disp_ref = 20,
                            wobs = w3, d = 0.3, log_link = FALSE,
                            trials = tr3),
    1 / rho - 1
  )
  # one trial for all observations: the observation weights alone
  expect_equal(
    brms:::lost_signal_disp("beta_binomial", nodes_bb, gh$w, disp_ref = 20,
                            wobs = w3, d = 0.3, log_link = FALSE,
                            trials = rep(1, 3)),
    brms:::lost_signal_disp("beta_binomial", nodes_bb, gh$w, disp_ref = 20,
                            wobs = w3, d = 0.3, log_link = FALSE)
  )
})

test_that("weibull_lost_kl() finds the KL optimum of the weibull mixture", {
  gh <- brms:::gauss_hermite_normal()
  # without a lost signal: no shift and the shape of the reference draw
  expect_equal(
    brms:::weibull_lost_kl(k_ref = 2, d = 0, gh = gh),
    c(0, 2), tolerance = 1e-5
  )
  # with a lost signal, the shape is smaller than without it
  ak <- brms:::weibull_lost_kl(k_ref = 2, d = 0.5, gh = gh)
  expect_lt(ak[2], 2)
  # the scalar fit has the optimum of the KL divergence summed over
  # observations with different eta and weights
  eta <- c(-1, 0.3, 2)
  w_eta <- c(1, 3, 0.5)
  euler <- -digamma(1)
  kl_full <- function(p) {
    k <- exp(p[2])
    log_lam_new <- eta + p[1] - lgamma(1 + 1 / k)
    -sum(w_eta * vapply(seq_along(eta), function(i) {
      log_lam <- eta[i] + 0.5 * gh$x - lgamma(1 + 1 / 2)
      e_log_y <- log_lam - euler / 2
      e_y_k <- exp(k * log_lam) * gamma(1 + k / 2)
      sum(gh$w * (log(k) - k * log_lam_new[i] + (k - 1) * e_log_y -
                    e_y_k / exp(k * log_lam_new[i])))
    }, numeric(1)))
  }
  o <- optim(c(0, log(2)), kl_full, method = "BFGS",
             control = list(reltol = 1e-14, maxit = 1000))
  expect_equal(ak, c(o$par[1], exp(o$par[2])), tolerance = 1e-5)
  # ... and differs from the shape that matches the variance of log(y)
  k_mm <- pi / sqrt(6 * (pi^2 / 24 + 0.25))
  expect_gt(abs(ak[2] - k_mm), 1e-3)
})

test_that("dinv_link() gives the derivatives of the inverse links", {
  x <- c(-3, -0.5, 0.4, 2.5)
  for (link in c("identity", "log", "sqrt", "logit", "probit",
                 "probit_approx", "cauchit", "cloglog", "softplus",
                 "squareplus", "softit")) {
    h <- 1e-6
    num <- (brms:::inv_link(x + h, link) - brms:::inv_link(x - h, link)) /
      (2 * h)
    expect_equal(brms:::dinv_link(x, link), num, tolerance = 1e-6,
                 info = link)
  }
})

test_that("lost_signal_fit_ab() finds the KL optimum of each loss type", {
  gh <- brms:::gauss_hermite_normal()
  u <- seq(-2, 2, length.out = 30)
  offs <- rep(c(0, 0.5), 15)
  w30 <- rep(1, 30)
  thres <- c(-1, 0.2, 1.1)
  d <- 0.8
  # the integrated means of the draw with the lost signal
  cat_pr <- function(e, link) {
    cdf <- brms:::inv_link(outer(-e, thres, "+"), link)
    cbind(cdf, 1) - cbind(0, cdf)
  }
  gh_mean <- function(f) {
    Reduce(`+`, lapply(seq_along(gh$x), function(j) gh$w[j] * f(gh$x[j])))
  }
  cases <- list(
    list(type = "ordinal", link = "cloglog", u = u,
         pbar = gh_mean(function(x) cat_pr(u + offs + d * x, "cloglog"))),
    list(type = "binary", link = "cauchit", u = u,
         pbar = gh_mean(function(x)
           brms:::inv_link(u + offs + d * x, "cauchit"))),
    list(type = "counts", link = "sqrt", u = u + 3,
         pbar = gh_mean(function(x)
           brms:::inv_link(u + 3 + offs + d * x, "sqrt")))
  )
  for (cs in cases) {
    loss_ab <- function(p, deriv = FALSE) {
      brms:::lost_signal_loss_ab(p, cs$type, u = cs$u, offs = offs,
                                 wt = w30, pbar = cs$pbar, link = cs$link,
                                 thres = thres, deriv = deriv)
    }
    # the gradient against finite differences of the loss
    p0 <- c(0.1, 0.8)
    h <- 1e-5
    num <- vapply(1:2, function(j) {
      e <- replace(c(0, 0), j, h)
      (loss_ab(p0 + e)$loss - loss_ab(p0 - e)$loss) / (2 * h)
    }, numeric(1))
    expect_equal(loss_ab(p0, deriv = TRUE)$grad, num, tolerance = 1e-6,
                 info = cs$type)
    # the scoring converges to the optimum of a tight BFGS fit
    ab <- brms:::lost_signal_fit_ab(cs$type, cs$u, offs, w30, cs$pbar,
                                    cs$link, start = c(0, 1), thres = thres)
    expect_equal(attr(ab, "method"), "scoring", info = cs$type)
    # (a wrong Fisher information makes the scoring slow)
    expect_lte(attr(ab, "iter"), 10)
    o <- optim(c(0, 0), function(lp) loss_ab(c(lp[1], exp(lp[2])))$loss,
               method = "BFGS", control = list(reltol = 1e-14, maxit = 1000))
    expect_equal(as.vector(ab), c(o$par[1], exp(o$par[2])),
                 tolerance = 1e-4, info = cs$type)
    expect_lte(loss_ab(ab)$loss, o$value + 1e-8)
    # the lost signal makes the slope smaller
    expect_lt(ab[2], 1)
    # without the lost signal (pbar are the means of the draw): c(0, 1)
    pbar0 <- switch(cs$type,
      ordinal = cat_pr(u + offs, cs$link),
      brms:::inv_link(cs$u + offs, cs$link)
    )
    ab0 <- brms:::lost_signal_fit_ab(cs$type, cs$u, offs, w30, pbar0,
                                     cs$link, start = c(0.5, 2),
                                     thres = thres)
    expect_equal(as.vector(ab0), c(0, 1), tolerance = 1e-6, info = cs$type)
    # there, the Fisher information is the Hessian of the loss
    loss0 <- function(p, deriv = FALSE) {
      brms:::lost_signal_loss_ab(p, cs$type, u = cs$u, offs = offs,
                                 wt = w30, pbar = pbar0, link = cs$link,
                                 thres = thres, deriv = deriv)
    }
    hess <- sapply(1:2, function(j) {
      e <- replace(c(0, 0), j, h)
      (loss0(c(0, 1) + e, TRUE)$grad - loss0(c(0, 1) - e, TRUE)$grad) /
        (2 * h)
    })
    expect_equal(loss0(c(0, 1), TRUE)$info, hess, tolerance = 1e-5,
                 info = cs$type)
  }
})

test_that("lost_signal_fit_ab() keeps b = 1 if only a + b * u is identified", {
  gh <- brms:::gauss_hermite_normal()
  w30 <- rep(1, 30)
  d <- 0.8
  gh_mean <- function(f) {
    Reduce(`+`, lapply(seq_along(gh$x), function(j) gh$w[j] * f(gh$x[j])))
  }
  # a constant linear predictor (a submodel with only the intercept)
  # identifies only a + b * u, so b stays 1
  # (u = eta - offsets is constant only up to rounding)
  offs_r <- log(seq(0.5, 2, length.out = 30))
  u_c <- (0.3 + offs_r) - offs_r
  pbar_c <- gh_mean(function(x)
    brms:::inv_link(0.3 + offs_r + d * x, "cloglog"))
  ab <- brms:::lost_signal_fit_ab("binary", u_c, offs_r, w30, pbar_c,
                                  "cloglog", start = c(0.2, 0.7))
  expect_equal(attr(ab, "method"), "scoring")
  expect_equal(ab[2], 1)
  a_opt <- optimize(function(a) {
    brms:::lost_signal_loss_ab(c(a, 1), "binary", u = u_c, offs = offs_r,
                               wt = w30, pbar = pbar_c, link = "cloglog",
                               deriv = FALSE)$loss
  }, c(-3, 3), tol = 1e-10)$minimum
  expect_equal(ab[1], a_opt, tolerance = 1e-5)
  # ordinal with one threshold: only a + b * theta is identified
  cdf1 <- function(e) brms:::inv_link(-e + 0.4, "cloglog")
  pbar1 <- gh_mean(function(x) cbind(cdf1(d * x), 1 - cdf1(d * x)))
  ab <- brms:::lost_signal_fit_ab("ordinal", rep(0, 30), rep(0, 30), w30,
                                  matrix(pbar1, 30, 2, byrow = TRUE),
                                  "cloglog", start = c(0.2, 0.7),
                                  thres = 0.4)
  expect_equal(attr(ab, "method"), "scoring")
  expect_equal(ab[2], 1)
  expect_equal(brms:::inv_link(ab[1] + 0.4, "cloglog"), pbar1[1],
               tolerance = 1e-6)
})

test_that("as_brmsfit() of a latent vsel with the lost signal stores the LOO", {
  skip_if_not(projpred_has_lost)
  vs <- with_latent_lost("draws", SW(SM(projpred::cv_varsel(
    fit_pois, latent = TRUE, validate_search = TRUE, nterms_max = 1,
    seed = 33, verbose = FALSE
  ))))
  fit_prj <- SW(SM(as_brmsfit(vs, nterms = 1, ndraws = 100, seed = 33)))
  expect_equal(family(fit_prj)$family, "negbinomial")
  lo <- SM(loo(fit_prj))
  expect_equal(lo$estimates["elpd_loo", "Estimate"], summary_elpd(vs, 1),
               tolerance = 1e-6)
  lpd_prj <- check_ploo_projpred(fit_prj, vs, "loo", seed = 33)
  expect_gt(lo$estimates["p_loo", "Estimate"], 0)
  # (the negbinomial approximation is close: the summed lpd differ by 2e-4)
  expect_gt(abs(sum(lpd_mean(log_lik(fit_prj))) - sum(lpd_prj)), 1e-5)
  lo_nv <- SW(loo(fit_prj, validated = FALSE))
  expect_s3_class(lo_nv, "psis_loo")
  expect_false(anyNA(lo_nv$pointwise[, "elpd_loo"]))
})

test_that("p_loo of a validated elpd with the lost signal uses projpred", {
  skip_if_not(projpred_has_lost)
  old_opts <- options(projpred.latent_lost = "draws")
  on.exit(options(old_opts), add = TRUE)
  vs_ss <- SW(SM(projpred::cv_varsel(
    fit_pois, latent = TRUE, validate_search = TRUE, nterms_max = 1,
    nloo = 15, seed = 34, verbose = FALSE
  )))
  fit_ss <- SW(SM(as_brmsfit(vs_ss, nterms = 1, ndraws = 100, seed = 34)))
  check_ploo_projpred(fit_ss, vs_ss, "loo_subsample", seed = 34)
  K <- 4
  folds <- rep(seq_len(K), length.out = n)
  cvfits <- lapply(seq_len(K), function(k) {
    ref_fit_glm(cnt ~ x1 + x2 + offset(log(expo)), dat[folds != k, ],
                poisson(), seed = k + 10)
  })
  attr(cvfits, "folds") <- folds
  vs_kf <- SW(SM(projpred::cv_varsel(
    fit_pois, latent = TRUE, cv_method = "kfold", cvfits = cvfits,
    nterms_max = 1, seed = 34, verbose = FALSE
  )))
  fit_kf <- SW(SM(as_brmsfit(vs_kf, nterms = 1, ndraws = 100, seed = 34)))
  check_ploo_projpred(fit_kf, vs_kf, "kfold", seed = 34)
})

test_that("as_brmsfit() holds the lost signal of families with trials", {
  skip_if_not(projpred_has_lost)
  dat_tr <- dat
  dat_tr$ytr <- rbinom(n, 10, plogis(0.3 + 0.8 * dat$x1 + 0.8 * dat$x2))
  cases <- list(
    binomial = list(family = binomial(), aux = NULL,
                    new = "beta_binomial"),
    beta_binomial = list(family = beta_binomial(), aux = list(phi = 20),
                         new = "beta_binomial"),
    zero_inflated_binomial = list(family = zero_inflated_binomial(),
                                  aux = list(zi = 0.1),
                                  new = "zero_inflated_beta_binomial"),
    # the means at the nodes can exceed 1 with the log link
    zero_inflated_binomial_log = list(
      family = zero_inflated_binomial(link = "log"), aux = list(zi = 0.1),
      new = "zero_inflated_beta_binomial",
      cf = c(b_Intercept = -1.5, b_x1 = 0.3, b_x2 = 0.3)
    )
  )
  for (nm in names(cases)) {
    cs <- cases[[nm]]
    fit <- ref_fit_draws(ytr | trials(10) ~ x1 + x2, dat_tr, cs$family,
                         cf = cs$cf %||% c(b_Intercept = 0.3, b_x1 = 0.8,
                                           b_x2 = 0.8),
                         aux = cs$aux)
    prj <- project_lost(fit, "x1", seed = 34)
    fit_prj <- SW(SM(as_brmsfit(prj, loo = FALSE)))
    expect_equal(family(fit_prj)$family, cs$new, info = nm)
    phi <- as.vector(as.matrix(fit_prj, variable = "phi"))
    expect_true(all(is.finite(phi) & phi > 0), info = nm)
    if (nm == "beta_binomial") {
      # the lost signal adds overdispersion
      ids_ref <- fit_prj$projpred$draw_ids_ref
      expect_true(all(
        phi < as.vector(as.matrix(fit, variable = "phi"))[ids_ref]
      ))
    }
    if (nm == "zero_inflated_binomial_log") {
      # (projpred's integrated lpd is NaN where the means at the nodes
      # exceed 1, but as_brmsfit() sets these means to the bound, so the lpd
      # is not checked here)
      expect_true(all(posterior_epred(fit_prj) <= 10))
      next
    }
    # ('phi' leaves out the zero-inflation)
    expect_lpd_lost(fit_prj, prj, tol = if (startsWith(nm, "zero")) 1 else 0.5)
  }
})

# projpred without mo() terms gives an error for them
projpred_has_mo <- "mo_effects" %in% getNamespaceExports("projpred")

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
  xb = sample(1:2, n, replace = TRUE),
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
  skip_if_not(projpred_has_mo, "projpred without mo() terms")
  fit_mo <- ref_fit_mo(
    y ~ mo(xo) + mo(fo) + mo(xb) + x1 + mo(xo):x2 + mo(xo):f, dat_mo,
    gaussian(), aux = list(sigma = 1)
  )
  # all terms but 'x1' (all terms would give the reference model)
  terms_mo <- c("mo(xo)", "mo(fo)", "mo(xb)", "mo(xo):x2", "mo(xo):f")
  prj <- SW(projpred::project(fit_mo, predictor_terms = terms_mo,
                              ndraws = 100, seed = 40))
  # the monotonic projection gives no message about the simplex
  expect_no_message(fit_prj <- SW(as_brmsfit(prj)), message = "simplex")
  expect_setequal(
    variables(fit_prj),
    c("b_Intercept", "bsp_moxo", "bsp_mofo", "bsp_moxb", "bsp_moxo:x2",
      "bsp_moxo:fb", "bsp_moxo:fc", paste0("simo_moxo1[", 1:3, "]"),
      paste0("simo_mofo1[", 1:2, "]"), "simo_moxb1[1]",
      paste0("simo_moxo:x21[", 1:3, "]"), paste0("simo_moxo:fb1[", 1:3, "]"),
      paste0("simo_moxo:fc1[", 1:3, "]"), "sigma")
  )
  # the monotonic projection gives 'simo' on the simplex
  for (g in c("moxo1", "mofo1", "moxb1", "moxo:x21", "moxo:fb1",
              "moxo:fc1")) {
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

test_that("as_brmsfit() matches the mo() coefficients by their levels", {
  skip_if_not(projpred_has_mo, "projpred without mo() terms")
  # 'xo2' starts at 2, 'xo' is a prefix of 'xo2', an interaction has
  # 'mo(xo)' in the second place, 'fs' has a level with a space, and two
  # terms have spaces in their names
  fml <- y ~ mo(xo2, id = "a") + x1 + x2 + x2:mo(xo) + mo(xo) + mo(fs) +
    mo(xo):I(x2 * 2)
  fit_mo <- ref_fit_mo(fml, dat_mo, gaussian(), aux = list(sigma = 1),
                       b = 0.2)
  terms_mo <- setdiff(labels(terms(fml)), "x1")
  prj <- SW(projpred::project(fit_mo, predictor_terms = terms_mo,
                              ndraws = 100, seed = 42))
  fit_prj <- SW(as_brmsfit(prj))
  keep <- fit_prj$projpred$draw_ids_prj
  expect_equal(unname(posterior_epred(fit_prj, newdata = nd_mo)),
               sub_rows(projpred::proj_epred(prj, newdata = nd_mo), keep))
  # the same parameters as projpred's mo_effects() (which keeps the order of
  # the projpred term 'x2:mo(xo)', while brms puts the mo() call first)
  me <- unclass(projpred::mo_effects(prj))
  me <- me[keep, colnames(me) != ".log_weight", drop = FALSE]
  colnames(me) <- sub("x2:moxo", "moxo:x2", colnames(me), fixed = TRUE)
  expect_true("x2:mo(xo)" %in% prj$predictor_terms)
  sp_nms <- grep("^(bsp|simo)_", variables(fit_prj), value = TRUE)
  expect_setequal(sp_nms, colnames(me))
  m_sp <- as.matrix(fit_prj, variable = colnames(me))
  expect_equal(dim(m_sp), dim(me))
  # mo_effects() gives NA for the simplex of zero coefficients, as_brmsfit()
  # the uniform simplex
  na <- is.na(as.vector(me))
  expect_equal(as.vector(m_sp)[!na], as.vector(me)[!na])
  expect_true(all(is.finite(m_sp)))

  # terms with the same 'id' share a simplex in brms, but not in projpred
  fit_id <- ref_fit_mo(y ~ mo(xo, id = "b") + mo(xo2, id = "b") + x1,
                       dat_mo, gaussian(), aux = list(sigma = 1))
  prj_id <- SW(projpred::project(
    fit_id, predictor_terms = c('mo(xo, id = "b")', 'mo(xo2, id = "b")'),
    ndraws = 100, seed = 43
  ))
  expect_error(as_brmsfit(prj_id), "the same 'id' are not supported")
})

test_that("projection_mo_draws() handles zero and non-monotonic draws", {
  skip_if_not(projpred_has_mo, "projpred without mo() terms")
  fit0 <- SW(brm(y ~ mo(xo) + x1, data = dat_mo, empty = TRUE))
  draws <- cbind(
    b_Intercept = 1, `b_mo(xo)1` = c(0, 0.5, 1), `b_mo(xo)2` = c(0, -1, -1),
    `b_mo(xo)3` = c(0, 1, 0), b_x1 = 2
  )
  expect_message(out <- brms:::projection_mo_draws(draws[1:2, ], fit0),
                 "outside the simplex")
  expect_setequal(colnames(out), c("b_Intercept", "b_x1", "bsp_moxo",
                                   paste0("simo_moxo1[", 1:3, "]")))
  simo <- out[, paste0("simo_moxo1[", 1:3, "]")]
  # all coefficients 0: b = 0 and a uniform simplex
  expect_equal(unname(out[1, "bsp_moxo"]), 0)
  expect_equal(unname(simo[1, ]), rep(1 / 3, 3))
  # b * D * cumsum(simo) gives the cumulative coefficients
  expect_equal(unname(out[2, "bsp_moxo"] * 3 * cumsum(simo[2, ])),
               unname(cumsum(draws[2, 2:4])))
  # coefficients that sum to 0
  expect_error(brms:::projection_mo_draws(draws[3, , drop = FALSE], fit0),
               "sum to zero")
})

test_that("as_brmsfit() converts latent projections with mo() terms", {
  skip_if_not(projpred_has_mo, "projpred without mo() terms")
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
  vs <- SW(SM(projpred::varsel(fit_wmo, latent = TRUE, nterms_max = 2,
                               seed = 41, verbose = FALSE)))
  fit_vs <- SW(SM(as_brmsfit(vs, nterms = 2, ndraws = 100)))
  expect_true(is.brmsfit_projection(fit_vs))
  expect_true(any(startsWith(variables(fit_vs), "bsp_")))
  prj_vs <- SW(SM(projpred::project(vs, nterms = 2, ndraws = 100)))
  keep <- fit_vs$projpred$draw_ids_prj
  pl <- SM(projpred::proj_linpred(prj_vs, transform = FALSE))
  expect_equal(unname(posterior_linpred(fit_vs)), sub_rows(pl$pred, keep))
})

vs_lat <- SW(SM(projpred::cv_varsel(
  fit_pois, latent = TRUE, validate_search = TRUE, nterms_max = 2, seed = 5,
  verbose = FALSE
)))

test_that("as_brmsfit() of a latent vsel stores the response-scale LOO", {
  fit_prj <- SW(as_brmsfit(vs_lat, nterms = 1, ndraws = 100))
  lo <- loo(fit_prj)
  expect_s3_class(lo, c("projpred_loo", "loo"), exact = TRUE)
  expect_equal(unname(lo$pointwise[, "elpd_loo"]),
               vs_lat$summaries$sub[[2]]$oscale$lppd)
  expect_equal(lo$estimates["elpd_loo", "Estimate"], summary_elpd(vs_lat, 1))

  # subsampled LOO: the elpd and its approximation on the response scale
  vs_ss <- SW(SM(projpred::cv_varsel(
    fit_pois, latent = TRUE, validate_search = TRUE, nterms_max = 1,
    nloo = 15, seed = 5, verbose = FALSE
  )))
  fit_ss <- SW(SM(as_brmsfit(vs_ss, nterms = 1, ndraws = 100)))
  ss <- fit_ss$criteria$loo_subsample
  expect_s3_class(ss, "psis_loo_ss")
  idx <- sort(vs_ss$loo_inds)
  expect_equal(unname(ss$pointwise[, "elpd_loo"]),
               vs_ss$summaries$sub[[2]]$oscale$lppd[idx])
  expect_equal(unname(ss$pointwise[, "elpd_loo_approx"]),
               vs_ss$summaries_fast$sub[[2]]$oscale$lppd[idx])
  # the search overfit from the response-scale fast PSIS-LOO of projpred
  expect_identical(attr(ss, "search_overfit_source"), "psis")
  expect_equal(attr(ss, "search_overfit")[["Estimate"]],
               sum(vs_ss$summaries_fast$sub[[2]]$oscale$lppd) -
                 ss$estimates["elpd_loo", "Estimate"])

  # cumulative: response scale from the latent_ilink function of brms
  fit_cum <- ref_fit_draws(
    yo ~ x1 + x2, dat, cumulative(),
    cf = c(b_x1 = 1, b_x2 = 0, `b_Intercept[1]` = -0.5,
           `b_Intercept[2]` = 0.5)
  )
  vs_cum <- SW(SM(projpred::cv_varsel(
    fit_cum, latent = TRUE, validate_search = TRUE, nterms_max = 1,
    seed = 5, verbose = FALSE
  )))
  fit_vcum <- SW(as_brmsfit(vs_cum, nterms = 1, ndraws = 100))
  expect_s3_class(loo(fit_vcum), "projpred_loo")
  expect_equal(unname(loo(fit_vcum)$pointwise[, "elpd_loo"]),
               vs_cum$summaries$sub[[2]]$oscale$lppd)
})

test_that("as_brmsfit() of a latent K-fold vsel stores the validated elpd", {
  # K-fold CV
  K <- 4
  folds <- rep(seq_len(K), length.out = n)
  cvfits <- lapply(seq_len(K), function(k) {
    ref_fit_glm(cnt ~ x1 + x2 + offset(log(expo)), dat[folds != k, ],
                poisson(), seed = k + 10)
  })
  attr(cvfits, "folds") <- folds
  vs_kf <- SW(SM(projpred::cv_varsel(
    fit_pois, latent = TRUE, cv_method = "kfold", cvfits = cvfits,
    nterms_max = 1, seed = 5, verbose = FALSE
  )))
  fit_kf <- SW(SM(as_brmsfit(vs_kf, nterms = 1, ndraws = 100)))
  expect_equal(unname(fit_kf$criteria$kfold$pointwise[, "elpd_kfold"]),
               vs_kf$summaries$sub[[2]]$oscale$lppd)

  # negbinomial() with the response-scale functions of brms
  fit_nb_k <- function(data, seed) {
    ref_fit_draws(cnt ~ x1 + x2, data, negbinomial(),
                  cf = c(b_Intercept = 0.5, b_x1 = 0.5, b_x2 = 0),
                  aux = list(shape = 3), seed = seed)
  }
  fit_nb <- fit_nb_k(dat, seed = 1)
  cvfits_nb <- lapply(seq_len(K), function(k) {
    fit_nb_k(dat[folds != k, ], seed = k + 10)
  })
  attr(cvfits_nb, "folds") <- folds
  vs_nb <- SW(SM(projpred::cv_varsel(
    fit_nb, latent = TRUE, cv_method = "kfold", cvfits = cvfits_nb,
    nterms_max = 1, seed = 5, verbose = FALSE
  )))
  lppd_nb <- vs_nb$summaries$sub[[2]]$oscale$lppd
  fit_vnb <- SW(SM(as_brmsfit(vs_nb, nterms = 1, ndraws = 100)))
  expect_equal(unname(fit_vnb$criteria$kfold$pointwise[, "elpd_kfold"]),
               lppd_nb)
  # as after add_criterion(fit, "kfold"): no 'loo' criterion
  expect_null(fit_vnb$criteria[["loo"]])
  expect_s3_class(fit_vnb$projpred$loo, FIXED_TERMS_LOO_CLASS, exact = TRUE)
  # no response-scale log likelihood: the LOO without validated search
  vs_na <- vs_nb
  vs_na$summaries$sub[[2]]$oscale$lppd[] <- NA
  expect_message(
    fit_vna <- SW(as_brmsfit(vs_na, nterms = 1, ndraws = 100)),
    "no response-scale log likelihood"
  )
  expect_null(fit_vna$criteria$kfold)
  expect_s3_class(fit_vna$criteria$loo, FIXED_TERMS_LOO_CLASS, exact = TRUE)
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

test_that("as_brmsfit() of a vsel can use the other projection approach", {
  # latent search, traditional projection onto the submodel
  msgs <- capture_messages(fit_trad <- SW(as_brmsfit(
    vs_lat, nterms = 1, ndraws = 100, latent = FALSE, seed = 18
  )))
  expect_true(any(grepl(
    paste("the search used the latent projection, but the submodel",
          "uses the traditional"),
    msgs, fixed = TRUE
  )))
  expect_s3_class(fit_trad$criteria$loo, FIXED_TERMS_LOO_CLASS, exact = TRUE)
  # the print gives the reason
  pr_trad <- paste(capture.output(print(fit_trad$criteria$loo)),
                   collapse = " ")
  expect_true(grepl("the search used the latent projection, but the ",
                    pr_trad, fixed = TRUE))
  expect_equal(fit_trad$projpred$approach, "traditional")
  prj_trad <- projpred::project(fit_pois,
                                predictor_terms = vs_lat$predictor_ranking[1],
                                ndraws = 100, seed = 18)
  expect_equal(as_draws_matrix(fit_trad),
               as_draws_matrix(SW(as_brmsfit(prj_trad))))
  fit_x2 <- SW(as_brmsfit(vs_lat, predictor_terms = "x2", ndraws = 100,
                          latent = FALSE))
  expect_equal(fit_x2$projpred$predictor_terms, "x2")

  # traditional search, latent projection onto the submodel
  vs_trad <- SW(projpred::varsel(fit_pois, nterms_max = 2, seed = 5,
                                 verbose = FALSE))
  msgs <- capture_messages(fit_lat <- SW(as_brmsfit(
    vs_trad, nterms = 1, ndraws = 100, latent = TRUE, seed = 19
  )))
  expect_true(any(grepl(
    paste("the search used the traditional projection, but the submodel",
          "uses the latent"),
    msgs, fixed = TRUE
  )))
  prj_lat <- project_latent(fit_pois, vs_trad$predictor_ranking[1],
                            seed = 19)
  expect_equal(as_draws_matrix(fit_lat),
               as_draws_matrix(SW(as_brmsfit(prj_lat))))

  # gaussian: the latent projection gets the 'sigma' draws as 'dis'
  vs_g <- SW(projpred::varsel(fit_gauss, nterms_max = 2, seed = 5,
                              verbose = FALSE))
  fit_glat <- SW(SM(as_brmsfit(
    vs_g, nterms = 1, ndraws = 100, latent = TRUE, seed = 20
  )))
  prj_glat <- project_latent(
    fit_gauss, vs_g$predictor_ranking[1], seed = 20,
    dis = as.vector(as.matrix(fit_gauss, variable = "sigma"))
  )
  expect_equal(as_draws_matrix(fit_glat),
               as_draws_matrix(SW(as_brmsfit(prj_glat))))
})

test_that("as_brmsfit() checks the size and family for the other approach", {
  # the default size is the suggested size, and size 0 is the intercept model
  sgg <- projpred::suggest_size(vs_lat)
  fit_sgg <- SW(SM(as_brmsfit(vs_lat, ndraws = 100, latent = FALSE)))
  expect_equal(fit_sgg$projpred$predictor_terms,
               head(vs_lat$predictor_ranking, sgg))
  fit_0 <- SW(SM(as_brmsfit(vs_lat, nterms = 0, ndraws = 100, latent = FALSE)))
  expect_equal(variables(fit_0), "b_Intercept")

  expect_error(as_brmsfit(vs_lat, nterms = 3, latent = FALSE),
               "between 0 and 2")
  # projpred has no traditional projection for weibull()
  vs_wb <- vs_lat
  vs_wb$refmodel$fit <- ref_fit_draws(
    ypos ~ x1 + x2, dat, weibull(),
    cf = c(b_Intercept = 0.3, b_x1 = 0.5, b_x2 = 0), aux = list(shape = 2)
  )
  expect_error(as_brmsfit(vs_wb, nterms = 1, latent = FALSE),
               "supports only the latent projection")
})

# does projpred support the traditional projection of negbinomial()?
projpred_has_nb <- brms:::projpred_supports_negbinomial()

test_that("get_refmodel() refuses the traditional negbinomial() projection", {
  skip_if(projpred_has_nb,
          "projpred with the traditional negbinomial projection")
  fit_nb <- ref_fit_draws(cnt ~ x1 + x2, dat, negbinomial(),
                          cf = c(b_Intercept = 0.5, b_x1 = 0.5, b_x2 = 0),
                          aux = list(shape = 3))
  expect_error(projpred::get_refmodel(fit_nb),
               "needs a version of projpred that supports it")
})

test_that("as_brmsfit() converts traditional projections of negbinomial()", {
  skip_if_not(projpred_has_nb,
              "projpred without the traditional negbinomial projection")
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

  # latent search, traditional projection onto the submodel
  vs_nb <- SW(SM(projpred::varsel(fit_nb, latent = TRUE, nterms_max = 2,
                                  seed = 5, verbose = FALSE)))
  fit_trad <- SW(SM(as_brmsfit(vs_nb, nterms = 1, ndraws = 100,
                               latent = FALSE, seed = 22)))
  expect_equal(fit_trad$projpred$approach, "traditional")
  prj_trad <- SW(projpred::project(
    fit_nb, predictor_terms = vs_nb$predictor_ranking[1], ndraws = 100,
    seed = 22
  ))
  expect_equal(as_draws_matrix(fit_trad),
               as_draws_matrix(SW(as_brmsfit(prj_trad))))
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

test_that("as_brmsfit() holds the lost signal of cox models", {
  skip_if_not(projpred_has_lost)
  fit_cx <- ref_fit_cox(ypos | cens(cc) ~ x1 + x2, dat,
                        cf = c(b_Intercept = -1, b_x1 = 0.5, b_x2 = 0.5))
  prj <- project_lost(fit_cx, "x1", seed = 36)
  fit_prj <- SW(SM(as_brmsfit(prj, loo = FALSE)))
  keep <- fit_prj$projpred$draw_ids_prj
  # the lost signal shrinks the coefficients
  b_ratio <- as.vector(as.matrix(fit_prj, variable = "b_x1")) /
    as.matrix(prj, nm_scheme = "brms")[keep, "b_x1"]
  expect_true(all(b_ratio < 1))
  sbhaz <- as.matrix(fit_prj, variable = "^sbhaz\\[", regex = TRUE)
  expect_equal(unname(rowSums(sbhaz)), rep(1, nrow(sbhaz)))
  # (the draws of this test do not fit the data, so the tolerance of the lpd
  # summed over 40 observations is larger)
  expect_lpd_lost(fit_prj, prj, tol = 2)
  # the fit is closer to projpred's lpd than the submodel without the lost
  # signal
  pl <- SM(projpred::proj_linpred(prj, transform = TRUE, integrated = FALSE))
  lpd_ref <- lpd_mean(sub_rows(pl$lpd, keep))
  prj0 <- prj
  prj0$lost_sd[] <- 0
  fit_none <- SW(SM(as_brmsfit(prj0, loo = FALSE)))
  diff_fit <- sum(abs(lpd_mean(log_lik(fit_prj)) - lpd_ref))
  diff_none <- sum(abs(lpd_mean(log_lik(fit_none)) - lpd_ref))
  expect_lt(diff_fit, diff_none)
  # no approximation for the identity link: the old draws, with a message
  fit_ci <- ref_fit_cox(ypos | cens(cc) ~ x1 + x2, dat, cox("identity"),
                        cf = c(b_Intercept = 3, b_x1 = 0.5, b_x2 = 0.5))
  prj <- project_lost(fit_ci, "x1", seed = 37)
  expect_message(fit_prj <- SW(as_brmsfit(prj, loo = FALSE)),
                 "family 'cox' with link 'identity'")
  expect_null(fit_prj$projpred$lost_signal)
})

test_that("as_brmsfit() holds the lost signal of cox models with offsets", {
  skip_if_not(projpred_has_lost)
  # with an offset, each observation is its own group
  fit_co <- ref_fit_cox(ypos | cens(cc) ~ x1 + x2 + offset(0.3 * x3), dat,
                        cf = c(b_Intercept = -1, b_x1 = 0.5, b_x2 = 0.5))
  prj <- project_lost(fit_co, "x1", seed = 38)
  fit_prj <- SM(as_brmsfit(prj, loo = FALSE))
  keep <- fit_prj$projpred$draw_ids_prj
  b_ratio <- as.vector(as.matrix(fit_prj, variable = "b_x1")) /
    as.matrix(prj, nm_scheme = "brms")[keep, "b_x1"]
  expect_true(all(b_ratio < 1))
  sbhaz <- as.matrix(fit_prj, variable = "^sbhaz\\[", regex = TRUE)
  expect_equal(unname(rowSums(sbhaz)), rep(1, nrow(sbhaz)))
  expect_true(all(is.finite(log_lik(fit_prj))))
  expect_lpd_lost(fit_prj, prj, tol = 2)
})

test_that("the KL fit of the lost signal of cox models is correct", {
  fit_cx <- ref_fit_cox(ypos | cens(cc) ~ x1 + x2, dat,
                        cf = c(b_Intercept = -1, b_x1 = 0.5, b_x2 = 0.5))
  grid <- brms:::cox_lost_grid(fit_cx$basis$bhaz$basis_matrix)
  gh <- brms:::gauss_hermite_normal(5L)
  sb <- as.vector(as.matrix(fit_cx, variable = "^sbhaz\\[", regex = TRUE)[1, ])
  u <- -1 + 0.5 * dat$x1
  obj_of <- function(u, offs = rep(0, length(u)), wobs = rep(1, length(u)),
                     d = 0.5, nbin = 0L) {
    brms:::cox_lost_objective(sb, u = u, offs = offs, wobs = wobs, d = d,
                              grid = grid, gh = gh, nbin = nbin)
  }
  fit_of <- function(obj) {
    o <- optim(obj$start, obj$loss, obj$grad, method = "BFGS",
               control = list(reltol = 1e-12, maxit = 500L))
    expect_equal(o$convergence, 0L)
    o$par
  }
  # the gradient, with offsets and with groups
  num_grad <- function(f, x, h = 1e-6) {
    vapply(seq_along(x), function(j) {
      e <- replace(numeric(length(x)), j, h)
      (f(x + e) - f(x - e)) / (2 * h)
    }, numeric(1))
  }
  par <- c(0.9, log(sb) + 0.3)
  for (obj in list(obj_of(u, offs = 0.3 * dat$x2), obj_of(u, nbin = 10L))) {
    expect_equal(unname(obj$grad(par)), num_grad(obj$loss, par),
                 tolerance = 1e-5)
  }
  # without a lost signal, the optimum is the reference draw itself (up to
  # the error of the grid)
  obj0 <- obj_of(u, d = 1e-4)
  par0 <- fit_of(obj0)
  expect_equal(par0[1], 1, tolerance = 1e-3)
  beta0 <- exp(par0[-1])
  expect_equal(beta0 / sum(beta0), sb, tolerance = 1e-2)
  expect_equal(log(sum(beta0)) - par0[1] * obj0$mean_u, 0, tolerance = 1e-2)
  # the lost signal shrinks the slope
  expect_lt(fit_of(obj_of(u))[1], 1)
  # integer weights give the loss of the duplicated observations
  wi <- rep(1:2, length.out = n)
  expect_equal(obj_of(u, wobs = wi)$loss(par), obj_of(rep(u, wi))$loss(par))
  # few distinct linear predictors: one group each, so the loss is that of
  # all observations. A constant linear predictor gives one group
  uf <- rep(c(-1, -0.5, 0.2), length.out = 300)
  expect_equal(brms:::cox_lost_groups(uf, 100L), rep(1:3, length.out = 300))
  expect_equal(obj_of(uf, nbin = 100L)$loss(par), obj_of(uf)$loss(par))
  expect_equal(brms:::cox_lost_groups(rep(-1, 300), 100L), rep(1L, 300))
  expect_true(is.finite(obj_of(rep(-1, 300), nbin = 100L)$loss(par)))
  # more distinct values than bins: 100 groups
  expect_equal(max(brms:::cox_lost_groups(rnorm(300), 100L)), 100L)
  # an observation with weight 0 is left out
  draws <- rbind(sb, sb)
  colnames(draws) <- paste0("sbhaz[", seq_along(sb), "]")
  eta <- rbind(u, 0.8 * u)
  basis <- fit_cx$basis$bhaz$basis_matrix
  w0 <- replace(rep(1, n), 1, 0)
  out_w0 <- brms:::cox_lost_draws(draws, eta = eta, offs = rep(0, n),
                                  wobs = w0, lost_sd = c(0.5, 0.3),
                                  basis = basis)
  out_drop <- brms:::cox_lost_draws(draws, eta = eta[, -1],
                                    offs = rep(0, n - 1), wobs = rep(1, n - 1),
                                    lost_sd = c(0.5, 0.3), basis = basis)
  expect_equal(out_w0, out_drop)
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

  # the validated elpd only if projpred's response-scale log likelihood
  # uses the censoring (attribute 'cens_var') and no interval censoring
  fit_lc <- ref_fit_draws(ypos | cens(cc) ~ x1 + x2, dat, lognormal(),
                          cf = c(b_Intercept = 0.3, b_x1 = 0.5, b_x2 = 0),
                          aux = list(sigma = 0.4))
  ll_cens <- structure(function(...) NULL, cens_var = ~cc)
  vs_fake <- function(fit, ll_fun) {
    list(refmodel = list(fit = fit, family = list(latent_ll_oscale = ll_fun)))
  }
  expect_null(brms:::cens_validated_reason(vs_fake(fit_lc, ll_cens)))
  expect_match(brms:::cens_validated_reason(vs_fake(fit_lc, function(...) 1)),
               "ignores the censoring")
  expect_match(brms:::cens_validated_reason(vs_fake(fit_li, ll_cens)),
               "interval censoring")
  expect_null(brms:::cens_validated_reason(vs_fake(fit_pois, NULL)))
})

test_that("as_brmsfit() refuses cens() with the traditional projection", {
  # the traditional projection ignores the censoring: refused
  fit_gc <- ref_fit_glm(y | cens(cc) ~ x1 + x2, dat, gaussian(),
                        glm_formula = y ~ x1 + x2)
  prj <- SW(projpred::project(fit_gc, predictor_terms = "x1", ndraws = 100,
                              seed = 32))
  expect_error(as_brmsfit(prj), "'cens' is supported only with the latent")
  vs_gc <- SW(projpred::varsel(fit_gc, latent = TRUE, nterms_max = 1,
                               dis = as.vector(as.matrix(fit_gc,
                                                         variable = "sigma")),
                               seed = 33, verbose = FALSE))
  expect_error(as_brmsfit(vs_gc, nterms = 1, latent = FALSE),
               "'cens' is supported only with the latent")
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

test_that("the validated elpd of a trunc() model needs 'trunc_bounds'", {
  fit_gt <- ref_fit_glm(ypos | trunc(lb = 0) ~ x1 + x2, dat, gaussian(),
                        glm_formula = ypos ~ x1 + x2)
  sigma_ref <- as.vector(as.matrix(fit_gt, variable = "sigma"))
  # The validated elpd only if the response-scale log likelihood has the
  # attribute 'trunc_bounds' (it uses the truncation). K-fold CV, because
  # the latent LOO of projpred needs a response-scale log likelihood.
  msg_trunc <- "does not show that it uses the truncation"
  K <- 4
  folds <- rep(seq_len(K), length.out = n)
  kfold_latent <- function(formula, family, glm_formula, ...) {
    fit <- ref_fit_glm(formula, dat, family, glm_formula = glm_formula)
    cvfits <- lapply(seq_len(K), function(k) {
      ref_fit_glm(formula, dat[folds != k, ], family, seed = k + 10,
                  glm_formula = glm_formula)
    })
    attr(cvfits, "folds") <- folds
    SW(SM(projpred::cv_varsel(
      fit, latent = TRUE, cv_method = "kfold", cvfits = cvfits,
      nterms_max = 1, seed = 41, verbose = FALSE, ...
    )))
  }
  # gaussian: projpred has no response-scale log likelihood
  vs_gt <- kfold_latent(ypos | trunc(lb = 0) ~ x1 + x2, gaussian(),
                        ypos ~ x1 + x2, dis = sigma_ref)
  # poisson: projpred's response-scale log likelihood ignores trunc()
  dat$ub <- max(dat$cnt) + 2
  vs_pt <- kfold_latent(cnt | trunc(ub = ub) ~ x1 + x2, poisson(),
                        cnt ~ x1 + x2)
  for (vs in list(vs_gt, vs_pt)) {
    lppd <- vs$summaries$sub[[2]]$oscale$lppd
    ll_fun <- vs$refmodel$family$latent_ll_oscale
    expect_false(is.null(attr(ll_fun, "trunc_bounds")))
    fit_v <- SW(SM(as_brmsfit(vs, nterms = 1, ndraws = 100)))
    expect_equal(unname(fit_v$criteria$kfold$pointwise[, "elpd_kfold"]),
                 lppd)
    # the response-scale log likelihood of brms uses the truncation
    prj_v <- SW(SM(projpred::project(
      vs$refmodel, predictor_terms = "x1", ndraws = 100, seed = 43
    )))
    expect_lpd_oscale(SW(as_brmsfit(prj_v, loo = FALSE)), prj_v)
  }
  # a response-scale log likelihood without the attribute
  vs_na <- vs_pt
  attr(vs_na$refmodel$family$latent_ll_oscale, "trunc_bounds") <- NULL
  expect_message(
    fit_v <- SW(as_brmsfit(vs_na, nterms = 1, ndraws = 100)), msg_trunc
  )
  expect_null(fit_v$criteria$kfold)
  expect_s3_class(fit_v$criteria$loo, FIXED_TERMS_LOO_CLASS, exact = TRUE)
  vs_fake <- function(fit, ll_fun) {
    list(refmodel = list(fit = fit, family = list(latent_ll_oscale = ll_fun)))
  }
  ll_trunc <- structure(function(...) NULL,
                        trunc_bounds = list(lb = 0, ub = Inf))
  expect_null(brms:::trunc_validated_reason(vs_fake(fit_gt, ll_trunc)))
  expect_match(
    brms:::trunc_validated_reason(vs_fake(fit_gt, function(...) 1)),
    msg_trunc
  )
  expect_match(brms:::trunc_validated_reason(vs_fake(fit_gt, NULL)),
               msg_trunc)
  expect_null(brms:::trunc_validated_reason(vs_fake(fit_pois, NULL)))
  expect_error(as_brmsfit(vs_gt, nterms = 1, latent = FALSE),
               "'trunc' is supported only with the latent")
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
    fit_prj <- SW(as_brmsfit(prj))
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
  # projpred versions without GAMM support in as.matrix() skip the GAMM
  # submodels
  no_gamm <- FALSE
  for (fam_nm in names(cases)) {
    cs <- cases[[fam_nm]]
    fit_sm <- ref_fit_gamm(cs$formula, cs$family, seed = cs$seed)
    # GLMM submodel (also with projpred 3.0.0)
    prj_mm <- SW(projpred::project(fit_sm, predictor_terms = c("v", "(1 | g)"),
                                   ndraws = 100, seed = 305))
    expect_prj_conversion(prj_mm, info = paste(fam_nm, "GLMM"))
    # GAMM submodel. Some projpred versions fit the Gaussian GAMM submodels
    # of all draws at once. Option 'projpred.mlvl_fixed_basis = FALSE' gives
    # the gamm4 fits of each draw (other projpred versions ignore the option).
    fixed_vals <- if (fam_nm == "gaussian") c(TRUE, FALSE) else FALSE
    for (fixed in fixed_vals) {
      info_gamm <- paste(fam_nm, "GAMM", if (fixed) "default" else "gamm4")
      prj <- local({
        old_opts <- options(projpred.mlvl_fixed_basis = fixed)
        on.exit(options(old_opts))
        SW(projpred::project(fit_sm,
                             predictor_terms = c("s(x)", "v", "(1 | g)"),
                             ndraws = 100, seed = 304))
      })
      if (!fixed) {
        expect_s3_class(prj$outdmin[[1]], "gamm4")
      }
      msg_am <- tryCatch({
        as.matrix(prj)
        ""
      }, error = conditionMessage)
      if (grepl("(GAMMs) yet", msg_am, fixed = TRUE)) {
        no_gamm <- TRUE
        next
      }
      fit_prj <- expect_prj_conversion(prj, info = info_gamm)
      expect_true(all(c("sds_sx_1", "sd_g__Intercept", "r_g[g1,Intercept]") %in%
                        variables(fit_prj)), info = info_gamm)
      expect_false(anyNA(as.matrix(fit_prj, variable = "sds_sx_1")),
                   info = info_gamm)
    }
  }
  skip_if(no_gamm, "projpred without GAMM support in as.matrix()")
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
  skip_if(is.null(vs_full$full_ref),
          "projpred without the reference model results for the full size")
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
  # all terms as 'predictor_terms': a projection, and the LOO without
  # validated search (projpred has the reference model results for this size)
  vs_val_full <- SW(projpred::cv_varsel(fit_small, validate_search = TRUE,
                                        seed = 5, verbose = FALSE))
  expect_message(
    fit_pt <- SW(as_brmsfit(vs_val_full,
                            predictor_terms = vs_val_full$predictor_ranking,
                            ndraws = 100)),
    "those of the reference model"
  )
  expect_true(is.brmsfit_projection(fit_pt))
  expect_s3_class(fit_pt$criteria$loo, FIXED_TERMS_LOO_CLASS, exact = TRUE)
  expect_message(fit_noloo <- as_brmsfit(vs_full, nterms = 2, loo = FALSE),
                 msg_ref)
  expect_null(fit_noloo$criteria$loo)
  # a projection that holds reference model draws:
  prj <- SW(projpred::project(vs_full, nterms = 2, ndraws = 100))
  expect_message(fit_prj <- as_brmsfit(prj, loo = FALSE), msg_ref)
  expect_equal(as_draws_matrix(fit_prj), as_draws_matrix(fit_small))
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

test_that("check_projection_double_bar() compares the columns of factors", {
  msg <- "This case is not supported."
  check_bar <- function(fml_ref, fml_sub, data) {
    brms:::check_projection_double_bar(fml_ref, fml_sub, data)
  }
  d <- data.frame(f = factor(c("a", "b", "c")), x = 1:3,
                  ch = c("a", "b", "c"), lg = c(TRUE, FALSE, TRUE), g = 1:3)
  expect_error(
    check_bar(y ~ f + (1 + f || g), y ~ f + (0 + f || g), d),
    paste("The group-level term '(0 + f || g)' of the submodel and the term",
          "'(1 + f || g)' of the reference model have different numbers of",
          "columns for 'f' (3 and 2). This case is not supported. Use",
          "'predictor_terms' that include '(1 || g)'."),
    fixed = TRUE
  )
  expect_error(check_bar(y ~ ch + (ch || g), y ~ (0 + ch || g), d), msg)
  expect_error(check_bar(y ~ lg + (lg || g), y ~ (0 + lg || g), d), msg)
  # the submodel term has the group-level intercept, the reference term not
  msg_rev <- tryCatch(
    check_bar(y ~ f + (1 || g) + (0 + f || g), y ~ f + (f || g), d),
    error = conditionMessage
  )
  expect_match(msg_rev,
               "columns for 'f' (2 and 3). This case is not supported.",
               fixed = TRUE)
  expect_true(!grepl("predictor_terms", msg_rev, fixed = TRUE))
  # the same columns, a numeric slope, a reference model without '||' terms
  # (projpred has no indicator columns), and correlated group-level effects
  expect_null(check_bar(y ~ f + (1 + f || g), y ~ f + (f || g), d))
  expect_null(check_bar(y ~ f + (0 + f || g), y ~ f + (0 + f || g), d))
  expect_null(
    check_bar(y ~ f + (1 || g) + (0 + f || g), y ~ f + (0 + f || g), d)
  )
  expect_null(check_bar(y ~ x + (1 + x || g), y ~ x + (0 + x || g), d))
  expect_null(check_bar(y ~ f + (1 | g) + (0 + f | g), y ~ (0 + f || g), d))
  expect_null(check_bar(y ~ f + (1 + f | g), y ~ f + (f | g), d))
})

test_that("as_brmsfit() refuses '||' terms with other factor columns", {
  set.seed(401)
  dat_bar <- expand.grid(species = paste0("species_", 1:5),
                         period = paste0("period_", 1:2), rep = 1:30)
  dat_bar$count <- rpois(nrow(dat_bar), 3)
  # reference model fit with draws around fixed values (see ref_fit_draws())
  ref_fit_bar <- function(formula) {
    fit0 <- SW(brm(formula, data = dat_bar, family = poisson(), empty = TRUE))
    nms <- brms:::projection_par_names(fit0)
    is_sd <- grepl("^sd_", nms)
    cf <- setNames(rep(0, sum(!is_sd)), nms[!is_sd])
    cf[c("b_Intercept", "b_periodperiod_2")] <- c(1, 0.3)
    is_r <- grepl("^r_species", names(cf))
    cf[is_r] <- rep(c(-0.4, -0.2, 0, 0.2, 0.4), length.out = sum(is_r))
    aux <- as.list(setNames(rep(0.3, sum(is_sd)), nms[is_sd]))
    ref_fit_draws(formula, dat_bar, poisson(), cf = cf, aux = aux, seed = 402)
  }
  fit_one <- ref_fit_bar(count ~ period + (1 + period || species))
  refm_one <- tryCatch(projpred::get_refmodel(fit_one), error = identity)
  skip_if(inherits(refm_one, "error") &&
            grepl("does not support group terms with `||`",
                  conditionMessage(refm_one), fixed = TRUE),
          "projpred without '||' group terms")
  fit_two <- ref_fit_bar(
    count ~ period + (1 || species) + (0 + period || species)
  )
  refm_two <- SW(projpred::get_refmodel(fit_two))
  project_bar <- function(refm, terms) {
    SW(projpred::project(refm, predictor_terms = c("period", terms),
                         ndraws = 20, seed = 403))
  }
  # the conversion gives the predictions of projpred if the columns match
  expect_prj_epred <- function(prj) {
    fit_prj <- SW(as_brmsfit(prj, loo = FALSE))
    keep <- fit_prj$projpred$draw_ids_prj
    expect_equal(unname(posterior_epred(fit_prj)),
                 sub_rows(projpred::proj_epred(prj), keep))
  }
  terms_both <- c("(1 || species)", "(0 + period || species)")
  expect_prj_epred(project_bar(refm_one, terms_both))
  expect_prj_epred(project_bar(refm_two, "(0 + period || species)"))
  expect_error(
    as_brmsfit(project_bar(refm_one, "(0 + period || species)"), loo = FALSE),
    paste("The group-level term '(0 + period || species)' of the submodel",
          "and the term '(1 + period || species)' of the reference model",
          "have different numbers of columns for 'period' (2 and 1)."),
    fixed = TRUE
  )
  expect_error(
    as_brmsfit(project_bar(refm_two, terms_both), loo = FALSE),
    "columns for 'period' (1 and 2). This case is not supported.",
    fixed = TRUE
  )
})
