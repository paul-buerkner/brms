source("setup_tests_local.R")

test_that("projpred methods can be run", suppressWarnings({
  fit <- brm(count ~ zAge + zBase + Trt,
             data = epilepsy, family = poisson())
  summary(fit)

  library(projpred)

  # perform variable selection without cross-validation
  vs <- varsel(fit)
  expect_is(vs, "vsel")

  # perform variable selection with cross-validation
  # takes very long and hence commented out
  # cv_vs <- cv_varsel(fit)
  # expect_is(vs, "vsel")
}))

test_that("projpred K-fold reference models use the 'dis' of their refit",
  suppressWarnings({
    fit <- brm(count ~ zAge + zBase, data = epilepsy, refresh = 0)
    # the refit without the first 20 rows stands in for a K-fold refit
    fit_fold <- update(fit, newdata = epilepsy[-(1:20), ], refresh = 0)
    sigma_fold <- as.data.frame(fit_fold, variable = "sigma")$sigma

    ref <- projpred::get_refmodel(fit)
    expect_equal(ref$cvrefbuilder(fit_fold)$dis, sigma_fold)

    dis_user <- rep(1, ndraws(fit))
    ref_user <- projpred::get_refmodel(fit, dis = dis_user)
    expect_equal(ref_user$cvrefbuilder(fit_fold)$dis, dis_user)
}))

test_that("projpred K-fold CV uses a user-supplied 'cvrefbuilder'",
  suppressWarnings({
    fit <- brm(count ~ zAge + zBase, data = epilepsy, refresh = 0)
    # the refit without the first 20 rows stands in for a K-fold refit
    fit_fold <- update(fit, newdata = epilepsy[-(1:20), ], refresh = 0)
    sigma_fold <- as.data.frame(fit_fold, variable = "sigma")$sigma

    cvrb_ks <- integer()
    cvrb <- function(cvfit) {
      cvrb_ks <<- c(cvrb_ks, cvfit$projpred_k)
      sigma <- as.data.frame(cvfit, variable = "sigma")$sigma
      projpred::get_refmodel(cvfit, dis = 2 * sigma,
                             called_from_cvrefbuilder = TRUE)
    }
    ref <- projpred::get_refmodel(fit, cvrefbuilder = cvrb)
    expect_identical(ref$cvrefbuilder, cvrb)
    expect_equal(ref$cvrefbuilder(fit_fold)$dis, 2 * sigma_fold)

    # the 'cvfun' returns the full-data fit for each fold, so no refit is needed
    cvfun <- function(folds, ...) rep(list(fit), max(folds))
    ref <- projpred::get_refmodel(fit, cvfun = cvfun, cvrefbuilder = cvrb)
    cvrb_ks <- integer()
    cvvs <- projpred::cv_varsel(ref, cv_method = "kfold", K = 2,
                                nterms_max = 1, verbose = FALSE)
    expect_is(cvvs, "vsel")
    expect_equal(cvrb_ks, 1:2)

    expect_error(projpred::get_refmodel(fit, cvrefbuilder = "a"),
                 "'cvrefbuilder' should be a function")
}))

# simulate the data for the tests of the projpred latent projection
sim_latent_data <- function(N = 100) {
  dat <- data.frame(x1 = rnorm(N), x2 = rnorm(N), x3 = rnorm(N))
  eta <- 0.5 * dat$x1 - 0.3 * dat$x2
  ctime <- runif(N, 0.5, 3)
  y_weib <- rweibull(N, shape = 1.5, scale = exp(eta) / gamma(1 + 1 / 1.5))
  dat$y_weib <- pmin(y_weib, ctime)
  dat$c_weib <- as.numeric(y_weib > ctime)
  y_lnorm <- rlnorm(N, meanlog = eta, sdlog = 0.5)
  dat$y_lnorm <- pmin(y_lnorm, ctime)
  dat$c_lnorm <- ifelse(y_lnorm > ctime, "right", "none")
  dat$y_nb <- rnbinom(N, size = 2, mu = exp(1 + eta))
  y_pois <- rpois(N, exp(1 + eta))
  dat$y_pois <- pmin(y_pois, 5)
  dat$c_pois <- as.numeric(y_pois > 5)
  dat$y_bern <- rbinom(N, 1, plogis(eta))
  # the number of trials differs between observations
  dat$n <- rep(c(10, 20), length.out = N)
  dat$y_bb <- rbinom(N, dat$n, rbeta(N, 5 * plogis(eta), 5 * plogis(-eta)))
  dat$y_zi <- ifelse(runif(N) < 0.2, 0, dat$y_bb)
  y_bin <- rbinom(N, dat$n, plogis(eta))
  dat$y_bin <- pmin(y_bin, 8)
  dat$c_bin <- as.numeric(y_bin > 8)
  dat$eta <- eta
  dat
}

# compare the response-scale functions of brms for the latent projection with
# the brms results, and run varsel(), project(), and proj_predict()
# @param cens censoring indicators of the observations or NULL
# @param data_oscale data frame with the numbers of trials or the standard
#   errors of the observations or NULL
# @return a list with the reference model 'ref' and the draws 'ppd' of
#   proj_predict()
check_latent_oscale <- function(fit, cens = NULL, data_oscale = NULL,
                                info = NULL) {
  ref <- projpred::get_refmodel(fit, latent = TRUE)
  # the functions of brms do not keep the fit through an argument that was
  # not evaluated
  env <- environment(ref$family$latent_ilink)
  if (identical(topenv(env), asNamespace("brms"))) {
    expect_false(any(rlang::env_binding_are_lazy(env)), info = info)
  }
  # with all draws, the functions give the brms results
  ilpreds <- posterior_linpred(fit, transform = TRUE)
  expect_equivalent(ref$family$latent_ilink(t(ref$mu), cl_ref = 1),
                    ilpreds, info = info)
  ll_args <- list(
    ilpreds, dis = ref$dis, y_oscale = ref$y_oscale, cens = cens,
    cl_ref = seq_len(ndraws(fit))
  )
  ll_args$data_oscale <- data_oscale
  ll <- do.call(ref$family$latent_ll_oscale, ll_args)
  expect_equivalent(ll, log_lik(fit), info = info)
  # the functions of brms give the expected values (projpred's own functions
  # have no 'latent_epred')
  if (!is.null(ref$family$latent_epred)) {
    epred <- ref$family$latent_epred(
      ilpreds, dis = ref$dis, cl_ref = seq_len(ndraws(fit)),
      data_oscale = data_oscale
    )
    expect_equivalent(epred, posterior_epred(fit), info = info)
  }

  vs <- projpred::varsel(ref, nterms_max = 2, verbose = FALSE)
  smry <- summary(vs, stats = "elpd")$perf_sub
  expect_true(all(is.finite(smry$elpd)), info = info)
  prj <- projpred::project(ref, predictor_terms = "x1", nclusters = 5)
  ppd <- projpred::proj_predict(prj, nresample_clusters = 30)
  expect_equal(dim(ppd), c(30, nobs(fit)), info = info)
  expect_true(all(is.finite(ppd) & ppd >= 0), info = info)
  list(ref = ref, ppd = ppd)
}

test_that("projpred latent projection has response-scale functions",
  suppressWarnings({
    set.seed(1234)
    dat <- sim_latent_data()

    fits <- list(
      poisson = brm(y_pois | cens(c_pois) ~ x1 + x2 + x3, data = dat,
                    family = poisson(), refresh = 0),
      negbinomial = brm(y_nb ~ x1 + x2 + x3, data = dat,
                        family = negbinomial(), refresh = 0),
      weibull = brm(y_weib | cens(c_weib) ~ x1 + x2 + x3, data = dat,
                    family = weibull(), refresh = 0),
      # the censoring times are at most 3, and P(Y > 3) changes the results
      lognormal = brm(y_lnorm | cens(c_lnorm) + trunc(ub = 3) ~ x1 + x2 + x3,
                      data = dat, family = lognormal(), refresh = 0)
    )
    cens <- list(bernoulli = NULL, poisson = dat$c_pois, negbinomial = NULL,
                 weibull = dat$c_weib, lognormal = dat$c_lnorm)
    for (fam in names(fits)) {
      fit <- fits[[fam]]
      out <- check_latent_oscale(fit, cens = cens[[fam]], info = fam)
      bounds_attr <- attr(out$ref$family$latent_ll_oscale, "trunc_bounds")
      if (fam == "lognormal") {
        expect_equal(out$ref$dis, as.data.frame(fit, variable = "sigma")$sigma)
        expect_equal(bounds_attr, list(lb = -Inf, ub = 3))
        expect_true(all(out$ppd <= 3))
      } else {
        expect_null(bounds_attr, info = fam)
      }
    }
    # the traditional projection uses the draws of 'shape'
    fit <- fits$negbinomial
    refmodel <- get_refmodel(fit)
    expect_equal(refmodel$dis, as.data.frame(fit, variable = "shape")$shape)

    # projpred has the functions for Poisson models without addition terms and
    # for Bernoulli models
    fit_pois <- brm(y_pois ~ x1 + x2 + x3, data = dat, family = poisson(),
                    refresh = 0)
    check_latent_oscale(fit_pois, info = "poisson without cens")
    fit_bern <- brm(y_bern ~ x1 + x2 + x3, data = dat, family = bernoulli(),
                    refresh = 0)
    check_latent_oscale(fit_bern, info = "bernoulli")
}))

test_that("projpred latent projection supports zero-inflated and hurdle counts",
  suppressWarnings({
    set.seed(1234)
    dat <- sim_latent_data()
    N <- nrow(dat)
    mu <- exp(1 + dat$eta)
    is_zero <- runif(N) < 0.2
    dat$y_zip <- ifelse(is_zero, 0, rpois(N, mu))
    dat$y_zinb <- ifelse(is_zero, 0, dat$y_nb)
    # zero-truncated counts by the inverse CDF above the probability of zero
    y_pos_pois <- qpois(runif(N, dpois(0, mu), 1), mu)
    y_pos_nb <- qnbinom(runif(N, dnbinom(0, size = 2, mu = mu), 1),
                        size = 2, mu = mu)
    y_hup <- ifelse(is_zero, 0, y_pos_pois)
    dat$y_hup <- pmin(y_hup, 5)
    dat$c_hup <- as.numeric(y_hup > 5)
    dat$y_hunb <- ifelse(is_zero, 0, y_pos_nb)

    fits <- list(
      zero_inflated_poisson = brm(y_zip ~ x1 + x2 + x3, data = dat,
                                  family = zero_inflated_poisson(),
                                  refresh = 0),
      zero_inflated_negbinomial = brm(y_zinb ~ x1 + x2 + x3, data = dat,
                                      family = zero_inflated_negbinomial(),
                                      refresh = 0),
      hurdle_poisson = brm(y_hup | cens(c_hup) ~ x1 + x2 + x3, data = dat,
                           family = hurdle_poisson(), refresh = 0),
      hurdle_negbinomial = brm(y_hunb ~ x1 + x2 + x3, data = dat,
                               family = hurdle_negbinomial(), refresh = 0)
    )
    cens <- list(hurdle_poisson = dat$c_hup)
    for (fam in names(fits)) {
      fit <- fits[[fam]]
      out <- check_latent_oscale(fit, cens = cens[[fam]], info = fam)
      expect_true(all(out$ppd == round(out$ppd)), info = fam)
    }
}))

test_that("projpred accepts distributional parameters with only an intercept",
  suppressWarnings({
    set.seed(1234)
    dat <- sim_latent_data()
    dat$y_zinb <- ifelse(runif(nrow(dat)) < 0.2, 0, dat$y_nb)
    dat$y_gauss <- dat$eta + rnorm(nrow(dat), sd = 0.5)
    dat$y_ord <- dat$y_pois + 1

    fit_zi <- brm(bf(y_zinb ~ x1 + x2 + x3, zi ~ 1), data = dat,
                  family = zero_inflated_negbinomial(), refresh = 0)
    check_latent_oscale(fit_zi, info = "zi ~ 1")

    # the default 'dis' has the draws of 'sigma'
    fit_sigma <- brm(bf(y_gauss ~ x1 + x2 + x3, sigma ~ 1), data = dat,
                     refresh = 0)
    sigma <- exp(as.data.frame(fit_sigma, variable = "b_sigma_Intercept")[[1]])
    expect_equal(projpred::get_refmodel(fit_sigma)$dis, sigma)
    expect_equal(projpred::get_refmodel(fit_sigma, latent = TRUE)$dis, sigma)

    # other distributional models are not supported
    fit_x1 <- brm(bf(y_zinb ~ x1, zi ~ x1), data = dat, empty = TRUE,
                  family = zero_inflated_negbinomial())
    fit_disc <- brm(bf(y_ord ~ x1, disc ~ 1), data = dat, empty = TRUE,
                    family = cumulative())
    for (fit in list(fit_x1, fit_disc)) {
      expect_error(projpred::get_refmodel(fit, latent = TRUE),
                   "Projpred does not support distributional models")
    }
}))

test_that("projpred latent projection supports families with trials",
  suppressWarnings({
    set.seed(1234)
    dat <- sim_latent_data()

    fits <- list(
      binomial = brm(y_bin | trials(n) ~ x1 + x2 + x3, data = dat,
                     family = binomial(), refresh = 0),
      binomial_cens = brm(y_bin | trials(n) + cens(c_bin) ~ x1 + x2 + x3,
                          data = dat, family = binomial(), refresh = 0),
      binomial_trunc = brm(y_bin | trials(n) + trunc(ub = 8) ~ x1 + x2 + x3,
                           data = dat, family = binomial(), refresh = 0),
      beta_binomial = brm(y_bb | trials(n) ~ x1 + x2 + x3, data = dat,
                          family = beta_binomial(), refresh = 0),
      zero_inflated_binomial = brm(y_zi | trials(n) ~ x1 + x2 + x3,
                                   data = dat, refresh = 0,
                                   family = zero_inflated_binomial()),
      zero_inflated_beta_binomial = brm(y_zi | trials(n) ~ x1 + x2 + x3,
                                        data = dat, refresh = 0,
                                        family = zero_inflated_beta_binomial())
    )
    cens <- list(binomial_cens = dat$c_bin)
    for (fam in names(fits)) {
      out <- check_latent_oscale(fits[[fam]], cens = cens[[fam]],
                                 data_oscale = data.frame(dat$n), info = fam)
      expect_true(all(out$ppd == round(out$ppd)), info = fam)
      expect_true(all(t(out$ppd) <= dat$n), info = fam)
      if (fam == "binomial_trunc") {
        expect_true(all(out$ppd <= 8))
      }
    }

    # only the traditional projection uses the trials as weights
    expect_equal(projpred::get_refmodel(fits$binomial)$wobs, dat$n)
    ref <- projpred::get_refmodel(fits$binomial, latent = TRUE)
    expect_equal(ref$wobs, rep(1, nrow(dat)))

    # new data can have other numbers of trials
    dat_new <- dat[1:5, ]
    dat_new$n <- 30
    expect_equal(
      unname(predict(ref, newdata = dat_new, type = "response")),
      unname(colMeans(posterior_epred(fits$binomial, newdata = dat_new)))
    )

    # the reference models of the K-fold refits also use the trials
    dat_fold <- dat[-(1:20), ]
    fit_fold <- update(fits$binomial, newdata = dat_fold, refresh = 0)
    ref_fold <- ref$cvrefbuilder(fit_fold)
    ll_fold <- ref_fold$family$latent_ll_oscale(
      posterior_linpred(fit_fold, transform = TRUE), dis = ref_fold$dis,
      y_oscale = ref_fold$y_oscale, cens = NULL,
      cl_ref = seq_len(ndraws(fit_fold)), data_oscale = data.frame(dat_fold$n)
    )
    expect_equivalent(ll_fold, log_lik(fit_fold))
}))

test_that("projpred latent functions use refits, clusters, and weights",
  suppressWarnings({
    set.seed(1234)
    dat <- sim_latent_data()
    N <- nrow(dat)
    fit <- brm(y_weib | cens(c_weib) ~ x1 + x2 + x3, data = dat,
               family = weibull(), refresh = 0)

    # the K-fold reference models use the draws of their refit
    fit_fold <- update(fit, newdata = dat[-(1:20), ], refresh = 0)
    ref_fold <- projpred::get_refmodel(fit, latent = TRUE)$cvrefbuilder(fit_fold)
    ll_fold <- ref_fold$family$latent_ll_oscale(
      posterior_linpred(fit_fold, transform = TRUE), dis = ref_fold$dis,
      y_oscale = ref_fold$y_oscale, cens = dat$c_weib[-(1:20)],
      cl_ref = seq_len(ndraws(fit_fold))
    )
    expect_equivalent(ll_fold, log_lik(fit_fold))

    # clustered draws and observation weights, compared with base R
    ref <- projpred::get_refmodel(fit, latent = TRUE)
    S <- ndraws(fit)
    cl_ref <- rep(1:2, length.out = S)
    wdraws_ref <- seq_len(S)
    shape <- as.data.frame(fit, variable = "shape")$shape
    shape_cl <- c(weighted.mean(shape[cl_ref == 1], wdraws_ref[cl_ref == 1]),
                  weighted.mean(shape[cl_ref == 2], wdraws_ref[cl_ref == 2]))
    ilpreds <- rbind(exp(dat$eta), exp(0.5 * dat$eta))
    wobs <- runif(N, 0.5, 2)
    ll <- ref$family$latent_ll_oscale(
      ilpreds, dis = c(NA, NA), y_oscale = dat$y_weib, wobs = wobs,
      cens = dat$c_weib, cl_ref = cl_ref, wdraws_ref = wdraws_ref
    )
    scale <- ilpreds / gamma(1 + 1 / shape_cl)
    y_mat <- matrix(dat$y_weib, 2, N, byrow = TRUE)
    cens_mat <- matrix(dat$c_weib == 1, 2, N, byrow = TRUE)
    ll_base <- ifelse(
      cens_mat,
      pweibull(y_mat, shape_cl, scale, lower.tail = FALSE, log.p = TRUE),
      dweibull(y_mat, shape_cl, scale, log = TRUE)
    )
    expect_equivalent(ll, ll_base * rep(wobs, each = 2))

    idxs <- c(2, 1, 2)
    set.seed(5)
    ppd <- ref$family$latent_ppd_oscale(
      ilpreds[idxs, ], dis_resamp = rep(NA, 3), cl_ref = cl_ref,
      wdraws_ref = wdraws_ref, idxs_prjdraws = idxs
    )
    set.seed(5)
    ppd_base <- rweibull(3 * N, shape_cl[idxs], scale[idxs, ])
    expect_equivalent(ppd, matrix(ppd_base, 3))
}))

test_that("projpred latent projection supports Cox models", suppressWarnings({
  set.seed(1234)
  dat <- sim_latent_data()
  N <- nrow(dat)
  fit <- brm(y_weib | cens(c_weib) ~ x1 + x2 + x3, data = dat,
             family = cox(), refresh = 0)
  S <- ndraws(fit)
  w <- capture_warnings(projpred::get_refmodel(fit, latent = TRUE))
  expect_false(any(grepl("not yet implemented in brms", w, fixed = TRUE)))
  ref <- check_latent_oscale(fit, cens = dat$c_weib)$ref
  # projpred does not get the mean event times of Cox models
  expect_null(ref$family$latent_epred)

  # the functions also give the brms results for a subset of the observations
  # in another order
  ilpreds <- posterior_linpred(fit, transform = TRUE)
  idx <- c(17, 3, 50)
  ll_sub <- ref$family$latent_ll_oscale(
    ilpreds[, idx], dis = ref$dis, y_oscale = ref$y_oscale[idx],
    cens = dat$c_weib[idx], cl_ref = seq_len(S)
  )
  expect_equivalent(ll_sub, log_lik(fit)[, idx])

  # clustered draws with weights, compared with the baseline hazard from the
  # stored basis
  cl_ref <- rep(1:2, length.out = S)
  wdraws_ref <- runif(S)
  sbhaz <- as.matrix(fit, variable = "^sbhaz\\[", regex = TRUE)
  sbhaz_cl <- rbind(
    colSums(sbhaz[cl_ref == 1, ] * wdraws_ref[cl_ref == 1]) /
      sum(wdraws_ref[cl_ref == 1]),
    colSums(sbhaz[cl_ref == 2, ] * wdraws_ref[cl_ref == 2]) /
      sum(wdraws_ref[cl_ref == 2])
  )
  bs <- fit$basis$bhaz$basis_matrix
  Zbhaz <- brms:::bhaz_basis_matrix(dat$y_weib, basis = bs)
  Zcbhaz <- brms:::bhaz_basis_matrix(dat$y_weib, integrate = TRUE, basis = bs)
  bhaz <- tcrossprod(sbhaz_cl, Zbhaz)
  cbhaz <- tcrossprod(sbhaz_cl, Zcbhaz)
  mu <- rbind(exp(dat$eta), exp(0.5 * dat$eta))
  ll_cl <- ref$family$latent_ll_oscale(
    mu, dis = c(NA, NA), y_oscale = dat$y_weib, cens = dat$c_weib,
    cl_ref = cl_ref, wdraws_ref = wdraws_ref
  )
  cens_mat <- matrix(dat$c_weib == 1, 2, N, byrow = TRUE)
  ll_base <- ifelse(cens_mat, -mu * cbhaz, log(bhaz) + log(mu) - mu * cbhaz)
  expect_equivalent(ll_cl, ll_base)

  # predictive draws of resampled clusters, compared with rcox()
  idxs <- c(2, 1, 1, 2, 2)
  set.seed(4321)
  ppd_cl <- ref$family$latent_ppd_oscale(
    mu[idxs, ], dis_resamp = rep(NA, 5), cl_ref = cl_ref,
    wdraws_ref = wdraws_ref, idxs_prjdraws = idxs
  )
  set.seed(4321)
  ppd_base <- sapply(seq_len(N), function(i) {
    brms:::rcox(5, mu[idxs, i], sbhaz = sbhaz_cl[idxs, ], basis = bs,
                tail = "constant")
  })
  expect_equivalent(ppd_cl, ppd_base)

  # with all draws, the functions pass the baseline hazard of the fit to the
  # predictive draws of brms
  set.seed(4321)
  ppd <- ref$family$latent_ppd_oscale(
    ilpreds, dis_resamp = ref$dis, cl_ref = seq_len(S),
    idxs_prjdraws = seq_len(S)
  )
  set.seed(4321)
  expect_equivalent(ppd, posterior_predict(fit))

  # times after the last knot follow the tail rule, which does not affect the
  # fit
  fit$formula$family$bhaz$tail <- "loglinear"
  ref <- projpred::get_refmodel(fit, latent = TRUE)
  dat_late <- dat[1:3, ]
  dat_late$y_weib <- max(dat$y_weib) * c(0.5, 1.5, 2)
  dat_late$c_weib <- c(0, 0, 1)
  ll_late <- ref$family$latent_ll_oscale(
    ilpreds[, 1:3], dis = ref$dis, y_oscale = dat_late$y_weib,
    cens = dat_late$c_weib, cl_ref = seq_len(S)
  )
  expect_equivalent(ll_late, log_lik(fit, newdata = dat_late))
  expect_false(isTRUE(all.equal(
    ll_late, log_lik(fit, newdata = dat_late, tail = "constant"),
    check.attributes = FALSE
  )))
}))

test_that("projpred latent projection warns or stops for unsupported models",
  suppressWarnings({
    set.seed(1234)
    dat <- sim_latent_data()
    N <- nrow(dat)

    # unsupported models give a warning and no functions
    dat$c_int <- ifelse(dat$c_weib == 1, "interval", "none")
    dat$y2 <- dat$y_weib + 1
    dat$ub_var <- 100 + seq_len(N)
    dat$denom <- runif(N, 0.5, 2)
    dat$g <- rep(c("a", "b"), length.out = N)
    fits_unsupp <- list(
      "family 'gamma'" = brm(y_weib ~ x1, data = dat, family = Gamma("log"),
                             empty = TRUE),
      "interval censoring" = brm(y_weib | cens(c_int, y2) ~ x1, data = dat,
                                 family = weibull(), empty = TRUE),
      "truncation bounds" = brm(y_nb | trunc(ub = ub_var) ~ x1, data = dat,
                                family = negbinomial(), empty = TRUE),
      "addition argument 'rate'" = brm(y_nb | rate(denom) ~ x1, data = dat,
                                       family = negbinomial(), empty = TRUE),
      "baseline hazards that vary between groups" =
        brm(y_weib | cens(c_weib) + bhaz(gr = g) ~ x1, data = dat,
            family = cox(), empty = TRUE),
      "addition argument 'trunc' in family 'cox'" =
        brm(y_weib | trunc(ub = 10) ~ x1, data = dat, family = cox(),
            empty = TRUE)
    )
    for (unsupp in names(fits_unsupp)) {
      fit_unsupp <- fits_unsupp[[unsupp]]
      expect_warning(
        funs <- brms:::latent_oscale_funs(
          fit_unsupp, family = family(fit_unsupp),
          bterms = brmsterms(formula(fit_unsupp)), resp = NULL
        ),
        unsupp, fixed = TRUE
      )
      expect_null(funs)
    }

    # weights other than 1 are not supported
    dat$w <- runif(N, 0.5, 2)
    fit_w <- brm(y_weib | weights(w) ~ x1, data = dat, family = weibull(),
                 empty = TRUE)
    expect_error(projpred::get_refmodel(fit_w, latent = TRUE),
                 "does not support 'weights' other than 1")
}))

test_that("projpred latent projection keeps user-supplied functions",
  suppressWarnings({
    set.seed(1234)
    dat <- sim_latent_data()
    N <- nrow(dat)
    fit <- brm(y_weib | cens(c_weib) ~ x1 + x2 + x3, data = dat,
               family = weibull(), refresh = 0)

    # functions passed by the user take precedence
    ll_user <- function(ilpreds, dis, y_oscale, wobs = rep(1, ncol(ilpreds)),
                        cens, cl_ref, wdraws_ref = rep(1, length(cl_ref))) {
      matrix(0, nrow(ilpreds), ncol(ilpreds))
    }
    ref <- projpred::get_refmodel(fit, latent = TRUE, latent_ll_oscale = ll_user)
    expect_identical(ref$family$latent_ll_oscale, ll_user)
    # brms adds none of its functions if the user passes one of them
    ilink_user <- function(lpreds, cl_ref, wdraws_ref = rep(1, length(cl_ref))) {
      exp(lpreds)
    }
    ref <- projpred::get_refmodel(fit, latent = TRUE, latent_ilink = ilink_user)
    S <- ndraws(fit)
    ilpreds <- rbind(exp(dat$eta), exp(0.5 * dat$eta))
    ll <- ref$family$latent_ll_oscale(
      ilpreds, dis = c(NA, NA), y_oscale = dat$y_weib, cens = dat$c_weib,
      cl_ref = rep(1:2, length.out = S), wdraws_ref = seq_len(S)
    )
    expect_true(all(is.na(ll)))

    # with 'latent_y_unqs', projpred uses its functions for categories
    dat$y_fac <- factor(dat$y_bern, labels = c("a", "b"))
    fit_fac <- brm(y_fac ~ x1 + x2 + x3, data = dat, family = bernoulli(),
                   refresh = 0)
    ref <- projpred::get_refmodel(fit_fac, latent = TRUE,
                                  latent_y_unqs = c("a", "b"))
    ilpreds <- ref$family$latent_ilink(t(ref$mu),
                                       cl_ref = seq_len(ndraws(fit_fac)))
    expect_equal(dim(ilpreds), c(ndraws(fit_fac), N, 2))
}))

test_that("projpred latent functions work with 'resp' and other links",
  suppressWarnings({
    set.seed(1234)
    dat <- sim_latent_data()
    N <- nrow(dat)

    # in multivariate models, the functions are defined for the response 'resp'
    dat$y_g <- rnorm(N, dat$eta)
    fit_mv <- brm(
      bf(y_weib | cens(c_weib) ~ x1 + x2 + x3, family = weibull()) +
        bf(y_nb ~ x1 + x2 + x3, family = negbinomial()) +
        bf(y_g ~ x1 + x2 + x3, family = gaussian()) + set_rescor(FALSE),
      data = dat, refresh = 0
    )
    cens <- list(yweib = dat$c_weib, ynb = NULL, yg = NULL)
    for (resp in names(cens)) {
      ref <- projpred::get_refmodel(fit_mv, resp = resp, latent = TRUE)
      if (resp == "yg") {
        sigma_yg <- as.data.frame(fit_mv, variable = "sigma_yg")$sigma_yg
        expect_equal(ref$dis, sigma_yg)
      }
      ilpreds <- posterior_linpred(fit_mv, resp = resp, transform = TRUE)
      ll <- ref$family$latent_ll_oscale(
        ilpreds, dis = ref$dis, y_oscale = ref$y_oscale, cens = cens[[resp]],
        cl_ref = seq_len(ndraws(fit_mv))
      )
      expect_equivalent(ll, log_lik(fit_mv, resp = resp), info = resp)
      epred <- ref$family$latent_epred(
        ilpreds, dis = ref$dis, cl_ref = seq_len(ndraws(fit_mv))
      )
      expect_equivalent(epred, posterior_epred(fit_mv, resp = resp),
                        info = resp)
    }

    # with other links than the identity, 'sigma' is not the SD of the latent
    # Gaussian distribution and comes from the draws of the model
    dat$y_lninv <- rlnorm(N, meanlog = 1 / (2 + 0.3 * dat$x1), sdlog = 0.3)
    fit_inv <- brm(y_lninv ~ x1, data = dat,
                   family = lognormal(link = "inverse"), refresh = 0)
    ref <- projpred::get_refmodel(fit_inv, latent = TRUE)
    expect_true(all(is.na(ref$dis)))
    ll <- ref$family$latent_ll_oscale(
      posterior_linpred(fit_inv, transform = TRUE), dis = ref$dis,
      y_oscale = ref$y_oscale, cens = NULL, cl_ref = seq_len(ndraws(fit_inv))
    )
    expect_equivalent(ll, log_lik(fit_inv))
    epred <- ref$family$latent_epred(
      posterior_linpred(fit_inv, transform = TRUE), dis = ref$dis,
      cl_ref = seq_len(ndraws(fit_inv))
    )
    expect_equivalent(epred, posterior_epred(fit_inv))
}))

test_that("projpred stops for 'se' with 'sigma = FALSE' and missing responses",
  suppressWarnings({
    set.seed(1234)
    N <- 100
    dat <- data.frame(x1 = rnorm(N))
    dat$y <- abs(rnorm(N, dat$x1)) + 0.1
    dat$se_y <- runif(N, 0.5, 1)
    dat$y_mis <- dat$y
    dat$y_mis[1:3] <- NA

    fit_se0 <- brm(y | se(se_y) ~ x1, dat, empty = TRUE)
    expect_error(projpred::get_refmodel(fit_se0),
                 "Use 'latent = TRUE'", fixed = TRUE)
    fit_mi <- brm(y_mis | mi() ~ x1, dat, empty = TRUE)
    expect_error(projpred::get_refmodel(fit_mi), "missing response values",
                 fixed = TRUE)
    expect_error(projpred::get_refmodel(fit_mi, latent = TRUE),
                 "missing response values", fixed = TRUE)
}))

test_that("projpred stops for 'subset' that excludes observations",
  suppressWarnings({
    set.seed(1234)
    dat <- data.frame(x1 = rnorm(20))
    dat$y1 <- dat$x1 + rnorm(20)
    dat$y2 <- dat$x1 + rnorm(20)
    bform <- bf(y1 | subset(sub) ~ x1) + bf(y2 ~ x1) + set_rescor(FALSE)
    msg <- "Projpred does not support the addition argument 'subset'"
    dat$sub <- rep(c(0, 1), 10)
    fit <- brm(bform, data = dat, chains = 1, iter = 500, refresh = 0)
    expect_error(projpred::get_refmodel(fit, resp = "y1"), msg, fixed = TRUE)
    expect_error(projpred::get_refmodel(fit, resp = "y1", latent = TRUE), msg,
                 fixed = TRUE)
    # the response without 'subset' is not affected
    expect_s3_class(projpred::get_refmodel(fit, resp = "y2"), "refmodel")
    # a subset with all rows works
    dat_all <- dat
    dat_all$sub <- 1
    fit_all <- update(fit, newdata = dat_all, refresh = 0)
    expect_s3_class(projpred::get_refmodel(fit_all, resp = "y1"), "refmodel")
    # a subset given as an expression
    fit_expr <- brm(bf(y1 | subset(x1 > 0) ~ x1) + bf(y2 ~ x1) +
                      set_rescor(FALSE), data = dat, empty = TRUE)
    expect_error(projpred::get_refmodel(fit_expr, resp = "y1"), msg,
                 fixed = TRUE)
}))

test_that("projpred latent projection supports Gaussian 'cens' and 'trunc'",
  suppressWarnings({
    set.seed(1234)
    N <- 100
    dat <- data.frame(x1 = rnorm(N), x2 = rnorm(N), x3 = rnorm(N))
    eta <- 0.5 + 0.5 * dat$x1 - 0.3 * dat$x2
    # normal distribution truncated at 0 and censored at 2
    y <- qnorm(runif(N, pnorm(0, eta), 1), eta)
    dat$c_y <- ifelse(y > 2, "right", "none")
    dat$y <- pmin(y, 2)
    fit <- brm(y | cens(c_y) + trunc(lb = 0) ~ x1 + x2 + x3, data = dat,
               refresh = 0)

    # the traditional projection ignores these terms
    expect_warning(
      projpred::get_refmodel(fit),
      "addition argument(s) 'trunc', 'cens' of the response", fixed = TRUE
    )

    # the latent projection supports them
    out <- check_latent_oscale(fit, cens = dat$c_y)
    expect_equal(out$ref$dis, as.data.frame(fit, variable = "sigma")$sigma)
}))

test_that("projpred latent projection supports Gaussian 'se'",
  suppressWarnings({
    set.seed(1234)
    N <- 100
    dat <- data.frame(x1 = rnorm(N), x2 = rnorm(N), x3 = rnorm(N))
    dat$se_y <- runif(N, 0.2, 1)
    eta <- 10 + 0.5 * dat$x1 - 0.3 * dat$x2
    dat$y0 <- rnorm(N, eta, dat$se_y)
    # normal distribution truncated at 9 and censored at 12
    sd_y <- sqrt(0.5^2 + dat$se_y^2)
    y <- qnorm(runif(N, pnorm(9, eta, sd_y), 1), eta, sd_y)
    dat$c_y <- ifelse(y > 12, "right", "none")
    dat$y <- pmin(y, 12)

    fit <- brm(y | se(se_y, sigma = TRUE) + cens(c_y) + trunc(lb = 9) ~
                 x1 + x2 + x3, data = dat, refresh = 0)
    expect_warning(projpred::get_refmodel(fit),
                   "Use 'latent = TRUE'", fixed = TRUE)
    out <- check_latent_oscale(fit, cens = dat$c_y,
                               data_oscale = data.frame(dat$se_y))
    expect_equal(out$ref$dis, as.data.frame(fit, variable = "sigma")$sigma)
    # 'sigma' is fixed at 0
    fit0 <- brm(y0 | se(se_y) ~ x1 + x2 + x3, data = dat, refresh = 0)
    out <- check_latent_oscale(fit0, data_oscale = data.frame(dat$se_y))
    expect_equal(out$ref$dis, rep(0, ndraws(fit0)))

    # LOO uses the standard errors of the left-out observations
    cvvs <- projpred::cv_varsel(out$ref, nterms_max = 1, verbose = FALSE,
                                validate_search = FALSE)
    expect_equal(unname(summary(cvvs, stats = "elpd")$perf_ref["elpd"]),
                 loo(fit0)$estimates["elpd_loo", "Estimate"],
                 tolerance = 0.01)
    # the predictive draws use the standard errors of new observations
    dat_new <- dat[1:2, ]
    dat_new$se_y <- c(0.1, 3)
    prj <- projpred::project(out$ref, predictor_terms = "x1", nclusters = 5)
    ppd <- projpred::proj_predict(prj, newdata = dat_new,
                                  nresample_clusters = 1000)
    expect_gt(var(ppd[, 2]), var(ppd[, 1]) + 5)
}))

test_that("projpred methods can be run with monotonic terms",
  suppressWarnings({
    set.seed(1234)
    dat <- data.frame(
      x = sample(0:4, 100, TRUE), z = rnorm(100),
      f = factor(sample(c("lo", "mid", "hi"), 100, TRUE),
                 levels = c("lo", "mid", "hi"), ordered = TRUE)
    )
    dat$y <- c(0, 1, 1.5, 1.7, 1.8)[dat$x + 1] +
      c(0, 0.4, 0.6)[as.integer(dat$f)] + 0.5 * dat$z + rnorm(100, sd = 0.5)
    fit <- brm(y ~ mo(x) + mo(f) + z, data = dat, refresh = 0)

    vs <- projpred::varsel(fit)
    expect_is(vs, "vsel")
    expect_setequal(projpred::ranking(vs)$fulldata, c("mo(x)", "mo(f)", "z"))
    prj <- projpred::project(fit, predictor_terms = c("mo(x)", "mo(f)", "z"),
                             ndraws = 25)
      pred_new <- projpred::proj_linpred(prj, newdata = dat[1:5, ])$pred
      pred_train <- projpred::proj_linpred(prj)$pred
      expect_equal(unname(pred_new), unname(pred_train[, 1:5]))

      # me() and mi() terms are not supported
      fit_me <- brm(y ~ me(z, 0.1) + mo(x), data = dat, empty = TRUE)
      expect_error(projpred::get_refmodel(fit_me), "me\\(\\) or mi\\(\\)")

      # the checks also apply to categorical models; 3 categories give the dpars
      # 'mu2' and 'mu3' and no dpar 'mu'
      dat$ycat <- factor(sample(1:3, 100, TRUE))
      fit_me_cat <- brm(ycat ~ me(z, 0.1) + mo(x), data = dat,
                        family = categorical(), empty = TRUE)
      expect_error(projpred::get_refmodel(fit_me_cat), "me\\(\\) or mi\\(\\)")
      fit_gp_cat <- brm(ycat ~ gp(z), data = dat,
                        family = categorical(), empty = TRUE)
      expect_error(projpred::get_refmodel(fit_gp_cat),
                   "only supports standard multilevel")
}))
