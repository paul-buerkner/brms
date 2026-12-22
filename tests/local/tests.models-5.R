source("setup_tests_local.R")

old_bayes_R2 <- function(fit) {
  y <- brms:::get_y(fit, warn = TRUE)
  ypred <- posterior_epred(fit, sort = TRUE)
  e <- -1 * sweep(ypred, 2, y)
  var_ypred <- matrixStats::rowVars(ypred)
  var_e <- matrixStats::rowVars(e)
  var_ypred / (var_ypred + var_e)
}

test_that("bayes_R2 prior-only draws match model-based formula", {
  set.seed(2801)
  dat <- data.frame(
    x = rnorm(40),
    y = rnorm(40)
  )
  fit <- brm(
    y ~ x, data = dat, family = gaussian(),
    prior = c(
      prior(normal(0, 0.5), class = b),
      prior(normal(0, 0.5), class = Intercept),
      prior(exponential(1), class = sigma)
    ),
    sample_prior = "only",
    chains = 1, iter = 600, warmup = 200,
    seed = 2802, refresh = 0
  )
  ypred <- posterior_epred(fit, sort = TRUE)
  sigma <- posterior_epred(fit, dpar = "sigma", sort = TRUE)
  var_mupred <- matrixStats::rowVars(ypred)
  var_res <- matrixStats::rowMeans2(sigma^2)
  expected <- var_mupred / (var_mupred + var_res)
  expect_equal(bayes_R2(fit, summary = FALSE)[, 1], expected)
})

test_that("bayes_R2 posterior difference shrinks with larger n", {
  make_fit <- function(n, seed) {
    set.seed(seed)
    dat <- data.frame(x = rnorm(n))
    dat$y <- 1 + 1.5 * dat$x + rnorm(n, sd = 1)
    brm(
      y ~ x, data = dat, family = gaussian(),
      chains = 1, iter = 700, warmup = 300,
      seed = seed, refresh = 0
    )
  }
  fit_small <- make_fit(8, 2803)
  fit_large <- make_fit(250, 2804)

  model_small <- bayes_R2(fit_small, summary = FALSE)[, 1]
  model_large <- bayes_R2(fit_large, summary = FALSE)[, 1]
  residual_small <- old_bayes_R2(fit_small)
  residual_large <- old_bayes_R2(fit_large)

  diff_small <- abs(stats::median(model_small) - stats::median(residual_small))
  diff_large <- abs(stats::median(model_large) - stats::median(residual_large))
  expect_gt(diff_small, diff_large)
})

test_that("global shrinkage priors work correctly", suppressWarnings({
  set.seed(2563)
  dat <- epilepsy
  dat$x1 <- sample(1:4, nrow(dat), TRUE)
  dat$x2 <- sample(1:10, nrow(dat), TRUE)
  dat$x3 <- sample(1:10, nrow(dat), TRUE)

  bprior <- prior(R2D2(main = TRUE), class = b) +
    prior(R2D2(), class = sd) +
    prior(R2D2(), class = sds) +
    prior(R2D2(), class = sdgp) +
    prior(R2D2(), class = ar) +
    prior(R2D2(), class = ma)
  bform <- bf(count ~ Trt * Base + Age + mo(x1) + (1|patient) +
                gp(x2) + s(x3) + arma(p = 2, q = 2, gr = patient))
  fit <- brm(bform, data = dat, prior = bprior, cores = 4,
             control = list(adapt_delta = 0.95), seed = 8892)

  classes <- c("sdb", "sdbsp", "sdbs", "sdar", "sdma")
  for (cl in classes) {
    expect_true(any(grepl(paste0("^", cl), variables(fit))))
  }
  expect_range(SW(waic(fit))$estimates[3, 1], 1580, 1660)
}))

test_that("Non-linear matrix covariates work correctly", suppressWarnings({
  set.seed(2134)
  N <- 100
  dat <- data.frame(y=rnorm(N))
  dat$X <- matrix(rnorm(N*2), N, 2)

  nlfun_stan <- "
    real nlfun(real a, real b, real c, row_vector X) {
       return a + b * X[1] + c * X[2];
    }
  "
  nlstanvar <- stanvar(scode = nlfun_stan, block = "functions")

  # fit the model
  bform <- bf(y~nlfun(a, b, c, X), a~1, b~1, c~1, nl = TRUE)
  fit <- brm(bform, dat, stanvars = nlstanvar)
  b <- as.matrix(fit, variable = "b_b_Intercept")
  # fit benchmark model that should yield the same results up to MCMC error
  fit2 <- brm(y~X, dat)
  b2 <- as.matrix(fit2, variable = "b_X1")
  expect_range(mean(b) - mean(b2), -0.1, 0.1)

  # test that post processing works too
  nlfun <- function(a, b, c, X) {
    a + b * X[, , 1] + c * X[, , 2]
  }
  expect_equal(dim(posterior_epred(fit)), c(ndraws(fit), nobs(fit)))
  expect_equal(dim(posterior_predict(fit)), c(ndraws(fit), nobs(fit)))

  lcomp <- loo(fit, fit2)$diffs
  expect_range(lcomp$elpd_diff[2], -1, 1)
}))

test_that("Addition argument 'subset' works correctly", suppressWarnings({
  set.seed(12454)
  data("BTdata", package = "MCMCglmm")
  BTdata$sub1 <- sample(0:1, nrow(BTdata), replace = TRUE)
  BTdata$sub2 <- sample(0:1, nrow(BTdata), replace = TRUE)

  bform <- bf(tarsus | subset(sub1) ~ sex + (1|p|fosternest) + (1|q|dam)) +
    bf(back | subset(sub2) ~ sex + (1|p|fosternest) + (1|q|dam)) +
    set_rescor(FALSE)
  fit <- brm(bform, BTdata, refresh = 0)
  print(summary(fit))
  expect_error(predict(fit), "'resp' must be a single variable name")
  pred <- predict(fit, resp = "tarsus")
  expect_equal(nrow(pred), sum(BTdata$sub1))
  pred <- fitted(fit, resp = "back")
  expect_equal(nrow(pred), sum(BTdata$sub2))
  waic <- waic(fit, resp = "back")
  expect_range(waic$estimates[3, 1], 1100, 1200)
  ce <- conditional_effects(fit)
  expect_ggplot(plot(ce, ask = FALSE)[[1]])
  expect_equal(nobs(fit, resp = "tarsus"), sum(BTdata$sub1))
}))

test_that("Cox models work correctly", suppressWarnings({
  set.seed(12345)
  covs <- data.frame(id  = 1:200, trt = stats::rbinom(200, 1L, 0.5))
  d1 <- simsurv::simsurv(lambdas = 0.1, gammas  = 1.5, betas = c(trt = -0.5),
                         x = covs, maxt  = 5)
  d1 <- merge(d1, covs)
  d1$g <- sample(c("a", "b"), nrow(d1), TRUE)

  fit1 <- brm(eventtime | cens(1 - status) ~ 1 + trt,
              data = d1, family = brmsfamily("cox"), refresh = 0)
  print(summary(fit1))
  expect_range(posterior_summary(fit1)["b_trt", "Estimate"], -0.70, -0.30)
  expect_range(waic(fit1)$estimates[3, 1], 620, 670)

  fit2 <- brm(eventtime | cens(1 - status) + bhaz(gr = g) ~ 1 + trt,
              data = d1, family = brmsfamily("cox"), refresh = 0)
  print(summary(fit2))
  expect_true("sbhaz[a,2]" %in% variables(fit2))
  expect_range(waic(fit2)$estimates[3, 1], 620, 670)
}))

test_that("weibull_ph models agree with survreg on the hazard scale",
          suppressWarnings({
  set.seed(1234)
  N <- 400
  dat <- data.frame(trt = rbinom(N, 1, 0.5), age = rnorm(N))
  # hazard mu * shape * t^(shape - 1) with log(mu) = -3 - 0.7 trt + 0.3 age
  shape <- 1.5
  mu <- exp(-3 - 0.7 * dat$trt + 0.3 * dat$age)
  event_time <- rweibull(N, shape, scale = mu^(-1 / shape))
  cens_time <- rexp(N, rate = 0.05)
  dat$time <- pmin(event_time, cens_time)
  dat$status <- as.numeric(event_time <= cens_time)

  fit <- brm(time | cens(1 - status) ~ trt + age, data = dat,
             family = weibull_ph(), refresh = 0)
  print(summary(fit))

  # survreg estimates the AFT form log(t) = a + X b + sigma * W, which gives
  # log hazard ratios -b / sigma and shape 1 / sigma
  sr <- survival::survreg(
    survival::Surv(time, status) ~ trt + age, data = dat, dist = "weibull"
  )
  ph <- -coef(sr) / sr$scale
  est <- posterior_summary(fit)[c("b_Intercept", "b_trt", "b_age"), "Estimate"]
  expect_equal(unname(est), unname(ph), tolerance = 0.05)
  expect_equal(
    posterior_summary(fit)["shape", "Estimate"], 1 / sr$scale,
    tolerance = 0.05
  )

  # the PH coefficients equal -shape times those of the weibull family
  fit_aft <- brm(time | cens(1 - status) ~ trt + age, data = dat,
                 family = weibull(), refresh = 0)
  b_aft <- fixef(fit_aft)["trt", "Estimate"]
  shape_aft <- posterior_summary(fit_aft)["shape", "Estimate"]
  expect_equal(fixef(fit)["trt", "Estimate"], -shape_aft * b_aft,
               tolerance = 0.05)

  epred <- posterior_epred(fit, ndraws = 100)
  expect_equal(dim(epred), c(100, N))
  expect_true(all(epred > 0))
  pred <- posterior_predict(fit, ndraws = 100)
  expect_true(all(pred > 0))
  expect_equal(
    loo(fit)$estimates["elpd_loo", "Estimate"],
    loo(fit_aft)$estimates["elpd_loo", "Estimate"],
    tolerance = 0.01
  )
}))

test_that("ordinal model with grouped thresholds works correctly",
          suppressWarnings({
  set.seed(1234)
  dat <- data.frame(
    y = sample(1:6, 100, TRUE),
    gr = rep(c("a", "b"), each = 50),
    th = rep(5:6, each = 50),
    x = rnorm(100)
  )

  prior <- prior(normal(0,1), class = "Intercept", group = "b")
  fit <- brm(y | thres(th, gr) ~ x, dat, cumulative(), prior = prior)
  print(summary(fit))
  pred <- predict(fit)
  expect_equal(dim(pred), c(nrow(dat), max(dat$th) + 1))
  expect_range(waic(fit)$estimates[3, 1], 350, 400)
  ce <- conditional_effects(fit, categorical = TRUE)
  expect_ggplot(plot(ce, ask = FALSE)[[1]])

  # test incl_thres = TRUE
  thres_minus_eta <- posterior_linpred(fit, incl_thres = TRUE)
  bprep <- prepare_predictions(fit)
  thres <- bprep$thres$thres
  eta <- posterior_linpred(fit)
  gr_unq <- unique(family(fit)$thres$group)
  gr_vec <- fit$data$gr
  nthres_max <- max(
    by(family(fit)$thres, family(fit)$thres$group, function(x) max(x$thres))
  )
  thres_minus_eta_ch <- lapply(setNames(nm = gr_unq), function(gr) {
    thres_gr_nms <- grepl(paste0("^b_Intercept\\[", gr, ","), colnames(thres))
    thres_gr <- thres[, thres_gr_nms]
    eta_gr <- eta[, gr_vec == gr, drop = FALSE]
    thres_minus_eta_ch_gr <- apply(thres_gr, 2, "-", eta_gr)
    thres_minus_eta_ch_gr <- array(
      thres_minus_eta_ch_gr,
      dim = c(nrow(thres_gr), ncol(eta_gr), ncol(thres_gr))
    )
    if (ncol(thres_gr) < nthres_max) {
      dim_NA <- c(
        dim(thres_minus_eta_ch_gr)[-3],
        nthres_max - dim(thres_minus_eta_ch_gr)[3]
      )
      thres_minus_eta_ch_gr <-
        abind::abind(thres_minus_eta_ch_gr, array(dim = dim_NA))
    }
    dimnames(thres_minus_eta_ch_gr) <-
      list(NULL, NULL, as.character(seq_len(nthres_max)))
    return(thres_minus_eta_ch_gr)
  })
  new_arrnms <- dimnames(thres_minus_eta_ch[[1]])
  thres_minus_eta_ch <- abind::abind(thres_minus_eta_ch, along = 2)
  dimnames(thres_minus_eta_ch) <- new_arrnms
  expect_equivalent(thres_minus_eta, thres_minus_eta_ch)
}))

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

test_that("alternative algorithms can be used", suppressWarnings({
  fit <- brm(
    count ~ zBase, data = epilepsy,
    backend = "cmdstanr", algorithm = "meanfield"
  )
  summary(fit)
  expect_is(fit, "brmsfit")

  fit <- brm(
    count ~ zBase, data = epilepsy,
    backend = "cmdstanr", algorithm = "pathfinder"
  )
  summary(fit)
  expect_is(fit, "brmsfit")

  fit <- brm(
    count ~ zBase, data = epilepsy,
    backend = "cmdstanr", algorithm = "laplace"
  )
  summary(fit)
  expect_is(fit, "brmsfit")
}))

test_that(paste(
  "Families sratio() and cratio() are equivalent for symmetric distribution",
  "functions (here only testing the logit link)"
), suppressWarnings({
  set.seed(1234)
  dat2 <- data.frame(
    rating = sample(1:4, 50, TRUE),
    subject = rep(1:10, 5),
    x1 = rnorm(50),
    x2 = rnorm(50),
    x3 = rnorm(50)
  )
  warmup <- 150
  iter <- 200
  chains <- 1

  fit_sratio <- brm(
    bf(rating ~ x1 + cs(x2) + (cs(x2)||subject), disc ~ 1),
    data = dat2, family = sratio(),
    warmup = warmup, iter = iter, chains = chains,
    seed = 533273
  )
  draws_sratio <- as.matrix(fit_sratio)

  fit_cratio <- brm(
    bf(rating ~ x1 + cs(x2) + (cs(x2)||subject), disc ~ 1),
    data = dat2, family = cratio(),
    warmup = warmup, iter = iter, chains = chains,
    seed = 533273
  )
  draws_cratio <- as.matrix(fit_cratio)

  expect_equal(draws_sratio, draws_cratio)
}))


test_that("prior tags correctly go to priorsense data", {
  library(priorsense)

  warmup <- 150
  iter <- 200
  chains <- 1

  set.seed(1234)
  N <- 40
  dat <- data.frame(
    count = rpois(N, lambda = 20),
    visit = factor(rep(1:4, each = N/4)),
    patient = factor(rep(1:(N/4), 4)),
    Trt = factor(sample(0:1, N, TRUE))
  )

  fit_tags <- SW(brm(
    formula = count ~ Trt + (1 | patient) + (1 + Trt | visit),
    data = dat,
    warmup = warmup, iter = iter, chains = chains,
    prior = c(prior(normal(0, 1), class = sd, tag = "prior_tag1"),
              prior(normal(0, 5), class = b, tag = "prior_tag2"),
              prior(normal(0, 0.5), coef = "Trt1", tag = "prior_tag3"),
              prior(normal(0, 10), class = "Intercept", tag = "prior_tag4"),
              prior(lkj_corr_cholesky(3), class = "L", group = "visit", tag = "prior_tag5")
              ),
    family = poisson()
  ))

  psd <- create_priorsense_data(fit_tags)

  expect_setequal(
    variables(psd$log_prior),
    c(
      "lprior",
      "lprior_prior_tag1",
      "lprior_prior_tag2",
      "lprior_prior_tag3",
      "lprior_prior_tag4",
      "lprior_prior_tag5"
    )
  )
})

test_that("Ordered beta models work correctly", suppressWarnings({
  set.seed(123)
  n <- 200
  x <- rnorm(n)
  mu <- 0.5 * x
  thres <- c(-1, 1.5)
  phi <- 5
  pr_zero <- plogis(thres[1] - mu)
  pr_one <- 1 - plogis(thres[2] - mu)
  pr_cont <- 1 - pr_zero - pr_one
  y <- vapply(seq_len(n), function(i) {
    component <- sample(1:3, 1, prob = c(pr_zero[i], pr_cont[i], pr_one[i]))
    if (component == 1) return(0)
    if (component == 3) return(1)
    rbeta(1, plogis(mu[i]) * phi, (1 - plogis(mu[i])) * phi)
  }, numeric(1))
  dat <- data.frame(y = y, x = x)

  fit1 <- brm(y ~ x, data = dat, family = ordbeta(), refresh = 0)
  print(summary(fit1))
  expect_range(posterior_summary(fit1)["b_x", "Estimate"], 0.3, 0.7)

  pred <- posterior_predict(fit1, ndraws = 100)
  expect_true(all(pred >= 0 & pred <= 1))
  expect_true(any(pred == 0) && any(pred == 1))

  epred <- posterior_epred(fit1, ndraws = 100)
  expect_true(all(epred >= 0 & epred <= 1))

  expect_range(loo(fit1)$estimates[3, 1], 300, 330)

  # distributional model
  fit2 <- brm(
    bf(y ~ x, xi ~ x, kappa ~ x),
    data = dat, family = ordbeta(), refresh = 0
  )
  print(summary(fit2))
  expect_range(posterior_summary(fit2)["b_x", "Estimate"], 0.3, 0.7)

  pred <- posterior_predict(fit2, ndraws = 100)
  expect_true(all(pred >= 0 & pred <= 1))
  expect_true(any(pred == 0) && any(pred == 1))

  epred <- posterior_epred(fit2, ndraws = 100)
  expect_true(all(epred >= 0 & epred <= 1))

  expect_range(loo(fit2)$estimates[3, 1], 300, 330)
}))
