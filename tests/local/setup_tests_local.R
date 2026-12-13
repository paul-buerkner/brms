library(testthat)
library(brms)
options(mc.cores = 2)
ggplot2::theme_set(theme_default())
# prevents rstan related crashes
options(brms.backend = "cmdstanr")
set.seed(1234)

expect_ggplot <- function(object, ...) {
  testthat::expect_true(is(object, "ggplot"), ...)
}

expect_range <- function(object, lower = -Inf, upper = Inf, ...) {
  testthat::expect_true(all(object >= lower & object <= upper), ...)
}

SW <- suppressWarnings
SM <- suppressMessages

# compare the predictions of 'as_brmsfit(prj)' with those of projpred
check_projection <- function(fit_prj, prj) {
  testthat::expect_s3_class(fit_prj, "brmsfit_projection")
  keep <- fit_prj$projpred$draw_ids_prj
  ep_b <- posterior_epred(fit_prj)
  ep_p <- projpred::proj_epred(prj)
  # categorical and cumulative models give draws x observations x categories
  if (length(dim(ep_p)) == 3L) {
    ep_p <- ep_p[keep, , , drop = FALSE]
  } else {
    ep_p <- ep_p[keep, , drop = FALSE]
  }
  plain <- function(a) array(as.vector(a), dim = dim(a))
  testthat::expect_equal(plain(ep_b), plain(ep_p))
  # for the latent projection, the log likelihood on the response scale
  latent <- isTRUE(prj$refmodel$family$for_latent)
  ll_p <- projpred::proj_linpred(prj, integrated = FALSE,
                                 transform = latent)$lpd
  testthat::expect_equal(unname(log_lik(fit_prj)),
                         unname(ll_p[keep, , drop = FALSE]))
  testthat::expect_s3_class(loo(fit_prj), "loo")
}

context("local tests")
