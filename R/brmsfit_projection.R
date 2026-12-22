#' Convert an object into a \code{brmsfit}
#'
#' The methods for \pkg{projpred} objects convert the projected draws of a
#' submodel into a \code{brmsfit}, if the reference model is a
#' \code{brmsfit}. The result has class \code{brmsfit_projection}, so
#' \code{summary}, \code{predict}, \code{conditional_effects},
#' \code{pp_check} and other \pkg{brms} functions work on the projected
#' draws.
#'
#' @aliases as_brmsfit.projection as_brmsfit.vsel
#'
#' @param x For \code{as_brmsfit}, a \code{projection} object (output of
#'   \code{\link[projpred:project]{projpred::project}}) or a \code{vsel} object
#'   (output of \code{\link[projpred:varsel]{projpred::varsel}} or
#'   \code{\link[projpred:cv_varsel]{projpred::cv_varsel}}), with a
#'   \code{brmsfit} as the reference model fit. For a \code{projection}, use
#'   \code{ndraws} (not \code{nclusters}) in \code{project}. For
#'   \code{is.brmsfit_projection}, an \R object.
#' @param loo Logical. If \code{TRUE} (the default), store a LOO object of
#'   the submodel in the result (as \code{\link{add_criterion}} does).
#' @param nterms Number of predictor terms of the submodel (the first
#'   \code{nterms} terms of the predictor ranking of \code{x}). If \code{NULL}
#'   (the default), \code{\link[projpred:suggest_size]{projpred::suggest_size}}
#'   gives it.
#' @param ndraws Number of projected draws. If \code{NULL} (the default), all
#'   draws of the reference model are projected. Otherwise, the draws are a
#'   thinned subset of the reference model draws. The computation time and
#'   the memory use grow with the number of draws: each draw is one submodel
#'   fit. For multilevel or additive submodels and many observations, a
#'   smaller value (for example 400) is faster.
#' @param ... For the \code{vsel} method, further arguments passed to
#'   \code{\link[projpred:project]{projpred::project}}. If they include
#'   \code{predictor_terms}, these terms replace \code{nterms};
#'   \pkg{projpred} drops the terms that are not in the predictor ranking of
#'   \code{x}, with a warning. \code{nclusters} and \code{refit_prj = FALSE}
#'   are not supported. The \code{projection} method does not use
#'   \code{...}.
#'
#' @details Each projected draw comes from one draw of the reference model
#'   (its reference draw) and keeps the chain of that draw. Rhat and ESS of
#'   the result describe the MCMC error of the projected draws.
#'   \code{as_brmsfit} sets up the submodel with the default priors and
#'   \code{\link{brmsformula}} options of \pkg{brms}. It does not copy them
#'   from the reference model.
#'
#'   For the submodel with all terms of the reference model, \pkg{projpred}
#'   can return the results of the reference model. \code{as_brmsfit} then
#'   returns the reference model fit with all its draws and gives a message.
#'
#'   \bold{Stored cross-validation results}
#'
#'   With \code{loo = TRUE}, the result stores the LOO without validated
#'   search as the \code{"loo"} criterion: a LOO of the submodel, computed
#'   with the importance ratios of the reference model. It does not include
#'   the selection of the predictor terms, and \code{print()} of it says so.
#'   \code{\link[projpred:cv_varsel]{cv_varsel}} with
#'   \code{validate_search = TRUE} computes an elpd that includes the
#'   selection. \code{summary} of the \code{vsel} object gives it;
#'   \code{as_brmsfit} does not store it.
#'
#'   \bold{Methods}
#'
#'   \code{loo} returns the stored LOO. \code{loo_predict},
#'   \code{loo_epred}, \code{loo_linpred} and the LOO-PIT use its importance
#'   ratios, and \code{model_weights} with \code{weights = "loo"} uses its
#'   elpd. The following functions stop with an error, also when the
#'   \code{brmsfit_projection} is a further model in the call:
#'   \code{update}, \code{waic}, \code{psis}, \code{kfold},
#'   \code{loo_subsample}, \code{reloo}, \code{loo_moment_match},
#'   \code{loo_R2}, \code{loo_model_weights}, \code{bridge_sampler},
#'   \code{post_prob}, \code{bayes_factor}, and \code{model_weights} with
#'   other \code{weights}.
#'
#'   \bold{Supported models}
#'
#'   \itemize{
#'   \item Families \code{gaussian}, \code{bernoulli}, \code{binomial},
#'   \code{poisson}, \code{negbinomial}, \code{categorical} and
#'   \code{cumulative}, with the traditional or augmented-data projection.
#'   For \code{negbinomial} with the traditional projection, the
#'   \code{shape} of the submodel is the projected shape (element
#'   \code{dis} of the projection), also if the reference model has a fixed
#'   \code{shape}.
#'   \item Families \code{gaussian}, \code{bernoulli}, \code{binomial},
#'   \code{poisson}, \code{cumulative}, \code{negbinomial}, \code{weibull},
#'   \code{lognormal}, \code{cox}, \code{beta_binomial},
#'   \code{zero_inflated_binomial}, \code{zero_inflated_beta_binomial},
#'   \code{zero_inflated_poisson}, \code{zero_inflated_negbinomial},
#'   \code{hurdle_poisson} and \code{hurdle_negbinomial}, with the latent
#'   projection.
#'   \item Addition terms \code{trials} and \code{weights}.
#'   \item Addition terms \code{cens}, \code{trunc} and \code{bhaz} (without
#'   argument \code{gr}), with the latent projection only.
#'   \item Smooth terms \code{s} and \code{t2}.
#'   \item Monotonic terms \code{mo}, also in interactions, except terms
#'   with more than one \code{mo} call, terms of a variable with two levels
#'   and the augmented-data projection.
#'   For the projected coefficients \eqn{\beta_1, \ldots, \beta_D} of a
#'   term, \code{bsp} is \eqn{\sum_k \beta_k / D} and \code{simo} is
#'   \eqn{\beta / \sum_k \beta_k}, as
#'   \code{\link[projpred:mo_effects]{projpred::mo_effects}} gives them. If
#'   the coefficients sum to 0 in a draw, \code{as_brmsfit} stops with an
#'   error. If \pkg{projpred}
#'   projects without the monotonicity constraint (for example with
#'   \code{options(projpred.mo_monotone = FALSE)}), \code{simo} can be
#'   outside the simplex; the predictions are still those of the
#'   projection. \pkg{projpred} ignores the argument \code{id} of \code{mo},
#'   so \code{as_brmsfit} stops with an error for submodels with \code{mo}
#'   terms that have the same \code{id}.
#'   }
#'   \code{as_brmsfit} stops with an error for multivariate models,
#'   \code{cumulative} thresholds other than \code{"flexible"}, projected
#'   draws from clustering (\code{nclusters}), and \code{te}, \code{ti},
#'   Gaussian-process, \code{me}, \code{mi} and \code{cs} terms.
#'
#'   \bold{Latent projection}
#'
#'   The submodel has the family of the reference model. Its regression
#'   coefficients and group-level parameters are the projected ones. The
#'   other parameters are:
#'   \itemize{
#'   \item \code{gaussian} and \code{lognormal} (identity link only):
#'   \code{sigma} is the projected dispersion \code{dis}. By default,
#'   \code{\link[projpred:get_refmodel]{get_refmodel}} gives the \code{sigma}
#'   draws of the reference model as \code{dis}.
#'   \item Families other than \code{gaussian}, \code{lognormal} and
#'   \code{cumulative}: the other distributional parameters (for example
#'   \code{shape}, \code{phi} and \code{zi}) are those of the reference
#'   draw, or their fixed values.
#'   \item \code{cox}: the coefficients \code{sbhaz} of the baseline hazard
#'   are those of the reference draw, with the basis of the reference model.
#'   \item \code{cumulative}: each threshold is the threshold of the
#'   reference draw minus the projected intercept.
#'   }
#'
#'   \pkg{projpred} integrates the response-scale results of a submodel over
#'   the signal of the reference model that the submodel does not predict
#'   (the lost signal, see argument \code{latent_lost} of
#'   \code{\link[projpred:extend_family]{projpred::extend_family}}). The
#'   submodel does not include the lost signal, except in the \code{sigma} of
#'   \code{gaussian} and \code{lognormal}. \code{as_brmsfit} then gives a
#'   message, because the log likelihood and the predictions of the submodel
#'   differ from those of \pkg{projpred}.
#'
#' @return An object of class \code{c("brmsfit_projection", "brmsfit")}, or,
#'   for the submodel with all terms of the reference model (see Details),
#'   the reference model fit.
#'   \code{summary} and \code{print} of it name the projection approach of
#'   the submodel (latent, traditional or augmented-data).
#'
#' @examples
#' \dontrun{
#' fit <- brm(count ~ zAge + zBase * Trt + (1 | patient),
#'            data = epilepsy, family = poisson())
#' vs <- projpred::varsel(fit)
#' prj <- projpred::project(vs, nterms = 2, ndraws = 400)
#' fit_prj <- as_brmsfit(prj)
#' summary(fit_prj)
#' loo(fit_prj)
#' }
#'
#' @export
as_brmsfit <- function(x, ...) {
  UseMethod("as_brmsfit")
}

#' @rdname as_brmsfit
#' @export
as_brmsfit.projection <- function(x, loo = TRUE, ...) {
  require_package("projpred", version = "3.1.0")
  projection_to_brmsfit(x, loo = as_one_logical(loo))
}

#' @rdname as_brmsfit
#' @export
as_brmsfit.vsel <- function(x, nterms = NULL, ndraws = NULL, loo = TRUE,
                            ...) {
  require_package("projpred", version = "3.1.0")
  loo <- as_one_logical(loo)
  dots <- list(...)
  if (!is.null(dots[["nclusters"]])) {
    stop2("Argument 'nclusters' is not supported; use 'ndraws'.")
  }
  if (!is.null(dots[["latent"]])) {
    # projpred::project() ignores it
    stop2("Argument 'latent' is not supported; the projection uses the ",
          "approach of the search.")
  }
  if (isFALSE(dots[["refit_prj"]])) {
    stop2("'refit_prj = FALSE' is not supported (it reuses the clustered ",
          "draws of the search).")
  }
  if (is.brmsfit(x$refmodel$fit)) {
    check_projection_ad(
      formula(x$refmodel$fit), isTRUE(x$refmodel$family$for_latent)
    )
  }
  if (isTRUE(x$full_ref) && is.null(dots[["predictor_terms"]])) {
    # projpred gives the results of the reference model for the submodel
    # with all terms of the reference model (projpred::project() would
    # return thinned reference model draws for it)
    check_projection_ref_fit(x$refmodel$fit)
    if (is.null(nterms)) {
      nterms <- projection_suggest_size(x, warnings = FALSE)
    }
    if (length(nterms) == 1L &&
        isTRUE(nterms == length(x$predictor_ranking))) {
      return(full_ref_fit(x$refmodel$fit, add_loo = loo))
    }
  }
  # check before the projection, because the projection is slow
  if (length(nterms) > 1L && is.null(dots[["predictor_terms"]])) {
    stop2("Use a single value of 'nterms'.")
  }
  # all draws of the reference model by default
  ndraws <- ndraws %||% length(x$refmodel$wdraws_ref)
  prj <- projpred::project(x, nterms = nterms, ndraws = ndraws, ...)
  out <- projection_to_brmsfit(prj, loo = loo)
  if (loo && isTRUE(x$validate_search)) {
    message("The stored LOO does not include the selection of the predictor ",
            "terms. summary() of the cv_varsel() results gives the validated ",
            "elpd.")
  }
  out
}

# stop if the reference model fit 'fit' of a projpred object is not a brmsfit
check_projection_ref_fit <- function(fit) {
  if (!is.brmsfit(fit)) {
    stop2("The reference model fit must be a 'brmsfit'.")
  }
  invisible(fit)
}

# the submodel size from projpred::suggest_size() for the vsel object 'vsel'
# @param ... further arguments of projpred::suggest_size()
projection_suggest_size <- function(vsel, ...) {
  out <- projpred::suggest_size(vsel, ...)
  if (length(out) != 1L || is.na(out)) {
    stop2("projpred::suggest_size() gave no submodel size; give 'nterms'.")
  }
  out
}

# stop if the reference model has cens() or trunc() and the projection is
# not latent
# @param x the formula of the reference model or its brmsterms() output
# @param latent use the latent projection?
check_projection_ad <- function(x, latent) {
  bterms <- if (is.brmsterms(x)) x else brmsterms(x)
  ad <- c("cens", "trunc")
  ad <- ad[ulapply(bterms$adforms[ad], is.formula)]
  if (!latent && length(ad)) {
    what <- c(cens = "censoring", trunc = "truncation")[ad]
    stop2("Addition argument", str_if(length(ad) > 1L, "s"), " ",
          collapse_comma(ad), str_if(length(ad) > 1L, " are", " is"),
          " supported only with the latent projection (the traditional ",
          "projection of projpred ignores ",
          paste("the", what, collapse = " and "), ").")
  }
  invisible(NULL)
}

# stop if as_brmsfit() does not support the family of the reference model
# with the projection approach
# @param family the family of the reference model fit
# @param latent is the projection the latent projection?
check_projection_family <- function(family, latent) {
  if (latent) {
    families <- projection_families_latent()
  } else {
    families <- projection_families()
  }
  if (!family$family %in% families) {
    stop2("Family '", family$family, "' is not supported",
          str_if(latent, " with the latent projection"), ".")
  }
  # a family with a dpar for the SD of the latent Gaussian distribution needs
  # the identity link
  has_dis_dpar <- !is.null(latent_dis_dpar(family$family, "identity"))
  if (latent && has_dis_dpar && family$link != "identity") {
    stop2("The latent projection of family '", family$family, "' is ",
          "supported only with the identity link.")
  }
  invisible(NULL)
}

# the reference model fit 'fit' as the result of as_brmsfit() for the
# submodel with all terms of the reference model, for which projpred gives the
# results of the reference model
# @param add_loo add the "loo" criterion if the fit has none?
full_ref_fit <- function(fit, add_loo = TRUE) {
  message("The submodel has all terms of the reference model, so ",
          "as_brmsfit() returns the reference model fit (all its draws)",
          str_if(add_loo, "; its 'loo' criterion is the PSIS-LOO of this fit"),
          ".")
  if (add_loo && is.null(fit$criteria[["loo"]])) {
    # not add_criterion(), which saves a fit that has a 'file'
    fit$criteria$loo <- loo.brmsfit(fit)
  }
  fit
}

# name of the projection approach of projpred
projection_approach <- function(latent, family_name) {
  if (latent) {
    "latent"
  } else if (family_name %in% c("categorical", "cumulative")) {
    "augmented-data"
  } else {
    "traditional"
  }
}

# convert a projection into a brmsfit_projection
# @param prj a projpred projection object
# @param loo store a LOO object?
projection_to_brmsfit <- function(prj, loo = TRUE) {
  refm <- prj$refmodel
  fit <- refm$fit
  check_projection_ref_fit(fit)
  if (inherits(prj$outdmin, "projpred_ref_draws")) {
    # thinned reference model draws for the submodel with all terms of the
    # reference model (see projpred::project())
    return(full_ref_fit(fit, add_loo = loo))
  }
  bform <- formula(fit)
  if (is.mvbrmsformula(bform)) {
    stop2("Multivariate models are not supported.")
  }
  # the terms and the family of 'fit' (computed once, because each call of
  # brmsterms() and of family() of a brmsfit takes time)
  bterms <- brmsterms(bform)
  family <- family(fit)
  check_projection_supported(prj, bterms, family)
  latent <- isTRUE(refm$family$for_latent)
  pred_terms <- prj$predictor_terms
  fml_sub <- projection_formula(prj, bform$formula, family$family)
  ch <- projection_chains(prj, fit)
  # projpred's response-scale results include the lost signal. The projected
  # 'sigma' of the families with a dpar for the latent SD holds it
  if (latent && any(prj$lost_sd[ch$keep] > 0, na.rm = TRUE) &&
      is.null(latent_dis_dpar(family$family, family$link))) {
    message("The submodel does not include the signal of the reference ",
            "model that it does not predict (the lost signal of the latent ",
            "projection). Its log likelihood and predictions differ from ",
            "those of projpred.")
  }
  fit_sub <- brm(
    fml_sub, data = fit$data, family = family, data2 = fit$data2,
    empty = TRUE, silent = 2, refresh = 0
  )
  # the name of the data of the reference model, not 'fit$data'
  attr(fit_sub$data, "data_name") <- get_data_name(fit$data)
  fit_sub <- projection_copy_sm_basis(fit_sub, fit)
  if (is_cox(family)) {
    # the submodel uses the baseline hazard basis of the reference model
    # (for fits of older brms versions, 'standata' finds the stored basis or
    # makes the basis of the data with the defaults of the brms version)
    fit_sub$basis$bhaz$basis_matrix <- fit$basis$bhaz$basis_matrix %||%
      standata(fit)$Zbhaz
  }
  draws <- projection_draws(fit_sub, prj, ch, bterms, family)
  fit_sub$fit <- stanfit_from_draws(draws, chain = ch$chain)
  fit_sub$algorithm <- "fixed_param"
  fit_sub$projpred <- list(
    approach = projection_approach(latent, family$family),
    predictor_terms = pred_terms,
    draw_ids_prj = ch$keep, draw_ids_ref = ch$ref_ids
  )
  class(fit_sub) <- c("brmsfit_projection", class(fit_sub))
  if (loo) {
    fit_sub$criteria$loo <- as_projpred_loo_fixed_terms(
      projection_loo(fit_sub, fit, ch$ref_ids, ch$chain), length(pred_terms)
    )
  }
  fit_sub
}

# stop if as_brmsfit() does not support the model, the terms or the draws of
# the projection 'prj'
# @param prj a projpred projection object
# @param bterms the brmsterms() output of the formula of the reference model
#   fit (not multivariate)
# @param family the family of the reference model fit
check_projection_supported <- function(prj, bterms, family) {
  refm <- prj$refmodel
  latent <- isTRUE(refm$family$for_latent)
  check_projection_family(family, latent)
  if (family$family == "cumulative" &&
      !identical(family$threshold, "flexible")) {
    stop2("Only flexible thresholds are supported (argument 'threshold' ",
          "of cumulative()).")
  }
  # clustering can give constant weights (one cluster, clusters of equal
  # size), so check also that each projected draw comes from one reference
  # draw
  cl_ref_used <- prj$cl_ref[!is.na(prj$cl_ref)]
  if (!isTRUE(prj$const_wdraws_prj) || isTRUE(prj$clust_used) ||
      anyDuplicated(cl_ref_used) > 0) {
    stop2("The projected draws come from clustering. ",
          "Use projpred::project() with 'ndraws' instead of 'nclusters'.")
  }
  ad_nms <- names(bterms$adforms)
  check_projection_ad(bterms, latent)
  if (has_bhaz_groups(bterms)) {
    stop2("Baseline hazards that vary between groups (argument 'gr' of ",
          "addition argument 'bhaz') are not supported.")
  }
  ad_bad <- setdiff(ad_nms, c("trials", "weights", "cens", "trunc", "bhaz"))
  if (length(ad_bad)) {
    stop2("Addition arguments other than 'trials', 'weights', 'cens', ",
          "'trunc' and 'bhaz' are not supported: ", collapse_comma(ad_bad),
          ".")
  }
  pred_terms <- prj$predictor_terms
  special_regex <- "(^|[^[:alnum:]_.])(te|ti|gp|me|mi|cs)\\("
  if (any(grepl(special_regex, pred_terms))) {
    stop2("te(), ti(), Gaussian-process, me(), mi() and cs() terms ",
          "are not supported.")
  }
  n_mo <- lengths(regmatches(
    pred_terms, gregexpr("(^|[^[:alnum:]_.])mo\\(", pred_terms)
  ))
  if (any(n_mo > 1L)) {
    terms_str <- collapse_comma(pred_terms[n_mo > 1L])
    stop2("Terms with more than one mo() call are not supported: ",
          "{terms_str}.")
  }
  if (any(n_mo > 0L) && isTRUE(refm$family$for_augdat)) {
    stop2("mo() terms are not supported with the augmented-data projection.")
  }
  invisible(NULL)
}

# draws of the brms submodel from the projected draws
# @param fit_sub the empty submodel fit
# @param prj a projpred projection object
# @param ch output of projection_chains()
# @param bterms the brmsterms() output of the formula of the reference model
#   fit
# @param family the family of the reference model fit
# @return a matrix; the columns are the parameters of 'fit_sub'
projection_draws <- function(fit_sub, prj, ch, bterms, family) {
  fit <- prj$refmodel$fit
  bterms_sub <- brmsterms(formula(fit_sub))
  sdata <- standata(fit_sub)
  draws <- as.matrix(prj, nm_scheme = "brms")[ch$keep, , drop = FALSE]
  draws <- projection_mo_draws(draws, prj, ch$keep, fit_sub,
                               bterms = bterms_sub)
  colnames(draws) <- rename_projection_pars(colnames(draws))
  if (isTRUE(prj$refmodel$family$for_latent)) {
    draws <- projection_latent_draws(draws, fit, bterms, family,
                                     ch$ref_ids)
  } else if (family$family == "negbinomial") {
    # as.matrix() of the projection does not have the projected shape
    shape <- prj$dis[ch$keep]
    if (length(shape) != nrow(draws) || !all(is.finite(shape) & shape > 0)) {
      stop2("The projection has no valid projected 'shape' (element 'dis').")
    }
    draws <- cbind(draws, shape = shape)
  }
  # correlations of singular fits can exceed [-1, 1] by rounding errors
  is_cor <- grepl("^cor_", colnames(draws))
  draws[, is_cor] <- pmin(pmax(draws[, is_cor], -1), 1)
  expected <- projection_par_names(fit_sub, sdata = sdata, bterms = bterms_sub,
                                   family = family)
  projection_check_sm_draws(colnames(draws), expected)
  missing_nms <- setdiff(expected, colnames(draws))
  unused_nms <- setdiff(colnames(draws), expected)
  if (length(missing_nms) || length(unused_nms)) {
    stop_draws_mismatch(missing_nms, unused_nms)
  }
  draws[, expected, drop = FALSE]
}

# the LOO without validated search with the projpred header in print()
as_projpred_loo_fixed_terms <- function(x, nterms) {
  attr(x, "nterms") <- nterms
  class(x) <- c("projpred_loo_fixed_terms", class(x))
  x
}

# the projpred header, then the output of print() of the loo package for the
# LOO without validated search
#' @export
print.projpred_loo_fixed_terms <- function(x, ...) {
  is_psis <- inherits(x, "psis_loo")
  cat(paste0(
    "\nLOO-CV of the projpred submodel without validated search ",
    "(submodel size ", attr(x, "nterms"), ").\n",
    "The elpd does not include the selection of the predictor terms.\n",
    "The log likelihood uses the ", attr(x, "dims")[1], " projected draws.\n",
    "The importance weights are the ", if (is_psis) "PSIS-LOO" else "SIS",
    " weights of the reference model.\n",
    str_if(is_psis, "The Pareto k values are from these weights.\n")
  ))
  # not NextMethod(): the loo package prints the first class
  print(structure(x, class = class(x)[-1]), ...)
  invisible(x)
}

#' @rdname as_brmsfit
#' @export
is.brmsfit_projection <- function(x) {
  inherits(x, "brmsfit_projection")
}

# families supported by as_brmsfit.projection() with the traditional or the
# augmented-data projection
projection_families <- function() {
  c("gaussian", "bernoulli", "binomial", "poisson", "negbinomial",
    "categorical", "cumulative")
}

# families supported by as_brmsfit.projection() with the latent projection
# (latent_oscale_families() has the families with response-scale functions)
projection_families_latent <- function() {
  c("gaussian", "bernoulli", "binomial", "poisson", "cumulative",
    "negbinomial", "weibull", "lognormal", "cox", "beta_binomial",
    "zero_inflated_binomial", "zero_inflated_beta_binomial",
    "zero_inflated_poisson", "zero_inflated_negbinomial", "hurdle_poisson",
    "hurdle_negbinomial")
}

# draws of the brms submodel from the draws of a latent projection
# The latent Gaussian submodel has the linear predictor of brms. The other
# parameters come from the projected 'dis' or from the reference draws, as in
# the response-scale functions of the latent projection.
# @param draws projected draws (one row per kept projected draw)
# @param fit the reference model fit
# @param bterms the brmsterms() output of the formula of 'fit'
# @param family the family of 'fit'
# @param ref_ids the reference draw of each row of 'draws'
projection_latent_draws <- function(draws, fit, bterms, family, ref_ids) {
  family_name <- family$family
  nms <- colnames(draws)
  sigma <- if ("sigma" %in% nms) draws[, "sigma"]
  # 'sigma' is the projected 'dis' (for the logit link, projpred uses 1.6)
  draws <- draws[, nms != "sigma", drop = FALSE]
  if (!is.null(latent_dis_dpar(family_name, family$link))) {
    # with the identity link, 'sigma' is the SD of the latent Gaussian
    if (is.null(sigma) || anyNA(sigma)) {
      stop2("The latent projection of family '", family_name, "' needs the ",
            "projected dispersion. Give the 'sigma' draws of the reference ",
            "model as argument 'dis' of projpred::get_refmodel().")
    }
    draws <- cbind(draws, sigma = sigma)
  } else if (family_name != "cumulative") {
    # the other dpars (for example 'shape', 'phi' and 'zi') are those of the
    # reference draw, as in the response-scale functions of the latent
    # projection
    fdpars <- bterms$fdpars
    for (dp in setdiff(valid_dpars(family), "mu")) {
      if (dp %in% variables(fit)) {
        dp_draws <- unname(as.matrix(fit, variable = dp)[ref_ids, 1])
      } else if (is.numeric(fdpars[[dp]]$value)) {
        # the submodel has the fixed value as constant draws
        dp_draws <- rep(fdpars[[dp]]$value, nrow(draws))
      } else {
        stop2("The reference model has neither '", dp, "' draws nor a ",
              "fixed value of '", dp, "'; this is not supported.")
      }
      draws <- cbind(draws, matrix(dp_draws, dimnames = list(NULL, dp)))
    }
    if (is_cox(family)) {
      # the baseline hazard of the reference draw, as in the response-scale
      # functions of the latent projection
      sbhaz <- as.matrix(fit, variable = "^sbhaz\\[", regex = TRUE)
      draws <- cbind(draws, sbhaz[ref_ids, , drop = FALSE])
    }
  } else {
    # P(y <= k) = F(thres_k - eta) with eta = b_Intercept + X b of the
    # latent submodel
    if (!"b_Intercept" %in% nms) {
      stop2("The latent projection has no intercept.")
    }
    thres <- as.matrix(fit, variable = "^b_Intercept\\[", regex = TRUE)
    thres <- thres[ref_ids, , drop = FALSE] - draws[, "b_Intercept"]
    draws <- cbind(
      draws[, colnames(draws) != "b_Intercept", drop = FALSE], thres
    )
  }
  draws
}

# formula of the submodel of a projection
# @param prj a projpred projection object
# @param fml_ref formula of the reference model
# @param family_name name of the family
projection_formula <- function(prj, fml_ref, family_name) {
  lhs <- deparse0(fml_ref[[2]])
  # the submodel formula of projpred merges the group terms of one grouping
  # factor, for example '(1 | g) + (x1 | g)' into '(x1 | g)'
  fml_prj <- formula(prj)
  rhs <- deparse0(fml_prj[[length(fml_prj)]])
  if (family_name == "categorical") {
    # one ID per grouping factor, so that brms correlates the group-level
    # effects of all categories (as projpred does)
    rhs <- gsub(
      "\\(([^|()]+)\\|\\s*([[:alnum:]_.]+)\\s*\\)", "(\\1|p_\\2| \\2)", rhs
    )
  }
  rhs <- paste(c(rhs, offset_terms(fml_ref)), collapse = " + ")
  as.formula(paste(lhs, "~", rhs), env = environment(fml_ref))
}

# offset terms of a formula as character strings, e.g. "offset(log(t))"
offset_terms <- function(formula) {
  tt <- terms(formula)
  idx <- attr(tt, "offset")
  if (is.null(idx)) {
    return(character(0))
  }
  vars <- attr(tt, "variables")
  ulapply(idx, function(i) deparse0(vars[[i + 1]]))
}

# give the smooth terms of the submodel the stored bases of the reference
# model fit, so that 'Xs' and 'Zs' are those of the reference model also if
# the fit was made on another machine (mgcv smooths use a machine-specific
# SVD) or with other defaults (older brms versions)
projection_copy_sm_basis <- function(fit_sub, fit) {
  sm_sub <- fit_sub$basis$dpars$mu$sm
  if (!length(sm_sub)) {
    return(fit_sub)
  }
  sm_ref <- fit$basis$dpars$mu$sm
  idx <- match(rename(names(sm_sub)), rename(names(sm_ref)))
  if (anyNA(idx)) {
    terms_str <- collapse_comma(names(sm_sub)[is.na(idx)])
    stop2("The reference model fit has no stored basis for the smooth ",
          "term(s) {terms_str}.")
  }
  fit_sub$basis$dpars$mu$sm <- setNames(sm_ref[idx], names(sm_sub))
  fit_sub
}

# stop with a clear message if the projected draws do not have the
# parameters of the smooth terms of the submodel
# @param nms the names of the projected draws
# @param expected the output of projection_par_names()
projection_check_sm_draws <- function(nms, expected) {
  sm_expected <- grep("^(bs|sds|s)_", expected, value = TRUE)
  if (!length(sm_expected)) {
    return(invisible(NULL))
  }
  if (!any(grepl("^(bs|s)_", nms))) {
    stop2("projpred gave the projected draws of the smooth terms in the ",
          "mgcv basis, not in the basis of brms. This happens if projpred ",
          "cannot map a smooth term to the basis of the reference model fit ",
          "(see the warnings of projpred), and if the submodel fits of the ",
          "draws are not all of the same class (without a warning).")
  }
  missing_nms <- setdiff(sm_expected, nms)
  if (length(missing_nms)) {
    missing_str <- collapse_comma(missing_nms)
    stop2("projpred gave no projected draws for the smooth term ",
          "parameter(s) {missing_str} (see the warnings of projpred). ",
          "For example, projpred gives no SDs for a smooth term that ",
          "overlaps another one (t2(x, z) next to s(x)).")
  }
  invisible(NULL)
}

# stop because the projected draws do not match the parameters of the brms
# submodel
# @param missing_nms the parameters of the submodel without projected draws
# @param unused_nms the projected draws without a parameter of the submodel
stop_draws_mismatch <- function(missing_nms, unused_nms) {
  missing_str <- collapse_comma(missing_nms)
  unused_str <- collapse_comma(unused_nms)
  stop2("The projected draws do not match the parameters of the brms ",
        "submodel.",
        str_if(length(missing_nms) > 0L, " Missing: {missing_str}."),
        str_if(length(unused_nms) > 0L, " Not used: {unused_str}."))
}

# parameter names that the post-processing of 'fit' needs
# built as in rename_pars()
# @param sdata the Stan data of 'fit'
# @param bterms the brmsterms() output of the formula of 'fit'
# @param family the family of 'fit' or NULL for family(fit) (a default
#   family(fit) would be a recursive default argument reference)
projection_par_names <- function(fit, sdata = standata(fit),
                                 bterms = brmsterms(formula(fit)),
                                 family = NULL) {
  out <- character(0)
  # population-level effects: one design matrix per linear predictor
  x_nms <- grep("^X(_[[:alnum:]]+)?$", names(sdata), value = TRUE)
  for (x_nm in x_nms) {
    if (!NCOL(sdata[[x_nm]])) {
      # (an ordinal model without predictors has no columns in 'X')
      next
    }
    sfx <- sub("^X_?", "", x_nm)
    pfx <- if (nzchar(sfx)) paste0("b_", sfx, "_") else "b_"
    out <- c(out, paste0(pfx, colnames(sdata[[x_nm]])))
  }
  if (!is.null(sdata$nthres)) {
    out <- c(out, paste0("b_Intercept[", seq_len(sdata$nthres), "]"))
  }
  # monotonic terms of 'mu', as in rename_sp()
  spf <- frame_sp(bterms$dpars$mu, fit$data)
  if (has_rows(spf)) {
    out <- c(out, paste0("bsp_", spf$coef))
    simo_coef <- get_simo_labels(spf)
    for (i in seq_along(simo_coef)) {
      out <- c(out, paste0(
        "simo_", simo_coef[i], "[", seq_len(sdata$Jmo[i]), "]"
      ))
    }
  }
  # smooth terms of 'mu', as in rename_sm()
  smf <- frame_sm(bterms$dpars$mu, fit$data)
  if (has_rows(smf)) {
    if (length(colnames(sdata$Xs))) {
      out <- c(out, paste0("bs_", colnames(sdata$Xs)))
    }
    for (i in seq_rows(smf)) {
      lab_k <- paste0(smf$label[i], "_", seq_len(smf$nbases[i]))
      out <- c(out, paste0("sds_", lab_k))
      for (k in seq_len(smf$nbases[i])) {
        n_k <- NCOL(sdata[[paste0("Zs_", i, "_", k)]])
        out <- c(out, paste0("s_", lab_k[k], "[", seq_len(n_k), "]"))
      }
    }
  }
  # group-level effects
  re <- fit$ranef
  if (NROW(re)) {
    for (id in unique(re$id)) {
      r <- re[re$id == id, , drop = FALSE]
      g <- r$group[1]
      rnames <- get_rnames(r)
      out <- c(out, paste0("sd_", g, "__", as.vector(rnames)))
      if (nrow(r) > 1L && isTRUE(r$cor[1])) {
        out <- c(out, get_cornames(
          rnames, paste0("cor_", g), brackets = FALSE
        ))
      }
    }
    for (i in seq_len(nrow(re))) {
      r <- re[i, , drop = FALSE]
      p <- usc(combine_prefix(r))
      lvls <- gsub("[ \t\r\n]", ".", attr(re, "levels")[[r$group]])
      out <- c(out, paste0(
        "r_", r$group, usc(p), make_index_names(lvls, r$coef, dim = 2)
      ))
    }
  }
  # the other dpars are single parameters (the projection has no
  # distributional terms). The categorical and ordinal families have none
  # ('disc' of the ordinal families is fixed)
  family <- family %||% family(fit)
  aux <- NULL
  if (!is_categorical(family) && !is_ordinal(family)) {
    aux <- setdiff(valid_dpars(family), "mu")
  }
  if (is_cox(family)) {
    # the coefficients of the basis of the baseline hazard
    c(aux) <- paste0("sbhaz[", seq_len(sdata$Kbhaz), "]")
  }
  c(out, aux)
}

# replace the projected coefficients of the mo() terms by the brms
# parameters 'bsp_<coef>' and 'simo_<coef>1[k]' of projpred::mo_effects()
# @param draws projected draws with the names of projpred (the projected draws
#   'keep' of 'prj')
# @param prj a projpred projection object
# @param keep indices of the projected draws of 'prj' in 'draws'
# @param fit_sub the empty submodel fit
# @param bterms the brmsterms() output of the formula of 'fit_sub'
projection_mo_draws <- function(draws, prj, keep, fit_sub,
                                bterms = brmsterms(formula(fit_sub))) {
  nms <- colnames(draws)
  # brms removes the whitespace from the names of special terms
  nms_b <- rm_wsp(sub("^b_", "", nms))
  is_mo <- grepl("^b_", nms) & grepl("(^|[^[:alnum:]_.])mo\\(", nms_b)
  if (!any(is_mo)) {
    return(draws)
  }
  # terms with the same 'id' share a simplex in brms, but not in projpred
  spf <- frame_sp(bterms$dpars$mu, fit_sub$data)
  ids <- na.omit(unlist(spf$ids_mo))
  if (anyDuplicated(ids)) {
    ids_str <- collapse_comma(unique(ids[duplicated(ids)]))
    stop2("mo() terms with the same 'id' are not supported: {ids_str}.")
  }
  # a name that differs from the parameters of 'fit_sub' gives the error of
  # stop_draws_mismatch() in projection_draws()
  eff <- projection_mo_effects(prj, keep)
  if (!all(is.finite(eff))) {
    bad_str <- collapse_comma(colnames(eff)[colSums(!is.finite(eff)) > 0])
    stop2("The projected coefficients of a mo() term sum to zero in a draw, ",
          "so the term has no brms parametrization: {bad_str}.")
  }
  if (any(eff[, startsWith(colnames(eff), "simo_")] < 0)) {
    message("The projection of a mo() term is not monotonic (projpred ",
            "projects without the monotonicity constraint with ",
            "options(projpred.mo_monotone = FALSE) and, in some versions, ",
            "by default for reference models with smooth terms), so 'simo' ",
            "parameters of the submodel are outside the simplex. The ",
            "predictions are those of the projection.")
  }
  cbind(draws[, !is_mo, drop = FALSE], eff)
}

# the bsp and simo draws of projpred::mo_effects() for the projected draws
# 'keep' of the projection 'prj', as a matrix without the weights
projection_mo_effects <- function(prj, keep) {
  eff <- unclass(projpred::mo_effects(prj))
  eff[keep, !startsWith(colnames(eff), "."), drop = FALSE]
}

# rename the projected draws from model.matrix() names to brms names, for
# example "b_I(x^2)" to "b_IxE2", with the whitespace in the levels of the
# grouping factors replaced as in rename_re_levels()
rename_projection_pars <- function(nms) {
  is_b <- grepl("^b_", nms) & !grepl("^b_Intercept\\[", nms)
  nms[is_b] <- paste0("b_", rename(sub("^b_", "", nms[is_b])))
  # the coefficients in 'r_<group>[<level>,<coef>]' are those in
  # 'sd_<group>__<coef>' ('<dpar>_<coef>' for categorical models). A level or a
  # coefficient can contain commas, so try the longest names first
  coefs <- sub("^sd_.+?__", "", nms[grepl("^sd_", nms)], perl = TRUE)
  coefs <- unique(c(coefs, sub("^[^_]*_", "", coefs)))
  is_sd_cor <- grepl("^(sd|cor)_", nms)
  nms[is_sd_cor] <- rename(nms[is_sd_cor])
  is_r <- grepl("^r_", nms)
  for (coef in coefs[order(-nchar(coefs))]) {
    end <- paste0(",", coef, "]")
    i <- is_r & endsWith(nms, end)
    start <- substr(nms[i], 1, nchar(nms[i]) - nchar(end))
    nms[i] <- paste0(gsub("[ \t\r\n]", ".", start), ",", rename(coef), "]")
    is_r <- is_r & !i
  }
  nms
}

# reference draw and chain of each projected draw, and the projected
# draws to keep so that all chains have the same number of draws
# @return a list with elements 'keep' (indices of projected draws, chain by
#   chain), 'ref_ids' (reference draw of each kept draw) and 'chain' (chain
#   of each kept draw)
projection_chains <- function(prj, fit) {
  cl_ref <- prj$cl_ref
  n_prj <- prj$nprjdraws
  s_used <- which(!is.na(cl_ref))
  ref_of_prj <- integer(n_prj)
  ref_of_prj[cl_ref[s_used]] <- s_used
  n_ref <- ndraws(fit)
  n_chains <- nchains(fit)
  if (length(cl_ref) != n_ref || n_ref %% n_chains != 0) {
    stop2("The reference model draws (", length(cl_ref), ") are not the ",
          "draws of the brms fit (", n_ref, " in ", n_chains, " chains).")
  }
  chain_of_prj <- (ref_of_prj - 1L) %/% (n_ref / n_chains) + 1L
  counts <- tabulate(chain_of_prj, nbins = n_chains)
  n_keep <- min(counts)
  if (n_keep < 2L) {
    message("A chain has fewer than 2 projected draws; the result has ",
            "one chain.")
    return(list(
      keep = seq_len(n_prj), ref_ids = ref_of_prj, chain = rep(1L, n_prj)
    ))
  }
  keep <- ulapply(seq_len(n_chains), function(i) {
    idx <- which(chain_of_prj == i)
    idx[order(ref_of_prj[idx])][seq_len(n_keep)]
  })
  if (length(keep) < n_prj) {
    message("Dropped ", n_prj - length(keep), " projected draw(s) so that ",
            "each of the ", n_chains, " chains has ", n_keep, " draws.")
  }
  list(keep = keep, ref_ids = ref_of_prj[keep], chain = chain_of_prj[keep])
}

# stanfit object that holds the draws of a matrix
# @param draws S x Q matrix; column names are the parameter names,
#   rows are ordered chain by chain
# @param chain chain of each row; all chains have the same number of rows
stanfit_from_draws <- function(draws, chain = rep(1L, nrow(draws)),
                               model_name = "projection") {
  rstan_ns <- asNamespace("rstan")
  nms <- colnames(draws)
  chains <- sort(unique(chain))
  n_iter <- sum(chain == chains[1])
  samples <- lapply(seq_along(chains), function(i) {
    d <- draws[chain == chains[i], , drop = FALSE]
    smp <- as.data.frame(unclass(d), optional = TRUE)
    names(smp) <- nms
    rownames(smp) <- NULL
    attr(smp, "sampler_params") <-
      as.data.frame(matrix(nrow = n_iter, ncol = 0))
    attr(smp, "adaptation_info") <- character(0)
    attr(smp, "args") <- list(sampler_t = "Fixed_param", chain_id = i)
    attr(smp, "mean_pars") <- colMeans(d)
    attr(smp, "mean_lp__") <- NA_real_
    smp
  })
  n_chains <- length(chains)
  dims <- setNames(rep(list(integer(0)), length(nms)), nms)
  sim <- list(
    samples = samples, iter = n_iter, thin = 1L, warmup = 0L,
    chains = n_chains, n_save = rep(n_iter, n_chains),
    warmup2 = rep(0L, n_chains),
    permutation = lapply(seq_len(n_chains), function(i) seq_len(n_iter)),
    pars_oi = nms, dims_oi = dims, fnames_oi = nms, n_flatnames = length(nms)
  )
  stan_args <- lapply(seq_len(n_chains), function(i) list(
    chain_id = i, iter = n_iter, warmup = 0L, thin = 1L,
    method = "sampling", algorithm = "Fixed_param", save_warmup = FALSE
  ))
  null_dso <- methods::new(
    methods::getClass("cxxdso", where = rstan_ns),
    sig = list(character(0)), dso_saved = FALSE,
    dso_filename = character(0), modulename = character(0),
    system = R.version$system, cxxflags = character(0),
    .CXXDSOMISC = new.env(parent = emptyenv())
  )
  null_sm <- methods::new(
    methods::getClass("stanmodel", where = rstan_ns),
    model_name = model_name, model_code = character(0), model_cpp = list(),
    dso = null_dso
  )
  methods::new(
    methods::getClass("stanfit", where = rstan_ns),
    model_name = model_name, model_pars = nms, par_dims = dims, mode = 0L,
    sim = sim, inits = list(), stan_args = stan_args, stanmodel = null_sm,
    date = format(Sys.time(), "%a %b %d %X %Y"),
    .MISC = new.env(parent = emptyenv())
  )
}

# PSIS-LOO of the submodel with the importance ratios of the reference model
projection_loo <- function(fit_sub, fit_ref, ref_ids, chain) {
  ll_sub <- log_lik(fit_sub)
  ll_ref <- log_lik(fit_ref, draw_ids = ref_ids)
  r_eff <- loo::relative_eff(exp(ll_ref), chain_id = chain)
  # relative_eff() gives NA for a constant column, so use 1, as loo::psis() does
  if (anyNA(r_eff)) {
    message("r_eff is NA for ", sum(is.na(r_eff)), " observation(s); ",
            "using r_eff = 1 for them.")
    r_eff[is.na(r_eff)] <- 1
  }
  # as projpred: standard importance sampling if loo::psis() would not
  # smooth (too few draws for the tail)
  n_draws <- nrow(ll_ref)
  tail_len <- ceiling(min(0.2 * n_draws, 3 * sqrt(n_draws)))
  if (tail_len < 5) {
    message("Using standard importance sampling (SIS) due to a small ",
            "number of draws.")
    is_method <- "sis"
    is_fun <- loo::sis
  } else {
    is_method <- "psis"
    is_fun <- loo::psis
  }
  # the tail length of the Pareto smoothing uses r_eff = 1 (as projpred), but
  # the effective sample sizes and the MCSE use the r_eff of the chains
  # TODO: replace the loo internals with an exported loo function
  psis_ref <- is_fun(-ll_ref, r_eff = 1)
  attr(psis_ref, "r_eff") <- r_eff
  psis_ref$diagnostics$r_eff <- r_eff
  psis_ref$diagnostics$n_eff <- loo:::psis_n_eff(
    weights(psis_ref, normalize = TRUE, log = FALSE), r_eff
  )
  pointwise <- loo:::pointwise_loo_calcs(ll_sub, psis_ref)
  # the stored importance-sampling object lets loo_predict(), loo_epred()
  # and the LOO-PIT use the reference ratios
  out <- loo:::importance_sampling_loo_object(
    pointwise = pointwise, diagnostics = psis_ref$diagnostics,
    dims = dim(psis_ref), is_method = is_method, is_object = psis_ref
  )
  attr(out, "yhash") <- hash_response(fit_sub)
  out
}

# stop because a function is not available for a brmsfit_projection
# @param what the function that is not available
# @param call the call to show in the error message; if NULL, the call of
#   the function that calls stop_projection()
stop_projection <- function(what, call = NULL) {
  if (is.null(call)) {
    call <- rlang::caller_call()
  }
  stop2("{what} is not available for a 'brmsfit_projection' ",
        "(a fit with projected draws).", call = call)
}

# stop if 'x' is a brmsfit_projection
stop_if_projection <- function(x, what) {
  if (is.brmsfit_projection(x)) {
    stop_projection(what, call = rlang::caller_call())
  }
  invisible(x)
}

# the stored LOO of a brmsfit_projection
projection_stored_loo <- function(x) {
  out <- x$criteria[["loo"]]
  if (is.null(out)) {
    stop2("No stored LOO; use as_brmsfit(loo = TRUE).")
  }
  out
}

# loo() returns the stored LOO object, with its importance-sampling object,
# so that loo_predict(), loo_epred(), loo_linpred() and the LOO-PIT (which
# call loo(save_psis = TRUE)) use the reference ratios
#' @export
loo.brmsfit_projection <- function(x, ..., save_psis = FALSE,
                                   moment_match = FALSE, reloo = FALSE,
                                   newdata = NULL, resp = NULL) {
  dots <- list(...)
  if (any(ulapply(dots, is.brmsfit))) {
    stop2("loo() of a 'brmsfit_projection' takes one model; use ",
          "loo_compare() for several models.")
  }
  if (isTRUE(moment_match) || isTRUE(reloo)) {
    stop_projection("loo() with moment matching or reloo")
  }
  if (!is.null(newdata)) {
    stop_projection("loo() with 'newdata'")
  }
  # pp_check() passes 'draw_ids = NULL' for the LOO-PIT
  if (!is.null(dots[["ndraws"]]) || !is.null(dots[["draw_ids"]])) {
    stop_projection(
      "loo() with 'ndraws' or 'draw_ids' (the stored LOO uses all draws)"
    )
  }
  out <- projection_stored_loo(x)
  if (isTRUE(save_psis) && is.null(out$psis_object)) {
    stop2("The stored LOO uses standard importance sampling (few draws), ",
          "so loo_predict(), loo_epred(), loo_linpred() and the LOO-PIT ",
          "are not available. Use more projected draws.")
  }
  out
}

# add_criterion(): the stored criteria and "bayes_R2" (valid for projected
# draws); other criteria stop
#' @export
add_criterion.brmsfit_projection <- function(x, criterion, ...) {
  ok <- c(names(x$criteria), "bayes_R2", "R2")
  bad <- setdiff(criterion, ok)
  if (length(bad)) {
    stop_projection(paste0("add_criterion() with ", collapse_comma(bad)))
  }
  overwrite <- list(...)[["overwrite"]]
  recompute <- setdiff(criterion, c("bayes_R2", "R2"))
  if (isTRUE(overwrite) && length(recompute)) {
    stop_projection(paste0(
      "add_criterion() with 'overwrite = TRUE' for ",
      collapse_comma(recompute)
    ))
  }
  NextMethod()
}

#' @export
update.brmsfit_projection <- function(object, ...) {
  stop_projection("update()")
}

#' @export
waic.brmsfit_projection <- function(x, ...) {
  stop_projection("waic()")
}

#' @export
kfold.brmsfit_projection <- function(x, ...) {
  stop_projection("kfold()")
}

#' @export
psis.brmsfit_projection <- function(log_ratios, ...) {
  stop_projection("psis()")
}

#' @export
loo_model_weights.brmsfit_projection <- function(x, ...) {
  stop_projection("loo_model_weights()")
}

#' @export
loo_moment_match.brmsfit_projection <- function(x, ...) {
  stop_projection("loo_moment_match()")
}

#' @export
loo_subsample.brmsfit_projection <- function(x, ...) {
  stop_projection("loo_subsample()")
}

#' @export
loo_R2.brmsfit_projection <- function(object, ...) {
  stop_projection("loo_R2()")
}

# model_weights() with weights = "loo" uses the stored LOO objects
#' @export
model_weights.brmsfit_projection <- function(x, ..., weights = "stacking",
                                             model_names = NULL) {
  method <- validate_weights_method(weights)
  if (method != "loo") {
    stop_projection(paste0("model_weights() with weights = '", method, "'"))
  }
  # the names of the models in the call of the user
  if (is.null(model_names)) {
    model_names <- names(split_dots(x, ...)$models)
  }
  model_weights.brmsfit(x, ..., weights = weights, model_names = model_names)
}

#' @export
reloo.brmsfit_projection <- function(x, ...) {
  stop_projection("reloo()")
}
