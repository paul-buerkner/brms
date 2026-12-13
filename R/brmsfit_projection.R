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
#' @param latent For the \code{vsel} method, \code{NULL} or a logical value.
#'   If \code{NULL} (the default), the projection onto the submodel uses the
#'   projection approach of the search in \code{x}. If \code{TRUE}, it uses
#'   the latent projection; if \code{FALSE}, the traditional (or, for
#'   \code{categorical} and \code{cumulative}, the augmented-data)
#'   projection. See section Details.
#' @param ... For the \code{vsel} method, further arguments passed to
#'   \code{\link[projpred:project]{projpred::project}}. If they include
#'   \code{predictor_terms}, these terms replace \code{nterms}.
#'   \code{nclusters} and \code{refit_prj = FALSE} are not supported. The
#'   \code{projection} method does not use \code{...}.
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
#'   search: a LOO of the submodel, computed with the importance ratios of
#'   the reference model. It does not include the selection of the predictor
#'   terms. If \code{x} has no validated elpd (see below), this LOO is the
#'   \code{"loo"} criterion. \code{print()} of this LOO starts with a header.
#'   The header says that the elpd does not include the selection of the
#'   predictor terms, and gives the reason if it is known.
#'
#'   \code{\link[projpred:cv_varsel]{cv_varsel}} with
#'   \code{validate_search = TRUE} computes an elpd that includes the
#'   selection of the predictor terms. This validated elpd does not include
#'   the choice of \code{nterms}. For the latent projection, it is the elpd
#'   on the response scale. If \code{x} has the validated elpd,
#'   \code{as_brmsfit} stores it for the submodel size:
#'   \itemize{
#'   \item LOO-CV with all observations: as the \code{"loo"} criterion.
#'   \item LOO-CV with \code{nloo} below the number of observations: as the
#'   \code{"loo_subsample"} criterion.
#'   \item K-fold CV: as the \code{"kfold"} criterion.
#'   }
#'   In the last two cases, the result has no \code{"loo"} criterion, as a
#'   \code{brmsfit} after \code{add_criterion} with only the
#'   \code{"loo_subsample"} or \code{"kfold"} criterion. Then
#'   \code{loo_compare} with \code{criterion = "loo"} stops with an error.
#'   \code{loo_subsample(fit_ref, fit)} compares the validated elpd with a
#'   reference model fit \code{fit_ref} that has a \code{"loo_subsample"}
#'   criterion of the same observations (from \code{add_criterion} with
#'   \code{observations} set to the stored criterion of \code{fit}).
#'   \code{kfold(fit_ref, fit)} needs a \code{"kfold"} criterion of
#'   \code{fit_ref} with the folds of \code{fit} (\code{add_criterion} with
#'   \code{folds = attr(fit$criteria$kfold, "folds")}); otherwise it refits
#'   \code{fit_ref} with other folds. After
#'   \code{add_criterion} with \code{"loo"}, \code{loo_compare} uses the LOO
#'   without validated search.
#'   If \code{as_brmsfit} finds that it cannot use the validated elpd for
#'   the submodel, it stores only the LOO without validated search and names
#'   the reason in a message.
#'
#'   For LOO-CV, the print of the validated elpd also shows the search
#'   overfit: the elpd without validated search minus the validated elpd,
#'   with its SE. For a subsample, the print also shows the subsampling SE.
#'   The search overfit shows how much the selection of the predictor terms
#'   overfits the data. The search overfit uses the first usable one of these
#'   results, and the print names it:
#'   \itemize{
#'   \item Element \code{summaries_fulldata_path}: the LOO-CV results of the
#'   submodels along the full-data predictor ranking, from the folds of the
#'   validated search. Both elpd values then come from the same folds and
#'   reference weights, and the search overfit is zero where all folds
#'   select the same terms. The print label is "fold-wise projections".
#'   \item Element \code{summaries_fast}: the fast PSIS-LOO results along the
#'   full-data search path. The print label is "one projection".
#'   \item The LOO that \code{loo(fit, validated = FALSE)} returns. The print
#'   label is "no validated search".
#'   }
#'   With the last two, the LOO computations use different projections, so
#'   the search overfit is not zero even when no selection happens. The value
#'   for \code{nterms = 0} shows this difference.
#'
#'   \code{as_brmsfit} cannot check two conditions of the validated elpd.
#'   \code{cv_varsel} must run with the option
#'   \code{projpred.mlvl_pred_new = FALSE} (the default). With a custom
#'   \code{cvrefbuilder}, the reference models of the folds must use the
#'   same response-scale functions.
#'
#'   \bold{Methods}
#'
#'   \code{loo} returns the stored \code{"loo"} criterion. If there is no
#'   \code{"loo"} criterion, \code{loo} returns the LOO without validated
#'   search and gives a message that names the validated criterion.
#'   \code{loo(fit, validated = FALSE)} returns the LOO without validated
#'   search, with its Pareto k warnings and without a message.
#'   \code{model_weights} with \code{weights = "loo"} and
#'   \code{add_criterion} with \code{"loo"} use the result of \code{loo}.
#'   \code{loo_subsample} and \code{kfold} return the stored
#'   \code{"loo_subsample"} and \code{"kfold"} criteria. They cannot compute
#'   new results, so they stop with an error if the criterion is not stored
#'   (\code{kfold} also if it gets arguments such as \code{K} or
#'   \code{folds}).
#'   \code{loo_predict}, \code{loo_epred}, \code{loo_linpred} and the LOO-PIT
#'   use the importance ratios of the LOO without validated search, also
#'   when the \code{"loo"} criterion is the validated elpd. The following
#'   functions stop with an error, also when the \code{brmsfit_projection}
#'   is a further model in the call: \code{update}, \code{waic},
#'   \code{psis}, \code{reloo}, \code{loo_moment_match}, \code{loo_R2},
#'   \code{loo_model_weights}, \code{bridge_sampler}, \code{post_prob},
#'   \code{bayes_factor}, and \code{model_weights} with other
#'   \code{weights}.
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
#'   \code{zero_inflated_binomial} and \code{zero_inflated_beta_binomial},
#'   with the latent projection.
#'   \item Addition terms \code{trials} and \code{weights}.
#'   \item Addition terms \code{cens}, \code{trunc} and \code{bhaz} (without
#'   argument \code{gr}), with the latent projection only.
#'   \item Smooth terms \code{s} and \code{t2}.
#'   \item Monotonic terms \code{mo}, also in interactions, except terms
#'   with more than one \code{mo} call and the augmented-data projection.
#'   For the projected coefficients \eqn{\beta_1, \ldots, \beta_D} of a
#'   term, \code{bsp} is \eqn{\sum_k \beta_k / D} and \code{simo} is
#'   \eqn{\beta / \sum_k \beta_k}. If all coefficients are 0, \code{simo}
#'   is \eqn{1 / D}. If projpred projects without the monotonicity
#'   constraint (for example with
#'   \code{options(projpred.mo_monotone = FALSE)}), \code{simo} can be
#'   outside the simplex; the predictions are still those of the
#'   projection. projpred ignores the argument \code{id} of \code{mo}, so
#'   \code{as_brmsfit} stops with an error for submodels with \code{mo}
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
#'   \code{sigma} is the projected dispersion \code{dis}. For this, pass the
#'   \code{sigma} draws of the reference model as argument \code{dis} of
#'   \code{\link[projpred:get_refmodel]{get_refmodel}}. The \code{vsel}
#'   method with \code{latent = TRUE} does this itself after a search with
#'   the traditional projection.
#'   \item Families other than \code{gaussian}, \code{lognormal} and
#'   \code{cumulative}: the other distributional parameters (for example
#'   \code{shape}, \code{phi} and \code{zi}) are those of the reference
#'   draw, or their fixed values.
#'   \item \code{cox}: the coefficients \code{sbhaz} of the baseline hazard
#'   are those of the reference draw, with the basis of the reference model,
#'   if the projection has no lost signal, for links other than \code{log},
#'   and for draws for which the fit of the lost signal fails.
#'   \item \code{cumulative}: each threshold is the threshold of the
#'   reference draw minus the projected intercept.
#'   }
#'
#'   If the projection has the element \code{lost_sd}, \pkg{projpred}
#'   integrates the response-scale results of a submodel over the signal of
#'   the reference model that the submodel does not predict (the lost
#'   signal), as Gaussian noise on the latent scale with the SD \eqn{d} of
#'   each projected draw (element \code{lost_sd}). \code{as_brmsfit} then
#'   changes the submodel so that its predictive distribution approximates
#'   the integrated one:
#'   \itemize{
#'   \item The linear predictor \eqn{\eta} (without offsets) of each draw
#'   becomes \eqn{a + b \eta}: the intercept \eqn{\alpha} becomes
#'   \eqn{a + b \alpha}, and the other coefficients, the group-level effects
#'   and SDs and the smooth-term parameters are multiplied by \eqn{b}. For
#'   \code{cumulative}, \eqn{\eta} becomes \eqn{b \eta} and each threshold
#'   \eqn{\theta_k} becomes \eqn{a + b \theta_k}. \eqn{a} and \eqn{b}
#'   minimize the Kullback-Leibler (KL) divergence from the means of the
#'   integrated predictive distribution (Gauss-Hermite quadrature) to the
#'   means of the submodel on the data of the reference model. For the
#'   probit link of binary and ordinal families (without offsets),
#'   \eqn{a = 0} and \eqn{b = 1 / \sqrt{1 + d^2}}; for the log link of count
#'   families, \eqn{a = d^2 / 2} and \eqn{b = 1}. These are exact. For the
#'   logit link (without offsets), \eqn{a = 0} and
#'   \eqn{b = 1 / \sqrt{1 + \pi d^2 / 8}} (the probit approximation of the
#'   logistic function).
#'   \item \code{poisson} becomes \code{negbinomial}, \code{binomial}
#'   becomes \code{beta_binomial}, and \code{zero_inflated_binomial} becomes
#'   \code{zero_inflated_beta_binomial}, with a message. The \code{shape} or
#'   \code{phi} of each draw matches the variance that the lost signal adds
#'   to the means, as a ratio of sums over the observations of the reference
#'   model with the observation weights. For a \code{poisson} reference
#'   model with the log link, \eqn{1 / shape = \exp(d^2) - 1}. For the
#'   beta-binomial families, the weights are multiplied by \eqn{n (n - 1)}
#'   with the number of trials \eqn{n}, because \code{phi} changes the
#'   variance of the counts by this factor. For
#'   \code{negbinomial} and the beta-binomial families of the reference
#'   model, the variance of the reference draw is included.
#'   \item \code{weibull} (log link only): \code{shape} and a shift of the
#'   intercept minimize the KL divergence from the integrated predictive
#'   distribution (the result does not depend on the observations).
#'   \item \code{cox} (log link only): \eqn{b}, \eqn{a} and the coefficients
#'   \code{sbhaz} of the baseline hazard minimize the KL divergence from the
#'   integrated distributions of the times, summed over the observations of
#'   the reference model with the observation weights. The KL divergence
#'   uses 200 intervals between the boundary knots of the baseline hazard,
#'   the times beyond the upper knot and 5 Gauss-Hermite nodes. Without
#'   offsets, observations with the same linear predictor form one group;
#'   with more than 100 distinct linear predictors, the groups are at most
#'   100 quantile bins of the linear predictor.
#'   }
#'   \eqn{a}, \eqn{b}, \code{shape}, \code{phi} and \code{sbhaz} come from the
#'   data of the reference model; for new data, the predictions use the same
#'   values, so the means are exact only for the probit and the log-link
#'   closed forms. For the zero-inflated families, \code{phi} leaves out the
#'   zero-inflation. \code{as_brmsfit} gives a message and keeps the submodel
#'   without the lost signal for \code{weibull} and \code{cox} with other
#'   links and for \code{binomial} with the log link. The stored validated
#'   elpd and the in-sample lpd in its \code{p_loo} (or \code{p_kfold}) come
#'   from \pkg{projpred}. Other results, for example \code{log_lik} and the
#'   LOO without validated search, use the approximation.
#'
#'   If \code{latent} of the \code{vsel} method differs from the projection
#'   approach of the search, \code{as_brmsfit} makes a new reference model
#'   with \code{get_refmodel} and projects onto the first \code{nterms}
#'   terms of the predictor ranking. The result then stores only the LOO
#'   without validated search, because the validated elpd of \code{x}
#'   belongs to the other projection approach.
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
  require_package("projpred", version = "3.0.0")
  projection_to_brmsfit(x, loo = as_one_logical(loo))
}

#' @rdname as_brmsfit
#' @export
as_brmsfit.vsel <- function(x, nterms = NULL, ndraws = NULL, loo = TRUE,
                            latent = NULL, ...) {
  require_package("projpred", version = "3.0.0")
  loo <- as_one_logical(loo)
  dots <- list(...)
  if (!is.null(dots[["nclusters"]])) {
    stop2("Argument 'nclusters' is not supported; use 'ndraws'.")
  }
  if (isFALSE(dots[["refit_prj"]])) {
    stop2("'refit_prj = FALSE' is not supported (it reuses the clustered ",
          "draws of the search).")
  }
  latent_search <- isTRUE(x$refmodel$family$for_latent)
  latent <- if (is.null(latent)) latent_search else as_one_logical(latent)
  if (latent == latent_search) {
    if (is.brmsfit(x$refmodel$fit)) {
      check_projection_ad(formula(x$refmodel$fit), latent)
    }
    if (isTRUE(x$full_ref) && is.null(dots[["predictor_terms"]])) {
      # projpred gives the results of the reference model for the submodel
      # with all terms of the reference model (projpred::project() would
      # return thinned reference model draws for it)
      if (!is.brmsfit(x$refmodel$fit)) {
        stop2("The reference model fit must be a 'brmsfit'.")
      }
      if (is.null(nterms)) {
        nterms <- projpred::suggest_size(x, warnings = FALSE)
        if (length(nterms) != 1L || is.na(nterms)) {
          stop2("projpred::suggest_size() gave no submodel size; ",
                "give 'nterms'.")
        }
      }
      if (length(nterms) == 1L &&
          isTRUE(nterms == length(x$predictor_ranking))) {
        return(full_ref_fit(x$refmodel$fit, add_loo = loo))
      }
    }
    # all draws of the reference model by default
    ndraws <- ndraws %||% length(x$refmodel$wdraws_ref)
    prj <- projpred::project(x, nterms = nterms, ndraws = ndraws, ...)
    if (!inherits(prj, "projection")) {
      stop2("Use a single value of 'nterms'.")
    }
    return(projection_to_brmsfit(prj, loo = loo, vsel = x))
  }
  prj <- project_other_approach(x, latent, nterms = nterms, ndraws = ndraws,
                                ...)
  out <- projection_to_brmsfit(prj, loo = loo)
  if (loo) {
    family_name <- family(x$refmodel$fit)$family
    reason <- paste0(
      "the search used the ", projection_approach(!latent, family_name),
      " projection, but the submodel uses the ",
      projection_approach(latent, family_name), " projection"
    )
    message_no_validated_search(reason)
    attr(out$criteria$loo, "no_validated_search_reason") <- reason
  }
  out
}

# stop if the reference model has cens() or trunc() and the projection is
# not latent
check_projection_ad <- function(bform, latent) {
  ad <- c("cens", "trunc")
  ad <- ad[ulapply(brmsterms(bform)$adforms[ad], is.formula)]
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
# @param hint_latent name 'latent = TRUE' in the error if as_brmsfit()
#   supports the family only with the latent projection?
check_projection_family <- function(family, latent, hint_latent = FALSE) {
  if (latent) {
    families <- projection_families_latent()
  } else {
    families <- projection_families()
  }
  if (!family$family %in% families) {
    if (hint_latent && !latent &&
        family$family %in% projection_families_latent()) {
      stop2("For family '", family$family, "', as_brmsfit() supports only ",
            "the latent projection; use 'latent = TRUE'.")
    }
    stop2("Family '", family$family, "' is not supported",
          str_if(latent, " with the latent projection"), ".")
  }
  if (latent && family$family %in% c("gaussian", "lognormal") &&
      family$link != "identity") {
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

# NULL if the validated elpd of 'vsel' can be used for a model with trunc(),
# otherwise the reason for the LOO without validated search: the
# response-scale log likelihood uses the truncation only if it has the
# attribute 'trunc_bounds' (the brms functions set it)
trunc_validated_reason <- function(vsel) {
  fit <- vsel$refmodel$fit
  if (!is.formula(brmsterms(formula(fit))$adforms$trunc)) {
    return(NULL)
  }
  ll_fun <- vsel$refmodel$family$latent_ll_oscale
  if (is.null(attr(ll_fun, "trunc_bounds"))) {
    return(paste0("the response-scale log likelihood does not show that it ",
                  "uses the truncation (no attribute 'trunc_bounds')"))
  }
  NULL
}

# NULL if the validated elpd of 'vsel' can be used for a model with cens(),
# otherwise the reason for the LOO without validated search: projpred's
# response-scale log likelihood uses the censoring only if it has the
# attribute 'cens_var', and the brms functions skip interval censoring
cens_validated_reason <- function(vsel) {
  fit <- vsel$refmodel$fit
  if (!is.formula(brmsterms(formula(fit))$adforms$cens)) {
    return(NULL)
  }
  ll_fun <- vsel$refmodel$family$latent_ll_oscale
  if (is.null(attr(ll_fun, "cens_var"))) {
    return(paste0("the response-scale log likelihood of projpred ignores ",
                  "the censoring"))
  }
  if (any(standata(fit)$cens == 2)) {
    return(paste0("the response-scale log likelihood of projpred does not ",
                  "support interval censoring"))
  }
  NULL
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

# projection of the brms reference model of 'vsel' with the other approach
# (latent or not) than the search of 'vsel'
# @param latent use the latent projection?
# @param nterms number of terms (the first terms of the predictor ranking)
#   or NULL for projpred::suggest_size()
# @param ... arguments of projpred::project(), possibly 'predictor_terms'
project_other_approach <- function(vsel, latent, nterms, ndraws, ...) {
  fit <- vsel$refmodel$fit
  if (!is.brmsfit(fit)) {
    stop2("The reference model fit must be a 'brmsfit'.")
  }
  family <- family(fit)
  check_projection_family(family, latent, hint_latent = TRUE)
  check_projection_ad(formula(fit), latent)
  dots <- list(...)
  terms <- dots[["predictor_terms"]]
  dots[["predictor_terms"]] <- NULL
  if (is.null(terms)) {
    if (is.null(nterms)) {
      nterms <- projpred::suggest_size(vsel)
      if (length(nterms) != 1L || is.na(nterms)) {
        stop2("projpred::suggest_size() gave no submodel size; ",
              "give 'nterms'.")
      }
    }
    rk <- vsel$predictor_ranking
    if (length(nterms) != 1L || is.na(nterms) || nterms < 0 ||
        nterms > length(rk)) {
      stop2("Use a single value of 'nterms' between 0 and ", length(rk),
            " (the length of the predictor ranking).")
    }
    terms <- rk[seq_len(nterms)]
  }
  refm_args <- list(fit, latent = latent)
  if (latent && family$family %in% c("gaussian", "lognormal")) {
    # the latent submodel needs the projected dispersion as 'sigma'
    refm_args$dis <- as.vector(as.matrix(fit, variable = "sigma"))
  }
  refm <- do_call(projpred::get_refmodel, refm_args)
  # all draws of the reference model by default
  ndraws <- ndraws %||% ndraws(fit)
  args <- c(list(refm, predictor_terms = terms, ndraws = ndraws), dots)
  do_call(projpred::project, args)
}

# convert a projection into a brmsfit_projection
# @param prj a projpred projection object
# @param loo store a LOO object?
# @param vsel the vsel object of the projection or NULL
projection_to_brmsfit <- function(prj, loo = TRUE, vsel = NULL) {
  refm <- prj$refmodel
  fit <- refm$fit
  if (!is.brmsfit(fit)) {
    stop2("The reference model fit must be a 'brmsfit'.")
  }
  if (inherits(prj$outdmin, "projpred_ref_draws")) {
    # thinned reference model draws for the submodel with all terms of the
    # reference model (see projpred::project())
    return(full_ref_fit(fit, add_loo = loo))
  }
  bform <- formula(fit)
  if (is.mvbrmsformula(bform)) {
    stop2("Multivariate models are not supported.")
  }
  family <- family(fit)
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
  ad_nms <- names(brmsterms(bform)$adforms)
  check_projection_ad(bform, latent)
  if (has_bhaz_groups(brmsterms(bform))) {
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
    stop2("Terms with more than one mo() call are not supported: ",
          collapse_comma(pred_terms[n_mo > 1L]), ".")
  }
  if (any(n_mo > 0L) && isTRUE(refm$family$for_augdat)) {
    stop2("mo() terms are not supported with the augmented-data projection.")
  }
  fml_sub <- projection_formula(bform$formula, pred_terms, family$family)
  check_projection_double_bar(bform$formula, fml_sub, fit$data)
  ch <- projection_chains(prj, fit)
  # the lost signal of the latent projection (see projection_lost_draws())
  lost_sd <- rep(0, length(ch$keep))
  family_sub <- family
  # does projpred integrate over a lost signal? (also if the submodel does
  # not hold it)
  has_lost <- FALSE
  if (latent) {
    lost_sd <- projection_lost_sd(prj, ch$keep)
    has_lost <- any(lost_sd > 0)
    lost_bad <- lost_signal_unsupported(family)
    if (any(lost_sd > 0) && !is.null(lost_bad)) {
      message("The submodel does not include the signal of the reference ",
              "model that it does not predict (the lost signal of the ",
              "latent projection) for ", lost_bad, ". Its log likelihood ",
              "and predictions differ from those of projpred.")
      lost_sd[] <- 0
    }
    if (any(lost_sd > 0)) {
      family_sub <- lost_signal_family(family)
    }
  }
  fit_sub <- brm(
    fml_sub, data = fit$data, family = family_sub, data2 = fit$data2,
    empty = TRUE, silent = 2, refresh = 0
  )
  # the name of the data of the reference model, not 'fit$data'
  attr(fit_sub$data, "data_name") <- get_data_name(fit$data)
  fit_sub <- projection_copy_sm_basis(fit_sub, fit)
  if (is_cox(family)) {
    # the submodel uses the baseline hazard basis of the reference model
    fit_sub$basis$bhaz$basis_matrix <- projection_bhaz_basis(fit)
  }
  draws <- as.matrix(prj, nm_scheme = "brms")[ch$keep, , drop = FALSE]
  draws <- projection_mo_draws(draws, fit_sub)
  colnames(draws) <- rename_projection_b(colnames(draws))
  lost <- NULL
  if (latent) {
    draws <- projection_latent_draws(draws, fit, family, ch$ref_ids)
    if (any(lost_sd > 0)) {
      lost <- projection_lost_draws(draws, fit_sub, family, lost_sd,
                                    ch$chain)
      draws <- lost$draws
      if (family_sub$family != family$family) {
        dp <- if (family_sub$family == "negbinomial") "shape" else "phi"
        message("The submodel has family '", family_sub$family, "' instead ",
                "of '", family$family, "': its '", dp, "' holds the signal ",
                "of the reference model that the submodel does not predict ",
                "(the lost signal of the latent projection).")
      }
    }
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
  expected <- projection_par_names(fit_sub)
  projection_check_sm_draws(colnames(draws), expected)
  missing_nms <- setdiff(expected, colnames(draws))
  unused_nms <- setdiff(colnames(draws), expected)
  if (length(missing_nms) || length(unused_nms)) {
    stop_draws_mismatch(missing_nms, unused_nms)
  }
  fit_sub$fit <- stanfit_from_draws(
    draws[, expected, drop = FALSE], chain = ch$chain
  )
  fit_sub$algorithm <- "fixed_param"
  fit_sub$projpred <- list(
    approach = projection_approach(latent, family$family),
    predictor_terms = pred_terms,
    draw_ids_prj = ch$keep, draw_ids_ref = ch$ref_ids
  )
  if (!is.null(lost)) {
    # the family of the reference model and, per draw, the SD of the lost
    # signal and the change a + b * eta of the linear predictor (cox: the
    # lost signal also changes 'sbhaz')
    fit_sub$projpred$family_ref <- family
    fit_sub$projpred$lost_signal <- list(sd = lost_sd, a = lost$a, b = lost$b)
  }
  class(fit_sub) <- c("brmsfit_projection", class(fit_sub))
  if (loo) {
    # keep the Pareto k warnings of the LOO without validated search; give
    # them only if the 'loo' criterion is this LOO
    warns <- list()
    loo_is <- withCallingHandlers(
      projection_loo(fit_sub, fit, ch$ref_ids, ch$chain),
      warning = function(w) {
        if (grepl("Pareto k", conditionMessage(w), fixed = TRUE)) {
          warns[[length(warns) + 1L]] <<- w
          invokeRestart("muffleWarning")
        }
      }
    )
    fit_sub$criteria$loo <- loo_is
    # the reason why the 'loo' criterion is the LOO without validated search
    reason_env <- new.env()
    val <- with_no_validated_search_reason(
      validated_info(vsel, pred_terms), reason_env
    )
    loo_validated <- FALSE
    if (!is.null(val)) {
      # the in-sample lpd of projpred for 'p_loo' if the projection has a
      # lost signal
      lpd_prj <- if (has_lost) projection_lpd_projpred(prj, ch$keep)
      loo_val <- with_no_validated_search_reason(
        projection_loo_validated(fit_sub, fit, vsel, val, loo_is,
                                 lpd_all = lpd_prj),
        reason_env
      )
      if (!is.null(loo_val)) {
        fit_sub$criteria[[val$criterion]] <- loo_val
        loo_validated <- TRUE
        # loo(validated = FALSE), and loo() without a 'loo' criterion, give
        # the LOO without validated search with these Pareto k warnings
        fit_sub$projpred$loo <- as_projpred_loo_fixed_terms(
          loo_is, length(pred_terms)
        )
        fit_sub$projpred$loo_warnings <- ulapply(warns, conditionMessage)
        if (val$criterion == "loo") {
          if (!is.null(loo_is$psis_object)) {
            # the 'loo' criterion holds the same importance-sampling object
            fit_sub$projpred$loo["psis_object"] <- list(NULL)
          }
        } else {
          # as a brmsfit after add_criterion() with only this criterion: no
          # 'loo' criterion, so that loo_compare() does not use the LOO
          # without validated search; loo() returns that LOO with a message
          fit_sub$criteria$loo <- NULL
          cmp <- if (val$criterion == "kfold") {
            "loo_compare(..., criterion = \"kfold\")"
          } else {
            paste0("loo_subsample(fit_ref, fit), where fit_ref has a ",
                   "'loo_subsample' criterion of the same observations")
          }
          message("The validated elpd is the '", val$criterion,
                  "' criterion; ", val$criterion, "() returns it. Compare ",
                  "it with ", cmp, ". The result has no 'loo' criterion.")
        }
      }
    }
    if (!loo_validated) {
      fit_sub$criteria$loo <- as_projpred_loo_fixed_terms(
        loo_is, length(pred_terms), reason = reason_env$reason
      )
      for (w in warns) {
        warning(w)
      }
    }
  }
  fit_sub
}

# message that the stored LOO is the LOO without validated search; the
# condition has the reason as element 'reason' (see
# with_no_validated_search_reason())
message_no_validated_search <- function(reason) {
  cond <- structure(
    class = c("no_validated_search_message", "message", "condition"),
    list(message = paste0("The stored LOO does not include the selection of ",
                          "the predictor terms (", reason, ").\n"),
         call = NULL, reason = reason)
  )
  message(cond)
  invisible(NULL)
}

# evaluate 'expr' and record the reason of a message_no_validated_search()
# call in 'env$reason' (the message is still shown)
with_no_validated_search_reason <- function(expr, env) {
  withCallingHandlers(
    expr,
    no_validated_search_message = function(m) env$reason <- m$reason
  )
}

# the LOO without validated search with the projpred header in print()
# @param reason why the 'loo' criterion is not the validated elpd, or NULL
as_projpred_loo_fixed_terms <- function(x, nterms, reason = NULL) {
  attr(x, "nterms") <- nterms
  attr(x, "no_validated_search_reason") <- reason
  class(x) <- c("projpred_loo_fixed_terms", class(x))
  x
}

# submodel size and criterion name if 'vsel' has validated cross-validation
# results for the submodel, otherwise NULL (with a message that says why)
# @return a list with elements 'nterms' (size), 'criterion' ("loo",
#   "loo_subsample" or "kfold") and 'idx' (observations with validated
#   results)
validated_info <- function(vsel, pred_terms) {
  if (is.null(vsel)) {
    return(NULL)
  }
  nterms <- length(pred_terms)
  if (is.null(vsel$cv_method)) {
    return(message_no_validated_search("varsel() results"))
  }
  if (!isTRUE(vsel$validate_search)) {
    return(message_no_validated_search("no validated search results"))
  }
  reason <- cens_validated_reason(vsel)
  if (is.null(reason)) {
    reason <- trunc_validated_reason(vsel)
  }
  if (!is.null(reason)) {
    return(message_no_validated_search(reason))
  }
  if (!setequal(pred_terms, vsel$predictor_ranking[seq_len(nterms)])) {
    return(message_no_validated_search(
      "the predictor terms are not the first terms of the predictor ranking"
    ))
  }
  if (any(grepl("|", pred_terms, fixed = TRUE)) &&
      isTRUE(getOption("projpred.mlvl_pred_new", FALSE))) {
    return(message_no_validated_search(
      "option projpred.mlvl_pred_new = TRUE with group-level terms"
    ))
  }
  if (nterms + 1 > length(vsel$summaries$sub)) {
    return(message_no_validated_search(
      "no cross-validation results for this submodel size"
    ))
  }
  if (isTRUE(vsel$full_ref) && nterms == length(vsel$predictor_ranking)) {
    # projpred gives the results of the reference model for this size, not
    # those of the projection
    return(message_no_validated_search(paste(
      "the cross-validation results of the submodel with all terms are",
      "those of the reference model"
    )))
  }
  n <- vsel$nobs_train
  if (identical(vsel$cv_method, "kfold")) {
    criterion <- "kfold"
    idx <- seq_len(n)
  } else if (!is.null(vsel$nloo) && vsel$nloo < n) {
    criterion <- "loo_subsample"
    idx <- sort(vsel$loo_inds)
    if (length(idx) != vsel$nloo || !all(idx %in% seq_len(n))) {
      return(message_no_validated_search(
        "no valid indices of the subsampled LOO"
      ))
    }
  } else {
    criterion <- "loo"
    idx <- seq_len(n)
  }
  list(nterms = nterms, criterion = criterion, idx = idx)
}

# Pareto k values of the PSIS-LOO weights of the reference model for the
# observations 'idx', from all its draws (as in projpred::cv_varsel()), or
# NULL (with a message) if they cannot be computed
reference_pareto_k <- function(fit_ref, idx) {
  n <- nobs(fit_ref)
  out <- tryCatch({
    if (length(idx) < n) {
      ll <- log_lik(fit_ref, newdata = fit_ref$data[idx, , drop = FALSE])
    } else {
      ll <- log_lik(fit_ref)
    }
    psis_ref <- SW(loo::psis(-ll, r_eff = 1))
    pareto_k <- loo::pareto_k_values(psis_ref)
    attr(pareto_k, "ndraws") <- dim(psis_ref)[1]
    pareto_k
  }, error = function(e) {
    message("No Pareto k values of the reference model: ",
            conditionMessage(e))
    NULL
  })
  out
}

# search overfit: the elpd without validated search minus the validated elpd,
# with its SE (for a subsample, the difference estimator of the subsampled
# LOO, with its subsampling SE)
# @param elpd_nv pointwise elpd without validated search (at least for the
#   observations 'idx')
# @param elpd validated pointwise elpd of the observations 'idx'
# @param idx observations of the validated elpd
# @param d_approx approximation of the pointwise difference for all
#   observations (only for a subsample)
# @return a named vector with elements 'Estimate', 'SE' and, for a
#   subsample, 'subsampling SE'
search_overfit <- function(elpd_nv, elpd, idx, d_approx = NULL) {
  n <- length(elpd_nv)
  d <- elpd_nv[idx] - elpd
  if (length(idx) == n) {
    return(c(Estimate = sum(d), SE = sqrt(n) * stats::sd(d)))
  }
  # TODO: replace the loo internals with an exported loo function
  est <- loo:::srs_diff_est(y_approx = d_approx, y = d, y_idx = idx)
  # (rounding can make a variance slightly negative)
  c(Estimate = est$y_hat, SE = sqrt(max(est$hat_v_y, 0)),
    "subsampling SE" = sqrt(max(est$v_y_hat, 0)))
}

# pointwise elpd without validated search for the search overfit, from the
# first usable one of these sources of the vsel object: "folds" (the LOO-CV of
# projpred along the full-data predictor ranking in the folds of the validated
# search, element 'summaries_fulldata_path'), "psis" (the fast PSIS-LOO of
# projpred along the full-data search path, element 'summaries_fast'), "loo"
# (the LOO of the submodel without validated search, 'loo_is')
# @param vsel the projpred vsel object
# @param loo_is the LOO object without validated search
# @param nterms submodel size
# @param idx observations of the validated elpd
# @param sub_lppd function that gives the response-scale lppd of a summary
# @return a list with elements 'elpd' (all observations; for "folds" with a
#   subsample, NA outside the validated observations) and 'source'
overfit_no_validated_search_elpd <- function(vsel, loo_is, nterms, idx,
                                             sub_lppd) {
  n <- nrow(loo_is$pointwise)
  fd <- vsel$summaries_fulldata_path$sub[[nterms + 1]]
  if (!is.null(fd)) {
    elpd_fd <- sub_lppd(fd)
    if (length(elpd_fd) == n && !anyNA(elpd_fd[idx])) {
      return(list(elpd = elpd_fd, source = "folds"))
    }
    message("The LOO-CV results of projpred along the full-data predictor ",
            "ranking do not fit the validated elpd, so the search overfit ",
            "does not use them.")
  }
  fast <- vsel$summaries_fast$sub[[nterms + 1]]
  if (!is.null(fast)) {
    elpd_fast <- sub_lppd(fast)
    if (length(elpd_fast) == n && !anyNA(elpd_fast)) {
      return(list(elpd = elpd_fast, source = "psis"))
    }
  }
  list(elpd = loo_is$pointwise[, "elpd_loo"], source = "loo")
}

# LOO, subsampled LOO or K-fold object with the validated pointwise elpd of
# a submodel from a projpred vsel object, or NULL (with a message)
# @param val output of validated_info()
# @param loo_is the LOO object without validated search; its importance
#   sampling object is kept for loo_predict() and the LOO-PIT
# @param lpd_all in-sample pointwise lpd of all observations for 'p_loo', or
#   NULL for the lpd from 'log_lik(fit_sub)'
projection_loo_validated <- function(fit_sub, fit_ref, vsel, val, loo_is,
                                     lpd_all = NULL) {
  nterms <- val$nterms
  idx <- val$idx
  n <- nobs(fit_sub)
  # for the latent projection, the elpd on the response scale
  latent <- isTRUE(vsel$refmodel$family$for_latent)
  sub_lppd <- function(summ) {
    if (latent) summ$oscale$lppd else summ$lppd
  }
  elpd_all <- sub_lppd(vsel$summaries$sub[[nterms + 1]])
  if (latent && !is.null(elpd_all) && all(is.na(elpd_all))) {
    return(message_no_validated_search(paste0(
      "projpred has no response-scale log likelihood of the latent ",
      "projection for family '", family(fit_sub)$family, "'"
    )))
  }
  if (length(elpd_all) != n || anyNA(elpd_all[idx])) {
    return(message_no_validated_search(paste0(
      "the projpred results do not have the validated elpd values of the ",
      length(idx), " observations"
    )))
  }
  elpd <- elpd_all[idx]
  ll <- log_lik(fit_sub)
  lpd_all <- lpd_all %||% apply(ll, 2, log_mean_exp)
  lpd <- lpd_all[idx]
  if (val$criterion == "kfold") {
    return(projection_kfold_validated(elpd, lpd, vsel, fit_ref, loo_is, nterms,
                                      ndraws_prj = nrow(ll)))
  }
  if (val$criterion == "loo_subsample") {
    approx <- sub_lppd(vsel$summaries_fast$sub[[nterms + 1]])
    if (length(approx) != n || anyNA(approx)) {
      return(message_no_validated_search(
        "no fast LOO results for all observations of the subsampled LOO"
      ))
    }
    mcse <- loo_is$pointwise[idx, "mcse_elpd_loo"]
    if (anyNA(mcse)) {
      return(message_no_validated_search(
        "no MCSE values for all observations of the subsampled LOO"
      ))
    }
    pareto_k <- reference_pareto_k(fit_ref, idx)
    if (is.null(pareto_k)) {
      return(message_no_validated_search(
        "no Pareto k values for the subsampled LOO"
      ))
    }
    pointwise <- cbind(
      elpd_loo = elpd, mcse_elpd_loo = mcse, p_loo = lpd - elpd,
      looic = -2 * elpd, influence_pareto_k = pareto_k, idx = idx,
      m_i = 1, elpd_loo_approx = approx[idx]
    )
    est_nms <- list(c("elpd_loo", "p_loo", "looic"),
                    c("Estimate", "SE", "subsampling SE"))
    out <- list(
      estimates = matrix(0, 3, 3, dimnames = est_nms),
      pointwise = pointwise,
      # n_eff of the reference weights is not available
      diagnostics = list(pareto_k = as.vector(pareto_k))
    )
    out["psis_object"] <- list(NULL)
    out$loo_subsampling <- list(
      elpd_loo_approx = approx, loo_approximation = "psis",
      loo_approximation_draws = NULL, estimator = "diff_srs",
      data_dim = as.integer(c(n, NA)), ndraws = NA_integer_
    )
    class(out) <- c("psis_loo_ss", "psis_loo", "importance_sampling_loo",
                    "loo")
    attr(out, "dims") <- c(attr(pareto_k, "ndraws"), length(idx))
    attr(out, "yhash") <- attr(loo_is, "yhash")
    # TODO: replace the loo internals with an exported loo function
    out <- loo:::loo_subsample_estimation_diff_srs(out)
    # print() gives the projpred header, then the output of the loo package
    class(out) <- c("projpred_loo_ss", class(out))
    attr(out, "ndraws_prj") <- nrow(ll)
    attr(out, "cv_method") <- vsel$cv_method
    attr(out, "nterms") <- nterms
    # the approximation of the pointwise difference: "folds", 0 (both elpd
    # values have the fast LOO approximation); "psis", 0 (the elpd without
    # validated search is the approximation); "loo", the LOO minus the
    # approximation
    nv <- overfit_no_validated_search_elpd(vsel, loo_is, nterms, idx, sub_lppd)
    d_approx <- if (nv$source == "folds") rep(0, n) else nv$elpd - approx
    attr(out, "search_overfit") <- search_overfit(nv$elpd, elpd, idx,
                                                  d_approx = d_approx)
    attr(out, "search_overfit_source") <- nv$source
    return(out)
  }
  pareto_k <- reference_pareto_k(fit_ref, idx)
  pointwise <- cbind(
    elpd_loo = elpd, mcse_elpd_loo = NA_real_, p_loo = lpd - elpd,
    looic = -2 * elpd
  )
  out <- list(
    estimates = projection_estimates(pointwise),
    pointwise = pointwise,
    psis_object = loo_is$psis_object
  )
  if (!is.null(pareto_k)) {
    out$diagnostics <- list(pareto_k = as.vector(pareto_k))
  }
  class(out) <- c("projpred_loo", "loo")
  ndraws_k <- if (is.null(pareto_k)) nrow(ll) else attr(pareto_k, "ndraws")
  attr(out, "dims") <- c(ndraws_k, n)
  attr(out, "ndraws_prj") <- nrow(ll)
  attr(out, "cv_method") <- vsel$cv_method
  attr(out, "nterms") <- nterms
  attr(out, "yhash") <- attr(loo_is, "yhash")
  nv <- overfit_no_validated_search_elpd(vsel, loo_is, nterms, idx, sub_lppd)
  attr(out, "search_overfit") <- search_overfit(nv$elpd, elpd, idx)
  attr(out, "search_overfit_source") <- nv$source
  out
}

# estimates of a pointwise matrix (without the MCSE column)
projection_estimates <- function(pointwise) {
  cols <- grep("^mcse_", colnames(pointwise), invert = TRUE, value = TRUE)
  t(apply(pointwise[, cols, drop = FALSE], 2, function(v) {
    c(Estimate = sum(v), SE = sqrt(length(v) * stats::var(v)))
  }))
}

# K-fold object with the validated pointwise elpd; the folds come from
# 'vsel$cvfits' if the user gave them to projpred::cv_varsel()
projection_kfold_validated <- function(elpd, lpd, vsel, fit_ref, loo_is, nterms,
                                       ndraws_prj) {
  pointwise <- cbind(
    elpd_kfold = elpd, mcse_elpd_kfold = NA_real_, p_kfold = lpd - elpd,
    kfoldic = -2 * elpd
  )
  out <- list(estimates = projection_estimates(pointwise),
              pointwise = pointwise)
  class(out) <- c("projpred_loo", "kfold", "loo")
  folds <- attr(vsel$cvfits, "folds")
  folds_ref <- attr(fit_ref$criteria$kfold, "folds")
  if (is.null(folds)) {
    message("projpred::cv_varsel() made its own folds (no 'cvfits'), so ",
            "a kfold() result of the reference model uses other folds.")
  } else if (!is.null(folds_ref) &&
             !identical(as.integer(folds), as.integer(folds_ref))) {
    message("The folds or fold labels of projpred::cv_varsel() differ ",
            "from those of the stored 'kfold' criterion of the reference ",
            "model fit given to projpred::cv_varsel().")
  }
  attr(out, "K") <- vsel$K
  attr(out, "folds") <- folds
  attr(out, "dims") <- c(ndraws_prj, length(elpd))
  attr(out, "ndraws_prj") <- ndraws_prj
  attr(out, "cv_method") <- vsel$cv_method
  attr(out, "nterms") <- nterms
  attr(out, "yhash") <- attr(loo_is, "yhash")
  out
}

# the first lines of print() for the validated elpd of projpred (the same
# for LOO-CV, subsampled LOO-CV and K-fold CV)
# @param cv name of the cross-validation method
# @param obs text about the observations
# @param sfx suffix of p_loo or p_kfold
# @param digits digits of the search overfit
print_projpred_loo_header <- function(x, cv, obs, sfx, digits = 1) {
  # lines of at most 80 characters for digits = 1 and usual estimates
  cat(paste0(
    "\nelpd from projpred (", cv, " with validated search, submodel size ",
    attr(x, "nterms"), ").\n",
    obs, ".\n",
    "The lpd in p_", sfx, " uses the ", attr(x, "ndraws_prj"),
    " projected draws.\n",
    "The elpd includes the selection of the predictor terms.\n"
  ))
  overfit <- attr(x, "search_overfit")
  if (!is.null(overfit)) {
    fmt <- function(v) format(round(v, digits), nsmall = digits)
    ss_se <- overfit["subsampling SE"]
    nv_txt <- switch(
      attr(x, "search_overfit_source") %||% "loo",
      folds = "fold-wise projections",
      psis = "one projection",
      "no validated search"
    )
    cat(paste0(
      "Search overfit = elpd without validated search minus validated elpd.\n",
      "Search overfit (", nv_txt, "): ",
      fmt(overfit[["Estimate"]]), " (SE ", fmt(overfit[["SE"]]),
      str_if(!is.na(ss_se), paste0(", subsampling SE ", fmt(ss_se))),
      ").\n"
    ))
  }
  invisible(x)
}

#' @export
print.projpred_loo <- function(x, digits = 1, ...) {
  is_kfold <- inherits(x, "kfold")
  cv <- if (is_kfold) paste0(attr(x, "K"), "-fold CV") else "LOO-CV"
  sfx <- if (is_kfold) "kfold" else "loo"
  print_projpred_loo_header(
    x, cv = cv, obs = paste(nrow(x$pointwise), "observations"), sfx = sfx,
    digits = digits
  )
  cat("\n")
  print(round(x$estimates, digits))
  pareto_k <- x$diagnostics$pareto_k
  if (length(pareto_k)) {
    S <- attr(x, "dims")[1]
    k_threshold <- min(posterior::ps_khat_threshold(S), 0.7)
    n_high <- sum(pareto_k > k_threshold, na.rm = TRUE)
    if (n_high > 0) {
      cat(paste0(
        "\n", n_high, " Pareto k values of the reference ",
        "PSIS-LOO weights (", S, " draws) are > ", round(k_threshold, 2), ".\n"
      ))
    }
  }
  invisible(x)
}

# the projpred header, then the output of print() of the loo package for a
# subsampled LOO
#' @export
print.projpred_loo_ss <- function(x, digits = 1, ...) {
  obs <- paste(nrow(x$pointwise), "of",
               length(x$loo_subsampling$elpd_loo_approx),
               "observations in the subsample")
  print_projpred_loo_header(x, cv = "LOO-CV", obs = obs, sfx = "loo",
                            digits = digits)
  cat(paste0(
    "The MCSE is from the LOO without validated search.\n",
    "The Pareto k values are from the reference PSIS-LOO weights (",
    attr(x, "dims")[1], " draws).\n"
  ))
  NextMethod()
}

# the projpred header, then the output of print() of the loo package for the
# LOO without validated search
#' @export
print.projpred_loo_fixed_terms <- function(x, ...) {
  reason <- attr(x, "no_validated_search_reason")
  sel <- paste0(
    "The elpd does not include the selection of the predictor terms",
    str_if(!is.null(reason), paste0(" (", reason, ")")), "."
  )
  is_psis <- inherits(x, "psis_loo")
  cat(paste0(
    "\nLOO-CV of the projpred submodel without validated search ",
    "(submodel size ", attr(x, "nterms"), ").\n",
    paste0(strwrap(sel, width = 80), "\n", collapse = ""),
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
projection_families_latent <- function() {
  c("gaussian", "bernoulli", "binomial", "poisson", "cumulative",
    "negbinomial", "weibull", "lognormal", "cox", "beta_binomial",
    "zero_inflated_binomial", "zero_inflated_beta_binomial")
}

# draws of the brms submodel from the draws of a latent projection
# The latent Gaussian submodel has the linear predictor of brms. The other
# parameters come from the projected 'dis' or from the reference draws, as in
# the response-scale functions of the latent projection.
# @param draws projected draws (one row per kept projected draw)
# @param fit the reference model fit
# @param family the family of 'fit'
# @param ref_ids the reference draw of each row of 'draws'
projection_latent_draws <- function(draws, fit, family, ref_ids) {
  family_name <- family$family
  nms <- colnames(draws)
  sigma <- if ("sigma" %in% nms) draws[, "sigma"]
  # 'sigma' is the projected 'dis' (for the logit link, projpred uses 1.6)
  draws <- draws[, nms != "sigma", drop = FALSE]
  if (family_name %in% c("gaussian", "lognormal")) {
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
    fdpars <- brmsterms(formula(fit))$fdpars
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
      draws <- cbind(draws, dp_draws)
      colnames(draws)[ncol(draws)] <- dp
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

# the lost signal of the latent projection: projpred integrates the
# response-scale results of a latent submodel over e ~ N(0, d^2) on the
# latent scale (element 'lost_sd' of the projection, one d per projected
# draw); the functions below change the family and the draws of the brms
# submodel so that its predictive distribution approximates the integrated
# one without projpred

# the SDs of the lost signal of the projected draws 'keep' (zeros if the
# projection has none, for example from projpred versions without it)
projection_lost_sd <- function(prj, keep) {
  out <- prj$lost_sd
  if (is.null(out)) {
    return(rep(0, length(keep)))
  }
  out <- as.numeric(out[keep])
  out[!is.finite(out) | out < 0] <- 0
  out
}

# in-sample pointwise lpd of the projected draws 'keep' on the response scale
# as projpred computes it, with the integral over the lost signal
# @return the lpd values, or NULL (with a message) if some are not finite
projection_lpd_projpred <- function(prj, keep) {
  ll <- projpred::proj_linpred(prj, transform = TRUE)$lpd
  out <- apply(ll[keep, , drop = FALSE], 2, log_mean_exp)
  if (!all(is.finite(out))) {
    message("Projpred gives no finite in-sample lpd for some observations, ",
            "so 'p_loo' uses the log likelihood of the submodel.")
    return(NULL)
  }
  out
}

# NULL if the brms submodel can hold the lost signal for 'family', otherwise
# the reason as a character string
lost_signal_unsupported <- function(family) {
  fam <- family$family
  link <- family$link
  if (fam %in% c("gaussian", "lognormal")) {
    return(paste0("family '", fam, "': the projected 'sigma' holds it ",
                  "already"))
  }
  if (fam == "cox" && link != "log") {
    return(paste0("family 'cox' with link '", link, "'"))
  }
  if (fam == "weibull" && link != "log") {
    return(paste0("family 'weibull' with link '", link, "'"))
  }
  if (fam == "binomial" && link == "log") {
    return(paste0("family 'binomial' with link 'log' ('beta_binomial' has ",
                  "no log link)"))
  }
  NULL
}

# family of the brms submodel that holds the lost signal as overdispersion
lost_signal_family <- function(family) {
  new <- switch(family$family,
    poisson = "negbinomial",
    binomial = "beta_binomial",
    zero_inflated_binomial = "zero_inflated_beta_binomial",
    NULL
  )
  if (is.null(new)) {
    return(family)
  }
  brmsfamily(new, link = family$link)
}

# nodes 'x' and weights 'w' of the Gauss-Hermite quadrature for N(0, 1)
# with 'n' nodes (as projpred): the eigenvalues of the Jacobi matrix are the
# nodes, the squared first components of the eigenvectors the weights
gauss_hermite_normal <- function(n = 10L) {
  if (n == 1L) {
    return(list(x = 0, w = 1))
  }
  i <- seq_len(n - 1L)
  jac <- matrix(0, n, n)
  jac[cbind(i, i + 1L)] <- sqrt(i)
  jac[cbind(i + 1L, i)] <- sqrt(i)
  e <- eigen(jac, symmetric = TRUE)
  list(x = e$values, w = e$vectors[1, ]^2)
}

# change the draws of a latent submodel so that its predictive distribution
# approximates the one of projpred with the lost signal
# For each draw with lost-signal SD d, the linear predictor eta (without
# offsets) becomes a + b * eta, and for cumulative, each threshold theta
# becomes a + b * theta. (a, b) minimize the KL divergence from the
# Gauss-Hermite means of the response (for cumulative: the category
# probabilities) to the means of the submodel on the data of the reference
# model. The probit link without offsets (a = 0, b = 1 / sqrt(1 + d^2)) and
# the log link of count families (a = d^2 / 2, b = 1) have exact closed
# forms; the logit link without offsets uses the probit approximation of the
# logistic function (a = 0, b = 1 / sqrt(1 + pi * d^2 / 8)). The
# 'shape' (negbinomial) or 'phi' (beta-binomial families) matches the
# variance of the integrated means; 'shape' and a shift of the intercept of
# weibull minimize the KL divergence from the integrated distribution. For
# cox, (a, b) and the coefficients of the baseline hazard minimize the KL
# divergence from the integrated distributions of the times (see
# cox_lost_draws()).
# @param draws draws of the submodel from projection_latent_draws() with the
#   distributional parameters of the reference family
# @param fit_sub the empty submodel fit (with the family of the result)
# @param family_ref the family of the reference model
# @param lost_sd the SD of the lost signal of each row of 'draws'
# @param chain the chain of each row of 'draws'
# @return a list with the new 'draws' and the vectors 'a' and 'b'
projection_lost_draws <- function(draws, fit_sub, family_ref, lost_sd,
                                  chain) {
  fam_ref <- family_ref$family
  fam_sub <- family(fit_sub)
  link <- fam_sub$link
  binary <- fam_ref %in% c("bernoulli", "binomial", "beta_binomial",
                           "zero_inflated_binomial",
                           "zero_inflated_beta_binomial")
  counts <- fam_ref %in% c("poisson", "negbinomial")
  ordinal <- is_ordinal(fam_sub)
  if (!(binary || counts || ordinal || fam_ref %in% c("weibull", "cox"))) {
    stop2("as_brmsfit() has no approximation of the lost signal for ",
          "family '", fam_ref, "'.")
  }
  ndr <- nrow(draws)
  a <- rep(0, ndr)
  b <- rep(1, ndr)
  nms <- colnames(draws)
  thres_nms <- grep("^b_Intercept\\[", nms, value = TRUE)
  # (projection_formula() gives each submodel an intercept)
  if (!ordinal && !"b_Intercept" %in% nms) {
    stop2("The latent projection has no intercept.")
  }
  # the linear predictor of the submodel, with placeholders for the
  # distributional parameters of a new family
  expected <- projection_par_names(fit_sub)
  tmp <- draws
  for (nm in setdiff(expected, nms)) {
    tmp <- cbind(tmp, 1)
    colnames(tmp)[ncol(tmp)] <- nm
  }
  fit_tmp <- fit_sub
  fit_tmp$fit <- stanfit_from_draws(tmp[, expected, drop = FALSE],
                                    chain = chain)
  eta <- posterior_linpred(fit_tmp, transform = FALSE)
  sdata <- standata(fit_sub)
  nobs <- ncol(eta)
  offs <- as.vector(sdata[["offsets"]] %||% rep(0, nobs))
  wobs <- as.vector(sdata[["weights"]] %||% rep(1, nobs))
  trials <- as.vector(sdata[["trials"]] %||% rep(1, nobs))
  gh <- gauss_hermite_normal(getOption("projpred.latent_lost_nodes", 10L))
  eps <- 1e-12
  # the closed forms of the probit link (exact) and of the logit link (the
  # probit approximation of the logistic function) scale eta including the
  # offsets, so they hold only without offsets
  scale_closed <- link %in% c("probit", "probit_approx", "logit") &&
    all(offs == 0)
  scale_factor <- function(d) {
    if (link == "logit") 1 / sqrt(1 + pi * d^2 / 8) else 1 / sqrt(1 + d^2)
  }
  log_exact <- counts && link == "log"
  # the overdispersion parameter of the reference draws (NULL if none)
  disp_nm <- switch(fam_sub$family,
    negbinomial = "shape", beta_binomial = "phi",
    zero_inflated_beta_binomial = "phi", NULL
  )
  disp_ref <- if (!is.null(disp_nm) && disp_nm %in% nms) draws[, disp_nm]
  # without the lost signal, the new families get (almost) no overdispersion
  disp <- disp_ref %||% rep(1e10, ndr)
  cat_probs <- function(th, et) {
    cdf <- inv_link(outer(-et, th, "+"), link)
    cbind(cdf, 1) - cbind(0, cdf)
  }
  # the start of the fit of (a, b): the result of the previous fitted draw
  start <- c(0, 1)
  n_failed <- 0L
  for (s in seq_len(ndr)) {
    d <- lost_sd[s]
    if (!(d > 0) || fam_ref %in% c("weibull", "cox")) {
      # (weibull and cox: after this loop)
      next
    }
    e <- eta[s, ]
    u <- e - offs
    fit_type <- NULL
    nodes <- lapply(gh$x, function(x) e + d * x)
    if (ordinal) {
      thres <- draws[s, thres_nms]
      if (scale_closed) {
        b[s] <- scale_factor(d)
        next
      }
      pbar <- Reduce(`+`, Map(function(w, x) w * cat_probs(thres, x),
                              gh$w, nodes))
      fit_type <- "ordinal"
      wt <- wobs
    } else {
      # (means outside the support, for example from the log link of a
      # binary family, are set to its bounds)
      mu_nodes <- lapply(nodes, function(x) {
        m <- inv_link(x, link)
        if (binary) pmin(pmax(m, eps), 1 - eps) else pmax(m, eps)
      })
      pbar <- Reduce(`+`, Map(`*`, gh$w, mu_nodes))
      if (binary && scale_closed) {
        b[s] <- scale_factor(d)
      } else if (log_exact) {
        # exp(eta + d^2 / 2) is the mean
        a[s] <- d^2 / 2
      } else {
        fit_type <- if (binary) "binary" else "counts"
        wt <- wobs * trials
      }
    }
    if (!is.null(fit_type)) {
      ab <- lost_signal_fit_ab(
        fit_type, u = u, offs = offs, wt = wt, pbar = pbar, link = link,
        start = start, thres = if (ordinal) thres
      )
      if (is.null(ab)) {
        # the probit approximation of the logistic function for the logit
        # link, otherwise no change
        n_failed <- n_failed + 1L
        ab <- c(0, if (link == "logit") scale_factor(d) else 1)
      } else {
        # (a result of the BFGS fallback can be far off, so it does not
        # become the next start)
        start <- if (attr(ab, "method") == "scoring") {
          as.vector(ab)
        } else {
          c(0, 1)
        }
      }
      a[s] <- ab[1]
      b[s] <- ab[2]
    }
    if (!is.null(disp_nm)) {
      disp[s] <- lost_signal_disp(
        fam_sub$family, mu_nodes = mu_nodes, w = gh$w,
        disp_ref = disp_ref[s], wobs = wobs, d = d, log_link = link == "log",
        trials = trials
      )
    }
  }
  if (n_failed > 0L) {
    warning2("The fit of the lost signal of the latent projection failed ",
             "for ", n_failed, " draw(s). These draws keep the linear ",
             "predictor of the projection (for the logit link, scaled by ",
             "the probit approximation of the logistic function).")
  }
  if (fam_ref == "cox") {
    # the slope of the linear predictor, its shift (the scale of the baseline
    # hazard) and the coefficients of the baseline hazard
    cox <- cox_lost_draws(draws, eta = eta, offs = offs, wobs = wobs,
                          lost_sd = lost_sd,
                          basis = fit_sub$basis$bhaz$basis_matrix)
    a <- cox$a
    b <- cox$b
    draws[, colnames(cox$sbhaz)] <- cox$sbhaz
  }
  # coefficients of the linear predictor (not the correlations, the simplex
  # parameters of mo() terms and the thresholds)
  is_coef <- grepl("^(b|bsp|bs|s|sds|sd|r)_", nms) & !nms %in% thres_nms &
    nms != "b_Intercept"
  draws[, is_coef] <- draws[, is_coef, drop = FALSE] * b
  if ("b_Intercept" %in% nms) {
    draws[, "b_Intercept"] <- draws[, "b_Intercept"] * b + a
  }
  if (length(thres_nms)) {
    draws[, thres_nms] <- draws[, thres_nms, drop = FALSE] * b + a
  }
  if (!is.null(disp_nm)) {
    if (disp_nm %in% nms) {
      draws[, disp_nm] <- disp
    } else {
      draws <- cbind(draws, disp)
      colnames(draws)[ncol(draws)] <- disp_nm
    }
  }
  if (fam_sub$family == "weibull") {
    # log(y) = log(scale) + G / k with a Gumbel variable G; if the KL fit
    # fails, the shape matches the variance of log(y) with the lost signal
    # and the shift keeps E log(y) (brms parameterizes weibull by the mean
    # scale * gamma(1 + 1 / k))
    k <- draws[, "shape"]
    k_new <- pi / sqrt(6 * (pi^2 / (6 * k^2) + lost_sd^2))
    euler <- -digamma(1)
    a <- (lgamma(1 + 1 / k_new) + euler / k_new) -
      (lgamma(1 + 1 / k) + euler / k)
    n_failed <- 0L
    for (s in which(lost_sd > 0)) {
      ak <- weibull_lost_kl(k[s], lost_sd[s], gh)
      if (is.null(ak)) {
        # keep the moment-match values
        n_failed <- n_failed + 1L
        next
      }
      a[s] <- ak[1]
      k_new[s] <- ak[2]
    }
    if (n_failed > 0L) {
      warning2("The fit of the lost signal of the latent projection failed ",
               "for ", n_failed, " draw(s). These draws use the 'shape' ",
               "that matches the variance of log(y).")
    }
    draws[, "b_Intercept"] <- draws[, "b_Intercept"] + a
    draws[, "shape"] <- k_new
  }
  list(draws = draws, a = a, b = b)
}

# the lost signal of Cox submodels with the log link: per draw, the slope 'b'
# of the linear predictor without the offsets, its shift 'a' (with the scale
# of the baseline hazard) and the coefficients 'sbhaz' of the baseline hazard
# (see cox_lost_objective())
# @param draws the draws of the submodel with the 'sbhaz' draws of the
#   reference draws
# @param eta the linear predictor of the submodel (draws x observations)
# @param offs the offsets
# @param wobs the observation weights
# @param lost_sd the SD of the lost signal of each row of 'draws'
# @param basis the M-spline basis of the baseline hazard
# @return a list with the vectors 'a' and 'b' and the matrix 'sbhaz'
cox_lost_draws <- function(draws, eta, offs, wobs, lost_sd, basis) {
  sb_nms <- grep("^sbhaz\\[", colnames(draws), value = TRUE)
  sbhaz <- draws[, sb_nms, drop = FALSE]
  ndr <- nrow(draws)
  a <- rep(0, ndr)
  b <- rep(1, ndr)
  grid <- cox_lost_grid(basis, n = 200L)
  # 5 nodes, not the option 'projpred.latent_lost_nodes': more nodes give
  # almost the same fit and take longer
  gh <- gauss_hermite_normal(5L)
  # without offsets, observations with similar linear predictors share one
  # representative; with offsets, the fit needs 200 x nobs matrices
  nbin <- if (all(offs == 0)) 100L else 0L
  # observations with weight 0 do not enter the KL divergence
  keep <- wobs > 0
  n_failed <- 0L
  for (s in which(lost_sd > 0)) {
    obj <- cox_lost_objective(
      sbhaz[s, ], u = eta[s, keep] - offs[keep], offs = offs[keep],
      wobs = wobs[keep], d = lost_sd[s], grid = grid, gh = gh, nbin = nbin
    )
    o <- try(optim(obj$start, obj$loss, obj$grad, method = "BFGS",
                   control = list(reltol = 1e-12, maxit = 500L)),
             silent = TRUE)
    if (is_try_error(o) || o$convergence != 0L || !all(is.finite(o$par))) {
      n_failed <- n_failed + 1L
      next
    }
    # the linear predictor b * (u - mean_u) + offs + log(sum(beta))
    beta <- exp(o$par[-1])
    b[s] <- o$par[1]
    a[s] <- log(sum(beta)) - b[s] * obj$mean_u
    sbhaz[s, ] <- beta / sum(beta)
  }
  if (n_failed > 0L) {
    warning2("The fit of the lost signal of the latent projection failed ",
             "for ", n_failed, " draw(s). These draws keep the linear ",
             "predictor of the projection and the baseline hazard of the ",
             "reference draw.")
  }
  nlist(a, b, sbhaz)
}

# a grid of 'n' intervals between the boundary knots of the baseline hazard
# 'basis' (shorter near the lower knot)
# @return a list with the M-spline and I-spline values 'M' and 'I' at the
#   midpoints of the intervals and the I-spline values 'I_br' at their limits
cox_lost_grid <- function(basis, n = 200L) {
  bounds <- attr(basis, "Boundary.knots")
  br <- bounds[1] + diff(bounds) * seq(0, 1, length.out = n + 1L)^2
  t <- (br[-1] + br[-length(br)]) / 2
  list(
    M = bhaz_basis_matrix(t, basis = basis),
    I = bhaz_basis_matrix(t, integrate = TRUE, basis = basis),
    I_br = bhaz_basis_matrix(br, integrate = TRUE, basis = basis)
  )
}

# groups of observations for cox_lost_objective(): one group per distinct
# linear predictor if there are at most 'nbin' of them, otherwise 'nbin'
# quantile bins
cox_lost_groups <- function(eta, nbin) {
  uniq <- unique(eta)
  if (length(uniq) <= nbin) {
    return(match(eta, uniq))
  }
  br <- unique(quantile(eta, seq(0, 1, length.out = nbin + 1L)))
  out <- findInterval(eta, br, rightmost.closed = TRUE, all.inside = TRUE)
  match(out, unique(out))
}

# The loss of the lost signal of one draw of a Cox submodel and its gradient.
# The submodel has the hazard exp(b * (u - mean_u) + offs) * M beta. The loss
# is the KL divergence (up to a constant) from the mixture over the lost
# signal (the Cox models with the linear predictors u + offs + d * x at the
# Gauss-Hermite nodes x and the baseline hazard 'sb') to the submodel, summed
# over the observations with their weights. The mixture gives the
# probabilities of the intervals of 'grid' and of the times beyond the upper
# knot; the submodel density is evaluated at the midpoints.
# @param sb the coefficients of the baseline hazard of the reference draw
# @param u the linear predictor without the offsets
# @param offs the offsets
# @param wobs the observation weights
# @param d the SD of the lost signal
# @param grid see cox_lost_grid()
# @param gh the Gauss-Hermite nodes and weights (gauss_hermite_normal())
# @param nbin see cox_lost_groups() (0: each observation is a group)
# @return a list with the functions 'loss' and 'grad' of c(b, log(beta)),
#   the start values 'start' (the reference draw) and 'mean_u'
cox_lost_objective <- function(sb, u, offs, wobs, d, grid, gh, nbin = 0L) {
  if (nbin > 0L) {
    grp <- cox_lost_groups(u + offs, nbin)
  } else {
    grp <- seq_along(u)
  }
  cnt <- as.vector(rowsum(wobs, grp, reorder = FALSE))
  wmean <- function(x) {
    as.vector(rowsum(wobs * x, grp, reorder = FALSE)) / cnt
  }
  u <- wmean(u)
  offs <- wmean(offs)
  eta <- u + offs
  mean_u <- sum(cnt * u) / sum(cnt)
  uc <- u - mean_u
  H_br <- drop(grid$I_br %*% sb)
  nbr <- length(H_br)
  I_ub <- grid$I_br[nbr, ]
  # P: the probabilities of the intervals (intervals x groups); S_ub: the
  # probabilities beyond the upper knot
  P <- matrix(0, nbr - 1L, length(eta))
  S_ub <- numeric(length(eta))
  for (g in seq_along(gh$x)) {
    lam <- exp(eta + d * gh$x[g])
    P <- P + gh$w[g] * (exp(-outer(H_br[-nbr], lam)) -
                          exp(-outer(H_br[-1], lam)))
    S_ub <- S_ub + gh$w[g] * exp(-lam * H_br[nbr])
  }
  W <- drop(P %*% cnt)
  mass_u <- sum(colSums(P) * uc * cnt)
  M <- grid$M
  I <- grid$I
  loss <- function(par) {
    nu <- cnt * exp(par[1] * uc + offs)
    beta <- exp(par[-1])
    -par[1] * mass_u - sum(W * log(drop(M %*% beta))) +
      sum(drop(I %*% beta) * drop(P %*% nu)) + sum(I_ub * beta) * sum(S_ub * nu)
  }
  grad <- function(par) {
    nu <- cnt * exp(par[1] * uc + offs)
    beta <- exp(par[-1])
    g_b <- -mass_u + sum(drop(I %*% beta) * drop(P %*% (nu * uc))) +
      sum(I_ub * beta) * sum(S_ub * nu * uc)
    g_beta <- -drop(crossprod(M, W / drop(M %*% beta))) +
      drop(crossprod(I, drop(P %*% nu))) + I_ub * sum(S_ub * nu)
    c(g_b, g_beta * beta)
  }
  start <- c(1, log(pmax(sb, 1e-8)) + mean_u)
  nlist(loss, grad, start, mean_u)
}

# (a, b) of one draw that minimize the KL divergence from the Gauss-Hermite
# means 'pbar' to the means of the submodel with the linear predictor
# a + b * u + offs (ordinal: the thresholds a + b * thres and the linear
# predictor b * u + offs)
# Fisher scoring with step halving needs few iterations. If it fails, BFGS
# on (a, log(b)) minimizes the same loss.
# @param type "binary" (Bernoulli loss), "counts" (Poisson loss) or
#   "ordinal" (categorical loss)
# @param u the linear predictor of the draw without offsets
# @param offs the offsets
# @param wt the weights of the observations (with the trials for "binary"
#   and "counts")
# @param pbar the integrated means (for "ordinal" the matrix of the
#   integrated category probabilities)
# @param link the link function
# @param start c(a, b) to start from
# @param thres the thresholds of the draw (only for "ordinal")
# @param maxit the maximum number of scoring iterations
# @param tol the scoring stops when the Newton decrement is below
#   tol * sum(wt)
# @return c(a, b) with the attributes "method" ("scoring" or "bfgs") and
#   "iter" (the scoring iterations), or NULL if both fits fail
lost_signal_fit_ab <- function(type, u, offs, wt, pbar, link, start,
                               thres = NULL, maxit = 50L, tol = 1e-10) {
  type <- match.arg(type, c("binary", "counts", "ordinal"))
  wt_sum <- sum(wt)
  # for binary and counts (ordinal: one threshold), a constant u identifies
  # only a + b * u, so b = 1
  # (u = eta - offsets of a submodel with only the intercept is constant
  # up to rounding)
  u_const <- isTRUE(diff(range(u)) <= 1e-10 * max(1, abs(u)))
  fix_b <- u_const && (type != "ordinal" || length(thres) == 1L)
  if (fix_b) {
    start[2] <- 1
  }
  eval_ab <- function(p, deriv = TRUE) {
    lost_signal_loss_ab(p, type, u = u, offs = offs, wt = wt, pbar = pbar,
                        link = link, thres = thres, deriv = deriv)
  }
  p <- start
  cur <- eval_ab(p)
  converged <- FALSE
  it <- 0L
  if (is.finite(cur$loss) && p[2] > 0) {
    while (it < maxit) {
      it <- it + 1L
      if (fix_b) {
        step <- c(cur$grad[1] / cur$info[1, 1], 0)
      } else {
        step <- try(solve(cur$info, cur$grad), silent = TRUE)
      }
      if (is_try_error(step) || !all(is.finite(step))) {
        break
      }
      # the Newton decrement (twice the decrease of a quadratic loss)
      # (negative only if rounding makes the information indefinite)
      dec <- sum(step * cur$grad)
      if (!(dec >= 0)) {
        break
      }
      if (dec < tol * wt_sum) {
        converged <- TRUE
        break
      }
      step_size <- 1
      cand <- NULL
      while (step_size > 1e-8) {
        p_cand <- p - step_size * step
        if (p_cand[2] > 0) {
          cand <- eval_ab(p_cand)
          # (the slack allows for rounding near the optimum)
          if (is.finite(cand$loss) &&
              cand$loss <= cur$loss + 1e-13 * (abs(cur$loss) + wt_sum)) {
            break
          }
        }
        cand <- NULL
        step_size <- step_size / 2
      }
      if (is.null(cand)) {
        break
      }
      p <- p_cand
      cur <- cand
    }
  }
  if (converged && all(is.finite(p))) {
    return(structure(p, method = "scoring", iter = it))
  }
  # BFGS on (a, log(b)) from the last valid point of the scoring
  if (!(is.finite(cur$loss) && p[2] > 0)) {
    p <- c(0, 1)
  }
  fn <- function(lp) eval_ab(c(lp[1], exp(lp[2])), deriv = FALSE)$loss
  gr <- function(lp) {
    g <- eval_ab(c(lp[1], exp(lp[2])))$grad
    c(g[1], if (fix_b) 0 else g[2] * exp(lp[2]))
  }
  o <- try(optim(c(p[1], log(p[2])), fn, gr, method = "BFGS",
                 control = list(reltol = 1e-12, maxit = 500)),
           silent = TRUE)
  if (is_try_error(o) || o$convergence != 0 || !all(is.finite(o$par))) {
    return(NULL)
  }
  structure(c(o$par[1], exp(o$par[2])), method = "bfgs", iter = it)
}

# the loss of lost_signal_fit_ab(), its gradient and its Fisher information
# at p = c(a, b), with derivatives 0 where the loss clamps the means
# @param p c(a, b)
# @param type,u,offs,wt,pbar,link,thres as in lost_signal_fit_ab()
# @param deriv also compute the gradient and the Fisher information?
# @return a list with 'loss' and, if 'deriv', 'grad' and 'info'
lost_signal_loss_ab <- function(p, type, u, offs, wt, pbar, link,
                                thres = NULL, deriv = TRUE) {
  eps <- 1e-12
  if (type == "ordinal") {
    # z = theta' - eta' with dz/da = 1 and dz/db = theta - u
    z <- outer(-(p[2] * u + offs), p[1] + p[2] * thres, "+")
    cdf <- inv_link(z, link)
    pr_raw <- cbind(cdf, 1) - cbind(0, cdf)
    pr <- pmax(pr_raw, eps)
    loss <- -sum(wt * pbar * log(pr))
    if (!deriv) {
      return(list(loss = loss))
    }
    dens <- dinv_link(z, link)
    dens_b <- dens * outer(-u, thres, "+")
    da <- cbind(dens, 0) - cbind(0, dens)
    db <- cbind(dens_b, 0) - cbind(0, dens_b)
    q <- wt / pr * (pr_raw > eps)
    r <- q * pbar
    grad <- -c(sum(r * da), sum(r * db))
    iab <- sum(q * da * db)
    info <- matrix(c(sum(q * da^2), iab, iab, sum(q * db^2)), 2)
  } else {
    eta <- p[1] + p[2] * u + offs
    m_raw <- inv_link(eta, link)
    if (type == "binary") {
      m <- pmin(pmax(m_raw, eps), 1 - eps)
      loss <- -sum(wt * (pbar * log(m) + (1 - pbar) * log1p(-m)))
      v <- m * (1 - m)
    } else {
      m <- pmax(m_raw, eps)
      loss <- sum(wt * (m - pbar * log(m)))
      v <- m
    }
    if (!deriv) {
      return(list(loss = loss))
    }
    dens <- dinv_link(eta, link) * (m == m_raw)
    r <- wt * (m - pbar) / v * dens
    q <- wt * dens^2 / v
    grad <- c(sum(r), sum(r * u))
    iab <- sum(q * u)
    info <- matrix(c(sum(q), iab, iab, sum(q * u^2)), 2)
  }
  list(loss = loss, grad = grad, info = info)
}

# derivative of the inverse link function
# @param x an array of arbitrary dimension
# @param link a character string defining the link
dinv_link <- function(x, link) {
  switch(link,
    identity = x * 0 + 1,
    log = exp(x),
    sqrt = 2 * x,
    logit = {
      m <- inv_logit(x)
      m * (1 - m)
    },
    probit = dnorm(x),
    probit_approx = dnorm(x),
    cauchit = dcauchy(x),
    cloglog = exp(x - exp(x)),
    softplus = inv_logit(x),
    squareplus = (1 + x / sqrt(x^2 + 4)) / 2,
    softit = inv_logit(x) / (1 + log1p_exp(x))^2,
    stop2("Link '", link, "' is not supported.")
  )
}

# shift 'a' of the log mean and shape 'k' of the weibull distribution that
# minimize the KL divergence from the mixture over the Gauss-Hermite nodes of
# weibull distributions with the log means eta + d * x and shape 'k_ref'
# The KL divergence needs only E log(y) and E y^k of the components:
# log(lambda) - euler / k_ref and lambda^k * gamma(1 + k / k_ref), with the
# scale lambda = exp(eta + d * x) / gamma(1 + 1 / k_ref). The lost signal
# shifts log(y) by the same amount for each observation, so the optimum
# depends only on 'k_ref' and 'd', not on eta: for a given k, the optimal
# shift is a = log(T) / k with T = E (y / lambda_0)^k and
# lambda_0 = exp(eta) / gamma(1 + 1 / k), and k needs a one-dimensional
# search.
# @param k_ref the shape of the reference draw
# @param d the SD of the lost signal
# @param gh the Gauss-Hermite nodes and weights (gauss_hermite_normal())
# @return c(a, k), or NULL if the optimization fails
weibull_lost_kl <- function(k_ref, d, gh) {
  euler <- -digamma(1)
  lg_ref <- lgamma(1 + 1 / k_ref)
  # the shift and the KL divergence (up to a constant) for log(k)
  fit_k <- function(lk) {
    k <- exp(lk)
    lg <- lgamma(1 + 1 / k)
    # log(T): log-sum-exp over the nodes of log(y / lambda_0) * k
    z <- k * (d * gh$x - lg_ref + lg) + log(gh$w)
    log_t <- max(z) + log(sum(exp(z - max(z)))) + lgamma(1 + k / k_ref)
    a <- log_t / k
    # E log(y) - log(lambda_new) and -log(lambda_new) without eta
    e_diff <- -lg_ref - euler / k_ref + lg - a
    list(a = a, loss = -(log(k) + lg - a + (k - 1) * e_diff - 1))
  }
  # (the interval contains the shape that matches the variance of log(y);
  # an optimum at an edge of the interval counts as a failure)
  k_mm <- pi / sqrt(6 * (pi^2 / (6 * k_ref^2) + d^2))
  lim <- c(log(k_mm) - 5, log(k_ref) + 1)
  o <- try(optimize(function(lk) fit_k(lk)$loss, lim, tol = 1e-10),
           silent = TRUE)
  if (is_try_error(o) || !is.finite(o$objective) ||
      min(abs(o$minimum - lim)) < 1e-6) {
    return(NULL)
  }
  c(fit_k(o$minimum)$a, exp(o$minimum))
}

# overdispersion parameter of one draw of the submodel: 'shape' of
# negbinomial or 'phi' of the beta-binomial families that matches the
# variance V of the means at the Gauss-Hermite nodes (the variance that the
# lost signal adds), as a ratio of sums over the observations
# For negbinomial, 1 / shape = 1 / shape_ref + (1 + 1 / shape_ref) * r with
# r = sum(V) / sum(pbar^2) (exactly exp(d^2) - 1 for the log link; for
# other links an approximation, because the submodel mean is not exactly
# pbar). For the beta-binomial families, rho = 1 / (1 + phi) is
# rho_ref + (1 - rho_ref) * r with r = sum(V) / sum(pbar * (1 - pbar)).
# The sums have the observation weights; for the beta-binomial families
# also n * (n - 1) with the trials n, because 'phi' changes the variance of
# the counts by this factor (observations with one trial have no weight).
# @param family_sub the family name of the submodel
# @param mu_nodes list of the means at the Gauss-Hermite nodes (inside the
#   support of the family)
# @param w the Gauss-Hermite weights
# @param disp_ref the parameter of the reference draw (NULL for poisson and
#   binomial)
# @param wobs the observation weights
# @param d the SD of the lost signal
# @param log_link does the family have the log link?
# @param trials the numbers of trials (beta-binomial families only)
lost_signal_disp <- function(family_sub, mu_nodes, w, disp_ref, wobs, d,
                             log_link, trials = NULL) {
  eps <- 1e-12
  pbar <- Reduce(`+`, Map(`*`, w, mu_nodes))
  vbar <- pmax(Reduce(`+`, Map(function(wj, m) wj * m^2, w, mu_nodes)) -
                 pbar^2, 0)
  if (family_sub == "negbinomial") {
    inv_ref <- if (is.null(disp_ref)) 0 else 1 / disp_ref
    r <- if (log_link) {
      expm1(d^2)
    } else {
      sum(wobs * vbar) / sum(wobs * pmax(pbar, eps)^2)
    }
    return(1 / max(inv_ref + (1 + inv_ref) * r, 1e-10))
  }
  rho_ref <- if (is.null(disp_ref)) 0 else 1 / (1 + disp_ref)
  wt <- wobs
  if (!is.null(trials) && any(trials > 1)) {
    wt <- wobs * trials * (trials - 1)
  }
  r <- sum(wt * vbar) / sum(wt * pmax(pbar * (1 - pbar), eps))
  rho <- min(max(rho_ref + (1 - rho_ref) * r, 1e-10), 1 - 1e-10)
  1 / rho - 1
}

# formula of the submodel of a projection
# @param fml_ref formula of the reference model
# @param pred_terms predictor terms of the projection
# @param family_name name of the family
projection_formula <- function(fml_ref, pred_terms, family_name) {
  lhs <- deparse0(fml_ref[[2]])
  # merge the group terms of one grouping factor as projpred does, for
  # example '(1 | g) + (x1 | g)' into '(x1 | g)'
  # TODO: replace the projpred internals with an exported projpred function
  rhs_flat <- projpred:::flatten_formula(
    projpred:::make_formula(c("1", pred_terms)),
    duplicates = FALSE
  )
  rhs <- deparse0(rhs_flat[[length(rhs_flat)]])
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

# stop if a factor, character or logical variable of a '||' term of the
# submodel has another number of columns than in the '||' term of the
# reference model with this variable: projpred fits the columns of the
# reference model term (without the first level if that term has the
# group-level intercept), and brms codes the submodel term
# @param fml_ref formula of the reference model
# @param fml_sub formula of the submodel
# @param data data of the reference model fit
check_projection_double_bar <- function(fml_ref, fml_sub, data) {
  bar_terms <- function(formula) {
    re_terms <- get_re_terms(formula, brackets = FALSE)
    out <- re_parts(re_terms)
    out$term <- get_re_terms(formula)
    out$rhs <- trimws(out$rhs)
    out[trimws(out$mid) == "||", , drop = FALSE]
  }
  # number of model matrix columns of each variable of 'lhs' with levels
  # (only a variable that is a term of its own has indicator columns in
  # projpred)
  level_cols <- function(lhs) {
    fml <- str2formula(lhs)
    labs <- attr(terms(fml), "term.labels")
    vars <- labs[labs %in% names(data)]
    vars <- vars[vapply(data[vars], is_like_factor, logical(1))]
    if (!length(vars)) {
      return(integer(0))
    }
    col_terms <- attr(model.matrix(fml, data = data), "assign")
    setNames(ulapply(vars, function(v) sum(col_terms == match(v, labs))),
             vars)
  }
  bars_sub <- bar_terms(fml_sub)
  if (!nrow(bars_sub)) {
    return(invisible(NULL))
  }
  bars_ref <- bar_terms(fml_ref)
  for (i in seq_rows(bars_sub)) {
    ncols_sub <- level_cols(bars_sub$lhs[i])
    group <- bars_sub$rhs[i]
    for (j in which(bars_ref$rhs == group)) {
      ncols_ref <- level_cols(bars_ref$lhs[j])
      vars <- intersect(names(ncols_sub), names(ncols_ref))
      bad <- vars[ncols_sub[vars] != ncols_ref[vars]]
      if (!length(bad)) {
        next
      }
      var_bad <- bad[1]
      term_sub <- bars_sub$term[i]
      term_ref <- bars_ref$term[j]
      n_sub <- ncols_sub[[var_bad]]
      n_ref <- ncols_ref[[var_bad]]
      add_intercept <- !has_intercept(str2formula(bars_sub$lhs[i])) &&
        has_intercept(str2formula(bars_ref$lhs[j]))
      stop2("The group-level term '{term_sub}' of the submodel and the term ",
            "'{term_ref}' of the reference model have different numbers of ",
            "columns for '{var_bad}' ({n_sub} and {n_ref}). This case is ",
            "not supported.",
            str_if(add_intercept,
                   " Use 'predictor_terms' that include '(1 || {group})'."))
    }
  }
  invisible(NULL)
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
    stop2("The reference model fit has no stored basis for the smooth ",
          "term(s) ", collapse_comma(names(sm_sub)[is.na(idx)]), ".")
  }
  fit_sub$basis$dpars$mu$sm <- setNames(sm_ref[idx], names(sm_sub))
  fit_sub
}

# the M-spline basis of the baseline hazard of the Cox reference model 'fit':
# the stored basis (brms 2.23.0 stored it with the predictor terms), or, as in
# data_bhaz(), the basis of the data of the fit with the defaults of its brms
# version
projection_bhaz_basis <- function(fit) {
  out <- fit$basis$bhaz$basis_matrix %||%
    fit$basis$dpars$mu$bhaz$basis_matrix
  if (is.null(out)) {
    old_opts <- options(.brmsfit_version = fit$version$brms)
    on.exit(options(old_opts))
    bterms <- brmsterms(formula(fit))
    out <- bhaz_basis(bterms, data = fit$data,
                      args = family_info(bterms, "bhaz")$args)
  }
  out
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
          "mgcv basis, not in the basis of brms (see the warnings of ",
          "projpred). This happens with projpred versions that do not give ",
          "the brms basis, and if projpred cannot match the basis of the ",
          "reference model fit (for example with user-specified knots).")
  }
  missing_nms <- setdiff(sm_expected, nms)
  if (length(missing_nms)) {
    stop2("projpred gave no projected draws for the smooth term ",
          "parameter(s) ", collapse_comma(missing_nms), " (see the ",
          "warnings of projpred). For example, projpred gives no SDs for a ",
          "smooth term that overlaps another one (t2(x, z) next to s(x)).")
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
projection_par_names <- function(fit) {
  sdata <- standata(fit)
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
  spf <- frame_sp(brmsterms(formula(fit))$dpars$mu, fit$data)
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
  smf <- frame_sm(brmsterms(formula(fit))$dpars$mu, fit$data)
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
  # distributional terms); the categorical and ordinal families have none
  # ('disc' of the ordinal families is fixed)
  family <- family(fit)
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
# parameters 'bsp_<coef>' and 'simo_<coef>1[k]' of the submodel 'fit_sub'.
# projpred gives one coefficient per level above the first, named by the
# level (for example 'b_mo(x)2' for the value 2 of an integer 'x' with
# minimum 1). For a monotonic spline ('degree' 1 or 2), projpred gives one
# coefficient per basis function, named 1, ..., D. With b = sum(beta) / D
# and simo = beta / sum(beta), b * D * simo equals beta.
# @param draws projected draws with the names of projpred
projection_mo_draws <- function(draws, fit_sub) {
  nms <- colnames(draws)
  # brms removes the whitespace from the names of special terms
  nms_b <- rm_wsp(sub("^b_", "", nms))
  is_mo <- grepl("^b_", nms) & grepl("(^|[^[:alnum:]_.])mo\\(", nms_b)
  spf <- frame_sp(brmsterms(formula(fit_sub))$dpars$mu, fit_sub$data)
  if (!has_rows(spf)) {
    if (any(is_mo)) {
      stop2("The projected draws have coefficients of mo() terms that the ",
            "brms submodel does not have: ", collapse_comma(nms[is_mo]), ".")
    }
    return(draws)
  }
  # terms with the same 'id' share a simplex in brms, but not in projpred
  ids <- na.omit(unlist(spf$ids_mo))
  if (anyDuplicated(ids)) {
    stop2("mo() terms with the same 'id' are not supported: ",
          collapse_comma(unique(ids[duplicated(ids)])), ".")
  }
  simo_coef <- get_simo_labels(spf)
  parts <- lapply(strsplit(nms_b, ":", fixed = TRUE), sort)
  used <- rep(FALSE, length(nms))
  out <- vector("list", nrow(spf))
  outside <- FALSE
  for (i in seq_rows(spf)) {
    call <- spf$calls_mo[[i]]
    if (length(call) != 1L) {
      stop2("Terms with more than one mo() call are not supported: ",
            spf$term[i], ".")
    }
    # the levels above the first, as in get_mo_values(), or the columns
    # 1, ..., D of the basis of a monotonic spline ('degree' 1 or 2)
    term <- get_sp_term(call)
    x <- eval2(term$term, fit_sub$data)
    if (isTRUE(term$degree > 0L)) {
      lvls <- seq_len(attr(get_mo_values(term, fit_sub$data), "max"))
    } else if (is.ordered(x)) {
      lvls <- levels(x)[-1]
    } else {
      lvls <- min(x) + seq_len(max(x) - min(x))
    }
    lvls <- rm_wsp(as.character(lvls))
    call_ws <- rm_wsp(call)
    term_parts <- rm_wsp(strsplit(spf$term[i], ":", fixed = TRUE)[[1]])
    is_call <- term_parts == call_ws
    # the column of each level, in the order of the levels (projpred gives
    # no level in the name if there are only two levels)
    cols <- vapply(lvls, function(l) {
      p <- term_parts
      p[is_call] <- paste0(call_ws, l)
      p_two <- term_parts
      is_col <- vapply(parts, function(q) {
        identical(q, sort(p)) ||
          length(lvls) == 1L && identical(q, sort(p_two))
      }, logical(1))
      j <- which(is_mo & is_col)
      if (length(j) != 1L) {
        stop2("The projected draws have no coefficient for the value '", l,
              "' of the mo() term '", spf$term[i], "'. Coefficients of ",
              "mo() terms: ", collapse_comma(nms[is_mo]), ".")
      }
      j
    }, integer(1))
    used[cols] <- TRUE
    D <- length(cols)
    beta <- draws[, cols, drop = FALSE]
    if (anyNA(beta)) {
      stop2("The projected coefficients of the mo() term '", spf$term[i],
            "' contain NA.")
    }
    beta_sum <- rowSums(beta)
    all_zero <- rowSums(beta != 0) == 0
    simo <- beta / beta_sum
    # all coefficients 0: the predictions do not depend on 'simo'
    simo[all_zero, ] <- 1 / D
    if (!all(is.finite(simo))) {
      stop2("The projected coefficients of the mo() term '", spf$term[i],
            "' sum to zero in a draw, so the term has no brms ",
            "parametrization.")
    }
    outside <- outside || any(simo < 0)
    colnames(simo) <- paste0(
      "simo_", simo_coef[spf$Imo[[i]]], "[", seq_len(D), "]"
    )
    bsp <- matrix(beta_sum / D, ncol = 1L,
                  dimnames = list(NULL, paste0("bsp_", spf$coef[i])))
    out[[i]] <- cbind(bsp, simo)
  }
  if (any(is_mo & !used)) {
    stop2("The projected draws have coefficients of mo() terms that the ",
          "brms submodel does not have: ",
          collapse_comma(nms[is_mo & !used]), ".")
  }
  if (outside) {
    message("The projection of a mo() term is not monotonic (projpred ",
            "projects without the monotonicity constraint with ",
            "options(projpred.mo_monotone = FALSE) and, in some versions, ",
            "by default for reference models with smooth terms), so 'simo' ",
            "parameters of the submodel are outside the simplex. The ",
            "predictions are those of the projection.")
  }
  cbind(draws[, !is_mo, drop = FALSE], do.call(cbind, out))
}

# rename population-level columns from model.matrix() names to brms names
# for example "I(x^2)" becomes "IxE2"
rename_projection_b <- function(nms) {
  is_b <- grepl("^b_", nms) & !grepl("^b_Intercept\\[", nms)
  nms[is_b] <- paste0("b_", rename(sub("^b_", "", nms[is_b])))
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
  if (is.null(cl_ref) || is.null(n_prj)) {
    stop2("The projection has no 'cl_ref' or 'nprjdraws' element.")
  }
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
  # relative_eff() gives NA for a constant column; use 1, as loo::psis() does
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
  # the tail length of the Pareto smoothing uses r_eff = 1 (as projpred);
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
  stop2(what, " is not available for a 'brmsfit_projection' ",
        "(a fit with projected draws).", call = call)
}

# stop if 'x' is a brmsfit_projection
stop_if_projection <- function(x, what) {
  if (is.brmsfit_projection(x)) {
    stop_projection(what, call = rlang::caller_call())
  }
  invisible(x)
}

# the stored LOO of a brmsfit_projection: the 'loo' criterion or, if the
# validated elpd is a 'loo_subsample' or 'kfold' criterion, the LOO without
# validated search (with a message that names the validated criterion)
# @param save_psis no message (the calls of loo_predict() and the LOO-PIT)?
#   The warnings stay.
projection_stored_loo <- function(x, save_psis = FALSE) {
  # [[ ]] without partial matching ('loo' would match 'loo_subsample' or
  # 'loo_warnings')
  out <- x$criteria[["loo"]]
  if (!is.null(out)) {
    return(out)
  }
  out <- x$projpred[["loo"]]
  if (is.null(out)) {
    stop2("No stored LOO; use as_brmsfit(loo = TRUE).")
  }
  if (!isTRUE(save_psis)) {
    crit <- intersect(c("loo_subsample", "kfold"), names(x$criteria))
    message(
      "This LOO does not include the selection of the predictor terms.",
      str_if(length(crit), paste0(
        " The validated elpd is the stored '", crit[1], "' criterion; ",
        crit[1], "() returns it."
      ))
    )
  }
  # the Pareto k warnings of this LOO, as loo() of a brmsfit gives them
  for (w in x$projpred$loo_warnings) {
    warning2(w)
  }
  out
}

# the LOO without validated search of a brmsfit_projection
# @return with a validated elpd, the stored LOO without validated search,
#   with the stored Pareto k warnings at each call (as
#   projection_stored_loo()); without a validated elpd, the 'loo' criterion
#   (as_brmsfit() gave its warnings)
projection_loo_no_validated_search <- function(x) {
  out <- x$projpred[["loo"]]
  if (is.null(out)) {
    out <- x$criteria[["loo"]]
    if (is.null(out) || inherits(out, "projpred_loo")) {
      stop2("No stored LOO without validated search; run ",
            "as_brmsfit(loo = TRUE) again.")
    }
    return(out)
  }
  if ("psis_object" %in% names(out) && is.null(out$psis_object)) {
    # the 'loo' criterion holds the importance-sampling object
    out["psis_object"] <- list(x$criteria[["loo"]]$psis_object)
  }
  for (w in x$projpred$loo_warnings) {
    warning2(w)
  }
  out
}

# loo() returns the stored LOO object, with its importance-sampling object,
# so that loo_predict(), loo_epred(), loo_linpred() and the LOO-PIT (which
# call loo(save_psis = TRUE)) use the reference ratios; 'validated = FALSE'
# returns the LOO without validated search
#' @export
loo.brmsfit_projection <- function(x, ..., save_psis = FALSE,
                                   moment_match = FALSE, reloo = FALSE,
                                   newdata = NULL, resp = NULL,
                                   validated = TRUE) {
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
  validated <- as_one_logical(validated)
  if (validated) {
    out <- projection_stored_loo(x, save_psis = save_psis)
  } else {
    out <- projection_loo_no_validated_search(x)
  }
  if (isTRUE(save_psis) && is.null(out$psis_object)) {
    stop2("The stored LOO uses standard importance sampling (few draws), ",
          "so loo_predict(), loo_epred(), loo_linpred() and the LOO-PIT ",
          "are not available. Use more projected draws.")
  }
  out
}

# add_criterion(): the stored criteria, "bayes_R2" (valid for projected
# draws) and "loo" (if the 'loo' criterion is missing, loo() gives the LOO
# without validated search with a message, as loo() computes the LOO of a
# brmsfit); other criteria stop
#' @export
add_criterion.brmsfit_projection <- function(x, criterion, ...) {
  ok <- c(names(x$criteria), str_if(!is.null(x$projpred[["loo"]]), "loo"),
          "bayes_R2", "R2")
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

# kfold() returns the stored 'kfold' criterion (the validated elpd), as for a
# brmsfit with this criterion; it cannot compute new results
#' @export
kfold.brmsfit_projection <- function(x, ..., model_names = NULL) {
  # other named arguments (for example 'K' or 'folds') need new results
  arg_nms <- setdiff(names(match.call())[-1],
                     c("", "x", "compare", "model_names"))
  if (is.null(x$criteria$kfold) || length(arg_nms)) {
    stop_projection("kfold() other than the stored 'kfold' criterion")
  }
  # the names of the models in the call of the user
  if (is.null(model_names)) {
    model_names <- names(split_dots(x, ...)$models)
  }
  kfold.brmsfit(x, ..., model_names = model_names)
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

# loo_subsample() returns the stored 'loo_subsample' criterion (the validated
# elpd), as for a brmsfit with this criterion; it cannot compute new results.
# As loo_subsample.brmsfit() with a stored criterion, it ignores arguments
# such as 'observations'.
#' @export
loo_subsample.brmsfit_projection <- function(x, ..., model_names = NULL) {
  if (is.null(x$criteria$loo_subsample)) {
    stop_projection(
      "loo_subsample() without a stored 'loo_subsample' criterion"
    )
  }
  # the names of the models in the call of the user
  if (is.null(model_names)) {
    model_names <- names(split_dots(x, ...)$models)
  }
  loo_subsample.brmsfit(x, ..., model_names = model_names)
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
