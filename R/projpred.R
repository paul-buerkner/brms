#' Projection Predictive Variable Selection: Get Reference Model
#'
#' The \code{get_refmodel.brmsfit} method can be used to create the reference
#' model structure which is needed by the \pkg{projpred} package for performing
#' a projection predictive variable selection. This method is called
#' automatically when performing variable selection via
#' \code{\link[projpred:varsel]{varsel}} or
#' \code{\link[projpred:cv_varsel]{cv_varsel}}, so you will rarely need to call
#' it manually yourself.
#'
#' @inheritParams posterior_predict.brmsfit
#' @param cvfun Optional cross-validation function
#' (see \code{\link[projpred:get_refmodel]{get_refmodel}} for details).
#' If \code{NULL} (the default), \code{cvfun} is defined internally
#' based on \code{\link{kfold.brmsfit}}.
#' @param dis Passed to argument \code{dis} of
#'   \code{\link[projpred:init_refmodel]{init_refmodel}}, but leave this at
#'   \code{NULL} unless \pkg{projpred} complains about it.
#' @param latent See argument \code{latent} of
#'   \code{\link[projpred:extend_family]{extend_family}}. Setting this to
#'   \code{TRUE} requires a \pkg{projpred} version >= 2.10.0. For some
#'   families, \pkg{brms} defines the functions for response-scale analyses
#'   (see 'Details').
#' @param brms_seed A seed used to infer seeds for \code{\link{kfold.brmsfit}}
#'   and for sampling group-level effects for new levels (in multilevel models).
#'   If \code{NULL}, then \code{\link{set.seed}} is not called at all. If not
#'   \code{NULL}, then the pseudorandom number generator (PRNG) state is reset
#'   (to the state before calling this function) upon exiting this function.
#' @param cvrefbuilder Optional function that creates the reference model for
#'   one fold of \eqn{K}-fold cross-validation
#'   (see \code{\link[projpred:init_refmodel]{init_refmodel}} for details).
#'   If \code{NULL} (the default), \code{cvrefbuilder} is defined internally
#'   and calls \code{get_refmodel} with the arguments of the original call.
#'   A custom function is needed, for example, if the reference model uses
#'   functions that depend on the posterior draws (see
#'   \code{\link[projpred:extend_family]{extend_family}}). It gets only the
#'   fold-wise fit, so set the other arguments of \code{get_refmodel} inside
#'   it.
#' @param ... Further arguments passed to
#' \code{\link[projpred:init_refmodel]{init_refmodel}}.
#'
#' @details The \code{extract_model_data} function used internally by
#'   \code{get_refmodel.brmsfit} ignores arguments \code{wrhs} and \code{orhs}
#'   (a warning is thrown if these are non-\code{NULL}). For example, arguments
#'   \code{weightsnew} and \code{offsetnew} of
#'   \code{\link[projpred:proj_linpred]{proj_linpred}},
#'   \code{\link[projpred:proj_predict]{proj_predict}}, and
#'   \code{\link[projpred:predict.refmodel]{predict.refmodel}} are passed to
#'   \code{wrhs} and \code{orhs}, respectively.
#'
#'   With \code{latent = TRUE}, \pkg{brms} defines the functions for
#'   response-scale analyses (see the latent-projection vignette of
#'   \pkg{projpred}) for the families \code{gaussian}, \code{bernoulli},
#'   \code{binomial}, \code{poisson}, \code{negbinomial}, \code{weibull},
#'   \code{lognormal}, \code{cox}, \code{beta_binomial},
#'   \code{zero_inflated_binomial}, and \code{zero_inflated_beta_binomial}.
#'   These functions support the addition terms \code{cens} (except interval
#'   censoring), \code{trunc} (with the same bounds for all observations; not
#'   for the \code{cox}, beta-binomial, and zero-inflated families), and
#'   \code{trials}. For \code{binomial} models with one trial per observation
#'   and without \code{cens} and \code{trunc}, and for \code{poisson} and
#'   \code{bernoulli} models without addition terms, \pkg{projpred} defines
#'   the functions instead. For other families and addition terms, \pkg{brms}
#'   gives a warning, and the response-scale results are \code{NA} or not
#'   valid. For \code{binomial} models, it gives an error instead, unless the
#'   user passes all of \code{latent_ilink}, \code{latent_ll_oscale}, and
#'   \code{latent_ppd_oscale}.
#'
#'   For \code{cox} models, the baseline hazard must be the same for all
#'   observations (no argument \code{gr} in \code{bhaz}). \pkg{projpred} does
#'   not get the mean event times of \code{cox} models. Thus the
#'   response-scale predictions (for example of
#'   \code{\link[projpred:proj_linpred]{proj_linpred}}) are relative hazards.
#'   The response-scale performance statistics other than the ELPD, MLPD, and
#'   GMPD compare the response values with these relative hazards. The time
#'   of a new observation, for example of a held-out observation in
#'   \eqn{K}-fold cross-validation, can be outside the boundary knots of the
#'   baseline hazard. The baseline hazard is zero before the lower boundary
#'   knot, so an event there has a log-likelihood of \code{-Inf}. After the
#'   upper boundary knot, the baseline hazard follows argument \code{tail} of
#'   \code{bhaz}.
#'
#'   With \code{latent = FALSE}, \pkg{projpred} ignores the addition terms
#'   \code{se}, \code{mi} (with argument \code{sdy}), \code{trunc},
#'   \code{cens}, and \code{rate}, and \pkg{brms} gives a warning. Models with
#'   \code{se(sigma = FALSE)} and \code{latent = FALSE} and models with missing
#'   response values (\code{mi()}) give an error.
#'
#' @return A \code{refmodel} object to be used in conjunction with the
#'   \pkg{projpred} package.
#'
#' @examples
#' \dontrun{
#' # fit a simple model
#' fit <- brm(count ~ zAge + zBase * Trt,
#'            data = epilepsy, family = poisson())
#' summary(fit)
#'
#' # The following code requires the 'projpred' package to be installed:
#' library(projpred)
#'
#' # perform variable selection without cross-validation
#' vs <- varsel(fit)
#' summary(vs)
#' plot(vs)
#'
#' # perform variable selection with cross-validation
#' cv_vs <- cv_varsel(fit)
#' summary(cv_vs)
#' plot(cv_vs)
#' }
#' @exportS3Method projpred::get_refmodel brmsfit
get_refmodel.brmsfit <- function(object, newdata = NULL, resp = NULL,
                                 cvfun = NULL, dis = NULL, latent = FALSE,
                                 brms_seed = NULL, cvrefbuilder = NULL, ...) {
  require_package("projpred")
  object <- restructure(object)
  stopifnot_resp(object, resp)
  resp <- validate_resp(resp, object, multiple = FALSE)
  formula <- formula(object)
  if (!is.null(resp)) {
    formula <- formula$forms[[resp]]
  }

  # Infer "sub-seeds":
  if (exists(".Random.seed", envir = .GlobalEnv)) {
    rng_state_old <- get(".Random.seed", envir = .GlobalEnv)
  }
  if (!is.null(brms_seed)) {
    if (exists(".Random.seed", envir = .GlobalEnv)) {
      on.exit(assign(".Random.seed", rng_state_old, envir = .GlobalEnv))
    }
    set.seed(brms_seed)
  }
  kfold_seed <- sample.int(.Machine$integer.max, 1)
  refprd_seed <- sample.int(.Machine$integer.max, 1)

  # prepare the family object for use in projpred
  family <- family(object, resp = resp)
  family_name <- family$family
  if (family$family == "bernoulli") {
    family$family <- "binomial"
  } else if (family$family == "gamma") {
    family$family <- "Gamma"
  } else if (family$family == "beta") {
    family$family <- "Beta"
  }
  aug_data <- (is_categorical(family) || is_ordinal(family)) && !latent
  # For the augmented-data and the latent approach, do not re-define the family
  # to preserve family-specific extra arguments ("extra" meaning "additionally
  # to `link`") like `refcat` and `thresholds` (see ?brmsfamily):
  if (!aug_data && !latent) {
    family <- get(family$family, mode = "function")(link = family$link)
  }

  # check if the model is supported by projpred
  bterms <- brmsterms(formula)
  if (length(bterms$dpars) > 1L && !conv_cats_dpars(family)) {
    stop2("Projpred does not support distributional models.")
  }
  if (conv_cats_dpars(family) && length(formula$pforms)) {
    stop2("Projpred does not support category-specific formulas.")
  }
  if (length(bterms$nlpars) > 0L) {
    stop2("Projpred does not support non-linear models.")
  }
  # get_effect() checks the terms of all dpars: if conv_cats_dpars(family),
  # the dpars are 'mu<category>' (no 'mu'); other dpars stopped above
  not_ok_term_types <- setdiff(
    all_term_types(), c("fe", "re", "offset", "sm", "sp")
  )
  has_not_ok <- ulapply(not_ok_term_types, function(t) {
    length(get_effect(bterms, target = t)) > 0L
  })
  if (any(has_not_ok)) {
    stop2("Projpred only supports standard multilevel, smoothing, and ",
          "monotonic terms as well as offsets.")
  }
  sp_terms <- get_effect(bterms, target = "sp")
  if (length(sp_terms)) {
    # 'sp' terms are mo(), me(), and mi() terms (see terms_sp())
    uni_me <- ulapply(sp_terms, attr, "uni_me")
    uni_mi <- ulapply(sp_terms, attr, "uni_mi")
    if (length(uni_me) || length(uni_mi)) {
      stop2("Projpred does not support me() or mi() terms.")
    }
    # check for the feature instead of a version number, so that development
    # versions of projpred with mo() support also work
    if (!"mo_effects" %in% getNamespaceExports("projpred")) {
      stop2("Monotonic terms need a version of projpred that supports them. ",
            "Please update package 'projpred'.")
    }
  }

  # projpred does not impute missing responses
  if (is.formula(bterms$adforms$mi)) {
    y <- model.response(model.frame(bterms$respform, object$data,
                                    na.action = na.pass))
    if (anyNA(y)) {
      stop2("Projpred does not support missing response values ",
            "(addition argument 'mi').")
    }
  }
  # the traditional projection has no submodel with a fixed SD per observation
  if (!latent && no_sigma(bterms)) {
    stop2("Projpred does not support addition argument 'se' with ",
          "'sigma = FALSE' if 'latent = FALSE'.")
  }

  # the unique numbers of trials of the fit, for the families with
  # 'trials = TRUE' in latent_oscale_families(); only the response-scale
  # functions use them, so projpred gets observation weights of 1
  trials_fit <- NULL
  # the number of trials of the response-scale functions of brms, which new
  # data must have (NULL if the family does not use the numbers of trials, if
  # brms does not define these functions, or if projpred passes the numbers
  # of trials of each observation)
  trials_oscale <- NULL
  # formula of the numbers of trials of each observation, which projpred
  # passes to the response-scale functions (projpred versions with argument
  # 'latent_oscale_vars' of extend_family())
  trials_var <- NULL
  if (latent) {
    # brms adds its functions only if the user passes none of these arguments
    oscale_args <- c("latent_ilink", "latent_ll_oscale", "latent_ppd_oscale",
                     "latent_epred", "latent_y_unqs", "latent_oscale_vars")
    user_oscale <- any(oscale_args %in% names(list(...)))
    # the latent projection of projpred does not support observation weights
    mdata <- .extract_model_data(object, resp = resp, extract_y = FALSE)
    # binomial models with one trial per observation and without 'cens' and
    # 'trunc' use the functions of projpred (which ignore 'cens' and 'trunc')
    binom_ad <- c("cens", "trunc")
    binom_ad <- any(ulapply(bterms$adforms[binom_ad], is.formula))
    binom_one <- family_name == "binomial" && !binom_ad &&
      isTRUE(all((object$brms_latent_trials %||% mdata$weights) == 1))
    if (latent_uses_trials(family_name) && !binom_one) {
      # K-fold refits take the numbers of trials from the full fit (see
      # 'cvrefbuilder' below), so that all folds use the same functions
      trials_fit <- object$brms_latent_trials %||% unique(mdata$weights)
      # with observation weights of 1, the binomial functions of projpred
      # would use one trial per observation and ignore 'cens' and 'trunc',
      # so these binomial models need all response-scale functions from brms
      # or from the user
      binom_hint <- paste0(
        "Pass all of 'latent_ilink', 'latent_ll_oscale', and ",
        "'latent_ppd_oscale' via '...' (see ?projpred::extend_family)."
      )
      if (!user_oscale) {
        trials_expr <- get_ad_expr(bterms, "trials", "trials")
        if (!is.null(trials_expr) && projpred_has_oscale_vars()) {
          trials_var <- str2formula(
            paste0("I(", trials_expr, ")"),
            env = environment(bterms$adforms$trials)
          )
        }
        unsupported <- latent_oscale_unsupported(
          family_name, bterms, data = object$data, trials = trials_fit,
          trials_var = trials_var
        )
        if (is.null(unsupported)) {
          if (is.null(trials_var)) {
            trials_oscale <- trials_fit
          }
        } else if (family_name == "binomial") {
          stop2("brms has no response-scale functions of the latent ",
                "projection for family 'binomial' with ", unsupported, ". ",
                binom_hint)
        }
      } else if (family_name == "binomial") {
        binom_funs <- c("latent_ilink", "latent_ll_oscale",
                        "latent_ppd_oscale")
        if (!all(binom_funs %in% names(list(...)))) {
          stop2("brms does not add its response-scale functions for family ",
                "'binomial' if you pass some of them. ", binom_hint)
        }
      }
    } else if (!isTRUE(all(mdata$weights == 1))) {
      stop2("Projpred does not support 'weights' or 'trials' other than 1 ",
            "in the latent projection.")
    }
  }

  if (family$family == "negbinomial" && !latent &&
      !projpred_supports_negbinomial()) {
    stop2("The traditional projection of family 'negbinomial' needs a ",
          "version of projpred that supports it. Please update package ",
          "'projpred' or use 'latent = TRUE'.")
  }

  # only use the raw formula for selection of terms
  formula <- formula$formula
  # LHS should only contain the response variable
  formula[[2]] <- bterms$respform[[2]]

  # keep the user's `dis` (possibly `NULL`) for the K-fold refits, so that
  # each refit computes its default `dis` from its own draws
  dis_user <- dis
  # projpred requires the dispersion parameter if present
  if (is.null(dis) && !latent) {
    if (family$family == "gaussian") {
      dis <- paste0("sigma", usc(resp))
      dis <- as.data.frame(object, variable = dis)[[dis]]
    } else if (family$family == "Gamma") {
      dis <- paste0("shape", usc(resp))
      dis <- as.data.frame(object, variable = dis)[[dis]]
    } else if (family$family == "negbinomial") {
      # for the negative binomial family, 'dis' holds the shape draws
      shape_fix <- bterms$fdpars$shape$value
      if (!is.null(shape_fix)) {
        dis <- rep(as.numeric(shape_fix), ndraws(object))
      } else {
        dis <- paste0("shape", usc(resp))
        dis <- as.data.frame(object, variable = dis)[[dis]]
      }
    }
  } else if (is.null(dis) && latent) {
    # the SD of the latent Gaussian distribution, if the family has a dpar
    # for it (see latent_oscale_families())
    dis_dpar <- latent_dis_dpar(family_name, family$link)
    # with 'se(sigma = FALSE)', 'sigma' is fixed at 0
    if (!is.null(dis_dpar) && !no_sigma(bterms)) {
      dis <- paste0(dis_dpar, usc(resp))
      dis <- as.data.frame(object, variable = dis)[[dis]]
    }
  }

  # allows to handle additional arguments implicitly
  extract_model_data <- function(object, newdata = NULL, ...) {
    out <- .extract_model_data(object, newdata = newdata, resp = resp, ...)
    if (!is.null(trials_fit)) {
      # the response-scale functions of brms use the number of trials of the
      # full fit
      if (!is.null(trials_oscale) && any(out$weights != trials_oscale)) {
        stop2("The response-scale functions of brms for family '",
              family_name, "' support only the number of trials of the ",
              "reference model (", trials_oscale, "). The new data have other ",
              "numbers of trials.")
      }
      out$weights <- rep(1, length(out$weights))
    }
    out
  }

  # The default `ref_predfun` from projpred does not set `allow_new_levels`, so
  # use a customized `ref_predfun` which also handles some preparations for the
  # augmented-data projection:
  ref_predfun <- function(fit, newdata = NULL) {
    # Setting a seed is necessary for reproducible sampling of group-level
    # effects for new levels:
    if (exists(".Random.seed", envir = .GlobalEnv)) {
      rng_state_old <- get(".Random.seed", envir = .GlobalEnv)
      on.exit(assign(".Random.seed", rng_state_old, envir = .GlobalEnv))
    }
    set.seed(refprd_seed)
    lprd_args <- nlist(
      object = fit, newdata, resp, allow_new_levels = TRUE,
      sample_new_levels = "gaussian"
    )
    if (is_ordinal(family) && !latent) {
      c(lprd_args) <- list(incl_thres = TRUE)
    }
    out <- do_call(posterior_linpred, lprd_args)
    if (length(dim(out)) == 2) {
      out <- t(out)
    }
    out
  }

  if (utils::packageVersion("projpred") <= "2.0.2" && NROW(object$ranef)) {
    warning2("In projpred versions <= 2.0.2, projpred's K-fold CV results may ",
             "not be reproducible for multilevel brms reference models.")
  }

  # extract a list of K-fold sub-models
  if (is.null(cvfun)) {
    cvfun <- function(folds, ...) {
      kfold(
        object, K = max(folds), save_fits = TRUE, folds = folds,
        seed = kfold_seed, ...
      )$fits[, "fit"]
    }
  } else {
    if (!is.function(cvfun)) {
      stop2("'cvfun' should be a function.")
    }
  }

  if (is.null(cvrefbuilder)) {
    cvrefbuilder <- function(cvfit) {
      # For `brms_seed` in fold `cvfit$projpred_k` (= k) of K, choose a new
      # seed which is based on the original `brms_seed`:
      if (is.null(brms_seed)) {
        brms_seed_k <- NULL
      } else {
        brms_seed_k <- brms_seed + cvfit$projpred_k
      }
      # the numbers of trials of the full fit decide whether brms defines
      # the response-scale functions
      cvfit$brms_latent_trials <- trials_fit
      projpred::get_refmodel(cvfit, resp = resp, dis = dis_user,
                             latent = latent, brms_seed = brms_seed_k,
                             called_from_cvrefbuilder = TRUE, ...)
    }
  } else {
    if (!is.function(cvrefbuilder)) {
      stop2("'cvrefbuilder' should be a function.")
    }
  }

  # prepare data passed to projpred
  if (!is.null(newdata)) {
    warning2("Argument 'newdata' of get_refmodel.brmsfit() is deprecated and ",
             "will be removed in the future.")
  }
  data <- current_data(
    object, newdata, resp = resp, check_response = TRUE,
    allow_new_levels = TRUE
  )
  attr(data, "terms") <- NULL
  args <- nlist(
    object, data, formula, family, dis, ref_predfun,
    cvfun, extract_model_data, cvrefbuilder, latent, ...
  )
  from_cvrefbuilder <- isTRUE(args[["called_from_cvrefbuilder"]])
  if (aug_data) {
    c(args) <- list(
      augdat_link = get(paste0("link_", family$family), mode = "function"),
      augdat_ilink = get(paste0("inv_link_", family$family), mode = "function")
    )
    if (is_ordinal(family)) {
      c(args) <- list(
        augdat_args_link = list(link = family$link),
        augdat_args_ilink = list(link = family$link)
      )
    }
  } else if (latent) {
    # the response-scale functions need argument 'cens' (projpred 2.10.0)
    require_package("projpred", "2.10.0")
    if (family$family == "cumulative") {
      args$latent_ilink <- latent_ilink_cumulative(
        object = object, family = family, bterms = bterms, resp = resp
      )
    } else if (!user_oscale) {
      c(args) <- latent_oscale_funs(
        object = object, family = family, family_name = family_name,
        bterms = bterms, resp = resp, trials = trials_fit,
        trials_var = trials_var, warn = !from_cvrefbuilder
      )
      # the check of new data above requires the functions of brms
      stopifnot(is.null(trials_oscale) || is.function(args$latent_ilink))
    }
    # TODO: If requested by users, add response-scale support for more families.
    # Ordinal families other than cumulative() need a `latent_ilink` function
    # that gives the category probabilities (projpred has the other functions
    # for categorical responses). Families with a numeric response can be added
    # in latent_oscale_families().
  }
  out <- do_call(projpred::init_refmodel, args)
  # warn only after projpred accepted the model (for example the family)
  if (!latent && !from_cvrefbuilder) {
    warn_projpred_ignored_ad(family_name, bterms, data = object$data)
  }
  out
}

# auxiliary data required in predictions via projpred
# @return a named list with slots 'y', 'weights', and 'offset'
.extract_model_data <- function(object, newdata = NULL, resp = NULL,
                                extract_y = TRUE, wrhs = NULL, orhs = NULL,
                                ...) {
  stopifnot(is.brmsfit(object))
  resp <- validate_resp(resp, object, multiple = FALSE)
  if (utils::packageVersion("projpred") >= "2.8.0") {
    if (!is.null(wrhs)) warn_wrhs_orhs("wrhs")
    if (!is.null(orhs)) warn_wrhs_orhs("orhs")
  }

  # extract the response variable manually instead of from standata
  # so that it passes input checks of validate_newdata later on (#1314)
  formula <- formula(object)
  if (!is.null(resp)) {
    formula <- formula$forms[[resp]]
  }
  bterms <- brmsterms(formula)
  y <- NULL
  if (extract_y) {
    data <- current_data(
      object, newdata, resp = resp, check_response = TRUE,
      allow_new_levels = TRUE, req_vars = all.vars(bterms$respform)
    )
    y <- model.response(model.frame(bterms$respform, data, na.action = na.pass))
    y <- unname(y)
  }

  # extract relevant auxiliary data (offsets and weights (or numbers of trials))
  # call standata to ensure the correct format of the data
  # For this, we use `check_response = FALSE` and only include offsets and
  # weights (or numbers of trials) in `req_vars` because of issue #1457 (note
  # that all.vars(NULL) gives character(0), as desired).
  req_vars <- unlist(lapply(bterms$dpars, function(x) all.vars(x[["offset"]])))
  req_vars <- unique(req_vars)
  c(req_vars) <- all.vars(bterms$adforms$weights)
  c(req_vars) <- all.vars(bterms$adforms$trials)
  args <- nlist(
    object, newdata, resp,
    allow_new_levels = TRUE,
    check_response = FALSE,
    internal = TRUE,
    req_vars = req_vars
  )
  # NOTE: Missing weights don't cause an error here (see #1459)
  sdata <- do_call(standata, args)

  usc_resp <- usc(resp)
  N <- sdata[[paste0("N", usc_resp)]]
  weights <- as.vector(sdata[[paste0("weights", usc_resp)]])
  trials <- as.vector(sdata[[paste0("trials", usc_resp)]])
  if (is_binary(formula)) {
    trials <- rep(1, N)
  }
  if (!is.null(trials)) {
    if (!is.null(weights)) {
      stop2("Projpred cannot handle 'trials' and 'weights' at the same time.")
    }
    weights <- trials
  }
  if (is.null(weights)) {
    weights <- rep(1, N)
  }
  offset <- as.vector(sdata[[paste0("offsets", usc_resp)]])
  if (is.null(offset)) {
    offset <- rep(0, N)
  }
  nlist(y, weights, offset)
}

# Helper function for throwing a warning if argument `wrhs` or `orhs` is
# non-`NULL`.
warn_wrhs_orhs <- function(arg_nm) {
  warning2("Argument `", arg_nm, "` is currently ignored. See section ",
           "'Details' of `?brms:::get_refmodel.brmsfit` for details.")
}

# Construct the inverse-link function required for the latent projection in case
# of the cumulative family.
#
# @param object See argument `object` of get_refmodel.brmsfit(), but here, the
#   `object` as modified inside of get_refmodel.brmsfit() is required.
# @param family The `family` object corresponding to `object` (taking `resp`
#   into account). Could be re-inferred from `object` and `resp`, but for
#   computational efficiency, this is avoided.
# @param bterms The `brmsterms` object corresponding to `object` (or rather
#   `object`'s `formula`, taking `resp` into account). Could be re-inferred from
#   `object` and `resp`, but for computational efficiency, this is avoided.
# @param resp See argument `resp` of get_refmodel.brmsfit(), but here, the
#   `resp` as modified inside of get_refmodel.brmsfit() is required.
#
# @return A function to be supplied to projpred::extend_family()'s argument
#   `latent_ilink`.
latent_ilink_cumulative <- function(object, family, bterms, resp) {
  stopifnot(!is.null(family$cats))
  draws_mat <- as_draws_matrix(object)
  thres_regex <- paste0("^b", usc(combine_prefix(bterms)), "_Intercept\\[")
  thres_draws <- prepare_draws(draws_mat, variable = thres_regex, regex = TRUE)
  if (ncol(thres_draws) > length(family$cats) - 1L) {
    stop2("Currently, projpred does not support group-specific thresholds ",
          "(argument `gr` of resp_thres()).")
  }
  # Note: Currently, `disc` should always be constantly 1 because
  # distributional models are not allowed here.
  disc_regex <- paste0("^", "disc", resp, "$")
  disc_draws <- prepare_draws(draws_mat, variable = disc_regex, regex = TRUE)

  out <- function(lpreds, cl_ref, wdraws_ref = rep(1, length(cl_ref))) {
    thres_agg <- projpred::cl_agg(thres_draws, cl = cl_ref, wdraws = wdraws_ref)
    disc_agg <- projpred::cl_agg(disc_draws, cl = cl_ref, wdraws = wdraws_ref)
    disc_agg <- as.vector(disc_agg)
    lpreds_thres <- apply(thres_agg, 2, function(thres_agg_c) {
      # Notes on dimensionalities (with S_agg = `nrow(lpreds)`):
      # * `disc_agg` is a vector of length S_agg (because `disc` is not
      #   predicted here),
      # * `thres_agg` is S_agg x C_lat (with C_lat = `ncats - 1L` =
      #   `nthres`) and thus `thres_agg_c` is a vector of length S_agg,
      # * `lpreds` is S_agg x N (with N denoting the number of (possibly
      #   new) observations (not necessarily the original number of
      #   observations)).
      disc_agg * (thres_agg_c - lpreds)
    }, simplify = FALSE)
    # Coerce to an S_agg x N x C_lat array:
    lpreds_thres <- do.call(abind, c(lpreds_thres, rev.along = 0))
    # Transform to response space, yielding an S_agg x N x C_cat array:
    return(inv_link_cumulative(lpreds_thres, link = family$link))
  }
  # Free up some memory (keeping `draws_mat` would lead to unnecessary memory
  # usage because `draws_mat` would continue to live in the environment of the
  # returned function):
  rm(draws_mat)
  out
}

# Families for which brms defines the functions required for response-scale
# analyses with the latent projection. The functions call log_lik_<family>(),
# posterior_predict_<family>(), and posterior_epred_<family>() with `mu`
# replaced by the (projected) predictions. A family can be added here if these
# functions use only `mu`, dpars that are not predicted, and the data elements
# set in latent_oscale_funs() (`Y`, `cens`, `lb`, `ub`, and `trials`). The
# functions of Cox models also use the spline coefficients, the basis, and the
# tail rule of the baseline hazard (see latent_oscale_funs()).
# Element `dis` names a dpar that is the SD of the latent Gaussian distribution
# if the link is the identity (see latent_dis_dpar()).
# Element `trials` is TRUE if the functions use the numbers of trials. If
# extend_family() of projpred has argument `latent_oscale_vars`, projpred
# passes the numbers of trials of each observation. Otherwise, the numbers of
# trials must be the same for all observations, because the functions do not
# get the data of new observations. For these families, `latent_ilink` gives
# `trials * mu`, the expected counts without zero inflation.
latent_oscale_families <- function() {
  list(
    gaussian = list(dis = "sigma"),
    bernoulli = list(),
    poisson = list(),
    negbinomial = list(),
    weibull = list(),
    lognormal = list(dis = "sigma"),
    cox = list(),
    # with one trial per observation, projpred defines the functions
    binomial = list(trials = TRUE),
    beta_binomial = list(trials = TRUE),
    zero_inflated_binomial = list(trials = TRUE),
    zero_inflated_beta_binomial = list(trials = TRUE)
  )
}

# The dpar that is the SD of the latent Gaussian distribution. Its draws are the
# default of argument `dis` of get_refmodel.brmsfit(), and the functions of
# latent_oscale_funs() take it from their argument `dis`, so that submodels use
# their projected SD. With other links than the identity, the dpar is not the
# SD of the latent Gaussian distribution, and its draws are aggregated as those
# of other dpars.
# @return The name of the dpar or NULL.
latent_dis_dpar <- function(family_name, link) {
  if (link != "identity") {
    return(NULL)
  }
  latent_oscale_families()[[family_name]]$dis
}

# Do the response-scale functions of the family use the numbers of trials (see
# latent_oscale_families())?
latent_uses_trials <- function(family_name) {
  isTRUE(latent_oscale_families()[[family_name]]$trials)
}

# Check if brms can define the response-scale functions of the latent
# projection for a family other than categorical and ordinal ones, and for
# binomial models with numbers of trials other than 1 (projpred defines the
# functions for binomial models with one trial per observation).
#
# @param family_name The brms name of the family.
# @param bterms A brmsterms object.
# @param data The data of the model.
# @param trials The unique numbers of trials of the model (only used for the
#   families with `trials = TRUE` in latent_oscale_families(); NULL counts as
#   numbers of trials that vary, so do not use NULL for binomial models with
#   one trial per observation).
# @param trials_var The formula of the numbers of trials of each observation
#   that projpred passes to the functions (see get_refmodel.brmsfit()), or
#   NULL.
#
# @return NULL if brms can define the functions. Otherwise, the reason for the
#   warning of latent_oscale_funs().
latent_oscale_unsupported <- function(family_name, bterms, data,
                                      trials = NULL, trials_var = NULL) {
  if (!family_name %in% names(latent_oscale_families())) {
    out <- paste0("family '", family_name, "'")
    ad <- c("se", "mi", "cens", "trunc", "rate")
    ad <- ad[ulapply(bterms$adforms[ad], is.formula)]
    if (length(ad)) {
      out <- paste0(out, " with addition argument(s) ", collapse_comma(ad))
    }
    return(out)
  }
  if (is.formula(bterms$adforms$se)) {
    # the functions do not get the standard errors of new observations
    return("addition argument 'se'")
  }
  if (!is.null(get_ad_expr(bterms, "mi", "sdy"))) {
    # the functions do not get the measurement errors of new observations
    return("addition argument 'mi'")
  }
  if (has_interval_cens(bterms)) {
    return("interval censoring")
  }
  if (has_bhaz_groups(bterms)) {
    # the functions do not get the groups of new observations
    return(paste0("baseline hazards that vary between groups ",
                  "(addition argument 'bhaz')"))
  }
  if (is.formula(bterms$adforms$rate)) {
    return("addition argument 'rate'")
  }
  bounds <- trunc_bounds(bterms, data = data)
  if (length(unique(bounds$lb)) > 1L || length(unique(bounds$ub)) > 1L) {
    return("truncation bounds that vary between observations")
  }
  if (family_name == "cox" && is.formula(bterms$adforms$trunc)) {
    # the log likelihood needs the baseline hazard at the truncation bounds
    return("addition argument 'trunc' in family 'cox'")
  }
  if (is.formula(bterms$adforms$trunc)) {
    # the expected values of truncated models need this function (see
    # posterior_epred_trunc())
    epred_trunc_fun <- paste0("posterior_epred_trunc_", family_name)
    epred_trunc_fun <- try(
      get(epred_trunc_fun, asNamespace("brms")), silent = TRUE
    )
    if (is_try_error(epred_trunc_fun)) {
      return(paste0("addition argument 'trunc' in family '", family_name, "'"))
    }
  }
  if (latent_uses_trials(family_name) && is.null(trials_var) &&
      length(trials) != 1L) {
    # without 'trials_var', the functions do not get the numbers of trials of
    # new observations
    return("numbers of trials that vary between observations")
  }
  NULL
}

# Warn if the model has addition terms of the response that the traditional
# projection (`latent = FALSE`) ignores. projpred gets the formula without
# these terms, so the projection and the performance statistics use the model
# without them.
#
# @param family_name The brms name of the family.
# @param bterms A brmsterms object.
# @param data The data of the model. In multivariate models with addition term
#   `subset`, it also has the rows that the response does not use. The checks
#   of `trunc`, `cens`, and `rate` include these rows, so a warning without
#   need is possible.
#
# @return NULL (invisibly).
warn_projpred_ignored_ad <- function(family_name, bterms, data) {
  ad <- character(0)
  if (is.formula(bterms$adforms$se)) {
    # 'se' with 'sigma = FALSE' stopped before
    c(ad) <- "se"
  }
  if (!is.null(get_ad_expr(bterms, "mi", "sdy"))) {
    # measurement error of the response
    c(ad) <- "mi"
  }
  bounds <- trunc_bounds(bterms, data = data)
  if (any(is.finite(c(bounds$lb, bounds$ub)))) {
    c(ad) <- "trunc"
  }
  if (any(get_cens(bterms, data) != 0, na.rm = TRUE)) {
    c(ad) <- "cens"
  }
  if (is.formula(bterms$adforms$rate) &&
      any(get_ad_values(bterms, "rate", "denom", data) != 1, na.rm = TRUE)) {
    c(ad) <- "rate"
  }
  if (!length(ad)) {
    return(invisible(NULL))
  }
  msg <- paste0(
    "Projpred ignores the addition argument(s) ", collapse_comma(ad),
    " of the response if 'latent = FALSE'. The projection and the ",
    "performance statistics use the model without these arguments."
  )
  # the latent projection does not support weights or trials other than 1
  latent_ok <-
    is.null(latent_oscale_unsupported(family_name, bterms, data = data)) &&
    !is.formula(bterms$adforms$weights) && !is.formula(bterms$adforms$trials)
  if (latent_ok) {
    msg <- paste0(msg, " Use 'latent = TRUE', which supports these arguments.")
  }
  warning2(msg)
  invisible(NULL)
}

# Does the model have addition terms that the response-scale functions of
# projpred do not support (all except 'weights' and 'trials')?
has_latent_oscale_ad <- function(bterms) {
  ad <- c("se", "mi", "cens", "trunc", "rate", "subset", "vreal", "vint")
  any(ulapply(bterms$adforms[ad], is.formula))
}

# Does projpred pass data of each observation to the response-scale functions
# of the latent projection (argument `latent_oscale_vars` of extend_family())?
projpred_has_oscale_vars <- function() {
  "latent_oscale_vars" %in% names(formals(projpred::extend_family))
}

# The name of the column of `data_oscale` that projpred gives to the variable
# `x` of `latent_oscale_vars` (as deparse1(), which needs R >= 4.0.0).
oscale_var_label <- function(x) {
  paste(deparse(x, width.cutoff = 500L), collapse = " ")
}

# Does projpred define the response-scale functions of the latent projection
# for 'family'? Checks the feature instead of a version number: older projpred
# versions give functions that return only NA for some families (bernoulli).
projpred_has_oscale_funs <- function(family) {
  fam <- try(suppressMessages(
    projpred::extend_family(family, latent = TRUE)
  ), silent = TRUE)
  if (is_try_error(fam)) {
    return(FALSE)
  }
  ll <- try(fam$latent_ll_oscale(
    matrix(0.5), dis = NA, y_oscale = 1, wobs = 1, cens = NULL, cl_ref = 1
  ), silent = TRUE)
  !is_try_error(ll) && isTRUE(is.finite(ll[1]))
}

# Construct the functions required for response-scale analyses with the latent
# projection for the families in latent_oscale_families().
#
# @param object, family, bterms, resp See latent_ilink_cumulative().
# @param family_name The brms name of the family.
# @param trials The unique numbers of trials of the model (only used for the
#   families with `trials = TRUE` in latent_oscale_families()).
# @param trials_var The formula of the numbers of trials of each observation
#   (see get_refmodel.brmsfit()), or NULL. If not NULL, the functions take the
#   numbers of trials from argument `data_oscale` instead of `trials`.
# @param warn Warn if the model is not supported?
#
# @return NULL if projpred defines the functions for the family or if the
#   model is not supported. Otherwise, a named list with elements
#   `latent_ilink`, `latent_ll_oscale`, `latent_ppd_oscale`, (if projpred
#   supports it) `latent_epred`, and (with `trials_var`)
#   `latent_oscale_vars` to be passed to projpred::extend_family().
latent_oscale_funs <- function(object, family, family_name, bterms, resp,
                               trials = NULL, trials_var = NULL,
                               warn = TRUE) {
  # binomial models with one trial per observation and without 'cens' and
  # 'trunc' (no 'trials' here, see get_refmodel.brmsfit()) use the functions
  # of projpred; so do Poisson and Bernoulli models without addition terms
  # if projpred has the functions (they are vectorized and faster)
  if ((family_name == "binomial" && is.null(trials)) ||
      is_categorical(family) || is_ordinal(family) ||
      (family_name %in% c("poisson", "bernoulli") &&
       !has_latent_oscale_ad(bterms) && projpred_has_oscale_funs(family))) {
    # projpred defines the functions for these families
    return(NULL)
  } else {
    # use the model data instead of prepare_predictions(), so that this check
    # also works for fits without draws ('empty = TRUE')
    unsupported <- latent_oscale_unsupported(
      family_name, bterms, data = object$data, trials = trials,
      trials_var = trials_var
    )
  }
  if (!is.null(unsupported)) {
    if (warn) {
      warning2("The response-scale functions of the latent projection are ",
               "not yet implemented in brms for ", unsupported, ", so the ",
               "response-scale results are NA or not valid. Pass these ",
               "functions via '...' (see ?projpred::extend_family).")
    }
    return(NULL)
  }

  prep <- prepare_predictions(object, resp = resp)
  bhaz_prep <- NULL
  if (is_cox(family)) {
    # the functions compute the baseline hazard for the draws and the
    # observations of each call from the spline coefficients, the basis and
    # the tail rule of the fit
    bhaz_prep <- prep$bhaz[c("sbhaz", "basis", "tail")]
    prep$bhaz <- NULL
  }
  # Free up some memory (keeping `object` would lead to unnecessary memory
  # usage because `object` would continue to live in the environment of the
  # returned functions, so a saved reference model or one sent to parallel
  # workers would contain the fit twice):
  rm(object)
  dis_dpar <- latent_dis_dpar(family_name, family$link)
  # other dpars are not predicted (no distributional models) and their draws
  # are aggregated in the same way as the projected draws; rep_len() is
  # required for fixed dpars of older models, which are single values
  prep$dpars$mu <- NULL
  aux_draws <- lapply(prep$dpars[setdiff(names(prep$dpars), dis_dpar)],
                      function(x) as.matrix(rep_len(x, prep$ndraws)))
  # truncation bounds are the same for all observations (see above)
  lb <- prep$data[["lb"]][1]
  ub <- prep$data[["ub"]][1]
  if (!latent_uses_trials(family_name)) {
    # the functions of other families do not use the number of trials
    trials <- NULL
    trials_var <- NULL
  }
  # the numbers of trials of the observations of a call: from 'data_oscale'
  # (the variable of 'trials_var') or the number of trials of the fit
  trials_lbl <- NULL
  if (!is.null(trials_var)) {
    trials_lbl <- oscale_var_label(trials_var[[2]])
  }
  trials_of <- function(data_oscale) {
    if (is.null(trials_var)) {
      return(trials)
    }
    if (is.null(data_oscale)) {
      # direct calls without 'data_oscale' work if all observations of the
      # fit have the same number of trials
      if (length(trials) == 1L) {
        return(trials)
      }
      stop2("The response-scale functions of brms need the numbers of ",
            "trials of the observations in argument 'data_oscale' (see ",
            "?projpred::extend_family).")
    }
    out <- data_oscale[[trials_lbl]]
    if (is.null(out)) {
      stop2("Argument 'data_oscale' has no column '{trials_lbl}'.")
    }
    out
  }
  prep$data <- list()
  prep$old_order <- NULL
  log_lik_fun <- paste0("log_lik_", prep$family$fun)
  log_lik_fun <- get(log_lik_fun, asNamespace("brms"))
  pp_fun <- paste0("posterior_predict_", prep$family$fun)
  pp_fun <- get(pp_fun, asNamespace("brms"))

  # prepare a brmsprep object for (projected) predictions 'ilpreds'
  latent_prep <- function(ilpreds, dis, cl_ref, wdraws_ref, idxs = NULL,
                          data_oscale = NULL) {
    out <- prep
    out$ndraws <- nrow(ilpreds)
    out$nobs <- ncol(ilpreds)
    out$dpars$mu <- ilpreds
    trials_obs <- trials_of(data_oscale)
    if (!is.null(trials_obs)) {
      # 'ilpreds' are 'trials * mu' (see latent_ilink() below)
      out$dpars$mu <- ilpreds / rep(trials_obs, each = nrow(ilpreds))
    }
    # cl_agg() is slow and not needed if each draw is its own cluster
    is_cl <- !identical(as.integer(cl_ref), seq_len(prep$ndraws))
    for (dp in names(aux_draws)) {
      draws <- aux_draws[[dp]]
      if (is_cl) {
        draws <- projpred::cl_agg(draws, cl = cl_ref, wdraws = wdraws_ref)
      }
      if (!is.null(idxs)) {
        draws <- draws[idxs, , drop = FALSE]
      }
      out$dpars[[dp]] <- as.vector(draws)
    }
    if (!is.null(dis_dpar)) {
      out$dpars[[dis_dpar]] <- dis
    }
    if (!is.null(lb)) {
      out$data$lb <- rep(lb, out$nobs)
    }
    if (!is.null(ub)) {
      out$data$ub <- rep(ub, out$nobs)
    }
    if (!is.null(trials_obs)) {
      out$data$trials <- rep_len(trials_obs, out$nobs)
    }
    if (!is.null(bhaz_prep)) {
      # the baseline hazard in the format of prepare_predictions_bhaz()
      sbhaz <- bhaz_prep$sbhaz[[1]]
      if (is_cl) {
        sbhaz <- projpred::cl_agg(sbhaz, cl = cl_ref, wdraws = wdraws_ref)
      }
      if (!is.null(idxs)) {
        sbhaz <- sbhaz[idxs, , drop = FALSE]
      }
      out$bhaz <- list(
        sbhaz = list(sbhaz), basis = bhaz_prep$basis, tail = bhaz_prep$tail,
        Jgrbhaz = rep(1L, out$nobs)
      )
    }
    out
  }

  # add the baseline hazard and the cumulative baseline hazard at the times
  # 'y' to element 'bhaz' of a brmsprep object of a Cox model
  latent_bhaz_at <- function(bhaz, y) {
    sbhaz <- bhaz$sbhaz[[1]]
    Zbhaz <- bhaz_basis_matrix(y, basis = bhaz$basis)
    Zcbhaz <- bhaz_basis_matrix(y, integrate = TRUE, basis = bhaz$basis)
    bhaz$bhaz <- tcrossprod(sbhaz, Zbhaz)
    bhaz$cbhaz <- tcrossprod(sbhaz, Zcbhaz)
    apply_bhaz_tail(bhaz, y = y)
  }

  # projpred passes 'data_oscale' to the response-scale functions only if the
  # family has 'latent_oscale_vars'
  latent_ilink <- function(lpreds, cl_ref,
                           wdraws_ref = rep(1, length(cl_ref)),
                           data_oscale = NULL) {
    out <- inv_link(lpreds, family$link)
    trials_obs <- trials_of(data_oscale)
    if (!is.null(trials_obs)) {
      # projpred versions without 'latent_epred' use this output as the
      # expected values of the response (correct without zero inflation)
      out <- out * rep(trials_obs, each = nrow(out))
    }
    out
  }
  latent_ll_oscale <- function(ilpreds, dis, y_oscale,
                               wobs = rep(1, ncol(ilpreds)), cens, cl_ref,
                               wdraws_ref = rep(1, length(cl_ref)),
                               data_oscale = NULL) {
    prep_ll <- latent_prep(
      ilpreds, dis, cl_ref = cl_ref, wdraws_ref = wdraws_ref,
      data_oscale = data_oscale
    )
    prep_ll$data$Y <- y_oscale
    if (!is.null(bhaz_prep)) {
      prep_ll$bhaz <- latent_bhaz_at(prep_ll$bhaz, y = y_oscale)
    }
    if (!is.null(cens)) {
      prep_ll$data$cens <- prepare_cens(cens)
    }
    out <- lapply(seq_cols(ilpreds), log_lik_fun, prep = prep_ll)
    out <- do_call(cbind, out)
    out * rep(wobs, each = nrow(out))
  }
  cens_expr <- get_ad_expr(bterms, "cens", "cens")
  if (!is.null(cens_expr)) {
    # projpred evaluates this formula in the data and passes the result to
    # argument 'cens' of latent_ll_oscale()
    cens_var <- str2formula(
      cens_expr, env = environment(bterms$adforms$cens)
    )
    attr(latent_ll_oscale, "cens_var") <- cens_var
  }
  if (is.formula(bterms$adforms$trunc)) {
    # mark that the log likelihood uses these truncation bounds
    attr(latent_ll_oscale, "trunc_bounds") <- list(lb = lb, ub = ub)
  }
  # predictions do not take censoring into account
  latent_ppd_oscale <- function(ilpreds_resamp, dis_resamp,
                                wobs = rep(1, ncol(ilpreds_resamp)), cl_ref,
                                wdraws_ref = rep(1, length(cl_ref)),
                                idxs_prjdraws, data_oscale = NULL) {
    prep_pp <- latent_prep(
      ilpreds_resamp, dis_resamp, cl_ref = cl_ref, wdraws_ref = wdraws_ref,
      idxs = idxs_prjdraws, data_oscale = data_oscale
    )
    out <- lapply(seq_cols(ilpreds_resamp), pp_fun, prep = prep_pp)
    out <- do_call(cbind, out)
    if (use_int(prep_pp$family)) {
      # as in posterior_predict(): round the invalid draws of truncated
      # discrete families (at the bounds -/+ 1e-10) to the bounds; its warning
      # names argument 'ntrys', which projpred does not pass
      out <- check_discrete_trunc_bounds(
        out, lb = prep_pp$data$lb, ub = prep_pp$data$ub
      )
    }
    out
  }
  out <- nlist(latent_ilink, latent_ll_oscale, latent_ppd_oscale)
  # check for the feature instead of a version number, so that development
  # versions of projpred with 'latent_epred' also work
  # the functions of Cox models have no 'latent_epred', so projpred uses the
  # output of 'latent_ilink' for these models
  if (!is_cox(family) &&
      "latent_epred" %in% names(formals(projpred::extend_family))) {
    posterior_epred_fun <- paste0("posterior_epred_", prep$family$family)
    posterior_epred_fun <- get(posterior_epred_fun, asNamespace("brms"))
    # the same as posterior_epred.brmsprep() for these families
    out$latent_epred <- function(ilpreds, dis, cl_ref,
                                 wdraws_ref = rep(1, length(cl_ref)),
                                 data_oscale = NULL) {
      prep_ep <- latent_prep(
        ilpreds, dis, cl_ref = cl_ref, wdraws_ref = wdraws_ref,
        data_oscale = data_oscale
      )
      if (is_trunc(prep_ep)) {
        return(posterior_epred_trunc(prep_ep))
      }
      posterior_epred_fun(prep_ep)
    }
  }
  # projpred passes the variable of 'trials_var' to the functions
  out$latent_oscale_vars <- trials_var
  out
}

# does projpred support the traditional projection of negbinomial()?
# check for the feature instead of a version number: projpred versions
# without this support stop in extend_family()
projpred_supports_negbinomial <- function() {
  tryCatch({
    projpred::extend_family(negbinomial())
    TRUE
  }, error = function(e) {
    if (grepl("is not supported", conditionMessage(e), fixed = TRUE)) {
      return(FALSE)
    }
    stop(e)
  })
}
