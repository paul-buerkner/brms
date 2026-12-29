#' Convert \pkg{projpred} Projections to \code{brmsfit} Objects
#'
#' The projected draws of a \pkg{projpred} submodel become the draws of a
#' \code{brmsfit} object. Then \code{summary}, \code{predict},
#' \code{conditional_effects}, \code{pp_check}, \code{loo}, and other
#' \pkg{brms} functions work for the submodel. The reference model has to be a
#' \code{brmsfit}.
#'
#' @aliases as_brmsfit.projection as_brmsfit.vsel
#'
#' @param x For \code{as_brmsfit}, the output of
#'   \code{\link[projpred:project]{projpred::project}},
#'   \code{\link[projpred:varsel]{projpred::varsel}}, or
#'   \code{\link[projpred:cv_varsel]{projpred::cv_varsel}}. For
#'   \code{is.brmsfit_projection}, an \R object.
#' @param loo Logical. Store the LOO of the submodel (see 'Details')?
#' @param nterms Number of predictor terms of the submodel. By default,
#'   \code{\link[projpred:suggest_size]{projpred::suggest_size}} chooses it.
#' @param ndraws Number of projected draws. By default, all draws of the
#'   reference model are projected, which can take a long time. Some projected
#'   draws are dropped if the chains would have different numbers of draws.
#' @param ... Further arguments passed to
#'   \code{\link[projpred:project]{projpred::project}} if \code{x} is the
#'   output of \code{varsel} or \code{cv_varsel}.
#'
#' @details The submodel can have population-level and group-level terms,
#'   \code{s}, \code{t2}, and \code{mo} terms, and offsets. The supported
#'   families are \code{gaussian}, \code{bernoulli}, \code{binomial},
#'   \code{poisson}, \code{negbinomial}, \code{categorical}, and
#'   \code{cumulative}. The latent projection (\code{latent = TRUE} in
#'   \pkg{projpred}) does not support \code{categorical}. It also supports
#'   \code{weibull}, \code{lognormal}, \code{cox}, \code{beta_binomial},
#'   zero-inflated binomial families, zero-inflated and hurdle count families,
#'   and the addition terms \code{se}, \code{cens}, and \code{trunc}.
#'
#'   \code{loo} returns the stored LOO. It uses the importance weights of the
#'   reference model and does not account for the selection of the predictor
#'   terms. The \code{summary} of a \code{\link[projpred:cv_varsel]{cv_varsel}}
#'   result with validated search accounts for it. Functions that need draws
#'   from the posterior distribution of the submodel, for example \code{waic},
#'   \code{kfold}, \code{bridge_sampler}, and \code{update}, stop with an
#'   error.
#'
#'   The latent projection does not project parameters such as \code{shape} or
#'   \code{phi}, so the submodel has the draws of the reference model for them.
#'   By default, \pkg{projpred} adds extra variation to the predictions of a
#'   latent projection, for the part of the reference model that the submodel
#'   does not explain. \code{as_brmsfit} does not add it, so the predictions
#'   can differ from those of \pkg{projpred}.
#'
#' @return An object of class \code{c("brmsfit_projection", "brmsfit")}. If
#'   the submodel has all terms of the reference model, \code{as_brmsfit}
#'   returns the reference model.
#'
#' @examples
#' \dontrun{
#' fit <- brm(count ~ zAge + zBase * Trt + (1 | patient),
#'            data = epilepsy, family = poisson())
#' vs <- projpred::varsel(fit)
#' fit_prj <- as_brmsfit(vs, nterms = 2, ndraws = 400)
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
as_brmsfit.vsel <- function(x, nterms = NULL, ndraws = NULL, loo = TRUE, ...) {
  require_package("projpred", version = "3.1.0")
  # check the input before the projection, which can take long
  if (!is.null(list(...)[["nclusters"]])) {
    stop2("Clustered projections are not supported. Please use argument ",
          "'ndraws' instead of 'nclusters'.")
  }
  check_projection_refmodel(x$refmodel)
  ndraws <- ndraws %||% ndraws(x$refmodel$fit)
  prj <- projpred::project(x, nterms = nterms, ndraws = ndraws, ...)
  as_brmsfit(prj, loo = loo)
}

#' @rdname as_brmsfit
#' @export
as_brmsfit.projection <- function(x, loo = TRUE, ...) {
  require_package("projpred", version = "3.1.0")
  loo <- as_one_logical(loo)
  check_projection_refmodel(x$refmodel)
  fit_ref <- x$refmodel$fit
  if (inherits(x$outdmin, "projpred_ref_draws")) {
    message("The submodel has all terms of the reference model, so ",
            "as_brmsfit() returns the reference model.")
    return(fit_ref)
  }
  if (anyDuplicated(na.omit(x$cl_ref))) {
    stop2("Clustered projections are not supported. Please use argument ",
          "'ndraws' of projpred::project() instead of 'nclusters'.")
  }
  family <- family(fit_ref)
  dis_dpar <- latent_dis_dpar(family$family, family$link)
  if (any(x$lost_sd > 0, na.rm = TRUE) && is.null(dis_dpar)) {
    message("projpred adds extra variation to the predictions of a latent ",
            "projection. as_brmsfit() does not add it, so the predictions ",
            "can differ. See ?as_brmsfit.")
  }

  # set up the submodel without draws
  out <- brm(
    projection_formula(x), data = fit_ref$data, data2 = fit_ref$data2,
    empty = TRUE
  )
  attr(out$data, "data_name") <- get_data_name(fit_ref$data)
  # copy the spline bases of the reference model, because the same term can
  # get another basis on another machine or with another version of brms
  sm <- names(out$basis$dpars$mu$sm)
  if (length(sm)) {
    sm_ref <- fit_ref$basis$dpars$mu$sm
    sm_ids <- match(rename(sm), rename(names(sm_ref)))
    out$basis$dpars$mu$sm[sm] <- sm_ref[sm_ids]
  }
  if (is_cox(family)) {
    out$basis$bhaz$basis_matrix <- standata(fit_ref)$Zbhaz
  }

  # add the projected draws
  ids <- projection_draw_ids(x)
  draws <- projection_draws(x, out, ids)
  approach <- str_if(
    isTRUE(x$refmodel$family$for_latent), "latent",
    str_if(isTRUE(x$refmodel$family$for_augdat), "augmented", "traditional")
  )
  out$fit <- projection_stanfit(draws, chain = ids$chain, approach = approach)
  # tell summary() that there are no sampler diagnostics
  out$algorithm <- "fixed_param"
  class(out) <- c("brmsfit_projection", class(out))
  if (loo) {
    out$criteria$loo <- projection_loo(out, fit_ref, ids)
  }
  out
}

#' @rdname as_brmsfit
#' @export
is.brmsfit_projection <- function(x) {
  inherits(x, "brmsfit_projection")
}

# stop if as_brmsfit() does not support the reference model
# @param refmodel the reference model object of projpred
check_projection_refmodel <- function(refmodel) {
  fit <- refmodel$fit
  if (!is.brmsfit(fit)) {
    stop2("The reference model has to be a 'brmsfit'.")
  }
  if (is_mv(fit)) {
    stop2("Multivariate models are not supported.")
  }
  latent <- isTRUE(refmodel$family$for_latent)
  if (latent) {
    families <- c(names(latent_oscale_families()), "bernoulli", "cumulative")
    ad_terms <- c("se", "trials", "weights", "cens", "trunc", "bhaz")
  } else {
    families <- c("gaussian", "bernoulli", "binomial", "poisson",
                  "negbinomial", "categorical", "cumulative")
    ad_terms <- c("trials", "weights")
  }
  family <- family(fit)$family
  if (!family %in% families) {
    stop2("Family '", family, "' is not supported with 'latent = ",
          latent, "'.")
  }
  bterms <- brmsterms(formula(fit))
  not_ok <- setdiff(names(bterms$adforms), ad_terms)
  if (has_bhaz_groups(bterms)) {
    c(not_ok) <- "bhaz(gr = )"
  }
  if (length(not_ok)) {
    stop2("Addition argument(s) ", collapse_comma(not_ok),
          " are not supported with 'latent = ", latent, "'.")
  }
}

# formula of the submodel: the formula of the reference model with the
# predictor terms of the projection
# @param prj a projpred projection object
projection_formula <- function(prj) {
  out <- formula(prj$refmodel$fit)
  rhs <- formula(prj)
  rhs <- deparse0(rhs[[length(rhs)]])
  if (is_categorical(out$family)) {
    # correlate the group-level terms of all categories as projpred does
    rhs <- gsub("\\(([^|()]+)\\| *([^ |()]+)\\)", "(\\1| p_\\2 | \\2)", rhs)
  }
  offset <- terms_offset(out$formula)
  if (!is.null(offset)) {
    rhs <- paste(rhs, "+", formula2str(offset, rm = 1))
  }
  lhs <- deparse0(out$formula[[2]])
  if (no_sigma(brmsterms(out))) {
    # add the projected 'sigma', which the reference model does not have
    lhs <- sub(", sigma = FALSE", "", lhs, fixed = TRUE)
    lhs <- sub("\\bse\\(", "se(sigma = TRUE, ", lhs)
  }
  new_formula <- as.formula(paste(lhs, "~", rhs))
  attributes(new_formula) <- attributes(out$formula)
  out$formula <- new_formula
  out
}

# find the reference model draw that each projected draw comes from
# drops projected draws so that all chains have the same number of draws
# @param prj a projpred projection object
# @return a list of vectors with one element per remaining draw, ordered by
#   chain: 'prj' is the index of the projected draw, 'ref' the index of the
#   reference model draw, and 'chain' its chain
projection_draw_ids <- function(prj) {
  fit_ref <- prj$refmodel$fit
  ref <- which(!is.na(prj$cl_ref))
  chain <- get_chain_id(ndraws(fit_ref), fit_ref)[ref]
  ndraws_chain <- min(tabulate(chain, nbins = nchains(fit_ref)))
  if (ndraws_chain < 1L) {
    stop2("Each chain of the reference model needs at least one projected ",
          "draw. Please increase 'ndraws'.")
  }
  keep <- ulapply(split(seq_along(ref), chain), function(i) {
    i[seq_len(ndraws_chain)]
  })
  list(prj = prj$cl_ref[ref[keep]], ref = ref[keep], chain = chain[keep])
}

# draws of all parameters of the submodel
# @param prj a projpred projection object
# @param fit the submodel without draws
# @param ids output of projection_draw_ids()
# @return a matrix with the parameters in columns
projection_draws <- function(prj, fit, ids) {
  fit_ref <- prj$refmodel$fit
  family <- family(fit)
  pars <- projection_pars(fit)
  draws <- as.matrix(prj, nm_scheme = "brms")
  if (any(startsWith(pars$terms, "bsp_"))) {
    # replace the coefficients of the single categories of monotonic terms
    is_mo <- grepl("mo(", colnames(draws), fixed = TRUE)
    mo_draws <- unclass(projpred::mo_effects(prj))
    mo_draws <- mo_draws[, colnames(mo_draws) != ".log_weight", drop = FALSE]
    draws <- cbind(draws[, !is_mo, drop = FALSE], mo_draws)
  }
  draws <- draws[ids$prj, , drop = FALSE]
  if (isTRUE(prj$refmodel$family$for_latent)) {
    dis_dpar <- latent_dis_dpar(family$family, family$link)
    if (is.null(dis_dpar)) {
      # drop the SD of the latent normal distribution
      draws <- draws[, colnames(draws) != "sigma", drop = FALSE]
    }
    # use the draws of the reference model for parameters without projection
    ref_pars <- setdiff(pars$family, dis_dpar)
    if (length(ref_pars)) {
      ref_draws <- as.matrix(fit_ref, variable = ref_pars)
      ref_draws <- ref_draws[ids$ref, , drop = FALSE]
      if (is_ordinal(family)) {
        # move the intercept of the latent submodel into the thresholds
        is_int <- colnames(draws) == "b_Intercept"
        ref_draws <- ref_draws - draws[, is_int]
        draws <- draws[, !is_int, drop = FALSE]
      }
      draws <- cbind(draws, ref_draws)
    }
  } else if (family$family == "negbinomial") {
    draws <- cbind(draws, shape = prj$dis[ids$prj])
  }

  # match the names after removing special characters as brms does
  pars <- unlist(pars, use.names = FALSE)
  pars_id <- rename(pars, check_dup = TRUE)
  draws_id <- rename(colnames(draws), check_dup = TRUE)
  no_match <- c(
    pars[!pars_id %in% draws_id], colnames(draws)[!draws_id %in% pars_id]
  )
  if (length(no_match)) {
    stop2("Some terms of the submodel are not supported. The projected draws ",
          "do not match these parameters: {collapse_comma(no_match)}")
  }
  draws <- draws[, match(pars_id, draws_id), drop = FALSE]
  # brms replaces whitespace in the levels of grouping factors
  colnames(draws) <- gsub("[ \t\r\n]", ".", pars)
  draws
}

# names of the parameters of a submodel, as rename_pars() gives them
# @param fit the submodel without draws
# @return a list with the names of the parameters of the predictor terms
#   ('terms') and of all other parameters, such as thresholds ('family')
projection_pars <- function(fit) {
  bterms <- brmsterms(formula(fit))
  sdata <- standata(fit)
  family <- family(fit)
  terms <- character(0)
  for (dp in names(bterms$dpars)) {
    p <- usc(combine_prefix(bterms$dpars[[dp]]))
    X <- sdata[[paste0("X", p)]]
    c(terms) <- sprintf("b%s_%s", p, colnames(X))
  }
  # monotonic terms
  spframe <- frame_sp(bterms$dpars$mu, fit$data)
  if (has_rows(spframe)) {
    simo <- rep(get_simo_labels(spframe), sdata$Jmo)
    c(terms) <- sprintf("bsp_%s", spframe$coef)
    c(terms) <- sprintf("simo_%s[%d]", simo, sequence(sdata$Jmo))
  }
  # smooth terms
  smframe <- frame_sm(bterms$dpars$mu, fit$data)
  c(terms) <- sprintf("bs_%s", colnames(sdata$Xs))
  for (i in seq_rows(smframe)) {
    for (j in seq_len(smframe$nbases[i])) {
      label <- paste0(smframe$label[i], "_", j)
      Zs <- sdata[[paste0("Zs_", i, "_", j)]]
      c(terms) <- paste0("sds_", label)
      c(terms) <- sprintf("s_%s[%d]", label, seq_cols(Zs))
    }
  }
  # group-level terms
  reframe <- fit$ranef
  for (id in unique(reframe$id)) {
    r <- subset2(reframe, id = id)
    group <- r$group[1]
    rnames <- get_rnames(r)
    c(terms) <- paste0("sd_", group, "__", rnames)
    if (r$cor[1]) {
      c(terms) <- get_cornames(rnames, paste0("cor_", group), brackets = FALSE)
    }
    levels <- attr(reframe, "levels")[[group]]
    for (i in seq_rows(r)) {
      p <- usc(usc(combine_prefix(r[i, ])))
      c(terms) <- paste0("r_", group, p, "[", levels, ",", r$coef[i], "]")
    }
  }
  if (is_ordinal(family)) {
    family_pars <- paste0("b_Intercept[", seq_len(sdata$nthres), "]")
  } else if (is_categorical(family)) {
    family_pars <- character(0)
  } else {
    family_pars <- setdiff(valid_dpars(family), c("mu", names(bterms$fdpars)))
    c(family_pars) <- sprintf("sbhaz[%d]", seq_len(sdata$Kbhaz %||% 0))
  }
  list(terms = terms, family = family_pars)
}

# create a stanfit object from a matrix of draws
# @param draws matrix of draws, ordered by chain
# @param chain the chain of each draw
# @param approach the approach of the projection, for the summary output
projection_stanfit <- function(draws, chain, approach) {
  pars <- colnames(draws)
  samples <- unname(split(as.data.frame(draws, optional = TRUE), chain))
  nchains <- length(samples)
  niter <- nrow(samples[[1]])
  for (i in seq_len(nchains)) {
    # the draws have no sampler parameters
    attr(samples[[i]], "sampler_params") <- data.frame()[seq_len(niter), ]
  }
  sim <- list(
    samples = samples, iter = niter, thin = 1L, warmup = 0L,
    chains = nchains, n_save = rep(niter, nchains),
    warmup2 = rep(0L, nchains),
    permutation = rep(list(seq_len(niter)), nchains),
    pars_oi = pars, dims_oi = named_list(pars, integer(0)),
    fnames_oi = pars, n_flatnames = length(pars)
  )
  stan_args <- list(method = "projection", algorithm = approach)
  new(
    "stanfit", model_name = "projection", model_pars = pars,
    par_dims = sim$dims_oi, mode = 0L, sim = sim,
    stan_args = rep(list(stan_args), nchains)
  )
}

# PSIS-LOO of the submodel with the importance weights of the reference model
# @param fit,fit_ref the submodel and the reference model
# @param ids output of projection_draw_ids()
projection_loo <- function(fit, fit_ref, ids) {
  ll <- log_lik(fit)
  ll_ref <- log_lik(fit_ref, draw_ids = ids$ref)
  r_eff <- r_eff_helper(exp(ll_ref), chain_id = ids$chain, allow_na = FALSE)
  psis <- loo::psis(-ll_ref, r_eff = r_eff)
  # TODO: replace the internal functions once loo exports this computation
  out <- loo:::importance_sampling_loo_object(
    pointwise = loo:::pointwise_loo_calcs(ll, psis),
    diagnostics = psis$diagnostics, dims = dim(psis),
    is_method = "psis", is_object = psis
  )
  attr(out, "yhash") <- hash_response(fit)
  class(out) <- c("loo_projection", class(out))
  out
}

#' @export
print.loo_projection <- function(x, ...) {
  cat("LOO of a projpred submodel. The elpd does not account for the ",
      "selection of the terms.\n", sep = "")
  class(x) <- setdiff(class(x), "loo_projection")
  print(x, ...)
}

# stop in functions that are not valid for projected draws
stop_if_projection <- function(x) {
  if (is.brmsfit_projection(x)) {
    stop2("This function is not available for projected draws. ",
          "See ?as_brmsfit.")
  }
}
