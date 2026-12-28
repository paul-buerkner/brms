#' Posterior Predictive Checks for \code{brmsfit} Objects
#'
#' Perform posterior predictive checks with the help
#' of the \pkg{bayesplot} package.
#'
#' @aliases pp_check
#'
#' @param object An object of class \code{brmsfit}.
#' @param type Type of the ppc plot as given by a character string.
#'   See \code{\link[bayesplot:PPC-overview]{PPC}} for an overview
#'   of currently supported types. You may also use an invalid
#'   type (e.g. \code{type = "xyz"}) to get a list of supported
#'   types in the resulting error message.
#' @param ndraws Positive integer indicating how many
#'  posterior draws should be used.
#'  If \code{NULL} all draws are used. If not specified,
#'  the number of posterior draws is chosen automatically.
#'  Ignored if \code{draw_ids} is not \code{NULL}.
#' @param prefix The prefix of the \pkg{bayesplot} function to be applied.
#'  Either `"ppc"` (posterior predictive check; the default)
#'  or `"ppd"` (posterior predictive distribution), the latter being the same
#'  as the former except that the observed data is not shown for `"ppd"`.
#' @param group Optional name of a factor variable in the model
#'  by which to stratify the ppc plot. This argument is required for
#'  ppc \code{*_grouped} types and ignored otherwise.
#' @param x Optional name of a variable in the model.
#'  Only used for ppc types having an \code{x} argument
#'  and ignored otherwise.
#' @param ... Further arguments passed to \code{\link{predict.brmsfit}}
#'   as well as to the PPC function specified in \code{type}.
#' @inheritParams prepare_predictions.brmsfit
#'
#' @return A ggplot object that can be further
#'  customized using the \pkg{ggplot2} package.
#'
#' @details For a detailed explanation of each of the ppc functions,
#' see the \code{\link[bayesplot:PPC-overview]{PPC}}
#' documentation of the \pkg{\link[bayesplot:bayesplot-package]{bayesplot}}
#' package.
#'
#' For the PIT types (for example \code{"loo_pit_ecdf"} and \code{"pit_ecdf"}),
#' \code{pp_check} computes the PIT values from the predictive CDF for most
#' models (see argument \code{output} of \code{\link{posterior_predict.brmsfit}}).
#' For the other models, \pkg{bayesplot} estimates them from random predictive
#' draws.
#'
#' The calibration types, for example \code{type = "calibration"}, compare
#' binary events with their predicted probabilities. For \code{bernoulli}
#' models, the event is \eqn{y = 1}. For other models, argument \code{q}
#' defines the event \eqn{y \le q}, or \eqn{y > q} with
#' \code{lower.tail = FALSE}. For discrete families, \code{output = "density"}
#' gives the event \eqn{y = q}. This is the only event for \code{categorical}
#' models, where \code{q} is the number of a category. With
#' \code{output = "random"}, \code{pp_check} uses random events instead of the
#' predicted probabilities. This is the default for models without a predictive
#' CDF in \pkg{brms}, for example \code{mixture} models, and for types that do
#' not support probabilities in \pkg{bayesplot}.
#'
#' The default band of the calibration types is
#' \code{interval = "consistency"}. It shows where the calibration curve of a
#' correct model would lie. For \code{interval = "confidence"}, \code{pp_check}
#' uses random events by default, because this band can have a width of zero
#' with predicted probabilities.
#'
#' @examples
#' \dontrun{
#' fit <-  brm(count ~ zAge + zBase * Trt
#'             + (1|patient) + (1|obs),
#'             data = epilepsy, family = poisson())
#'
#' pp_check(fit)  # shows dens_overlay plot by default
#' pp_check(fit, type = "error_hist", ndraws = 11)
#' pp_check(fit, type = "scatter_avg", ndraws = 100)
#' pp_check(fit, type = "stat_2d")
#' pp_check(fit, type = "rootogram")
#' pp_check(fit, type = "loo_pit_ecdf")
#'
#' ## calibration of the predicted probabilities of zero counts
#' pp_check(fit, type = "calibration", q = 0)
#' ## calibration of the predicted probabilities of the count 2
#' pp_check(fit, type = "calibration", q = 2, output = "density")
#'
#' ## get an overview of all valid types
#' pp_check(fit, type = "xyz")
#'
#' ## get a plot without the observed data
#' pp_check(fit, prefix = "ppd")
#' }
#'
#' @importFrom bayesplot pp_check
#' @export pp_check
#' @export
pp_check.brmsfit <- function(object, type, ndraws = NULL, prefix = c("ppc", "ppd"),
                             group = NULL, x = NULL, newdata = NULL, resp = NULL,
                             draw_ids = NULL, nsamples = NULL, subset = NULL, ...) {
  dots <- list(...)
  if (missing(type)) {
    type <- "dens_overlay"
  }
  type <- as_one_character(type)
  prefix <- match.arg(prefix)
  if (!is.null(group)) {
    group <- as_one_character(group)
  }
  if (!is.null(x)) {
    x <- as_one_character(x)
  }
  ndraws_given <- any(c("ndraws", "nsamples") %in% names(match.call()))
  ndraws <- use_alias(ndraws, nsamples)
  draw_ids <- use_alias(draw_ids, subset)
  resp <- validate_resp(resp, object, multiple = FALSE)
  if (prefix == "ppc") {
    # no type checking for prefix 'ppd' yet
    valid_types <- as.character(bayesplot::available_ppc(""))
    valid_types <- sub("^ppc_", "", valid_types)
    if (!type %in% valid_types) {
      stop2("Type '", type, "' is not a valid ppc type. ",
            "Valid types are:\n", collapse_comma(valid_types))
    }
  }
  ppc_fun <- get(paste0(prefix, "_", type), asNamespace("bayesplot"))

  object <- restructure(object)
  stopifnot_resp(object, resp)
  family <- family(object, resp = resp)
  if (has_multicol(family)) {
    stop2("'pp_check' is not implemented for this family.")
  }
  valid_vars <- names(model.frame(object))
  if ("group" %in% names(formals(ppc_fun))) {
    if (is.null(group)) {
      stop2("Argument 'group' is required for ppc type '", type, "'.")
    }
    if (!group %in% valid_vars) {
      stop2("Variable '", group, "' could not be found in the data.")
    }
  }
  if ("x" %in% names(formals(ppc_fun))) {
    if (!is.null(x) && !x %in% valid_vars) {
      stop2("Variable '", x, "' could not be found in the data.")
    }
  }
  bterms <- brmsterms(object$formula)
  # the calibration types compare binary events with their probabilities
  calib <- NULL
  if (prefix == "ppc" && grepl("calibration", type) &&
      !"prep" %in% names(dots)) {
    calib <- calibration_args(
      family, dots, ppc_fun, has_cdf = has_cdf_output(bterms, resp = resp)
    )
    dots[c("output", "q", "lower.tail", "log.p", "log")] <- NULL
  }
  if (type == "error_binned") {
    if (is_polytomous(family)) {
      stop2("Type '", type, "' is not available for polytomous models.")
    }
    method <- "posterior_epred"
  } else if (identical(calib$output, "epred")) {
    method <- "posterior_epred"
  } else {
    method <- "posterior_predict"
  }
  # the LOO types need the importance weights of all draws
  uses_loo <- any(c("lw", "psis_object") %in% names(formals(ppc_fun)))
  if (!ndraws_given) {
    aps_types <- c(
      "calibration", "calibration_grouped",
      "error_scatter_avg", "error_scatter_avg_vs_x",
      "intervals", "intervals_grouped",
      "loo_intervals", "loo_pit", "loo_pit_overlay",
      "loo_pit_qq", "loo_ribbon",
      "loo_pit_ecdf",
      'pit_ecdf', 'pit_ecdf_grouped',
      "ribbon", "ribbon_grouped",
      "rootogram", "scatter_avg", "scatter_avg_grouped",
      "stat", "stat_2d", "stat_freqpoly_grouped", "stat_grouped",
      "violin_grouped"
    )
    if (!is.null(draw_ids)) {
      ndraws <- NULL
    } else if (type %in% aps_types || uses_loo) {
      ndraws <- NULL
      message("Using all posterior draws for ppc type '",
              type, "' by default.")
    } else {
      ndraws <- 10
      message("Using 10 posterior draws for ppc type '",
              type, "' by default.")
    }
  }

  y <- NULL
  if (prefix == "ppc") {
    # y is ignored in prefix 'ppd' plots
    y <- get_y(object, resp = resp, newdata = newdata, ...)
  }
  if (!is.null(calib) && is.null(calib$q) && !all(y %in% c(0, 1, NA))) {
    stop2("The calibration types need a binary response. Set the ",
          "argument 'q' to plot the events 'y <= q'.")
  }
  draw_ids <- validate_draw_ids(object, draw_ids, ndraws)
  pred_args <- c(
    list(object, newdata = newdata, resp = resp, draw_ids = draw_ids),
    dots
  )
  if (isTRUE(calib$output %in% c("probability", "density"))) {
    c(pred_args) <- calib[c("output", "q", "lower.tail")]
  }
  # PIT values from the predictive CDF replace the PIT values that
  # bayesplot computes from the predictive draws
  pit_args <- c("pit", "pareto_pit", "output", "q", "lower.tail", "log.p")
  use_pit_output <- prefix == "ppc" &&
    "pit" %in% names(formals(ppc_fun)) &&
    !any(pit_args %in% names(dots)) &&
    has_pit_output(bterms, resp = resp)
  if (use_pit_output) {
    yrep <- do_call(method, c(pred_args, output = "pit"))
  } else {
    yrep <- do_call(method, pred_args)
  }

  if (anyNA(y)) {
    warning2("NA responses are not shown in 'pp_check'.")
    take <- !is.na(y)
    y <- y[take]
    yrep <- yrep[, take, drop = FALSE]
  }
  if (!is.null(calib$q)) {
    y <- calibration_event(y, calib)
    if (calib$output == "random") {
      yrep <- calibration_event(yrep, calib)
    }
  }

  data <- current_data(
    object, newdata = newdata, resp = resp,
    re_formula = NA, check_response = TRUE, ...
  )

  # prepare plotting arguments
  ppc_args <- list()
  if (prefix == "ppc") {
    ppc_args$y <- y
    ppc_args$yrep <- yrep
  } else if (prefix == "ppd") {
    ppc_args$ypred <- yrep
  }
  if (!is.null(group)) {
    ppc_args$group <- data[[group]]
  }
  if (!is.null(x)) {
    ppc_args$x <- data[[x]]
    if (!is_like_factor(ppc_args$x)) {
      ppc_args$x <- as.numeric(ppc_args$x)
    }
  }
  if ("lw" %in% setdiff(names(formals(ppc_fun)), names(ppc_args))) {
    # run loo instead of psis to allow for moment matching
    loo_object <- do_call(loo, c(pred_args, save_psis = TRUE))
    ppc_args$lw <- weights(loo_object$psis_object, log = TRUE)
  } else if ("psis_object" %in% setdiff(names(formals(ppc_fun)), names(ppc_args))) {
    # some PPCs may only support 'psis_object' but not 'lw' for whatever reason
    loo_object <- do_call(loo, c(pred_args, save_psis = TRUE))
    ppc_args$psis_object <- loo_object$psis_object
  }

  # censored responses are misleading when displayed in pp_check
  cens <- get_cens(bterms, data, resp = resp)
  is_censoring_type <- type %in% c("km_overlay", "km_overlay_grouped")
  if (!is.null(cens)) {
    if (is_censoring_type) {
      if (any(cens %in% c(-1, 2))) {
        warning2("Left and interval censored responses are not included.")
      }
      take <- cens %in% c(0, 1)
      ppc_args$status_y <- 1 - cens[take]
    } else {
      warning2("Censored responses are not included.")
      take <- !cens
    }
    if (!any(take)) {
      stop2("No valid responses found to include.")
    }
    ppc_args$y <- ppc_args$y[take]
    ppc_args$yrep <- ppc_args$yrep[, take, drop = FALSE]
    if (!is.null(ppc_args$group)) {
      ppc_args$group <- ppc_args$group[take]
    }
    if (!is.null(ppc_args$x)) {
      ppc_args$x <- ppc_args$x[take]
    }
    if (!is.null(ppc_args$lw)) {
      ppc_args$lw <- ppc_args$lw[, take, drop = FALSE]
    } else if (!is.null(ppc_args$psis_object)) {
      ppc_args$psis_object <- subset(ppc_args$psis_object, take)
    }
  } else if (is_censoring_type) {
    # status_y is mandatory for some ppc types
    ppc_args$status_y <- rep(1, length(ppc_args$y))
  }

  if (use_pit_output) {
    # average the PIT values over the draws, with PSIS weights for LOO types
    if (uses_loo) {
      # TODO: with 'moment_match = TRUE', the weights belong to the moment
      # matched draws, but the PIT values come from the original draws
      lw <- ppc_args$lw %||% weights(ppc_args$psis_object, log = TRUE)
      pit <- colSums(exp(lw) * ppc_args$yrep)
    } else {
      pit <- colMeans(ppc_args$yrep)
    }
    ppc_args$pit <- limit_pit(pit)
    ppc_args[c("yrep", "lw", "psis_object")] <- NULL
    if (type != "loo_pit_overlay") {
      # only 'loo_pit_overlay' uses y, to warn about binary data
      ppc_args$y <- NULL
    }
  }

  if (!is.null(calib) && calib$output != "random") {
    # TODO: with 'moment_match = TRUE', the LOO weights belong to the moment
    # matched draws, but the probabilities come from the original draws
    ppc_args$prep <- ppc_args$yrep
    ppc_args$yrep <- NULL
  }
  if ("interval" %in% names(formals(ppc_fun)) && is.null(dots$interval)) {
    # default band of the calibration types
    ppc_args$interval <- "consistency"
  }

  # most ... arguments are meant for the prediction function
  for_pred <- names(dots) %in% names(formals(prepare_predictions.brmsfit))
  ppc_args <- c(ppc_args, dots[!for_pred])

  do_call(ppc_fun, ppc_args)
}

# can 'pp_check' use the PIT values of 'posterior_predict' for the response?
# @param bterms a brmsterms or mvbrmsterms object
# @param resp optional name of the response
# @return TRUE or FALSE
has_pit_output <- function(bterms, resp = NULL) {
  # TODO: the PIT values of continuous families with a point mass are not
  # randomized
  no_pit <- c(
    "hurdle_gamma", "hurdle_lognormal", "xbeta", "zero_inflated_beta",
    "zero_one_inflated_beta", "zero_inflated_asym_laplace"
  )
  has_cdf_output(bterms, resp = resp, exclude = no_pit)
}

# can 'pp_check' use the predictive CDF of 'posterior_predict'?
# @param exclude names of further families without this output
# @return TRUE or FALSE
has_cdf_output <- function(bterms, resp = NULL, exclude = NULL) {
  if (is.mvbrmsterms(bterms)) {
    if (bterms$rescor) {
      return(FALSE)
    }
    bterms <- bterms$terms[[resp]]
  }
  exclude <- c(pp_output_random_only_families, "custom", exclude)
  !prepare_family(bterms)$fun %in% exclude
}

# limit PIT values to the open interval (0, 1), which rounding can leave
limit_pit <- function(pit) {
  eps <- .Machine$double.neg.eps
  pmin(pmax(pit, eps), 1 - eps)
}

# choose the binary event of the calibration types and its predictions
# @param family family of the response
# @param dots list of the '...' arguments of 'pp_check'
# @param ppc_fun the bayesplot function
# @param has_cdf does the model support the outputs of the predictive CDF?
# @return a list with the elements 'q', 'lower.tail', 'event' ("le", "gt" or
#   "eq") and 'output' ("epred", "probability", "density" or "random")
calibration_args <- function(family, dots, ppc_fun, has_cdf) {
  # '[[' avoids partial matching, for example of 'q' with 'qdots_quantiles'
  q <- dots[["q"]]
  if (!is.null(q)) {
    q <- as_one_numeric(q)
  }
  lower.tail <- as_one_logical(dots[["lower.tail"]] %||% TRUE)
  output <- dots[["output"]]
  interval <- dots[["interval"]]
  # does the type support predicted probabilities or random events?
  has_prep <- "prep" %in% names(formals(ppc_fun))
  has_yrep <- "yrep" %in% names(formals(ppc_fun))
  if (!is.null(output)) {
    output <- match.arg(output, c("probability", "density", "random"))
  } else if (!has_prep || (has_yrep && identical(interval, "confidence"))) {
    # the confidence band can have a width of zero with probabilities
    output <- "random"
  } else if (!is.null(q) && has_cdf) {
    output <- "probability"
  } else if (is.null(q) && family$family == "bernoulli") {
    output <- "epred"
  } else {
    output <- "random"
  }

  if (output == "random" && !has_yrep) {
    stop2("This type needs predicted probabilities. ",
          str_if(has_cdf, "Set 'q' and output = 'probability' or 'density'.",
                 "They are not available for this model."))
  }
  if (output != "random" && !has_prep) {
    stop2("This type supports only output = 'random' in this version of ",
          "bayesplot.")
  }
  if (output %in% c("probability", "density") && is.null(q)) {
    stop2("Argument 'q' is required for output '", output, "'.")
  }
  if (output == "density" && !identical(family_info(family, "type"), "int")) {
    stop2("Output 'density' requires a discrete family.")
  }

  # the categories of a categorical model have no order
  if (output == "density" || is_categorical(family)) {
    event <- "eq"
    if (output == "probability") {
      output <- "density"
    }
    if (!is.null(q) && !is_wholenumber(q)) {
      stop2("The event 'y == q' needs a whole number 'q'.")
    }
  } else if (lower.tail) {
    event <- "le"
  } else {
    event <- "gt"
  }
  nlist(q, lower.tail, event, output)
}

# binary events of the calibration types
# @param x vector or matrix of responses
# @param calib output of 'calibration_args'
# @return integer vector or matrix with the dimensions of 'x'
calibration_event <- function(x, calib) {
  out <- switch(calib$event,
    le = x <= calib$q,
    gt = x > calib$q,
    eq = x == calib$q
  )
  1L * out
}
