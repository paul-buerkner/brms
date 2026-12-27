# Most of the functions below have equivalents in Stan. Defining them in R is
# necessary to evaluate non-linear formulas containing these functions.

logit <- function(p) {
  log(p) - log1p(-p)
}

inv_logit <- function(x) {
  1 / (1 + exp(-x))
}

cloglog <- function(x) {
  log(-log1p(-x))
}

inv_cloglog <- function(x) {
  1 - exp(-exp(x))
}

Phi <- function(x) {
  pnorm(x)
}

# incomplete gamma funcion
incgamma <- function(a, x) {
  pgamma(x, shape = a) * gamma(a)
}

square <- function(x) {
  x^2
}

cbrt <- function(x) {
  x^(1/3)
}

exp2 <- function(x) {
  2^x
}

pow <- function(x, y) {
  x^y
}

inv <- function(x) {
  1/x
}

inv_sqrt <- function(x) {
  1/sqrt(x)
}

inv_square <- function(x) {
  1/x^2
}

hypot <- function(x, y) {
  stopifnot(all(x >= 0))
  stopifnot(all(y >= 0))
  sqrt(x^2 + y^2)
}

log1m <- function(x) {
  log(1 - x)
}

step <- function(x) {
  if (is.logical(x)) {
    warning2(
      "Consider using int_step() instead of step(), ",
      "because step(FALSE) = step(TRUE) = 1 in Stan."
    )
  }
  ifelse(x >= 0, 1, 0)
}

int_step <- function(x) {
  ifelse(x > 0, 1, 0)
}

#' Logarithm with a minus one offset.
#'
#' Computes \code{log(x - 1)}.
#'
#' @param x A numeric or complex vector.
#' @param base A positive or complex number: the base with respect to which
#'   logarithms are computed. Defaults to \emph{e} = \code{exp(1)}.
#'
#' @export
logm1 <- function(x, base = exp(1)) {
  log(x - 1, base = base)
}

#' Exponential function plus one.
#'
#' Computes \code{exp(x) + 1}.
#'
#' @param x A numeric or complex vector.
#'
#' @export
expp1 <- function(x) {
  exp(x) + 1
}

#' Scaled logit-link
#'
#' Computes \code{logit((x - lb) / (ub - lb))}
#'
#' @param x A numeric or complex vector.
#' @param lb Lower bound defaulting to \code{0}.
#' @param ub Upper bound defaulting to \code{1}.
#'
#' @return A numeric or complex vector.
#'
#' @export
logit_scaled <- function(x, lb = 0, ub = 1) {
  logit((x - lb) / (ub - lb))
}

#' Scaled inverse logit-link
#'
#' Computes \code{inv_logit(x) * (ub - lb) + lb}
#'
#' @param x A numeric or complex vector.
#' @param lb Lower bound defaulting to \code{0}.
#' @param ub Upper bound defaulting to \code{1}.
#'
#' @return A numeric or complex vector between \code{lb} and \code{ub}.
#'
#' @export
inv_logit_scaled <- function(x, lb = 0, ub = 1) {
  inv_logit(x) * (ub - lb) + lb
}

multiply_log <- function(x, y) {
  ifelse(x == y & x == 0, 0, x * log(y))
}

log1p_exp <- function(x) {
  # approaches identity(x) for x -> Inf
  out <- log1p(exp(x))
  ifelse(out < Inf, out, x)
}

# log(1 - exp(x)) for x < 0, following Stan's log1m_exp
# Uses the two-branch algorithm of Maechler (2012); the naive log1p(-exp(x))
# returns -Inf as x approaches 0 from below, because exp(x) rounds to 1
log1m_exp <- function(x) {
  out <- x
  out[] <- NaN
  near_zero <- which(x < 0 & x > -log(2))
  far <- which(x <= -log(2))
  out[near_zero] <- log(-expm1(x[near_zero]))
  out[far] <- log1p(-exp(x[far]))
  out[is.na(x)] <- x[is.na(x)]
  out
}

# complement of a probability given on the log scale, log(1 - exp(lp)).
# Stan's log1m_exp() returns NaN for lp >= 0, which is right for a generic
# argument; lp == 0 is a saturated probability rather than an out-of-domain
# one, so it maps to log(0) = -Inf here. lp > 0 is not a probability at all
# and is left as NaN
log1m_prob <- function(lp) {
  out <- log1m_exp(lp)
  out[!is.na(lp) & lp == 0] <- -Inf
  out
}

# log(exp(x) - exp(y)) for x >= y, following Stan's log_diff_exp
# Factoring out the larger term keeps the result usable when exp(x) and
# exp(y) both underflow, as they do for bounds far in the same tail (#1899)
log_diff_exp <- function(x, y) {
  stopifnot(length(x) == length(y))
  out <- x + log1m_exp(y - x)
  # as in Stan, equal arguments give log(0) = -Inf rather than NaN
  out[which(x == y & x < Inf)] <- -Inf
  out
}

log_sum_exp <- function(x, y) {
  max <- pmax(x, y)
  out <- max + log(exp(x - max) + exp(y - max))
  # two zero probabilities sum to zero rather than to NaN, as in Stan. The
  # infinite cases still differ from Stan, which returns Inf for them
  out[!is.na(max) & max == -Inf] <- -Inf
  out
}

# mean of the standard normal distribution truncated to [a, b] (see Wikipedia)
# The formula (dnorm(a) - dnorm(b)) / (pnorm(b) - pnorm(a)) gives NaN or Inf
# for bounds far in the tails. This function computes it on the log scale and
# reflects positive bounds to the lower tail, where pnorm() is accurate
# @param a,b lower and upper bounds (vectors or matrices of the same size)
# @return the truncated means with the dimensions of 'a'
trunc_mean_std_normal <- function(a, b) {
  flip <- a > 0
  lower <- ifelse(flip, -b, a)
  upper <- ifelse(flip, -a, b)
  log_norm <- log_diff_exp(
    pnorm(upper, log.p = TRUE), pnorm(lower, log.p = TRUE)
  )
  out <- exp(dnorm(lower, log = TRUE) - log_norm) -
    exp(dnorm(upper, log = TRUE) - log_norm)
  ifelse(flip, -out, out)
}

# stable row-wise log(sum(exp(x)))
log_sum_exp_rows <- function(x) {
  matrixStats::rowLogSumExps(matrix(x, nrow = dim(x)[1]))
}

log_mean_exp <- function(x) {
  max_x <- max(x)
  max_x + log(sum(exp(x - max_x))) - log(length(x))
}

log_expm1 <- function(x) {
  # approaches identity(x) for x -> Inf
  out <- log(expm1(x))
  ifelse(out < Inf, out, x)
}

# log(inv_logit(x)) and log(1 - inv_logit(x)), as Stan's built-ins compute
# them. The naive forms round inv_logit(x) to 1 from x = 36.74, which makes
# the first exactly 0 and the second -Inf, and to 0 below x = -709.78. These
# back the logit link in log_cdf() and log_ccdf()
log_inv_logit <- function(x) {
  plogis(x, log.p = TRUE)
}

log1m_inv_logit <- function(x) {
  plogis(x, lower.tail = FALSE, log.p = TRUE)
}

# log(inv_cloglog(x)) = log(1 - exp(-exp(x))), which is x to double precision
# below x = -37; exp(x) is subnormal below -708.4 and 0 below -745.13, which
# made log1m_exp() of it inaccurate and then NaN
log_inv_cloglog <- function(x) {
  out <- log1m_exp(-exp(x))
  small <- which(x < -37)
  out[small] <- x[small]
  out
}

scale_unit <- function(x, lb = min(x), ub = max(x)) {
  (x - lb) / (ub - lb)
}

fabs <- function(x) {
  abs(x)
}

log_softmax <- function(x) {
  ndim <- length(dim(x))
  if (ndim <= 1) {
    x <- matrix(x, nrow = 1)
    ndim <- length(dim(x))
  }
  dims <- dim(x)
  dnames <- dimnames(x)
  ncat <- dims[ndim]
  # one row per cell of the other dimensions; column-major storage keeps
  # each category contiguous, so this is a reshape rather than a copy
  dim(x) <- c(prod(dims[-ndim]), ncat)
  # factoring out the largest category keeps exp() from overflowing and
  # underflowing; a non-finite maximum is left in place, since shifting by
  # it would turn the other categories into NaN
  xmax <- matrixStats::rowMaxs(x)
  xmax[!is.finite(xmax)] <- 0
  x <- x - xmax
  x <- x - log(rowSums(exp(x)))
  dim(x) <- dims
  dimnames(x) <- dnames
  x
}

softmax <- function(x) {
  # log_softmax is more numerically stable #1401
  exp(log_softmax(x))
}

inv_odds <- function(x) {
  x / (1 + x)
}

# inspired by logit but with softplus instead of log
softit <- function(x) {
  log_expm1(x / (1 - x))
}

# inspired by inv_logit but with softplus instead of exp
inv_softit <- function(x) {
  y <- log1p_exp(x)
  y / (1 + y)
}

# inspired by inv_logit but with softplus instead of exp
log_inv_softit <- function(x) {
  y <- log1p_exp(x)
  out <- log(y) - log1p(y)
  # this is x to double precision below x = -37, while log1p_exp(x) loses
  # precision once exp(x) is subnormal and is 0 below x = -745.13
  small <- which(x < -37)
  out[small] <- x[small]
  out
}

# inspired by inv_logit but with softplus instead of exp
log1m_inv_softit <- function(x) {
  y <- log1p_exp(x)
  -log1p(y)
}

# names of built-in stan functons reimplemented in R within brms
names_stan_functions <- function() {
  c("logit", "inv_logit", "cloglog", "inv_cloglog", "Phi", "incgamma",
    "square", "cbrt", "exp2", "pow", "inv", "inv_sqrt", "inv_square",
    "hypot", "log1m", "step", "logm1", "expp1", "logit_scaled",
    "inv_logit_scaled", "multiply_log", "log1p_exp", "log1m_exp",
    "log_diff_exp", "log_sum_exp", "log_mean_exp", "log_expm1",
    "log_inv_logit", "log1m_inv_logit", "scale_unit", "fabs", "log_softmax",
    "softmax", "inv_odds", "softit", "inv_softit", "log_inv_softit",
    "log1m_inv_softit")
}

# create an environement with all the reimplemented stan functions in it
# see issue #1635 for discussion of this approach
env_stan_functions <- function(...) {
  env <- new.env(...)
  brms_env <- asNamespace("brms")
  for (f in names_stan_functions()) {
    env[[f]] <- get(f, brms_env)
  }
  env
}
