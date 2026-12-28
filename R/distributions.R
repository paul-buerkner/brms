#' The Student-t Distribution
#'
#' Density, distribution function, quantile function and random generation
#' for the Student-t distribution with location \code{mu}, scale \code{sigma},
#' and degrees of freedom \code{df}.
#'
#' @name StudentT
#'
#' @param x Vector of quantiles.
#' @param q Vector of quantiles.
#' @param p Vector of probabilities.
#' @param n Number of draws to sample from the distribution.
#' @param mu Vector of location values.
#' @param sigma Vector of scale values.
#' @param df Vector of degrees of freedom.
#' @param log Logical; If \code{TRUE}, values are returned on the log scale.
#' @param log.p Logical; If \code{TRUE}, values are returned on the log scale.
#' @param lower.tail Logical; If \code{TRUE} (default), return P(X <= x).
#'   Else, return P(X > x) .
#'
#' @details See \code{vignette("brms_families")} for details
#' on the parameterization.
#'
#' @seealso \code{\link[stats:TDist]{TDist}}
#'
#' @export
dstudent_t <- function(x, df, mu = 0, sigma = 1, log = FALSE) {
  if (isTRUE(any(sigma < 0))) {
    stop2("sigma must be non-negative.")
  }
  if (log) {
    dt((x - mu) / sigma, df = df, log = TRUE) - log(sigma)
  } else {
    dt((x - mu) / sigma, df = df) / sigma
  }
}

#' @rdname StudentT
#' @export
pstudent_t <- function(q, df, mu = 0, sigma = 1,
                       lower.tail = TRUE, log.p = FALSE) {
  if (isTRUE(any(sigma < 0))) {
    stop2("sigma must be non-negative.")
  }
  pt((q - mu) / sigma, df = df, lower.tail = lower.tail, log.p = log.p)
}

#' @rdname StudentT
#' @export
qstudent_t <-  function(p, df, mu = 0, sigma = 1,
                        lower.tail = TRUE, log.p = FALSE) {
  if (isTRUE(any(sigma < 0))) {
    stop2("sigma must be non-negative.")
  }
  mu + sigma * qt(p, df = df, lower.tail = lower.tail, log.p = log.p)
}

#' @rdname StudentT
#' @export
rstudent_t <- function(n, df, mu = 0, sigma = 1) {
  if (isTRUE(any(sigma < 0))) {
    stop2("sigma must be non-negative.")
  }
  mu + sigma * rt(n, df = df)
}

#' The Multivariate Normal Distribution
#'
#' Density function and random generation for the multivariate normal
#' distribution with mean vector \code{mu} and covariance matrix \code{Sigma}.
#'
#' @name MultiNormal
#'
#' @inheritParams StudentT
#' @param x Vector or matrix of quantiles. If \code{x} is a matrix,
#'   each row is taken to be a quantile.
#' @param mu Mean vector with length equal to the number of dimensions.
#' @param Sigma Covariance matrix.
#' @param check Logical; Indicates whether several input checks
#'   should be performed. Defaults to \code{FALSE} to improve
#'   efficiency.
#'
#' @details See the Stan user's manual \url{https://mc-stan.org/docs/}
#' for details on the parameterization
#'
#' @export
dmulti_normal <- function(x, mu, Sigma, log = FALSE, check = FALSE) {
  if (is.vector(x) || length(dim(x)) == 1L) {
    x <- matrix(x, ncol = length(x))
  }
  p <- ncol(x)
  if (check) {
    if (length(mu) != p) {
      stop2("Dimension of mu is incorrect.")
    }
    if (!all(dim(Sigma) == c(p, p))) {
      stop2("Dimension of Sigma is incorrect.")
    }
    if (!is_symmetric(Sigma)) {
      stop2("Sigma must be a symmetric matrix.")
    }
  }
  chol_Sigma <- chol(Sigma)
  rooti <- backsolve(chol_Sigma, t(x) - mu, transpose = TRUE)
  quads <- colSums(rooti^2)
  out <- -(p / 2) * log(2 * pi) - sum(log(diag(chol_Sigma))) - .5 * quads
  if (!log) {
    out <- exp(out)
  }
  out
}

#' @rdname MultiNormal
#' @export
rmulti_normal <- function(n, mu, Sigma, check = FALSE) {
  p <- length(mu)
  if (check) {
    if (!(is_wholenumber(n) && n > 0)) {
      stop2("n must be a positive integer.")
    }
    if (!all(dim(Sigma) == c(p, p))) {
      stop2("Dimension of Sigma is incorrect.")
    }
    if (!is_symmetric(Sigma)) {
      stop2("Sigma must be a symmetric matrix.")
    }
  }
  draws <- matrix(rnorm(n * p), nrow = n, ncol = p)
  sweep(draws %*% chol(Sigma), 2, mu, "+")
}

#' The Multivariate Student-t Distribution
#'
#' Density function and random generation for the multivariate Student-t
#' distribution with location vector \code{mu}, covariance matrix \code{Sigma},
#' and degrees of freedom \code{df}.
#'
#' @name MultiStudentT
#'
#' @inheritParams StudentT
#' @param x Vector or matrix of quantiles. If \code{x} is a matrix,
#'   each row is taken to be a quantile.
#' @param mu Location vector with length equal to the number of dimensions.
#' @param Sigma Covariance matrix.
#' @param check Logical; Indicates whether several input checks
#'   should be performed. Defaults to \code{FALSE} to improve
#'   efficiency.
#'
#' @details See the Stan user's manual \url{https://mc-stan.org/docs/}
#'   for details on the parameterization
#'
#' @export
dmulti_student_t <- function(x, df, mu, Sigma, log = FALSE, check = FALSE) {
  if (is.vector(x) || length(dim(x)) == 1L) {
    x <- matrix(x, ncol = length(x))
  }
  p <- ncol(x)
  if (check) {
    if (isTRUE(any(df <= 0))) {
      stop2("df must be greater than 0.")
    }
    if (length(mu) != p) {
      stop2("Dimension of mu is incorrect.")
    }
    if (!all(dim(Sigma) == c(p, p))) {
      stop2("Dimension of Sigma is incorrect.")
    }
    if (!is_symmetric(Sigma)) {
      stop2("Sigma must be a symmetric matrix.")
    }
  }
  chol_Sigma <- chol(Sigma)
  rooti <- backsolve(chol_Sigma, t(x) - mu, transpose = TRUE)
  quads <- colSums(rooti^2)
  out <- lgamma((p + df)/2) - (lgamma(df / 2) + sum(log(diag(chol_Sigma))) +
         p / 2 * log(pi * df)) - 0.5 * (df + p) * log1p(quads / df)
  if (!log) {
    out <- exp(out)
  }
  out
}

#' @rdname MultiStudentT
#' @export
rmulti_student_t <- function(n, df, mu, Sigma, check = FALSE) {
  p <- length(mu)
  if (isTRUE(any(df <= 0))) {
    stop2("df must be greater than 0.")
  }
  draws <- rmulti_normal(n, mu = rep(0, p), Sigma = Sigma, check = check)
  draws <- draws / sqrt(rchisq(n, df = df) / df)
  sweep(draws, 2, mu, "+")
}

#' The (Multivariate) Logistic Normal Distribution
#'
#' Density function and random generation for the (multivariate) logistic normal
#' distribution with latent mean vector \code{mu} and covariance matrix \code{Sigma}.
#'
#' @name LogisticNormal
#'
#' @inheritParams StudentT
#' @param x Vector or matrix of quantiles. If \code{x} is a matrix,
#'   each row is taken to be a quantile.
#' @param mu Mean vector with length equal to the number of dimensions.
#' @param Sigma Covariance matrix.
#' @param refcat A single integer indicating the reference category.
#'   Defaults to \code{1}.
#' @param check Logical; Indicates whether several input checks
#'   should be performed. Defaults to \code{FALSE} to improve
#'   efficiency.
#'
#' @export
dlogistic_normal <- function(x, mu, Sigma, refcat = 1, log = FALSE,
                             check = FALSE) {
  if (is.vector(x) || length(dim(x)) == 1L) {
    x <- matrix(x, ncol = length(x))
  }
  lx <- link_categorical(x, refcat)
  out <- dmulti_normal(lx, mu, Sigma, log = TRUE) - rowSums(log(x))
  if (!log) {
    out <- exp(out)
  }
  out
}

#' @rdname LogisticNormal
#' @export
rlogistic_normal <- function(n, mu, Sigma, refcat = 1, check = FALSE) {
  out <- rmulti_normal(n, mu, Sigma, check = check)
  inv_link_categorical(out, refcat = refcat)
}

#' The Skew-Normal Distribution
#'
#' Density, distribution function, and random generation for the
#' skew-normal distribution with mean \code{mu},
#' standard deviation \code{sigma}, and skewness \code{alpha}.
#'
#' @name SkewNormal
#'
#' @inheritParams StudentT
#' @param x,q Vector of quantiles.
#' @param mu Vector of mean values.
#' @param sigma Vector of standard deviation values.
#' @param alpha Vector of skewness values.
#' @param xi Optional vector of location values.
#'   If \code{NULL} (the default), will be computed internally.
#' @param omega Optional vector of scale values.
#'   If \code{NULL} (the default), will be computed internally.
#' @param tol Tolerance of the approximation used in the
#'   computation of quantiles.
#'
#' @details See \code{vignette("brms_families")} for details
#' on the parameterization.
#'
#' @export
dskew_normal <- function(x, mu = 0, sigma = 1, alpha = 0,
                         xi = NULL, omega = NULL, log = FALSE) {
  if (isTRUE(any(sigma < 0))) {
    stop2("sigma must be greater than 0.")
  }
  args <- cp2dp(mu, sigma, alpha, xi = xi, omega = omega, x = x)
  out <- with(args, {
    # do it like sn::dsn
    z <- (x - xi) / omega
    if (length(alpha) == 1L) {
      alpha <- rep(alpha, length(z))
    }
    logN <- -log(sqrt(2 * pi)) - log(omega) - z^2 / 2
    logS <- ifelse(
      abs(alpha) < Inf,
      pnorm(alpha * z, log.p = TRUE),
      log(as.numeric(sign(alpha) * z > 0))
    )
    out <- logN + logS - pnorm(0, log.p = TRUE)
    ifelse(abs(z) == Inf, -Inf, out)
  })
  if (!log) {
    out <- exp(out)
  }
  out
}

#' @rdname SkewNormal
#' @export
pskew_normal <- function(q, mu = 0, sigma = 1, alpha = 0,
                         xi = NULL, omega = NULL,
                         lower.tail = TRUE, log.p = FALSE) {
  require_package("mnormt")
  if (isTRUE(any(sigma < 0))) {
    stop2("sigma must be non-negative.")
  }
  args <- cp2dp(mu, sigma, alpha, xi = xi, omega = omega, q = q)
  out <- with(args, {
    # do it like sn::psn
    z <- (q - xi) / omega
    nz <- length(z)
    is_alpha_inf <- abs(alpha) == Inf
    delta[is_alpha_inf] <- sign(alpha[is_alpha_inf])
    out <- numeric(nz)
    for (k in seq_len(nz)) {
      if (is.infinite(z[k])) {
        if (z[k] > 0) {
          out[k] <- 1
        } else {
          out[k] <- 0
        }
      } else if (is_alpha_inf[k]) {
        if (alpha[k] > 0) {
          out[k] <- 2 * (pnorm(pmax(z[k], 0)) - 0.5)
        } else {
          out[k] <- 1 - 2 * (0.5 - pnorm(pmin(z[k], 0)))
        }
      } else {
        S <- matrix(c(1, -delta[k], -delta[k], 1), 2, 2)
        out[k] <- 2 * mnormt::biv.nt.prob(
          0, lower = rep(-Inf, 2), upper = c(z[k], 0),
          mean = c(0, 0), S = S
        )
      }
    }
    pmin(1, pmax(0, out))
  })
  if (!lower.tail) {
    out <- 1 - out
  }
  if (log.p) {
    out <- log(out)
  }
  out
}

#' @rdname SkewNormal
#' @export
qskew_normal <- function(p, mu = 0, sigma = 1, alpha = 0,
                         xi = NULL, omega = NULL,
                         lower.tail = TRUE, log.p = FALSE,
                         tol = 1e-8) {
  if (isTRUE(any(sigma < 0))) {
    stop2("sigma must be non-negative.")
  }
  p <- validate_p_dist(p, lower.tail = lower.tail, log.p = log.p)
  args <- cp2dp(mu, sigma, alpha, xi = xi, omega = omega, p = p)
  out <- with(args, {
    # do it like sn::qsn
    na <- is.na(p) | (p < 0) | (p > 1)
    zero <- (p == 0)
    one <- (p == 1)
    p <- replace(p, (na | zero | one), 0.5)
    cum <- skew_normal_cumulants(0, 1, alpha, n = 4)
    g1 <- cum[, 3] / cum[, 2]^(3 / 2)
    g2 <- cum[, 4] / cum[, 2]^2
    x <- qnorm(p)
    x <- x + (x^2 - 1) * g1 / 6 +
      x * (x^2 - 3) * g2 / 24 -
      x * (2 * x^2 - 5) * g1^2 / 36
    x <- cum[, 1] + sqrt(cum[, 2]) * x
    px <- pskew_normal(x, xi = 0, omega = 1, alpha = alpha)
    max_err <- 1
    while (max_err > tol) {
      x1 <- x - (px - p) /
        dskew_normal(x, xi = 0, omega = 1, alpha = alpha)
      x <- x1
      px <- pskew_normal(x, xi = 0, omega = 1, alpha = alpha)
      max_err <- max(abs(px - p))
      if (is.na(max_err)) {
        warning2("Approximation in 'qskew_normal' might have failed.")
      }
    }
    x <- replace(x, na, NA)
    x <- replace(x, zero, -Inf)
    x <- replace(x, one, Inf)
    as.numeric(xi + omega * x)
  })
  out
}

#' @rdname SkewNormal
#' @export
rskew_normal <- function(n, mu = 0, sigma = 1, alpha = 0,
                         xi = NULL, omega = NULL) {
  if (isTRUE(any(sigma < 0))) {
    stop2("sigma must be non-negative.")
  }
  args <- cp2dp(mu, sigma, alpha, xi = xi, omega = omega)
  with(args, {
    # do it like sn::rsn
    z1 <- rnorm(n)
    z2 <- rnorm(n)
    id <- z2 > args$alpha * z1
    z1[id] <- -z1[id]
    xi + omega * z1
  })
}

# convert skew-normal mixed-CP to DP parameterization
# @return a data.frame containing all relevant parameters
cp2dp <- function(mu = 0, sigma = 1, alpha = 0,
                  xi = NULL, omega = NULL, ...) {
  delta <- alpha / sqrt(1 + alpha^2)
  if (is.null(omega)) {
    omega <- sigma / sqrt(1 - 2 / pi * delta^2)
  }
  if (is.null(xi)) {
    xi <- mu - omega * delta * sqrt(2 / pi)
  }
  expand(dots = nlist(mu, sigma, alpha, xi, omega, delta, ...))
}

# helper function for qskew_normal
# code basis taken from sn::sn.cumulants
# uses xi and omega rather than mu and sigma
skew_normal_cumulants <- function(xi = 0, omega = 1, alpha = 0, n = 4) {
  cumulants_half_norm <- function(n) {
    n <- max(n, 2)
    n <- as.integer(2 * ceiling(n/2))
    half.n <- as.integer(n/2)
    m <- 0:(half.n - 1)
    a <- sqrt(2/pi)/(gamma(m + 1) * 2^m * (2 * m + 1))
    signs <- rep(c(1, -1), half.n)[seq_len(half.n)]
    a <- as.vector(rbind(signs * a, rep(0, half.n)))
    coeff <- rep(a[1], n)
    for (k in 2:n) {
      ind <- seq_len(k - 1)
      coeff[k] <- a[k] - sum(ind * coeff[ind] * a[rev(ind)]/k)
    }
    kappa <- coeff * gamma(seq_len(n) + 1)
    kappa[2] <- 1 + kappa[2]
    return(kappa)
  }

  args <- expand(dots = nlist(xi, omega, alpha))
  with(args, {
    # do it like sn::sn.cumulants
    delta <- alpha / sqrt(1 + alpha^2)
    kv <- cumulants_half_norm(n)
    if (length(kv) > n)  {
      kv <- kv[-(n + 1)]
    }
    kv[2] <- kv[2] - 1
    kappa <- outer(delta, 1:n, "^") *
      matrix(rep(kv, length(xi)), ncol = n, byrow = TRUE)
    kappa[, 2] <- kappa[, 2] + 1
    kappa <- kappa * outer(omega, 1:n, "^")
    kappa[, 1] <- kappa[, 1] + xi
    kappa
  })
}

# CDF of the inverse gamma function
pinvgamma <- function(q, shape, rate, lower.tail = TRUE, log.p = FALSE) {
  pgamma(1/q, shape, rate = rate, lower.tail = !lower.tail, log.p = log.p)
}

#' The von Mises Distribution
#'
#' Density, distribution function, quantile function and random generation
#' for the von Mises distribution with location \code{mu}, and precision
#' \code{kappa}.
#'
#' @name VonMises
#'
#' @inheritParams StudentT
#' @param x,q Vector of quantiles between \code{-pi} and \code{pi}.
#' @param kappa Vector of precision values.
#' @param acc Accuracy of numerical approximations.
#' @param tol Tolerance of the approximation used in the
#'   quantile function.
#'
#' @details See \code{vignette("brms_families")} for details
#' on the parameterization.
#'
#' @export
dvon_mises <- function(x, mu, kappa, log = FALSE) {
  if (isTRUE(any(kappa < 0))) {
    stop2("kappa must be non-negative")
  }
  # expects x in [-pi, pi] rather than [0, 2*pi] as CircStats::dvm
  be <- besselI(kappa, nu = 0, expon.scaled = TRUE)
  out <- -log(2 * pi * be) + kappa * (cos(x - mu) - 1)
  if (!log) {
    out <- exp(out)
  }
  out
}

#' @rdname VonMises
#' @export
pvon_mises <- function(q, mu, kappa, lower.tail = TRUE,
                       log.p = FALSE, acc = 1e-20) {
  if (isTRUE(any(kappa < 0))) {
    stop2("kappa must be non-negative")
  }
  pi <- base::pi
  pi2 <- 2 * pi
  q <- (q + pi) %% pi2
  mu <- (mu + pi) %% pi2
  args <- expand(q = q, mu = mu, kappa = kappa)
  q <- args$q
  mu <- args$mu
  kappa <- args$kappa
  rm(args)

  # code basis taken from CircStats::pvm but improved
  # considerably with respect to speed and stability
  rec_sum <- function(q, kappa, acc, sum = 0, i = 1) {
    # compute the sum of of besselI functions recursively
    term <- (besselI(kappa, nu = i) * sin(i * q)) / i
    sum <- sum + term
    rd <- abs(term) >= acc
    if (sum(rd)) {
      sum[rd] <- rec_sum(
        q[rd], kappa[rd], acc, sum = sum[rd], i = i + 1
      )
    }
    sum
  }

  .pvon_mises <- function(q, kappa, acc) {
    sum <- rec_sum(q, kappa, acc)
    q / pi2 + sum / (pi * besselI(kappa, nu = 0))
  }

  out <- rep(NA, length(mu))
  zero_mu <- mu == 0
  if (sum(zero_mu)) {
    out[zero_mu] <- .pvon_mises(q[zero_mu], kappa[zero_mu], acc)
  }
  lq_mu <- q <= mu
  if (sum(lq_mu)) {
    upper <- (q[lq_mu] - mu[lq_mu]) %% pi2
    upper[upper == 0] <- pi2
    lower <- (-mu[lq_mu]) %% pi2
    out[lq_mu] <-
      .pvon_mises(upper, kappa[lq_mu], acc) -
      .pvon_mises(lower, kappa[lq_mu], acc)
  }
  uq_mu <- q > mu
  if (sum(uq_mu)) {
    upper <- q[uq_mu] - mu[uq_mu]
    lower <- mu[uq_mu] %% pi2
    out[uq_mu] <-
      .pvon_mises(upper, kappa[uq_mu], acc) +
      .pvon_mises(lower, kappa[uq_mu], acc)
  }
  if (!lower.tail) {
    out <- 1 - out
  }
  if (log.p) {
    out <- log(out)
  }
  out
}

#' @rdname VonMises
#' @export
qvon_mises <- function(p, mu, kappa, lower.tail = TRUE, log.p = FALSE,
                       acc = 1e-20, tol = 1e-8) {
  if (isTRUE(any(kappa < 0))) {
    stop2("kappa must be non-negative")
  }
  pi <- base::pi
  p <- validate_p_dist(p, lower.tail = lower.tail, log.p = log.p)
  args <- do_call(expand, nlist(p, mu, kappa))
  eps <- 1e-10
  out <- vapply(seq_along(args$p), function(i) {
    p_i <- args$p[i]
    if (!is.finite(p_i)) {
      return(p_i)
    }
    if (p_i <= 0) {
      return(-pi)
    }
    if (p_i >= 1) {
      return(pi)
    }
    if (args$kappa[i] == 0) {
      return(-pi + 2 * pi * p_i)
    }
    f <- function(q) {
      pvon_mises(q, mu = args$mu[i], kappa = args$kappa[i], acc = acc) - p_i
    }
    lo <- -pi + eps
    hi <- pi - eps
    if (f(lo) * f(hi) > 0) {
      return(NA_real_)
    }
    uniroot(f, c(lo, hi), tol = tol)$root
  }, numeric(1))
  dim(out) <- attributes(args)$max_dim
  out
}

#' @rdname VonMises
#' @export
rvon_mises <- function(n, mu, kappa) {
  if (isTRUE(any(kappa < 0))) {
    stop2("kappa must be non-negative")
  }
  args <- expand(mu = mu, kappa = kappa, length = n)
  mu <- args$mu
  kappa <- args$kappa
  rm(args)
  pi <- base::pi
  mu <- mu + pi

  # code basis taken from CircStats::rvm but improved
  # considerably with respect to speed and stability
  rvon_mises_outer <- function(r, mu, kappa) {
    n <- length(r)
    U1 <- runif(n, 0, 1)
    z <- cos(pi * U1)
    f <- (1 + r * z) / (r + z)
    c <- kappa * (r - f)
    U2 <- runif(n, 0, 1)
    outer <- is.na(f) | is.infinite(f) |
      !(c * (2 - c) - U2 > 0 | log(c / U2) + 1 - c >= 0)
    inner <- !outer
    out <- rep(NA, n)
    if (sum(inner)) {
      out[inner] <- rvon_mises_inner(f[inner], mu[inner])
    }
    if (sum(outer)) {
      # evaluate recursively until a valid sample is found
      out[outer] <- rvon_mises_outer(r[outer], mu[outer], kappa[outer])
    }
    out
  }

  rvon_mises_inner <- function(f, mu) {
    n <- length(f)
    U3 <- runif(n, 0, 1)
    (sign(U3 - 0.5) * acos(f) + mu) %% (2 * pi)
  }

  a <- 1 + (1 + 4 * (kappa^2))^0.5
  b <- (a - (2 * a)^0.5) / (2 * kappa)
  r <- (1 + b^2) / (2 * b)
  # indicates underflow due to kappa being close to zero
  is_uf <- is.na(r) | is.infinite(r)
  not_uf <- !is_uf
  out <- rep(NA, n)
  if (sum(is_uf)) {
    out[is_uf] <- runif(sum(is_uf), 0, 2 * pi)
  }
  if (sum(not_uf)) {
    out[not_uf] <- rvon_mises_outer(r[not_uf], mu[not_uf], kappa[not_uf])
  }
  out - pi
}

#' The Exponentially Modified Gaussian Distribution
#'
#' Density, distribution function, quantile function, and random generation
#' for the exponentially modified Gaussian distribution with
#' mean \code{mu} and standard deviation \code{sigma} of the gaussian
#' component, as well as scale \code{beta} of the exponential
#' component.
#'
#' @name ExGaussian
#'
#' @inheritParams StudentT
#' @param x,q Vector of quantiles.
#' @param mu Vector of means of the combined distribution.
#' @param sigma Vector of standard deviations of the gaussian component.
#' @param beta Vector of scales of the exponential component.
#' @param tol Tolerance of the approximation used in the
#'   quantile function. Default 1e-8.
#'
#' @details See \code{vignette("brms_families")} for details
#' on the parameterization.
#'
#' @export
dexgaussian <- function(x, mu, sigma, beta, log = FALSE) {
  if (isTRUE(any(sigma < 0))) {
    stop2("sigma must be non-negative.")
  }
  if (isTRUE(any(beta < 0))) {
    stop2("beta must be non-negative.")
  }
  args <- nlist(x, mu, sigma, beta)
  args <- do_call(expand, args)
  args$mu <- with(args, mu - beta)
  args$z <- with(args, x - mu - sigma^2 / beta)

  out <- with(args,
    -log(beta) - (z + sigma^2 / (2 * beta)) / beta +
      pnorm(z / sigma, log.p = TRUE)
  )
  if (!log) {
    out <- exp(out)
  }
  out
}

#' @rdname ExGaussian
#' @export
pexgaussian <- function(q, mu, sigma, beta,
                        lower.tail = TRUE, log.p = FALSE) {
  if (isTRUE(any(sigma < 0))) {
    stop2("sigma must be non-negative.")
  }
  if (isTRUE(any(beta < 0))) {
    stop2("beta must be non-negative.")
  }
  args <- nlist(q, mu, sigma, beta)
  args <- do_call(expand, args)
  args$mu <- with(args, mu - beta)
  args$z <- with(args, q - mu - sigma^2 / beta)

  # the cdf is a difference of two terms and the survival function is their
  # sum, so each tail is taken in the form that does not cancel
  out <- with(args, {
    k <- ((mu + sigma^2 / beta)^2 - mu^2 - 2 * q * sigma^2 / beta) /
      (2 * sigma^2)
    if (lower.tail) {
      log_diff_exp(
        pnorm((q - mu) / sigma, log.p = TRUE),
        pnorm(z / sigma, log.p = TRUE) + k
      )
    } else {
      # sigma^2 / beta far above 1 makes k large enough that the second term
      # loses its leading digits and the sum can exceed 1. beta is then
      # negligible against sigma, so the leading term alone is the answer
      lead <- pnorm(-(q - mu) / sigma, log.p = TRUE)
      lS <- log_sum_exp(lead, pnorm(z / sigma, log.p = TRUE) + k)
      # subset assignment rather than ifelse, which turns NaN into NA and
      # returns a logical vector for empty input
      lS[!is.na(lS) & lS > 0] <- lead[!is.na(lS) & lS > 0]
      lS
    }
  })
  if (!log.p) {
    out <- exp(out)
  }
  out
}

#' @rdname ExGaussian
#' @export
qexgaussian <- function(p, mu, sigma, beta, lower.tail = TRUE, log.p = FALSE,
                        tol = 1e-8) {
  if (isTRUE(any(sigma < 0))) {
    stop2("sigma must be non-negative.")
  }
  if (isTRUE(any(beta < 0))) {
    stop2("beta must be non-negative.")
  }
  p <- validate_p_dist(p, lower.tail = lower.tail, log.p = log.p)
  args <- do_call(expand, nlist(p, mu, sigma, beta))
  out <- vapply(seq_along(args$p), function(i) {
    p_i <- args$p[i]
    if (!is.finite(p_i)) {
      return(p_i)
    }
    if (p_i <= 0) {
      return(-Inf)
    }
    if (p_i >= 1) {
      return(Inf)
    }
    f <- function(x) {
      pexgaussian(x, mu = args$mu[i], sigma = args$sigma[i],
                  beta = args$beta[i]) - p_i
    }
    sd <- sqrt(args$sigma[i]^2 + args$beta[i]^2)
    center <- qnorm(p_i, mean = args$mu[i], sd = sd)
    lo <- center - sd
    hi <- center + sd
    while (f(lo) > 0 && lo > -1e12) {
      lo <- lo - sd
    }
    while (f(hi) < 0 && hi < 1e12) {
      hi <- hi + sd
    }
    if (f(lo) * f(hi) > 0) {
      return(NA_real_)
    }
    uniroot(f, c(lo, hi), tol = tol)$root
  }, numeric(1))
  dim(out) <- attributes(args)$max_dim
  out
}

#' @rdname ExGaussian
#' @export
rexgaussian <- function(n, mu, sigma, beta) {
  if (isTRUE(any(sigma < 0))) {
    stop2("sigma must be non-negative.")
  }
  if (isTRUE(any(beta < 0))) {
    stop2("beta must be non-negative.")
  }
  mu <- mu - beta
  rnorm(n, mean = mu, sd = sigma) + rexp(n, rate = 1 / beta)
}

#' The Frechet Distribution
#'
#' Density, distribution function, quantile function and random generation
#' for the Frechet distribution with location \code{loc}, scale \code{scale},
#' and shape \code{shape}.
#'
#' @name Frechet
#'
#' @inheritParams StudentT
#' @param x,q Vector of quantiles.
#' @param loc Vector of locations.
#' @param scale Vector of scales.
#' @param shape Vector of shapes.
#'
#' @details See \code{vignette("brms_families")} for details
#' on the parameterization.
#'
#' @export
dfrechet <- function(x, loc = 0, scale = 1, shape = 1, log = FALSE) {
  if (isTRUE(any(scale <= 0))) {
    stop2("Argument 'scale' must be positive.")
  }
  if (isTRUE(any(shape <= 0))) {
    stop2("Argument 'shape' must be positive.")
  }
  x <- (x - loc) / scale
  args <- nlist(x, loc, scale, shape)
  args <- do_call(expand, args)
  out <- with(args,
    log(shape / scale) - (1 + shape) * log(x) - x^(-shape)
  )
  if (!log) {
    out <- exp(out)
  }
  out
}

#' @rdname Frechet
#' @export
pfrechet <- function(q, loc = 0, scale = 1, shape = 1,
                     lower.tail = TRUE, log.p = FALSE) {
  if (isTRUE(any(scale <= 0))) {
    stop2("Argument 'scale' must be positive.")
  }
  if (isTRUE(any(shape <= 0))) {
    stop2("Argument 'shape' must be positive.")
  }
  q <- pmax((q - loc) / scale, 0)
  # log F(q) = -q^(-shape) is exact, so both tails stay on the log scale
  lcdf <- -q^(-shape)
  out <- if (lower.tail) lcdf else log1m_prob(lcdf)
  if (!log.p) {
    out <- exp(out)
  }
  out
}

#' @rdname Frechet
#' @export
qfrechet <- function(p, loc = 0, scale = 1, shape = 1,
                     lower.tail = TRUE, log.p = FALSE) {
  if (isTRUE(any(scale <= 0))) {
    stop2("Argument 'scale' must be positive.")
  }
  if (isTRUE(any(shape <= 0))) {
    stop2("Argument 'shape' must be positive.")
  }
  p <- validate_p_dist(p, lower.tail = lower.tail, log.p = log.p)
  loc + scale * (-log(p))^(-1/shape)
}

#' @rdname Frechet
#' @export
rfrechet <- function(n, loc = 0, scale = 1, shape = 1) {
  if (isTRUE(any(scale <= 0))) {
    stop2("Argument 'scale' must be positive.")
  }
  if (isTRUE(any(shape <= 0))) {
    stop2("Argument 'shape' must be positive.")
  }
  loc + scale * rexp(n)^(-1 / shape)
}

#' The Shifted Log Normal Distribution
#'
#' Density, distribution function, quantile function and random generation
#' for the shifted log normal distribution with mean \code{meanlog},
#' standard deviation \code{sdlog}, and shift parameter \code{shift}.
#'
#' @name Shifted_Lognormal
#'
#' @inheritParams StudentT
#' @param x,q Vector of quantiles.
#' @param meanlog Vector of means.
#' @param sdlog Vector of standard deviations.
#' @param shift Vector of shifts.
#'
#' @details See \code{vignette("brms_families")} for details
#' on the parameterization.
#'
#' @export
dshifted_lnorm <- function(x, meanlog = 0, sdlog = 1, shift = 0, log = FALSE) {
  args <- nlist(dist = "lnorm", x, shift, meanlog, sdlog, log)
  do_call(dshifted, args)
}

#' @rdname Shifted_Lognormal
#' @export
pshifted_lnorm <- function(q, meanlog = 0, sdlog = 1, shift = 0,
                           lower.tail = TRUE, log.p = FALSE) {
  args <- nlist(dist = "lnorm", q, shift, meanlog, sdlog, lower.tail, log.p)
  do_call(pshifted, args)
}

#' @rdname Shifted_Lognormal
#' @export
qshifted_lnorm <- function(p, meanlog = 0, sdlog = 1, shift = 0,
                           lower.tail = TRUE, log.p = FALSE) {
  args <- nlist(dist = "lnorm", p, shift, meanlog, sdlog, lower.tail, log.p)
  do_call(qshifted, args)
}

#' @rdname Shifted_Lognormal
#' @export
rshifted_lnorm <- function(n, meanlog = 0, sdlog = 1, shift = 0) {
  args <- nlist(dist = "lnorm", n, shift, meanlog, sdlog)
  do_call(rshifted, args)
}

#' The Inverse Gaussian Distribution
#'
#' Density, distribution function, quantile function and random generation
#' for the inverse Gaussian distribution with location \code{mu},
#' and shape \code{shape}.
#'
#' The quantile function has no known closed form and is therefore computed
#' numerically via inversion of the cumulative distribution function.
#'
#' @name InvGaussian
#'
#' @inheritParams StudentT
#' @param x,q Vector of quantiles.
#' @param mu Vector of locations.
#' @param shape Vector of shapes.
#' @param tol Tolerance of the approximation used in the
#'   quantile function. Default 1e-8.
#'
#' @details See \code{vignette("brms_families")} for details
#' on the parameterization.
#'
#' @export
dinv_gaussian <- function(x, mu = 1, shape = 1, log = FALSE) {
  if (isTRUE(any(mu <= 0))) {
    stop2("Argument 'mu' must be positive.")
  }
  if (isTRUE(any(shape <= 0))) {
    stop2("Argument 'shape' must be positive.")
  }
  args <- nlist(x, mu, shape)
  args <- do_call(expand, args)
  out <- with(args,
    0.5 * log(shape / (2 * pi)) -
    1.5 * log(x) - 0.5 * shape * (x - mu)^2 / (x * mu^2)
  )
  if (!log) {
    out <- exp(out)
  }
  out
}

#' @rdname InvGaussian
#' @export
pinv_gaussian <- function(q, mu = 1, shape = 1, lower.tail = TRUE,
                          log.p = FALSE) {
  if (isTRUE(any(mu <= 0))) {
    stop2("Argument 'mu' must be positive.")
  }
  if (isTRUE(any(shape <= 0))) {
    stop2("Argument 'shape' must be positive.")
  }
  args <- nlist(q, mu, shape)
  args <- do_call(expand, args)
  # q outside (0, Inf) has a known value but would give NaN below, via
  # sqrt(shape / q) for q < 0 and 0 * Inf for q = Inf. Evaluate those entries
  # at a placeholder and overwrite them afterwards (NA stays NA)
  q_low <- !is.na(args$q) & args$q <= 0
  q_high <- !is.na(args$q) & args$q == Inf
  args$q[q_low | q_high] <- 1
  # mirrors inv_gaussian_lcdf() in inst/chunks/fun_inv_gaussian.stan; taking
  # the sum on the log scale avoids overflow of exp(2 * shape / mu)
  if (lower.tail) {
    out <- with(args, log_sum_exp(
      pnorm(sqrt(shape / q) * (q / mu - 1), log.p = TRUE),
      2 * shape / mu + pnorm(-sqrt(shape / q) * (q / mu + 1), log.p = TRUE)
    ))
  } else {
    # S(q) = Phi(-a) - exp(2 * shape / mu) * Phi(b), which stays accurate
    # well past the point where log1m_exp() of the cdf does. The two terms
    # are asymptotically equal, since 2 * shape / mu - b^2 / 2 equals
    # -a^2 / 2 identically, so the far tail still cancels and saturates to
    # -Inf; recovering it needs an asymptotic expansion
    out <- with(args, {
      lhs <- pnorm(-sqrt(shape / q) * (q / mu - 1), log.p = TRUE)
      rhs <- 2 * shape / mu +
        pnorm(-sqrt(shape / q) * (q / mu + 1), log.p = TRUE)
      log_diff_exp(pmax(lhs, rhs), rhs)
    })
  }
  # log probabilities of the entries outside the support
  out[q_low] <- if (lower.tail) -Inf else 0
  out[q_high] <- if (lower.tail) 0 else -Inf
  if (!log.p) {
    out <- exp(out)
  }
  out
}

#' @rdname InvGaussian
#' @export
qinv_gaussian <- function(p, mu = 1, shape = 1, lower.tail = TRUE,
                          log.p = FALSE, tol = 1e-8) {
  if (isTRUE(any(mu <= 0))) {
    stop2("Argument 'mu' must be positive.")
  }
  if (isTRUE(any(shape <= 0))) {
    stop2("Argument 'shape' must be positive.")
  }
  p <- validate_p_dist(p, lower.tail = lower.tail, log.p = log.p)
  args <- do_call(expand, nlist(p, mu, shape))
  out <- vapply(seq_along(args$p), function(i) {
    p_i <- args$p[i]
    if (!is.finite(p_i)) {
      return(p_i)
    }
    if (p_i <= 0) {
      return(0)
    }
    if (p_i >= 1) {
      return(Inf)
    }
    f <- function(x) {
      pinv_gaussian(x, mu = args$mu[i], shape = args$shape[i]) - p_i
    }
    lo <- .Machine$double.eps
    hi <- args$mu[i]
    while (f(hi) < 0 && hi < 1e12) {
      hi <- hi * 2
    }
    if (f(lo) * f(hi) > 0) {
      return(NA_real_)
    }
    uniroot(f, c(lo, hi), tol = tol)$root
  }, numeric(1))
  dim(out) <- attributes(args)$max_dim
  out
}

#' @rdname InvGaussian
#' @export
rinv_gaussian <- function(n, mu = 1, shape = 1) {
  # create random numbers for the inverse gaussian distribution
  # Args:
  #   Args: see dinv_gaussian
  if (isTRUE(any(mu <= 0))) {
    stop2("Argument 'mu' must be positive.")
  }
  if (isTRUE(any(shape <= 0))) {
    stop2("Argument 'shape' must be positive.")
  }
  args <- nlist(mu, shape, length = n)
  args <- do_call(expand, args)
  # algorithm from wikipedia
  args$y <- rnorm(n)^2
  args$x <- with(args,
    mu + (mu^2 * y) / (2 * shape) - mu / (2 * shape) *
      sqrt(4 * mu * shape * y + mu^2 * y^2)
  )
  args$z <- runif(n)
  with(args, ifelse(z <= mu / (mu + x), x, mu^2 / x))
}

#' The Beta-binomial Distribution
#'
#' Cumulative density & mass functions, and random number generation for the
#' Beta-binomial distribution using the following re-parameterisation of the
#' \href{https://mc-stan.org/docs/2_29/functions-reference/beta-binomial-distribution.html}{Stan
#' Beta-binomial definition}:
#' \itemize{
#'  \item{\code{mu = alpha * beta}} mean probability of trial success.
#'  \item{\code{phi = (1 - mu) * beta}} precision or over-dispersion, component.
#' }
#'
#' The quantile function has no known closed form for this parameterization and
#' is therefore computed numerically via inversion of the cumulative
#' distribution function over the finite support \code{0:size}.
#'
#' @name BetaBinomial
#'
#' @inheritParams StudentT
#' @param x,q Vector of quantiles.
#' @param size Vector of number of trials (zero or more).
#' @param mu Vector of means.
#' @param phi Vector of precisions.
#'
#' @export
dbeta_binomial <- function(x, size, mu, phi, log = FALSE) {
  require_package("extraDistr")
  alpha <- mu * phi
  beta <- (1 - mu) * phi
  extraDistr::dbbinom(x, size, alpha = alpha, beta = beta, log = log)
}

#' @rdname BetaBinomial
#' @export
pbeta_binomial <- function(q, size, mu, phi, lower.tail = TRUE, log.p = FALSE) {
  require_package("extraDistr")
  alpha <- mu * phi
  beta <- (1 - mu) * phi
  extraDistr::pbbinom(q, size, alpha = alpha, beta = beta,
                      lower.tail = lower.tail, log.p = log.p)
}

#' @rdname BetaBinomial
#' @export
qbeta_binomial <- function(p, size, mu, phi, lower.tail = TRUE, log.p = FALSE) {
  require_package("extraDistr")
  p <- validate_p_dist(p, lower.tail = lower.tail, log.p = log.p)
  args <- do_call(expand, nlist(p, size, mu, phi))
  out <- vapply(seq_along(args$p), function(i) {
    if (!is.finite(args$p[i])) {
      return(args$p[i])
    }
    alpha <- args$mu[i] * args$phi[i]
    beta <- (1 - args$mu[i]) * args$phi[i]
    x <- 0:args$size[i]
    cdf <- cumsum(extraDistr::dbbinom(x, args$size[i], alpha = alpha, beta = beta))
    ind <- which(cdf >= args$p[i])[1]
    if (is.na(ind)) {
      args$size[i]
    } else {
      x[ind]
    }
  }, numeric(1))
  dim(out) <- attributes(args)$max_dim
  out
}

#' @rdname BetaBinomial
#' @export
rbeta_binomial <- function(n, size, mu, phi) {
  # beta location-scale probabilities
  probs <- rbeta(n, mu * phi, (1 - mu) * phi)
  # binomial draws
  rbinom(n, size = size, prob = probs)
}

#' The Generalized Extreme Value Distribution
#'
#' Density, distribution function, and random generation
#' for the generalized extreme value distribution with
#' location \code{mu}, scale \code{sigma} and shape \code{xi}.
#'
#' @name GenExtremeValue
#'
#' @inheritParams StudentT
#' @param x,q Vector of quantiles.
#' @param mu Vector of locations.
#' @param sigma Vector of scales.
#' @param xi Vector of shapes.
#'
#' @details See \code{vignette("brms_families")} for details
#' on the parameterization.
#'
#' @export
dgen_extreme_value <- function(x, mu = 0, sigma = 1, xi = 0, log = FALSE) {
  if (isTRUE(any(sigma <= 0))) {
    stop2("sigma bust be positive.")
  }
  x <- (x - mu) / sigma
  args <- nlist(x, mu, sigma, xi)
  args <- do_call(expand, args)
  args$t <- with(args, 1 + xi * x)
  out <- with(args, ifelse(
    xi == 0,
    -log(sigma) - x - exp(-x),
    -log(sigma) - (1 + 1 / xi) * log(t) - t^(-1 / xi)
  ))
  if (!log) {
    out <- exp(out)
  }
  out
}

#' @rdname GenExtremeValue
#' @export
pgen_extreme_value <- function(q, mu = 0, sigma = 1, xi = 0,
                               lower.tail = TRUE, log.p = FALSE) {
  if (isTRUE(any(sigma <= 0))) {
    stop2("sigma bust be positive.")
  }
  q <- (q - mu) / sigma
  args <- nlist(q, mu, sigma, xi)
  args <- do_call(expand, args)
  # log F(q) = -t is exact, so both tails stay on the log scale. Outside the
  # support 1 + xi * q turns negative and the power is meaningless, so the
  # two endpoints are set directly: F = 0 below the support when xi > 0 and
  # F = 1 above it when xi < 0
  lcdf <- with(args, ifelse(
    xi == 0,
    -exp(-q),
    ifelse(
      1 + xi * q > 0,
      -(1 + xi * q)^(-1 / xi),
      ifelse(xi > 0, -Inf, 0)
    )
  ))
  out <- if (lower.tail) lcdf else log1m_prob(lcdf)
  if (!log.p) {
    out <- exp(out)
  }
  out
}

#' @rdname GenExtremeValue
#' @export
qgen_extreme_value <- function(p, mu = 0, sigma = 1, xi = 0,
                               lower.tail = TRUE, log.p = FALSE) {
  if (isTRUE(any(sigma <= 0))) {
    stop2("sigma bust be positive.")
  }
  p <- validate_p_dist(p, lower.tail = lower.tail, log.p = log.p)
  args <- nlist(p, mu, sigma, xi)
  args <- do_call(expand, args)
  out <- with(args, ifelse(
    xi == 0,
    mu - sigma * log(-log(p)),
    mu - sigma * (1 - (-log(p)) ^ (-xi)) / xi
  ))
  out
}

#' @rdname GenExtremeValue
#' @export
rgen_extreme_value <- function(n, mu = 0, sigma = 1, xi = 0) {
  if (isTRUE(any(sigma <= 0))) {
    stop2("sigma bust be positive.")
  }
  args <- nlist(mu, sigma, xi, length = n)
  args <- do_call(expand, args)
  with(args, ifelse(
    xi == 0,
    mu - sigma * log(rexp(n)),
    mu + sigma * (rexp(n)^(-xi) - 1) / xi
  ))
}

#' The Asymmetric Laplace Distribution
#'
#' Density, distribution function, quantile function and random generation
#' for the asymmetric Laplace distribution with location \code{mu},
#' scale \code{sigma} and asymmetry parameter \code{quantile}.
#'
#' @name AsymLaplace
#'
#' @inheritParams StudentT
#' @param x,q Vector of quantiles.
#' @param mu Vector of locations.
#' @param sigma Vector of scales.
#' @param quantile Asymmetry parameter corresponding to quantiles
#'   in quantile regression (hence the name).
#'
#' @details See \code{vignette("brms_families")} for details
#' on the parameterization.
#'
#' @export
dasym_laplace <- function(x, mu = 0, sigma = 1, quantile = 0.5,
                          log = FALSE) {
  out <- ifelse(x < mu,
    yes = (quantile * (1 - quantile) / sigma) *
           exp((1 - quantile) * (x - mu) / sigma),
    no = (quantile * (1 - quantile) / sigma) *
          exp(-quantile * (x - mu) / sigma)
  )
  if (log) {
    out <- log(out)
  }
  out
}

#' @rdname AsymLaplace
#' @export
pasym_laplace <- function(q, mu = 0, sigma = 1, quantile = 0.5,
                          lower.tail = TRUE, log.p = FALSE) {
  # below mu the cdf is exact in logs, above it the survival function is;
  # each side is obtained from the other with log1m_exp()
  lcdf_lo <- log(quantile) + (1 - quantile) * (q - mu) / sigma
  lccdf_hi <- log1p(-quantile) - quantile * (q - mu) / sigma
  if (lower.tail) {
    out <- ifelse(q < mu, lcdf_lo, log1m_prob(lccdf_hi))
  } else {
    out <- ifelse(q < mu, log1m_prob(lcdf_lo), lccdf_hi)
  }
  # ifelse() returns the type of its test, which is logical for empty input;
  # set the type without dropping dim or names
  storage.mode(out) <- "double"
  if (!log.p) {
    out <- exp(out)
  }
  out
}

#' @rdname AsymLaplace
#' @export
qasym_laplace <- function(p, mu = 0, sigma = 1, quantile = 0.5,
                          lower.tail = TRUE, log.p = FALSE) {
  p <- validate_p_dist(p, lower.tail = lower.tail, log.p = log.p)
  if (length(quantile) == 1L) {
    quantile <- rep(quantile, length(mu))
  }
  ifelse(p < quantile,
    yes = mu + ((sigma * log(p / quantile)) / (1 - quantile)),
    no = mu - ((sigma * log((1 - p) / (1 - quantile))) / quantile)
  )
}

#' @rdname AsymLaplace
#' @export
rasym_laplace <- function(n, mu = 0, sigma = 1, quantile = 0.5) {
  u <- runif(n)
  qasym_laplace(u, mu = mu, sigma = sigma, quantile = quantile)
}

# The Discrete Weibull Distribution
#
# Density, distribution function, quantile function and random generation
# for the discrete Weibull distribution with location \code{mu} and
# shape \code{shape}.
#
# @name DiscreteWeibull
#
# @inheritParams StudentT
# @param mu Location parameter in the unit interval.
# @param shape Positive shape parameter.
#
# @details See \code{vignette("brms_families")} for details
# on the parameterization.
#
# @export
ddiscrete_weibull <- function(x, mu, shape, log = FALSE) {
  if (isTRUE(any(mu < 0 | mu > 1))) {
    stop2("mu bust be between 0 and 1.")
  }
  if (isTRUE(any(shape <= 0))) {
    stop2("shape bust be positive.")
  }
  x <- round(x)
  out <- mu^x^shape - mu^(x + 1)^shape
  out[x < 0] <- 0
  if (log) {
    out <- log(out)
  }
  out
}

# @rdname DiscreteWeibull
# @export
pdiscrete_weibull <- function(x, mu, shape, lower.tail = TRUE, log.p = FALSE) {
  if (isTRUE(any(mu < 0 | mu > 1))) {
    stop2("mu bust be between 0 and 1.")
  }
  if (isTRUE(any(shape <= 0))) {
    stop2("shape bust be positive.")
  }
  x <- round(x)
  # log S(x) = (x + 1)^shape * log(mu) is exact, so both tails stay on the
  # log scale
  lccdf <- (x + 1)^shape * log(mu)
  if (lower.tail) {
    out <- log1m_prob(lccdf)
    out[x < 0] <- -Inf
  } else {
    out <- lccdf
    out[x < 0] <- 0
  }
  if (!log.p) {
    out <- exp(out)
  }
  out
}

# @rdname DiscreteWeibull
# @export
qdiscrete_weibull <- function(p, mu, shape, lower.tail = TRUE, log.p = FALSE) {
  if (isTRUE(any(mu < 0 | mu > 1))) {
    stop2("mu bust be between 0 and 1.")
  }
  if (isTRUE(any(shape <= 0))) {
    stop2("shape bust be positive.")
  }
  p <- validate_p_dist(p, lower.tail = lower.tail, log.p = log.p)
  ceiling((log(1 - p) / log(mu))^(1 / shape) - 1)
}

# @rdname DiscreteWeibull
# @export
rdiscrete_weibull <- function(n, mu, shape) {
  u <- runif(n, 0, 1)
  qdiscrete_weibull(u, mu, shape)
}

# mean of the discrete weibull distribution
# @param mu location parameter
# @param shape shape parameter
# @param M maximal evaluated element of the series
# @param thres threshold for new elements at which to stop evaluation
mean_discrete_weibull <- function(mu, shape, M = 1000, thres = 0.001) {
  opt_M <- ceiling(max((log(thres) / log(mu))^(1 / shape)))
  if (opt_M <= M) {
    M <- opt_M
  } else {
    # avoid the loop below running too slow
    warning2(
      "Approximating the mean of the 'discrete_weibull' ",
      "distribution failed and results be inaccurate."
    )
  }
  out <- 0
  for (y in seq_len(M)) {
    out <- out + mu^y^shape
  }
  # approximation of the residual series (see Englehart & Li, 2011)
  # returns unreasonably large values presumably due to numerical issues
  out
}

# PDF of the COM-Poisson distribution
# com_poisson in brms uses the mode parameterization
dcom_poisson <- function(x, mu, shape, log = FALSE) {
  x <- round(x)
  log_mu <- log(mu)
  log_Z <- log_Z_com_poisson(log_mu, shape)
  out <- shape * (x * log_mu - lgamma(x + 1)) - log_Z
  if (!log) {
    out <- exp(out)
  }
  out
}

# random numbers from the COM-Poisson distribution
rcom_poisson <- function(n, mu, shape, M = 10000) {
  n <- check_n_rdist(n, mu, shape)
  qcom_poisson(runif(n), mu, shape, M = M)
}

# CDF of the COM-Poisson distribution
pcom_poisson <- function(x, mu, shape, lower.tail = TRUE, log.p = FALSE) {
  args <- expand(x = floor(x), mu = mu, shape = shape)
  x <- args$x
  out <- rep(if (lower.tail) -Inf else 0, length(x))
  dim(out) <- attributes(args)$max_dim
  out[is.na(x)] <- x[is.na(x)]
  out[which(x == Inf)] <- if (lower.tail) 0 else -Inf
  valid <- which(is.finite(x) & x >= 0)
  if (length(valid)) {
    out[valid] <- com_poisson_log_cdf(x[valid], log(args$mu[valid]),
                                     args$shape[valid], lower.tail)
  }
  if (!log.p) out <- exp(out)
  out
}

# quantile function of the COM-Poisson distribution
qcom_poisson <- function(p, mu, shape, lower.tail = TRUE, log.p = FALSE,
                         M = 10000) {
  p <- validate_p_dist(p, lower.tail = lower.tail, log.p = log.p)
  args <- expand(p = p, mu = mu, shape = shape)
  p <- args$p
  mu <- args$mu
  shape <- args$shape
  M <- as.integer(as_one_numeric(M))
  if (M < 0) stop2("'M' must be nonnegative.")
  out <- rep(NA_real_, length(p))
  dim(out) <- attributes(args)$max_dim
  out[!is.finite(p)] <- p[!is.finite(p)]
  poisson <- which(is.finite(p) & shape == 1)
  out[poisson] <- qpois(p[poisson], mu[poisson])
  out[which(p == 0)] <- 0
  out[which(p == 1)] <- Inf
  use <- which(is.finite(p) & p > 0 & p < 1 & shape != 1)
  if (!length(use)) return(out)
  log_mu <- log(mu[use])
  shape <- shape[use]
  p <- p[use]
  log_Z <- log_Z_com_poisson(log_mu, shape)
  # Compare the smaller tail on its log scale. Binary search preserves M as
  # the largest admissible quantile, without accumulating rounded CDF terms.
  reached <- function(x, j) {
    lp <- com_poisson_log_cdf(x, log_mu[j], shape[j], log_Z = log_Z[j])
    upper <- p[j] > 0.5
    if (any(upper)) {
      lp[upper] <- com_poisson_log_cdf(x[upper], log_mu[j[upper]],
        shape[j[upper]], lower.tail = FALSE, log_Z = log_Z[j[upper]])
    }
    ifelse(upper, lp <= log1p(-p[j]), lp >= log(p[j]))
  }
  j <- seq_along(use)
  found <- reached(rep(M, length(j)), j)
  if (any(!found)) {
    warning2("Computing quantiles of the 'com_poisson' distribution failed in ",
             sum(!found), " cases.")
  }
  lo <- rep(-1, length(j))
  hi <- rep(M, length(j))
  active <- which(found & hi - lo > 1)
  while (length(active)) {
    mid <- floor((lo[active] + hi[active]) / 2)
    yes <- reached(mid, active)
    hi[active[yes]] <- mid[yes]
    lo[active[!yes]] <- mid[!yes]
    active <- which(found & hi - lo > 1)
  }
  out[use[found]] <- hi[found]
  out
}

# Mode-centred sum with geometric bounds on omitted mass; see Shmueli et al.
# (2005), Appendix B.1, Eqs. (33)-(35), doi:10.1111/j.1467-9876.2005.00474.x.
# Apply the bounds in both directions and additionally bound the first moment.
# M limits terms per direction; thres controls relative mass/moment tails.
# If the first omitted weight is a at count t and outward ratios are <= r < 1:
#   omitted mass <= a / (1 - r)
#   right first moment <= a * (t / (1 - r) + r / (1 - r)^2)
#   left first moment <= t * a / (1 - r), since remaining counts are <= t.
com_poisson_sum <- function(log_mu, shape, M = 100000, thres = 1e-12) {
  args <- expand(log_mu = log_mu, shape = shape)
  log_mu <- args$log_mu
  shape <- args$shape
  M <- as.integer(as_one_numeric(M))
  thres <- as_one_numeric(thres)
  if (M < 0 || !is.finite(thres) || thres <= 0 || thres >= 1) {
    stop2("Invalid COM-Poisson summation controls.")
  }
  if (any(!is.finite(log_mu)) || any(!is.finite(shape) | shape <= 0)) {
    stop2("COM-Poisson requires finite positive 'mu' and 'shape'.")
  }
  mode <- floor(exp(log_mu))
  if (any(!is.finite(mode))) stop2("COM-Poisson modal location is too large.")
  mass <- rep(1, length(mode))
  log_moment <- log(mode)
  for (direction in c(-1, 1)) {
    k <- mode
    lt <- rep(0, length(mode))
    active <- seq_along(mode)
    for (i in 0:M) {
      if (!length(active)) break
      j <- active
      lr <- if (direction < 0) {
        shape[j] * (log(k[j]) - log_mu[j])
      } else shape[j] * (log_mu[j] - log(k[j] + 1))
      # Successive ratios decrease away from the mode. Their current value
      # therefore bounds all remaining ratios by a geometric sequence.
      tail <- moment_tail <- rep(Inf, length(j))
      decreasing <- which(lr < 0)
      if (length(decreasing)) {
        h <- decreasing
        denom <- -expm1(lr[h])
        tail[h] <- lt[j[h]] + lr[h] - log(denom)
        factor <- if (direction < 0) pmax(k[j[h]] - 1, 0) else
          k[j[h]] + 1 + exp(lr[h]) / denom
        moment_tail[h] <- tail[h] + log(factor)
      }
      done <- tail <= log(thres / 2) + log(mass[j]) &
        moment_tail <= log(thres / 2) + log_moment[j]
      if (direction < 0) done[k[j] == 0] <- TRUE
      active <- j[!done]
      if (!length(active)) break
      if (i == M) stop2("COM-Poisson summation failed to converge within M terms per direction.")
      h <- which(!done)
      lt[active] <- lt[active] + lr[h]
      k[active] <- k[active] + direction
      w <- exp(lt[active])
      mass[active] <- mass[active] + w
      log_moment[active] <- log_sum_exp(log_moment[active], log(k[active]) + lt[active])
    }
  }
  out <- list(logZ = shape * (mode * log_mu - lgamma(mode + 1)) + log(mass),
              mean = exp(log_moment - log(mass)))
  dim(out$logZ) <- dim(out$mean) <- attributes(args)$max_dim
  out
}

# Log of an unnormalized one-sided sum, starting at its boundary. Log sums
# also permit traversing the mode when the initially chosen tail exceeds 1/2.
com_poisson_log_tail <- function(x, log_mu, shape, lower, M = 100000,
                                 thres = 1e-12) {
  k <- ifelse(lower, x, x + 1)
  first <- shape * (k * log_mu - lgamma(k + 1))
  total <- lt <- rep(0, length(k))
  active <- seq_along(k)
  for (i in 0:M) {
    if (!length(active)) break
    j <- active
    lr <- shape[j] * ifelse(lower[j], log(k[j]) - log_mu[j],
                            log_mu[j] - log(k[j] + 1))
    bound <- rep(Inf, length(j))
    h <- which(lr < 0)
    bound[h] <- lt[j[h]] + lr[h] - log(-expm1(lr[h]))
    done <- bound <= log(thres) + total[j]
    done[lower[j] & k[j] == 0] <- TRUE
    active <- j[!done]
    if (!length(active)) break
    if (i == M) stop2("COM-Poisson tail sum failed to converge within M terms.")
    lt[active] <- lt[active] + lr[!done]
    k[active] <- k[active] + ifelse(lower[active], -1, 1)
    total[active] <- log_sum_exp(total[active], lt[active])
  }
  first + total
}

# Finite nonnegative cutoffs only. Always evaluate the smaller probability
# directly, keeping the far survival tail usable for censoring/truncation.
com_poisson_log_cdf <- function(x, log_mu, shape, lower.tail = TRUE,
                                log_Z = log_Z_com_poisson(log_mu, shape)) {
  lower <- x < floor(exp(log_mu))
  lp <- com_poisson_log_tail(x, log_mu, shape, lower) - log_Z
  switch <- which(lp > -log(2))
  if (length(switch)) {
    lower[switch] <- !lower[switch]
    lp[switch] <- com_poisson_log_tail(x[switch], log_mu[switch], shape[switch],
                                      lower[switch]) - log_Z[switch]
  }
  lp <- pmin(lp, 0)
  complement <- lower != lower.tail
  lp[complement] <- log1m_prob(lp[complement])
  lp
}

# Same empirical Gaunt region as Stan, compared on the log scale.
# These thresholds are tested, not a uniform error bound.
com_poisson_use_approx <- function(log_mu, shape) {
  log_shape <- log(shape)
  log_mu + log_shape >= log(200) & log_mu - log_shape >= log(50)
}

# Gaunt et al. (2019), Eq. (A.31), doi:10.1007/s10463-017-0629-6.
# Retain three corrections, avoiding large powers of shape.
# The mean is d log(Z) / d log(mu) / shape for the same expansion.
com_poisson_approx <- function(log_mu, shape) {
  mu <- exp(log_mu)
  a <- shape / mu
  b <- 1 / (shape * mu)
  t1 <- (a - b) / 24
  t2 <- (a - b) * (a + 23 * b) / 1152
  t3 <- (a - b) * (5 * a^2 - 298 * a * b + 11237 * b^2) / 414720
  correction <- t1 + t2 + t3
  list(logZ = shape * mu - (shape - 1) / 2 * (log(2 * pi) + log_mu) -
         log(shape) / 2 + log1p(correction),
       mean = mu - (1 - 1 / shape) / 2 -
         (t1 + 2 * t2 + 3 * t3) / (shape * (1 + correction)))
}

# Shared normalizer/mean policy. approx = FALSE forces direct summation.
# M and thres apply only to the direct sum, not the approximation error.
com_poisson_normalizer <- function(log_mu, shape, M = 100000, thres = 1e-12,
                                   approx = TRUE) {
  approx <- as_one_logical(approx)
  M <- as.integer(as_one_numeric(M))
  thres <- as_one_numeric(thres)
  if (M < 0 || !is.finite(thres) || thres <= 0 || thres >= 1) {
    stop2("Invalid COM-Poisson summation controls.")
  }
  args <- expand(log_mu = log_mu, shape = shape)
  log_mu <- args$log_mu
  shape <- args$shape
  if (any(!is.finite(log_mu)) || any(!is.finite(shape) | shape <= 0)) {
    stop2("COM-Poisson requires finite positive 'mu' and 'shape'.")
  }
  if (any(!is.finite(exp(log_mu)))) stop2("COM-Poisson modal location is too large.")
  use_approx <- approx & com_poisson_use_approx(log_mu, shape)
  out <- list(logZ = numeric(length(log_mu)), mean = numeric(length(log_mu)))
  for (use in c(TRUE, FALSE)) {
    j <- which(use_approx == use)
    if (!length(j)) next
    a <- if (use) com_poisson_approx(log_mu[j], shape[j]) else
      com_poisson_sum(log_mu[j], shape[j], M, thres)
    out$logZ[j] <- a$logZ
    out$mean[j] <- a$mean
  }
  dim(out$logZ) <- dim(out$mean) <- attributes(args)$max_dim
  out
}

# log_mu is log modal location. Main distribution interfaces still use mu.
log_Z_com_poisson <- function(log_mu, shape, M = 100000, thres = 1e-12,
                              approx = TRUE) {
  com_poisson_normalizer(log_mu, shape, M, thres, approx)$logZ
}

mean_com_poisson <- function(mu, shape, M = 100000, thres = 1e-12,
                             approx = TRUE) {
  com_poisson_normalizer(log(mu), shape, M, thres, approx)$mean
}

# PMF of the generalized Poisson distribution (GP-1)
# gen_poisson1 in brms uses the mean-dispersion parameterization
# theta = mu / sigma and lambda = 1 - 1 / sigma of Consul's GP
dgen_poisson1 <- function(x, mu, sigma, log = FALSE) {
  gen_poisson1_check_pars(mu, sigma)
  args <- expand(x = round(x), mu = mu, sigma = sigma)
  x <- args$x
  theta <- args$mu / args$sigma
  lambda <- (args$sigma - 1) / args$sigma
  z <- theta + lambda * x
  out <- rep(-Inf, length(x))
  valid <- x >= 0 & z > 0
  out[valid] <- log(theta[valid]) + (x[valid] - 1) * log(z[valid]) -
    z[valid] - lgamma(x[valid] + 1)
  if (!log) {
    out <- exp(out)
  }
  out <- gen_poisson1_nan_invalid(out, args$mu, args$sigma)
  dim(out) <- attributes(args)$max_dim
  out
}

# random numbers from the generalized Poisson distribution (GP-1)
rgen_poisson1 <- function(n, mu, sigma) {
  n <- check_n_rdist(n, mu, sigma)
  qgen_poisson1(runif(n), mu, sigma)
}

# CDF of the generalized Poisson distribution (GP-1)
pgen_poisson1 <- function(q, mu, sigma, lower.tail = TRUE, log.p = FALSE) {
  gen_poisson1_check_pars(mu, sigma)
  args <- expand(q = floor(q), mu = mu, sigma = sigma)
  q <- args$q
  mu <- args$mu
  sigma <- args$sigma
  out <- rep(if (lower.tail) -Inf else 0, length(q))
  out[is.na(q)] <- q[is.na(q)]
  out[which(q == Inf)] <- if (lower.tail) 0 else -Inf
  valid <- which(is.finite(q) & q >= 0 & gen_poisson1_valid_pars(mu, sigma))
  if (length(valid)) {
    out[valid] <- gen_poisson1_log_cdf(
      q[valid], mu[valid], sigma[valid], lower.tail = lower.tail
    )
  }
  if (!log.p) {
    out <- exp(out)
  }
  out <- gen_poisson1_nan_invalid(out, mu, sigma)
  dim(out) <- attributes(args)$max_dim
  out
}

# quantile function of the generalized Poisson distribution (GP-1)
qgen_poisson1 <- function(p, mu, sigma, lower.tail = TRUE, log.p = FALSE,
                          M = 10000) {
  gen_poisson1_check_pars(mu, sigma)
  p <- validate_p_dist(p, lower.tail = lower.tail, log.p = log.p)
  args <- expand(p = p, mu = mu, sigma = sigma)
  p <- args$p
  mu <- args$mu
  sigma <- args$sigma
  ymax <- gen_poisson1_ymax(mu, sigma)
  out <- rep(NA_real_, length(p))
  invalid <- !gen_poisson1_valid_pars(mu, sigma)
  # with unrenormalized PMF, the CDF may never reach p
  # so the end of the support is returned instead
  is_one <- !is.na(p) & p >= 1 & !invalid
  out[is_one] <- ymax[is_one]
  todo <- !is.na(p) & !is_one & !invalid
  # accumulate the CDF exactly as in gen_poisson1_log_cdf so that both
  # return bitwise identical CDF values for the same arguments
  lcdf <- rep(-Inf, length(p))
  k <- 0
  while (any(todo) && k <= M) {
    term <- dgen_poisson1(k, mu[todo], sigma[todo], log = TRUE)
    if (k == 0) {
      lcdf[todo] <- term
    } else {
      lcdf[todo] <- log_sum_exp(lcdf[todo], term)
    }
    done <- todo & (exp(pmin(lcdf, 0)) >= p | k >= ymax)
    out[done] <- k
    todo <- todo & !done
    k <- k + 1
  }
  if (any(todo)) {
    out[todo] <- M
    warning2(
      "Computing quantiles of the 'gen_poisson1' distribution was ",
      "stopped at M = ", M, " for some values."
    )
  }
  out <- gen_poisson1_nan_invalid(out, mu, sigma)
  dim(out) <- attributes(args)$max_dim
  out
}

# Finite nonnegative cutoffs only. The lower tail is always summed directly.
# The upper tail is a direct sum if ymax <= 40, where the PMF's sum can be
# off 1 by up to ~4e-3, and is otherwise the complement of the lower tail
# unless that is below delta and the direct sum is predicted to stop within
# M terms. This mirrors gen_poisson1_lccdf in Stan.
gen_poisson1_log_cdf <- function(x, mu, sigma, lower.tail = TRUE,
                                 delta = 1e-4, M = 1000) {
  ymax <- gen_poisson1_ymax(mu, sigma)
  # sum the PMF over 0, ..., x; the unrenormalized PMF may sum to slightly
  # more than 1, so the result is capped at 0
  lcdf <- dgen_poisson1(0, mu, sigma, log = TRUE)
  # terms beyond the truncated support are zero and can be skipped
  kmax <- max(pmin(x, ymax))
  k <- 1
  while (k <= kmax) {
    sel <- which(x >= k)
    term <- dgen_poisson1(k, mu[sel], sigma[sel], log = TRUE)
    lcdf[sel] <- log_sum_exp(lcdf[sel], term)
    k <- k + 1
  }
  lcdf <- pmin(lcdf, 0)
  if (lower.tail) {
    return(lcdf)
  }
  out <- rep(-Inf, length(x))
  small <- which(ymax <= 40)
  if (length(small)) {
    out[small] <- gen_poisson1_upper_sum(
      x[small], mu[small], sigma[small], M = 40
    )
  }
  large <- which(!ymax <= 40)
  out[large] <- log1m_prob(lcdf[large])
  direct <- large[which(
    lcdf[large] > log1p(-delta) & gen_poisson1_short_tail(sigma[large], M)
  )]
  if (length(direct)) {
    upper_sum <- gen_poisson1_upper_sum(
      x[direct], mu[direct], sigma[direct], M = M
    )
    conv <- !is.na(upper_sum)
    out[direct[conv]] <- upper_sum[conv]
  }
  out
}

# Upper tail P(Y > x) summed directly. Past the mode, the ratios of
# successive terms decrease if lambda < 0 and otherwise first decrease and
# then increase towards lambda * exp(1 - lambda) from below, so r, the larger
# of the current and the limiting ratio, bounds all later ratios: after a
# term a, the omitted mass is at most a * r / (1 - r).
# M limits the number of terms; NA where the sum did not converge within
# them. thres controls the relative omitted mass.
gen_poisson1_upper_sum <- function(x, mu, sigma, M = 1000, thres = 1e-12) {
  lambda <- (sigma - 1) / sigma
  lr_inf <- rep(-Inf, length(lambda))
  pos <- lambda > 0
  lr_inf[pos] <- log(lambda[pos]) + 1 - lambda[pos]
  k <- x + 1
  lt <- dgen_poisson1(k, mu, sigma, log = TRUE)
  total <- lt
  todo <- seq_along(x)
  steps <- 0
  while (length(todo) && steps < M) {
    lr <- dgen_poisson1(k[todo] + 1, mu[todo], sigma[todo], log = TRUE) -
      lt[todo]
    r <- pmax(lr, lr_inf[todo])
    # lt is -Inf if x + 1 lies beyond a finite support
    done <- lt[todo] == -Inf |
      r < 0 & lt[todo] + r - log1m_exp(r) <= log(thres) + total[todo]
    go <- todo[!done]
    lt[go] <- lt[go] + lr[!done]
    k[go] <- k[go] + 1
    total[go] <- log_sum_exp(total[go], lt[go])
    todo <- go
    steps <- steps + 1
  }
  total[todo] <- NA_real_
  total
}

# Whether the direct sum of the upper tail is predicted to stop within M
# terms: past the mode, the terms decay at least as fast as
# lambda * exp(1 - lambda) if lambda > 0, and faster otherwise.
gen_poisson1_short_tail <- function(sigma, M, thres = 1e-12) {
  lambda <- (sigma - 1) / sigma
  out <- rep(TRUE, length(lambda))
  pos <- which(lambda > 0)
  lr_inf <- log(lambda[pos]) + 1 - lambda[pos]
  out[pos] <- lr_inf < 0 & (log(thres) + log1m_exp(lr_inf)) / lr_inf <= M
  out
}

# Largest value of the support, finite only if sigma < 1 (underdispersion).
gen_poisson1_ymax <- function(mu, sigma) {
  out <- rep(Inf, max(length(mu), length(sigma)))
  mu <- rep_len(mu, length(out))
  sigma <- rep_len(sigma, length(out))
  under <- sigma < 1
  # largest integer y with mu + (sigma - 1) * y > 0
  out[under] <- ceiling(mu[under] / (1 - sigma[under])) - 1
  out
}

# Consul's conditions lambda >= max(-1, -theta / 4), which ensure at least
# five support points and keep the unrenormalized PMF close to summing to 1.
gen_poisson1_valid_pars <- function(mu, sigma) {
  sigma >= 0.5 & mu + 4 * (sigma - 1) > 0
}

# NaN, with a single warning, where Consul's conditions are violated.
gen_poisson1_nan_invalid <- function(out, mu, sigma) {
  invalid <- which(!gen_poisson1_valid_pars(mu, sigma))
  if (length(invalid)) {
    out[invalid] <- NaN
    warning2(
      "NaNs produced: some combinations of 'mu' and 'sigma' violate ",
      "Consul's conditions for the 'gen_poisson1' distribution, ",
      "that is, sigma >= 0.5 and, if mu < 4, sigma > 1 - mu / 4."
    )
  }
  out
}

gen_poisson1_check_pars <- function(mu, sigma) {
  if (isTRUE(any(mu <= 0))) {
    stop2("mu must be positive.")
  }
  if (isTRUE(any(sigma <= 0))) {
    stop2("sigma must be positive.")
  }
  invisible(TRUE)
}

#' The Dirichlet Distribution
#'
#' Density function and random number generation for the dirichlet
#' distribution with shape parameter vector \code{alpha}.
#'
#' @name Dirichlet
#'
#' @inheritParams StudentT
#' @param x Matrix of quantiles. Each row corresponds to one probability vector.
#' @param alpha Matrix of positive shape parameters. Each row corresponds to one
#'   probability vector.
#'
#' @details See \code{vignette("brms_families")} for details on the
#' parameterization.
#'
#' @export
ddirichlet <- function(x, alpha, log = FALSE) {
  log <- as_one_logical(log)
  if (!is.matrix(x)) {
    x <- matrix(x, nrow = 1)
  }
  if (!is.matrix(alpha)) {
    alpha <- matrix(alpha, nrow(x), length(alpha), byrow = TRUE)
  }
  if (nrow(x) == 1L && nrow(alpha) > 1L) {
    x <- repl(x, nrow(alpha))
    x <- do_call(rbind, x)
  } else if (nrow(x) > 1L && nrow(alpha) == 1L) {
    alpha <- repl(alpha, nrow(x))
    alpha <- do_call(rbind, alpha)
  }
  if (isTRUE(any(x < 0))) {
    stop2("x must be non-negative.")
  }
  if (!is_equal(rowSums(x), rep(1, nrow(x)))) {
    stop2("x must sum to 1 per row.")
  }
  if (isTRUE(any(alpha <= 0))) {
    stop2("alpha must be positive.")
  }
  out <- lgamma(rowSums(alpha)) - rowSums(lgamma(alpha)) +
    rowSums((alpha - 1) * log(x))
  if (!log) {
    out <- exp(out)
  }
  return(out)
}

#' @rdname Dirichlet
#' @export
rdirichlet <- function(n, alpha) {
  n <- as_one_numeric(n)
  if (!is.matrix(alpha)) {
    alpha <- matrix(alpha, nrow = 1)
  }
  if (prod(dim(alpha)) == 0) {
    stop2("alpha should be non-empty.")
  }
  if (isTRUE(any(alpha <= 0))) {
    stop2("alpha must be positive.")
  }
  if (n == 1) {
    n <- nrow(alpha)
  }
  if (n > nrow(alpha)) {
    alpha <- matrix(alpha, nrow = n, ncol = ncol(alpha), byrow = TRUE)
  }
  x <- matrix(rgamma(ncol(alpha) * n, alpha), ncol = ncol(alpha))
  x / rowSums(x)
}

#' The Wiener Diffusion Model Distribution
#'
#' Density function and random generation for the Wiener
#' diffusion model distribution with boundary separation \code{alpha},
#' non-decision time \code{tau}, bias  \code{beta} and
#' drift rate \code{delta}.
#'
#' @name Wiener
#'
#' @inheritParams StudentT
#' @param alpha Boundary separation parameter.
#' @param tau Non-decision time parameter.
#' @param beta Bias parameter.
#' @param delta Drift rate parameter.
#' @param resp Response: \code{"upper"} or \code{"lower"}.
#'   If no character vector, it is coerced to logical
#'   where \code{TRUE} indicates \code{"upper"} and
#'   \code{FALSE} indicates \code{"lower"}.
#' @param types Which types of responses to return? By default,
#'   return both the response times \code{"q"} and the dichotomous
#'   responses \code{"resp"}. If either \code{"q"} or \code{"resp"},
#'   return only one of the two types.
#' @param backend Name of the package to use as backend for the computations.
#'   Either \code{"Rwiener"} (the default) or \code{"rtdists"}.
#'   Can be set globally for the current \R session via the
#'   \code{"wiener_backend"} option (see \code{\link{options}}).
#'
#' @details
#' These are wrappers around functions of the \pkg{RWiener} or \pkg{rtdists}
#' package (depending on the chosen \code{backend}). See
#' \code{vignette("brms_families")} for details on the parameterization.
#'
#' @seealso \code{\link[RWiener:wienerdist]{wienerdist}},
#'   \code{\link[rtdists:Diffusion]{Diffusion}}
#'
#' @export
dwiener <- function(x, alpha, tau, beta, delta, resp = 1, log = FALSE,
                    backend = getOption("wiener_backend", "Rwiener")) {
  alpha <- as.numeric(alpha)
  tau <- as.numeric(tau)
  beta <- as.numeric(beta)
  delta <- as.numeric(delta)
  if (!is.character(resp)) {
    resp <- ifelse(resp, "upper", "lower")
  }
  log <- as_one_logical(log)
  backend <- match.arg(backend, c("Rwiener", "rtdists"))
  .dwiener <- paste0(".dwiener_", backend)
  args <- nlist(x, alpha, tau, beta, delta, resp)
  args <- as.list(do_call(expand, args))
  args$log <- log
  do_call(.dwiener, args)
}

# dwiener using Rwiener as backend
.dwiener_Rwiener <- function(x, alpha, tau, beta, delta, resp, log) {
  require_package("RWiener")
  .dwiener <- Vectorize(
    RWiener::dwiener,
    c("q", "alpha", "tau", "beta", "delta", "resp")
  )
  args <- nlist(q = x, alpha, tau, beta, delta, resp, give_log = log)
  do_call(.dwiener, args)
}

# dwiener using rtdists as backend
.dwiener_rtdists <- function(x, alpha, tau, beta, delta, resp, log) {
  require_package("rtdists")
  args <- list(
    rt = x, response = resp, a = alpha,
    t0 = tau, z = beta * alpha, v = delta
  )
  out <- do_call(rtdists::ddiffusion, args)
  if (log) {
    out <- log(out)
  }
  out
}

#' @rdname Wiener
#' @export
rwiener <- function(n, alpha, tau, beta, delta, types = c("q", "resp"),
                    backend = getOption("wiener_backend", "Rwiener")) {
  n <- as_one_numeric(n)
  alpha <- as.numeric(alpha)
  tau <- as.numeric(tau)
  beta <- as.numeric(beta)
  delta <- as.numeric(delta)
  types <- match.arg(types, several.ok = TRUE)
  backend <- match.arg(backend, c("Rwiener", "rtdists"))
  .rwiener <- paste0(".rwiener_", backend)
  args <- nlist(n, alpha, tau, beta, delta, types)
  do_call(.rwiener, args)
}

# rwiener using Rwiener as backend
.rwiener_Rwiener <- function(n, alpha, tau, beta, delta, types) {
  require_package("RWiener")
  max_len <- max(lengths(list(alpha, tau, beta, delta)))
  if (max_len > 1L) {
    if (!n %in% c(1, max_len)) {
      stop2("Can only sample exactly once for each condition.")
    }
    n <- 1
  }
  # helper function to return a numeric vector instead
  # of a data.frame with two columns as for RWiener::rwiener
  .rwiener_num <- function(n, alpha, tau, beta, delta, types) {
    out <- RWiener::rwiener(n, alpha, tau, beta, delta)
    out$resp <- ifelse(out$resp == "upper", 1, 0)
    if (length(types) == 1L) {
      out <- out[[types]]
    }
    out
  }
  # vectorized version of .rwiener_num
  .rwiener <- function(...) {
    fun <- Vectorize(
      .rwiener_num,
      c("alpha", "tau", "beta", "delta"),
      SIMPLIFY = FALSE
    )
    do_call(rbind, fun(...))
  }
  args <- nlist(n, alpha, tau, beta, delta, types)
  do_call(.rwiener, args)
}

# rwiener using rtdists as backend
.rwiener_rtdists <- function(n, alpha, tau, beta, delta, types) {
  require_package("rtdists")
  max_len <- max(lengths(list(alpha, tau, beta, delta)))
  if (max_len > 1L) {
    if (!n %in% c(1, max_len)) {
      stop2("Can only sample exactly once for each condition.")
    }
    n <- max_len
  }
  out <- rtdists::rdiffusion(
    n, a = alpha, t0 = tau, z = beta * alpha, v = delta
  )
  # TODO: use column names of rtdists in the output?
  names(out)[names(out) == "rt"] <- "q"
  names(out)[names(out) == "response"] <- "resp"
  out$resp <- ifelse(out$resp == "upper", 1, 0)
  if (length(types) == 1L) {
    out <- out[[types]]
  }
  out
}

# density of the cox proportional hazards model
# @param x currently ignored as the information is passed
#   via 'bhaz' and 'cbhaz'. Before exporting the cox distribution
#   functions, this needs to be refactored so that x is actually used
# @param mu positive location parameter
# @param bhaz baseline hazard
# @param cbhaz cumulative baseline hazard
dcox <- function(x, mu, bhaz, cbhaz, log = FALSE) {
  out <- hcox(x, mu, bhaz, cbhaz, log = TRUE) +
    pcox(x, mu, bhaz, cbhaz, lower.tail = FALSE, log.p = TRUE)
  if (!log) {
    out <- exp(out)
  }
  out
}

# hazard function of the cox model
hcox <- function(x, mu, bhaz, cbhaz, log = FALSE) {
  out <- log(bhaz) + log(mu)
  if (!log) {
    out <- exp(out)
  }
  out
}

# distribution function of the cox model
pcox <- function(q, mu, bhaz, cbhaz, lower.tail = TRUE, log.p = FALSE) {
  log_surv <- -cbhaz * mu
  if (lower.tail) {
    if (log.p) {
      out <- log1m_exp(log_surv)
    } else {
      out <- 1 - exp(log_surv)
    }
  } else {
    if (log.p) {
      out <- log_surv
    } else {
      out <- exp(log_surv)
    }
  }
  out
}

# log probability of the cox model between two times, log[S(lower) -
# S(upper)], computed from the cumulative baseline hazards at both times
# @param mu positive location parameter
# @param cbhaz_lower cumulative baseline hazard at the lower time
# @param cbhaz_upper cumulative baseline hazard at the upper time
# @return a vector of log probabilities
log_prob_interval_cox <- function(mu, cbhaz_lower, cbhaz_upper) {
  -mu * cbhaz_lower + log1m_exp(-mu * (cbhaz_upper - cbhaz_lower))
}

# baseline hazard and cumulative baseline hazard of the cox model after the
# upper boundary knot of its spline
# @param t vector of times after the upper boundary knot
# @param upper_knot upper boundary knot of the spline
# @param bhaz_knot,cbhaz_knot baseline hazard and cumulative baseline hazard
#   at 'upper_knot', of length one or the length of 't'
# @param tail "constant" for a constant baseline hazard or "loglinear" for
#   a log cumulative baseline hazard that is linear in log time
# @return a list with elements 'bhaz' and 'cbhaz'
bhaz_tail <- function(t, upper_knot, bhaz_knot, cbhaz_knot, tail) {
  if (tail == "constant") {
    bhaz <- rep_len(bhaz_knot, length(t))
    cbhaz <- cbhaz_knot + bhaz_knot * (t - upper_knot)
  } else if (tail == "loglinear") {
    # the slope of the log cumulative baseline hazard at 'upper_knot'
    k <- upper_knot * bhaz_knot / cbhaz_knot
    log_cbhaz <- log(cbhaz_knot) + k * log(t / upper_knot)
    cbhaz <- exp(log_cbhaz)
    bhaz <- exp(log(k) + log_cbhaz - log(t))
  } else {
    stop2("Tail rule '", tail, "' is not supported.")
  }
  nlist(bhaz, cbhaz)
}

# baseline hazard and cumulative baseline hazard of the cox model
# @param t vector of times of length one or 'nrow(sbhaz)'
# @param sbhaz matrix of the spline coefficients of the baseline hazard
#   with one row per value
# @param basis M-spline basis matrix of the baseline hazard
# @param tail rule after the upper boundary knot (see 'bhaz_tail')
# @return a list with elements 'bhaz' and 'cbhaz'
bhaz_at_times <- function(t, sbhaz, basis, tail) {
  upper_knot <- attr(basis, "Boundary.knots")[2]
  t_inner <- pmin(t, upper_knot)
  Zbhaz <- bhaz_basis_matrix(t_inner, basis = basis)
  Zcbhaz <- bhaz_basis_matrix(t_inner, integrate = TRUE, basis = basis)
  if (length(t) == 1L) {
    bhaz <- tcrossprod(sbhaz, Zbhaz)
    cbhaz <- tcrossprod(sbhaz, Zcbhaz)
  } else {
    bhaz <- rowSums(sbhaz * Zbhaz)
    cbhaz <- rowSums(sbhaz * Zcbhaz)
  }
  out <- list(bhaz = as.vector(bhaz), cbhaz = as.vector(cbhaz))
  t <- rep_len(t, length(out$bhaz))
  after <- which(t > upper_knot)
  if (length(after)) {
    tail_after <- bhaz_tail(
      t[after], upper_knot, out$bhaz[after], out$cbhaz[after], tail
    )
    out$bhaz[after] <- tail_after$bhaz
    out$cbhaz[after] <- tail_after$cbhaz
  }
  out
}

# quantile function of the cox proportional hazards model
# @param p vector of probabilities
# @param mu positive location parameter
# @param sbhaz matrix of the spline coefficients of the baseline hazard
#   with one row per value
# @param basis M-spline basis matrix of the baseline hazard
# @param tail rule after the upper boundary knot (see 'bhaz_tail')
# @param lower.tail are the probabilities P(T <= t) or P(T > t)?
# @param log.p are the probabilities given on the log scale?
# @return a vector of quantiles with one value per row of 'sbhaz'
qcox <- function(p, mu, sbhaz, basis, tail, lower.tail = TRUE, log.p = FALSE) {
  tail <- match.arg(tail, c("constant", "loglinear"))
  lower.tail <- as_one_logical(lower.tail)
  log.p <- as_one_logical(log.p)
  lower_knot <- attr(basis, "Boundary.knots")[1]
  upper_knot <- attr(basis, "Boundary.knots")[2]
  if (lower.tail) {
    log_surv <- if (log.p) log1m_prob(p) else log1p(-p)
  } else {
    log_surv <- if (log.p) p else log(p)
  }
  # the quantile t solves cbhaz(t) = -log_surv / mu
  target <- rep_len(-log_surv / mu, nrow(sbhaz))
  target[target < 0] <- NaN
  grid <- seq(lower_knot, upper_knot, length.out = 50L)
  Zcbhaz <- bhaz_basis_matrix(grid, integrate = TRUE, basis = basis)
  cbhaz_grid <- unname(tcrossprod(sbhaz, Zcbhaz))
  cbhaz_knot <- cbhaz_grid[, length(grid)]
  Zbhaz_knot <- bhaz_basis_matrix(upper_knot, basis = basis)
  bhaz_knot <- as.vector(tcrossprod(sbhaz, Zbhaz_knot))
  # after the upper boundary knot, the tail rule gives the quantiles
  if (tail == "constant") {
    out <- upper_knot + (target - cbhaz_knot) / bhaz_knot
  } else if (tail == "loglinear") {
    k <- upper_knot * bhaz_knot / cbhaz_knot
    out <- upper_knot * (target / cbhaz_knot)^(1 / k)
  }
  # inside the spline domain, the grid gives a bracket and a start value
  todo <- which(target < cbhaz_knot)
  pos <- rowSums(cbhaz_grid[todo, , drop = FALSE] < target[todo])
  pos <- pmax(pos, 1L)
  lo <- grid[pos]
  hi <- grid[pos + 1L]
  cbhaz_lo <- cbhaz_grid[cbind(todo, pos)]
  cbhaz_hi <- cbhaz_grid[cbind(todo, pos + 1L)]
  x <- lo + (hi - lo) * (target[todo] - cbhaz_lo) / (cbhaz_hi - cbhaz_lo)
  # solve cbhaz(t) = target with Newton steps, and replace a Newton step
  # that leaves the bracket with a bisection step
  while (length(todo)) {
    haz_x <- bhaz_at_times(x, sbhaz[todo, , drop = FALSE], basis, tail)
    resid <- haz_x$cbhaz - target[todo]
    lo <- ifelse(resid < 0, x, lo)
    hi <- ifelse(resid > 0, x, hi)
    x_new <- x - resid / haz_x$bhaz
    # if 'x_new' equals 'x', the root is found, also at an end of the bracket
    outside <- !is.finite(x_new) |
      ((x_new <= lo | x_new >= hi) & x_new != x)
    x_new[outside] <- (lo[outside] + hi[outside]) / 2
    out[todo] <- x_new
    keep <- which(abs(x_new - x) > 1e-10 * (upper_knot - lower_knot))
    todo <- todo[keep]
    lo <- lo[keep]
    hi <- hi[keep]
    x <- x_new[keep]
  }
  out
}

# random numbers from the cox proportional hazards model
# @param n number of random values
# @param mu positive location parameter
# @param sbhaz matrix of the spline coefficients of the baseline hazard
#   with one row per random value
# @param basis M-spline basis matrix of the baseline hazard
# @param tail rule after the upper boundary knot (see 'bhaz_tail')
# @return a vector of 'n' random values
rcox <- function(n, mu, sbhaz, basis, tail) {
  qcox(runif(n), mu = mu, sbhaz = sbhaz, basis = basis, tail = tail,
       lower.tail = FALSE)
}

# ensures that posterior_predict and friends can safely find these functions
dxbeta <- function(...) {
  require_package("betareg")
  betareg::dxbeta(...)
}

pxbeta <- function(...) {
  require_package("betareg")
  betareg::pxbeta(...)
}

qxbeta <- function(...) {
  require_package("betareg")
  betareg::qxbeta(...)
}

rxbeta <- function(...) {
  require_package("betareg")
  betareg::rxbeta(...)
}

#' Ordered Beta Distribution
#'
#' Density, distribution function, quantile function and random generation
#' for the ordered beta distribution as described in Kubinec (2023).
#'
#' @name OrdBeta
#'
#' @param x,q vector of quantiles
#' @param p vector of probabilities
#' @param n number of observations
#' @param mu mean parameter (on response scale, i.e., in (0, 1))
#' @param phi precision parameter of the beta distribution
#' @param xi cutpoint of boundary at 0 (latent scale)
#' @param kappa offset to xi for cutpoint of boundary at 1 (i.e., cutpoint = xi + kappa)
#' @param log,log.p logical; if TRUE, probabilities are given as log(p)
#' @param lower.tail logical; if TRUE (default), probabilities are
#'   \eqn{P(X \le x)}, otherwise, \eqn{P(X > x)}
#'
#' @details
#' The ordered beta distribution combines a beta distribution for values
#' in (0, 1) with point masses at 0 and 1. The probability of each component
#' is determined by cutpoint thresholds: P(Y=0) = logit^-1(xi - logit(mu)),
#' P(Y=1) = 1 - logit^-1((xi + kappa) - logit(mu)), and P(0 < Y < 1) is the remaining
#' probability. For the continuous component, the mean is mu and precision is phi.
#'
#' @references
#' Kubinec, R. (2023). Ordered Beta Regression: A Parsimonious, Well-Fitting
#' Model for Continuous Data with Lower and Upper Bounds.
#' \emph{Political Analysis}, 31(4), 519-536.
#' \doi{10.1017/pan.2022.20}
#'
NULL

#' @rdname OrdBeta
#' @export
dordbeta <- function(x, mu, phi, xi, kappa, log = FALSE) {
  # Determine output length
  n <- max(length(x), length(mu))
  x <- rep_len(x, n)
  mu <- rep_len(mu, n)
  phi <- rep_len(phi, n)
  xi <- rep_len(xi, n)
  kappa <- rep_len(kappa, n)
  coi <- xi + kappa
  # Transform mu to latent scale for threshold comparison
  mu_latent <- qlogis(mu)
  # probability of each component
  pr_zero <- plogis(xi - mu_latent)
  pr_one <- 1 - plogis(coi - mu_latent)
  pr_cont <- plogis(coi - mu_latent) - plogis(xi - mu_latent)
  # compute log-density
  out <- rep(NA_real_, n)
  is_zero <- x == 0
  is_one <- x == 1
  is_cont <- x > 0 & x < 1
  if (any(is_zero)) {
    out[is_zero] <- log(pr_zero[is_zero])
  }
  if (any(is_one)) {
    out[is_one] <- log(pr_one[is_one])
  }
  if (any(is_cont)) {
    out[is_cont] <- log(pr_cont[is_cont]) +
      dbeta(x[is_cont], mu[is_cont] * phi[is_cont],
            (1 - mu[is_cont]) * phi[is_cont], log = TRUE)
  }
  if (!log) {
    out <- exp(out)
  }
  out
}

#' @rdname OrdBeta
#' @export
pordbeta <- function(q, mu, phi, xi, kappa,
                     lower.tail = TRUE, log.p = FALSE) {
  # Determine output length
  n <- max(length(q), length(mu))
  q <- rep_len(q, n)
  mu <- rep_len(mu, n)
  phi <- rep_len(phi, n)
  xi <- rep_len(xi, n)
  kappa <- rep_len(kappa, n)
  coi <- xi + kappa
  # Transform mu to latent scale for threshold comparison
  mu_latent <- qlogis(mu)
  # probability of each component
  pr_zero <- plogis(xi - mu_latent)
  pr_one <- 1 - plogis(coi - mu_latent)
  pr_cont <- plogis(coi - mu_latent) - plogis(xi - mu_latent)
  # compute CDF
  out <- rep(NA_real_, n)
  is_neg <- q < 0
  is_zero <- q == 0
  is_cont <- q > 0 & q < 1
  is_one <- q >= 1
  if (any(is_neg)) {
    out[is_neg] <- 0
  }
  if (any(is_zero)) {
    out[is_zero] <- pr_zero[is_zero]
  }
  if (any(is_cont)) {
    out[is_cont] <- pr_zero[is_cont] + pr_cont[is_cont] *
      pbeta(q[is_cont], mu[is_cont] * phi[is_cont],
            (1 - mu[is_cont]) * phi[is_cont])
  }
  if (any(is_one)) {
    out[is_one] <- 1
  }
  if (!lower.tail) {
    out <- 1 - out
  }
  if (log.p) {
    out <- log(out)
  }
  out
}

#' @rdname OrdBeta
#' @export
qordbeta <- function(p, mu, phi, xi, kappa,
                     lower.tail = TRUE, log.p = FALSE) {
  if (log.p) {
    p <- exp(p)
  }
  if (!lower.tail) {
    p <- 1 - p
  }
  # Determine output length
  n <- max(length(p), length(mu))
  p <- rep_len(p, n)
  mu <- rep_len(mu, n)
  phi <- rep_len(phi, n)
  xi <- rep_len(xi, n)
  kappa <- rep_len(kappa, n)
  coi <- xi + kappa
  # Transform mu to latent scale for threshold comparison
  mu_latent <- qlogis(mu)
  # probability of each component
  pr_zero <- plogis(xi - mu_latent)
  pr_one <- 1 - plogis(coi - mu_latent)
  pr_cont <- plogis(coi - mu_latent) - plogis(xi - mu_latent)
  # compute quantile
  out <- rep(NA_real_, n)
  is_zero <- p <= pr_zero
  is_one <- p >= 1 - pr_one
  is_cont <- !is_zero & !is_one
  if (any(is_zero)) {
    out[is_zero] <- 0
  }
  if (any(is_one)) {
    out[is_one] <- 1
  }
  if (any(is_cont)) {
    # rescale p to be within the continuous component
    p_rescaled <- (p[is_cont] - pr_zero[is_cont]) / pr_cont[is_cont]
    out[is_cont] <- qbeta(p_rescaled, mu[is_cont] * phi[is_cont],
                          (1 - mu[is_cont]) * phi[is_cont])
  }
  out
}

#' @rdname OrdBeta
#' @export
rordbeta <- function(n, mu, phi, xi, kappa) {
  # recycle parameters to length n
  mu <- rep_len(mu, n)
  phi <- rep_len(phi, n)
  xi <- rep_len(xi, n)
  kappa <- rep_len(kappa, n)
  coi <- xi + kappa
  # Transform mu to latent scale for threshold comparison
  mu_latent <- qlogis(mu)
  # probability of each component
  pr_zero <- plogis(xi - mu_latent)
  pr_one <- 1 - plogis(coi - mu_latent)
  pr_cont <- plogis(coi - mu_latent) - plogis(xi - mu_latent)
  # sample component indicators
  u <- runif(n)
  out <- rep(NA_real_, n)
  is_zero <- u < pr_zero
  is_one <- u >= 1 - pr_one
  is_cont <- !is_zero & !is_one
  if (any(is_zero)) {
    out[is_zero] <- 0
  }
  if (any(is_one)) {
    out[is_one] <- 1
  }
  if (any(is_cont)) {
    out[is_cont] <- rbeta(sum(is_cont),
                          mu[is_cont] * phi[is_cont],
                          (1 - mu[is_cont]) * phi[is_cont])
  }
  out
}

#' Zero-Inflated Distributions
#'
#' Density and distribution functions for zero-inflated distributions.
#'
#' @name ZeroInflated
#'
#' @inheritParams StudentT
#' @param zi zero-inflation probability
#' @param mu,lambda location parameter
#' @param shape,shape1,shape2 shape parameter
#' @param phi precision parameter
#' @param size number of trials
#' @param prob probability of success on each trial
#'
#' @details
#' The density of a zero-inflated distribution can be specified as follows.
#' If \eqn{x = 0} set \eqn{f(x) = \theta + (1 - \theta) * g(0)}.
#' Else set \eqn{f(x) = (1 - \theta) * g(x)},
#' where \eqn{g(x)} is the density of the non-zero-inflated part.
#' For the zero-inflated negative binomial distribution, the quantile function
#' has no known closed form and is therefore computed numerically.
NULL

#' @rdname ZeroInflated
#' @export
dzero_inflated_poisson <- function(x, lambda, zi, log = FALSE) {
  pars <- nlist(lambda)
  .dzero_inflated(x, "pois", zi, pars, log)
}

#' @rdname ZeroInflated
#' @export
pzero_inflated_poisson <- function(q, lambda, zi, lower.tail = TRUE,
                                   log.p = FALSE) {
  pars <- nlist(lambda)
  .pzero_inflated(q, "pois", zi, pars, lower.tail, log.p)
}

#' @rdname ZeroInflated
#' @export
qzero_inflated_poisson <- function(p, lambda, zi, lower.tail = TRUE,
                                   log.p = FALSE) {
  pars <- nlist(lambda)
  .qzero_inflated(p, "pois", zi, pars, lower.tail, log.p)
}

#' @rdname ZeroInflated
#' @export
dzero_inflated_negbinomial <- function(x, mu, shape, zi, log = FALSE) {
  pars <- nlist(mu, size = shape)
  .dzero_inflated(x, "nbinom", zi, pars, log)
}

#' @rdname ZeroInflated
#' @export
pzero_inflated_negbinomial <- function(q, mu, shape, zi, lower.tail = TRUE,
                                       log.p = FALSE) {
  pars <- nlist(mu, size = shape)
  .pzero_inflated(q, "nbinom", zi, pars, lower.tail, log.p)
}

#' @rdname ZeroInflated
#' @export
qzero_inflated_negbinomial <- function(p, mu, shape, zi, lower.tail = TRUE,
                                       log.p = FALSE) {
  pars <- nlist(mu, size = shape)
  .qzero_inflated(p, "nbinom", zi, pars, lower.tail, log.p)
}

#' @rdname ZeroInflated
#' @export
dzero_inflated_binomial <- function(x, size, prob, zi, log = FALSE) {
  pars <- nlist(size, prob)
  .dzero_inflated(x, "binom", zi, pars, log)
}

#' @rdname ZeroInflated
#' @export
pzero_inflated_binomial <- function(q, size, prob, zi, lower.tail = TRUE,
                                    log.p = FALSE) {
  pars <- nlist(size, prob)
  .pzero_inflated(q, "binom", zi, pars, lower.tail, log.p)
}

#' @rdname ZeroInflated
#' @export
qzero_inflated_binomial <- function(p, size, prob, zi, lower.tail = TRUE,
                                    log.p = FALSE) {
  pars <- nlist(size, prob)
  .qzero_inflated(p, "binom", zi, pars, lower.tail, log.p)
}

#' @rdname ZeroInflated
#' @export
dzero_inflated_beta_binomial <- function(x, size, mu, phi, zi, log = FALSE) {
  pars <- nlist(size, mu, phi)
  .dzero_inflated(x, "beta_binomial", zi, pars, log)
}

#' @rdname ZeroInflated
#' @export
pzero_inflated_beta_binomial <- function(q, size, mu, phi, zi,
                                         lower.tail = TRUE, log.p = FALSE) {
  pars <- nlist(size, mu, phi)
  .pzero_inflated(q, "beta_binomial", zi, pars, lower.tail, log.p)
}

#' @rdname ZeroInflated
#' @export
qzero_inflated_beta_binomial <- function(p, size, mu, phi, zi,
                                         lower.tail = TRUE, log.p = FALSE) {
  pars <- nlist(size, mu, phi)
  .qzero_inflated(p, "beta_binomial", zi, pars, lower.tail, log.p)
}

#' @rdname ZeroInflated
#' @export
dzero_inflated_beta <- function(x, shape1, shape2, zi, log = FALSE) {
  pars <- nlist(shape1, shape2)
  # zi_beta is technically a hurdle model
  .dhurdle(x, "beta", zi, pars, log, type = "real")
}

#' @rdname ZeroInflated
#' @export
pzero_inflated_beta <- function(q, shape1, shape2, zi, lower.tail = TRUE,
                                log.p = FALSE) {
  pars <- nlist(shape1, shape2)
  # zi_beta is technically a hurdle model
  .phurdle(q, "beta", zi, pars, lower.tail, log.p, type = "real")
}

#' @rdname ZeroInflated
#' @export
qzero_inflated_beta <- function(p, shape1, shape2, zi, lower.tail = TRUE,
                                log.p = FALSE) {
  pars <- nlist(shape1, shape2)
  # zi_beta is technically a hurdle model
  .qzero_inflated(p, "beta", zi, pars, lower.tail, log.p)
}

# @rdname ZeroInflated
# @export
dzero_inflated_asym_laplace <- function(x, mu, sigma, quantile, zi,
                                        log = FALSE) {
  pars <- nlist(mu, sigma, quantile)
  # zi_asym_laplace is technically a hurdle model
  .dhurdle(x, "asym_laplace", zi, pars, log, type = "real")
}

# @rdname ZeroInflated
# @export
pzero_inflated_asym_laplace <- function(q, mu, sigma, quantile, zi,
                                        lower.tail = TRUE, log.p = FALSE) {
  pars <- nlist(mu, sigma, quantile)
  # zi_asym_laplace is technically a hurdle model
  .phurdle(q, "asym_laplace", zi, pars, lower.tail, log.p,
           type = "real", lb = -Inf, ub = Inf)
}

# @rdname ZeroInflated
# @export
qzero_inflated_asym_laplace <- function(p, mu, sigma, quantile, zi,
                                        lower.tail = TRUE, log.p = FALSE) {
  # mixture: zi at 0 and (1 - zi) * asym_laplace on (-Inf, Inf)
  # so the quantile is not a standard positive-support hurdle quantile
  p <- validate_p_dist(p, lower.tail = lower.tail, log.p = log.p)
  args <- expand(dots = nlist(p, mu, sigma, quantile, zi))
  p <- args$p
  mu <- args$mu
  sigma <- args$sigma
  quantile <- args$quantile
  zi <- args$zi
  F0_base <- pasym_laplace(0, mu = mu, sigma = sigma, quantile = quantile)
  F0_minus <- (1 - zi) * F0_base
  F0 <- zi + (1 - zi) * F0_base
  out <- rep(0, length(p))
  idx_lo <- which(p < F0_minus & zi < 1)
  idx_hi <- which(p > F0 & zi < 1)
  if (length(idx_lo)) {
    out[idx_lo] <- qasym_laplace(
      p[idx_lo] / (1 - zi[idx_lo]),
      mu = mu[idx_lo], sigma = sigma[idx_lo], quantile = quantile[idx_lo]
    )
  }
  if (length(idx_hi)) {
    out[idx_hi] <- qasym_laplace(
      (p[idx_hi] - zi[idx_hi]) / (1 - zi[idx_hi]),
      mu = mu[idx_hi], sigma = sigma[idx_hi], quantile = quantile[idx_hi]
    )
  }
  out[!is.finite(p)] <- p[!is.finite(p)]
  dim(out) <- attributes(args)$max_dim
  out
}

#' Zero-One-Inflated Beta Distribution
#'
#' Density, distribution function and quantile function for the
#' zero-one-inflated beta distribution.
#'
#' @name ZeroOneInflated
#'
#' @inheritParams StudentT
#' @param shape1,shape2 shape parameters of the beta component
#' @param zoi zero-one-inflation probability
#' @param coi conditional one-inflation probability
#'
#' @details
#' With probability \eqn{\zeta}{zoi} the response is 0 or 1, and conditionally
#' on inflation it is 1 with probability \eqn{\gamma}{coi}. With probability
#' \eqn{1 - \zeta}{1 - zoi} the response follows a beta distribution.
NULL

#' @rdname ZeroOneInflated
#' @export
dzero_one_inflated_beta <- function(x, shape1, shape2, zoi, coi, log = FALSE) {
  log <- as_one_logical(log)
  args <- expand(dots = nlist(x, shape1, shape2, zoi, coi))
  x <- args$x
  shape1 <- args$shape1
  shape2 <- args$shape2
  zoi <- args$zoi
  coi <- args$coi
  out <- ifelse(
    x == 0,
    dbinom(1, size = 1, prob = zoi, log = TRUE) +
      dbinom(0, size = 1, prob = coi, log = TRUE),
    ifelse(
      x == 1,
      dbinom(1, size = 1, prob = zoi, log = TRUE) +
        dbinom(1, size = 1, prob = coi, log = TRUE),
      dbinom(0, size = 1, prob = zoi, log = TRUE) +
        dbeta(x, shape1 = shape1, shape2 = shape2, log = TRUE)
    )
  )
  out[x < 0 | x > 1] <- -Inf
  if (!log) {
    out <- exp(out)
  }
  dim(out) <- attributes(args)$max_dim
  out
}

#' @rdname ZeroOneInflated
#' @export
pzero_one_inflated_beta <- function(q, shape1, shape2, zoi, coi,
                                    lower.tail = TRUE, log.p = FALSE) {
  lower.tail <- as_one_logical(lower.tail)
  log.p <- as_one_logical(log.p)
  args <- expand(dots = nlist(q, shape1, shape2, zoi, coi))
  q <- args$q
  shape1 <- args$shape1
  shape2 <- args$shape2
  zoi <- args$zoi
  coi <- args$coi
  # F(q) = zoi * (1 - coi) + (1 - zoi) * F_beta(q) for q in [0, 1)
  # and F(q) = 1 for q >= 1
  out <- zoi * (1 - coi) + (1 - zoi) * pbeta(q, shape1 = shape1, shape2 = shape2)
  out[q < 0] <- 0
  out[q >= 1] <- 1
  if (!lower.tail) {
    out <- 1 - out
  }
  if (log.p) {
    out <- log(out)
  }
  dim(out) <- attributes(args)$max_dim
  out
}

#' @rdname ZeroOneInflated
#' @export
qzero_one_inflated_beta <- function(p, shape1, shape2, zoi, coi,
                                    lower.tail = TRUE, log.p = FALSE) {
  p <- validate_p_dist(p, lower.tail = lower.tail, log.p = log.p)
  args <- expand(dots = nlist(p, shape1, shape2, zoi, coi))
  p <- args$p
  shape1 <- args$shape1
  shape2 <- args$shape2
  zoi <- args$zoi
  coi <- args$coi
  p0 <- zoi * (1 - coi)
  p1 <- zoi * coi
  out <- rep(0, length(p))
  idx_mid <- which(p > p0 & p < (1 - p1) & zoi < 1)
  idx_one <- which(p >= (1 - p1))
  if (length(idx_mid)) {
    out[idx_mid] <- qbeta(
      (p[idx_mid] - p0[idx_mid]) / (1 - zoi[idx_mid]),
      shape1 = shape1[idx_mid], shape2 = shape2[idx_mid]
    )
  }
  out[idx_one] <- 1
  out[!is.finite(p)] <- p[!is.finite(p)]
  dim(out) <- attributes(args)$max_dim
  out
}

# density of a zero-inflated distribution
# @param dist name of the distribution
# @param zi bernoulli zero-inflated parameter
# @param pars list of parameters passed to pdf
.dzero_inflated <- function(x, dist, zi, pars, log) {
  stopifnot(is.list(pars))
  dist <- as_one_character(dist)
  log <- as_one_logical(log)
  args <- expand(dots = c(nlist(x, zi), pars))
  x <- args$x
  zi <- args$zi
  pars <- args[names(pars)]
  pdf <- paste0("d", dist)
  out <- ifelse(x == 0,
    log(zi + (1 - zi) * do_call(pdf, c(0, pars))),
    log(1 - zi) + do_call(pdf, c(list(x), pars, log = TRUE))
  )
  if (!log) {
    out <- exp(out)
  }
  out
}

# CDF of a zero-inflated distribution
# @param dist name of the distribution
# @param zi bernoulli zero-inflated parameter
# @param pars list of parameters passed to pdf
# @param lb lower bound of the conditional distribution
# @param ub upper bound of the conditional distribution
.pzero_inflated <- function(q, dist, zi, pars, lower.tail, log.p,
                            lb = 0, ub = Inf) {
  stopifnot(is.list(pars))
  dist <- as_one_character(dist)
  lower.tail <- as_one_logical(lower.tail)
  log.p <- as_one_logical(log.p)
  lb <- as_one_numeric(lb)
  ub <- as_one_numeric(ub)
  args <- expand(dots = c(nlist(q, zi), pars))
  q <- args$q
  zi <- args$zi
  pars <- args[names(pars)]
  cdf <- paste0("p", dist)
  # compute log CCDF values
  out <- log(1 - zi) +
    do_call(cdf, c(list(q), pars, lower.tail = FALSE, log.p = TRUE))
  # take the limits of the distribution into account
  out <- ifelse(q < lb, 0, out)
  out <- ifelse(q > ub, -Inf, out)
  if (lower.tail) {
    # 'out' is the log survival function, so stay on the log scale rather
    # than forming 1 - exp(out), which cancels in the lower tail
    out <- log1m_prob(out)
  }
  if (!log.p) {
    out <- exp(out)
  }
  out
}

# quantile function of a zero-inflated distribution
# @param dist name of the distribution
# @param zi bernoulli zero-inflated parameter
# @param pars list of parameters passed to qfun
.qzero_inflated <- function(p, dist, zi, pars, lower.tail, log.p) {
  stopifnot(is.list(pars))
  dist <- as_one_character(dist)
  lower.tail <- as_one_logical(lower.tail)
  log.p <- as_one_logical(log.p)
  p <- validate_p_dist(p, lower.tail = lower.tail, log.p = log.p)
  args <- expand(dots = c(nlist(p, zi), pars))
  p <- args$p
  zi <- args$zi
  pars <- args[names(pars)]
  qfun <- paste0("q", dist)
  p_dist <- ifelse(zi == 1, 0, (p - zi) / (1 - zi))
  p_dist <- pmin(1, pmax(0, p_dist))
  out <- do_call(qfun, c(list(p_dist), pars))
  out[!is.finite(p)] <- p[!is.finite(p)]
  dim(out) <- attributes(args)$max_dim
  out
}

#' Hurdle Distributions
#'
#' Density, distribution function, quantile function and random generation
#' for hurdle distributions.
#'
#' @name Hurdle
#'
#' @inheritParams StudentT
#' @param hu hurdle probability
#' @param mu,lambda location parameter
#' @param shape shape parameter
#' @param sigma,scale scale parameter
#'
#' @details
#' The density of a hurdle distribution can be specified as follows.
#' If \eqn{x = 0} set \eqn{f(x) = \theta}. Else set
#' \eqn{f(x) = (1 - \theta) * g(x) / (1 - G(0))}
#' where \eqn{g(x)} and \eqn{G(x)} are the density and distribution
#' function of the non-hurdle part, respectively.
NULL

#' @rdname Hurdle
#' @export
dhurdle_poisson <- function(x, lambda, hu, log = FALSE) {
  pars <- nlist(lambda)
  .dhurdle(x, "pois", hu, pars, log, type = "int")
}

#' @rdname Hurdle
#' @export
phurdle_poisson <- function(q, lambda, hu, lower.tail = TRUE,
                            log.p = FALSE) {
  pars <- nlist(lambda)
  .phurdle(q, "pois", hu, pars, lower.tail, log.p, type = "int")
}

#' @rdname Hurdle
#' @export
qhurdle_poisson <- function(p, lambda, hu, lower.tail = TRUE,
                            log.p = FALSE) {
  pars <- nlist(lambda)
  .qhurdle(p, "pois", hu, pars, lower.tail, log.p, type = "int")
}

#' @rdname Hurdle
#' @export
rhurdle_poisson <- function(n, lambda, hu) {
  n <- check_n_rdist(n, lambda, hu)
  qhurdle_poisson(runif(n), lambda = lambda, hu = hu)
}

#' @rdname Hurdle
#' @export
dhurdle_negbinomial <- function(x, mu, shape, hu, log = FALSE) {
  pars <- nlist(mu, size = shape)
  .dhurdle(x, "nbinom", hu, pars, log, type = "int")
}

#' @rdname Hurdle
#' @export
phurdle_negbinomial <- function(q, mu, shape, hu, lower.tail = TRUE,
                                log.p = FALSE) {
  pars <- nlist(mu, size = shape)
  .phurdle(q, "nbinom", hu, pars, lower.tail, log.p, type = "int")
}

#' @rdname Hurdle
#' @export
qhurdle_negbinomial <- function(p, mu, shape, hu, lower.tail = TRUE,
                                log.p = FALSE) {
  pars <- nlist(mu, size = shape)
  .qhurdle(p, "nbinom", hu, pars, lower.tail, log.p, type = "int")
}

#' @rdname Hurdle
#' @export
rhurdle_negbinomial <- function(n, mu, shape, hu) {
  n <- check_n_rdist(n, mu, shape, hu)
  qhurdle_negbinomial(runif(n), mu = mu, shape = shape, hu = hu)
}

#' @rdname Hurdle
#' @export
dhurdle_gamma <- function(x, shape, scale, hu, log = FALSE) {
  pars <- nlist(shape, scale)
  .dhurdle(x, "gamma", hu, pars, log, type = "real")
}

#' @rdname Hurdle
#' @export
phurdle_gamma <- function(q, shape, scale, hu, lower.tail = TRUE,
                          log.p = FALSE) {
  pars <- nlist(shape, scale)
  .phurdle(q, "gamma", hu, pars, lower.tail, log.p, type = "real")
}

#' @rdname Hurdle
#' @export
qhurdle_gamma <- function(p, shape, scale, hu, lower.tail = TRUE,
                          log.p = FALSE) {
  pars <- nlist(shape, scale)
  .qhurdle(p, "gamma", hu, pars, lower.tail, log.p, type = "real")
}

#' @rdname Hurdle
#' @export
rhurdle_gamma <- function(n, shape, scale, hu) {
  n <- check_n_rdist(n, shape, scale, hu)
  qhurdle_gamma(runif(n), shape = shape, scale = scale, hu = hu)
}

#' @rdname Hurdle
#' @export
dhurdle_lognormal <- function(x, mu, sigma, hu, log = FALSE) {
  pars <- list(meanlog = mu, sdlog = sigma)
  .dhurdle(x, "lnorm", hu, pars, log, type = "real")
}

#' @rdname Hurdle
#' @export
phurdle_lognormal <- function(q, mu, sigma, hu, lower.tail = TRUE,
                              log.p = FALSE) {
  pars <- list(meanlog = mu, sdlog = sigma)
  .phurdle(q, "lnorm", hu, pars, lower.tail, log.p, type = "real")
}

#' @rdname Hurdle
#' @export
qhurdle_lognormal <- function(p, mu, sigma, hu, lower.tail = TRUE,
                              log.p = FALSE) {
  pars <- list(meanlog = mu, sdlog = sigma)
  .qhurdle(p, "lnorm", hu, pars, lower.tail, log.p, type = "real")
}

#' @rdname Hurdle
#' @export
rhurdle_lognormal <- function(n, mu, sigma, hu) {
  n <- check_n_rdist(n, mu, sigma, hu)
  qhurdle_lognormal(runif(n), mu = mu, sigma = sigma, hu = hu)
}

# density of the hurdle-cumulative distribution
# categories: 0 = hurdle, 1..ncat = cumulative ordinal categories
# @param x category indices
# @param eta draws of the linear predictor
# @param thres draws of threshold parameters
# @param hu hurdle probability
# @param disc discrimination parameter
# @param link link function of the ordinal part
# @param log return values on the log scale?
dhurdle_cumulative <- function(x, eta, thres, hu, disc = 1, link = "logit",
                               log = FALSE) {
  log <- as_one_logical(log)
  link <- as_one_character(link)
  ncat <- NCOL(thres) + 1L
  ndraws <- if (!is.null(dim(eta))) NROW(eta) else length(eta)
  if (length(hu) == 1L) {
    hu <- rep(hu, ndraws)
  }
  out <- matrix(0, nrow = ndraws, ncol = length(x))
  for (j in seq_along(x)) {
    xj <- x[j]
    if (xj == 0) {
      out[, j] <- hu
    } else if (xj >= 1 && xj <= ncat) {
      out[, j] <- (1 - hu) * as.vector(
        dcumulative(xj, eta = eta, thres = thres, disc = disc, link = link)
      )
    }
  }
  if (length(x) == 1L) {
    out <- as.vector(out)
  }
  if (log) {
    out <- log(out)
  }
  out
}

# CDF of the hurdle-cumulative distribution
# @return a vector (if length(q) == 1) or matrix of probabilities P(X <= q)
phurdle_cumulative <- function(q, eta, thres, hu, disc = 1, link = "logit") {
  link <- as_one_character(link)
  ncat <- NCOL(thres) + 1L
  ndraws <- if (!is.null(dim(eta))) NROW(eta) else length(eta)
  if (length(hu) == 1L) {
    hu <- rep(hu, ndraws)
  }
  .fun <- function(j) {
    if (j < 0) {
      return(rep(0, ndraws))
    }
    if (j == 0) {
      return(hu)
    }
    if (j >= ncat) {
      return(rep(1, ndraws))
    }
    F_ord <- pordinal(
      j, eta = eta, thres = thres, disc = disc,
      family = "cumulative", link = link
    )
    hu + (1 - hu) * F_ord
  }
  out <- cblapply(q, .fun)
  if (length(q) == 1L) {
    out <- as.vector(out)
  }
  out
}

# quantile function of the hurdle-cumulative distribution
qhurdle_cumulative <- function(p, eta, thres, hu, disc = 1, link = "logit",
                               lower.tail = TRUE, log.p = FALSE) {
  p <- validate_p_dist(p, lower.tail = lower.tail, log.p = log.p)
  link <- as_one_character(link)
  ndraws <- if (!is.null(dim(eta))) NROW(eta) else length(eta)
  if (length(hu) == 1L) {
    hu <- rep(hu, ndraws)
  }
  if (length(p) == 1L) {
    p <- rep(p, ndraws)
  }
  if (length(disc) == 1L) {
    disc <- rep(disc, ndraws)
  }
  out <- rep(0L, ndraws)
  idx <- which(p > hu & hu < 1)
  if (length(idx)) {
    out[idx] <- qordinal(
      (p[idx] - hu[idx]) / (1 - hu[idx]),
      eta = eta[idx], thres = thres[idx, , drop = FALSE], disc = disc[idx],
      family = "cumulative", link = link
    )
  }
  out[!is.finite(p)] <- p[!is.finite(p)]
  out
}

# random generation for the hurdle-cumulative distribution
rhurdle_cumulative <- function(n, eta, thres, hu, disc = 1, link = "logit") {
  n <- check_n_rdist(n, eta, thres, hu, disc)
  qhurdle_cumulative(
    runif(n), eta = eta, thres = thres, hu = hu, disc = disc, link = link
  )
}

# density of a hurdle distribution
# @param dist name of the distribution
# @param hu bernoulli hurdle parameter
# @param pars list of parameters passed to pdf
# @param type support of distribution (int or real)
.dhurdle <- function(x, dist, hu, pars, log, type) {
  stopifnot(is.list(pars))
  dist <- as_one_character(dist)
  log <- as_one_logical(log)
  type <- match.arg(type, c("int", "real"))
  args <- expand(dots = c(nlist(x, hu), pars))
  x <- args$x
  hu <- args$hu
  pars <- args[names(pars)]
  pdf <- paste0("d", dist)
  if (type == "int") {
    lccdf0 <- log(1 - do_call(pdf, c(0, pars)))
  } else {
    lccdf0 <- 0
  }
  out <- ifelse(x == 0,
    log(hu),
    log(1 - hu) + do_call(pdf, c(list(x), pars, log = TRUE)) - lccdf0
  )
  if (!log) {
    out <- exp(out)
  }
  out
}

# CDF of a hurdle distribution
# @param dist name of the distribution
# @param hu bernoulli hurdle parameter
# @param pars list of parameters passed to pdf
# @param type support of distribution (int or real)
# @param lb lower bound of the conditional distribution
# @param ub upper bound of the conditional distribution
.phurdle <- function(q, dist, hu, pars, lower.tail, log.p, type,
                     lb = 0, ub = Inf) {
  stopifnot(is.list(pars))
  dist <- as_one_character(dist)
  lower.tail <- as_one_logical(lower.tail)
  log.p <- as_one_logical(log.p)
  type <- match.arg(type, c("int", "real"))
  lb <- as_one_numeric(lb)
  ub <- as_one_numeric(ub)
  args <- expand(dots = c(nlist(q, hu), pars))
  q <- args$q
  hu <- args$hu
  pars <- args[names(pars)]
  cdf <- paste0("p", dist)
  # compute log CCDF values
  out <- log(1 - hu) +
    do_call(cdf, c(list(q), pars, lower.tail = FALSE, log.p = TRUE))
  if (type == "int") {
    pdf <- paste0("d", dist)
    out <- out - log(1 - do_call(pdf, c(0, pars)))
  }
  out <- ifelse(q < 0, log_sum_exp(out, log(hu)), out)
  # take the limits of the distribution into account
  out <- ifelse(q < lb, 0, out)
  out <- ifelse(q > ub, -Inf, out)
  if (lower.tail) {
    # 'out' is the log survival function, so stay on the log scale rather
    # than forming 1 - exp(out), which cancels in the lower tail
    out <- log1m_prob(out)
  }
  if (!log.p) {
    out <- exp(out)
  }
  out
}

# quantile function of a hurdle distribution
# @param dist name of the distribution
# @param hu bernoulli hurdle parameter
# @param pars list of parameters passed to qfun
# @param type support of distribution (int or real)
.qhurdle <- function(p, dist, hu, pars, lower.tail, log.p, type) {
  stopifnot(is.list(pars))
  dist <- as_one_character(dist)
  lower.tail <- as_one_logical(lower.tail)
  log.p <- as_one_logical(log.p)
  type <- match.arg(type, c("int", "real"))
  p <- validate_p_dist(p, lower.tail = lower.tail, log.p = log.p)
  args <- expand(dots = c(nlist(p, hu), pars))
  p <- args$p
  hu <- args$hu
  pars <- args[names(pars)]
  qfun <- paste0("q", dist)
  if (type == "int") {
    pdf <- paste0("d", dist)
    cdf0 <- do_call(pdf, c(0, pars))
    p_dist <- cdf0 + (p - hu) / (1 - hu) * (1 - cdf0)
  } else {
    p_dist <- (p - hu) / (1 - hu)
  }
  p_dist <- ifelse(hu == 1, 0, p_dist)
  p_dist <- pmin(1, pmax(0, p_dist))
  out <- do_call(qfun, c(list(p_dist), pars))
  # point mass at zero for p in [0, hu]
  out[p <= hu] <- 0
  out[!is.finite(p)] <- p[!is.finite(p)]
  dim(out) <- attributes(args)$max_dim
  out
}

# density of the categorical distribution with the softmax transform
# @param x positive integers not greater than ncat
# @param eta the linear predictor (of length or ncol ncat)
# @param log return values on the log scale?
dcategorical <- function(x, eta, log = FALSE) {
  if (is.null(dim(eta))) {
    eta <- matrix(eta, nrow = 1)
  }
  if (length(dim(eta)) != 2L) {
    stop2("eta must be a numeric vector or matrix.")
  }
  out <- inv_link_categorical(eta, log = log, refcat = NULL)
  out[, x, drop = FALSE]
}

# generic inverse link function for the categorical family
#
# @param x Matrix (S x `ncat` or S x `ncat - 1` (depending on `refcat_obj`),
#   with S denoting the number of posterior draws and `ncat` denoting the number
#   of response categories) with values of `eta` for one observation (see
#   dcategorical()) or an array (S x N x `ncat` or S x N x `ncat - 1` (depending
#   on `refcat_obj`)) containing the same values as the matrix just described,
#   but for N observations.
# @param refcat Integer indicating the reference category to be inserted in 'x'.
#   If NULL, `x` is not modified at all.
# @param log Logical (length 1) indicating whether to log the return value.
#
# @return If `x` is a matrix, then a matrix (S x `ncat`, with S denoting the
#   number of posterior draws and `ncat` denoting the number of response
#   categories) containing the values of the inverse-link function applied to
#   `x`. If `x` is an array, then an array (S x N x `ncat`) containing the same
#   values as the matrix just described, but for N observations.
inv_link_categorical <- function(x, refcat = 1, log = FALSE) {
  if (!is.null(refcat)) {
    x <- insert_refcat(x, refcat = refcat)
  }
  out <- log_softmax(x)
  if (!log) {
    out <- exp(out)
  }
  out
}

# generic link function for the categorical family
#
# @param x Matrix (S x `ncat`, with S denoting the number of posterior draws and
#   `ncat` denoting the number of response categories) of probabilities for the
#   response categories or an array (S x N x `ncat`) containing the same values
#   as the matrix just described, but for N observations.
# @param refcat Numeric (length 1) giving the index of the reference category.
# @param return_refcat Logical (length 1) indicating whether to include the
#   reference category in the return value.
#
# @return If `x` is a matrix, then a matrix (S x `ncat` or S x `ncat - 1`
#   (depending on `return_refcat`), with S denoting the number of posterior
#   draws and `ncat` denoting the number of response categories) containing the
#   values of the link function applied to `x`. If `x` is an array, then an
#   array (S x N x `ncat` or S x N x `ncat - 1` (depending on `return_refcat`))
#   containing the same values as the matrix just described, but for N
#   observations.
link_categorical <- function(x, refcat = 1, return_refcat = FALSE) {
  ndim <- length(dim(x))
  marg_noncat <- seq_along(dim(x))[-ndim]
  if (return_refcat) {
    x_tosweep <- x
  } else {
    x_tosweep <- slice(x, ndim, -refcat, drop = FALSE)
  }
  log(sweep(
    x_tosweep,
    MARGIN = marg_noncat,
    STATS = slice(x, ndim, refcat),
    FUN = "/"
  ))
}

# CDF of the categorical distribution with the softmax transform
# @param q positive integers not greater than ncat
# @param eta the linear predictor (of length or ncol ncat)
# @param log.p return values on the log scale?
# @return a vector (if length(q) == 1) or matrix of probabilities P(X <= q)
pcategorical <- function(q, eta, log.p = FALSE) {
  if (is.null(dim(eta))) {
    eta <- matrix(eta, nrow = 1)
  }
  if (length(dim(eta)) != 2L) {
    stop2("eta must be a numeric vector or matrix.")
  }
  ncat <- NCOL(eta)
  ndraws <- NROW(eta)
  q_max <- max(q)
  if (q_max > 0) {
    p <- dcategorical(seq_len(min(q_max, ncat)), eta = eta)
  } else {
    p <- matrix(0, nrow = ndraws, ncol = 0)
  }
  .fun <- function(j) {
    if (j <= 0) {
      return(rep(0, ndraws))
    }
    if (j >= ncat) {
      return(rep(1, ndraws))
    }
    rowSums(as.matrix(p[, 1:j, drop = FALSE]))
  }
  out <- cblapply(q, .fun)
  if (log.p) {
    out <- log(out)
  }
  if (length(q) == 1L) {
    out <- as.vector(out)
  }
  out
}

# quantile function of the categorical distribution
# @param p vector of probabilities
# @param eta the linear predictor (of length or ncol ncat)
# @return a vector of category indices
qcategorical <- function(p, eta, lower.tail = TRUE, log.p = FALSE) {
  p <- validate_p_dist(p, lower.tail = lower.tail, log.p = log.p)
  if (is.null(dim(eta))) {
    eta <- matrix(eta, nrow = 1)
  }
  ncat <- NCOL(eta)
  F_all <- pcategorical(seq_len(ncat), eta = eta)
  ndraws <- NROW(F_all)
  if (length(p) == 1L) {
    p <- rep(p, ndraws)
  }
  first_greater(F_all, target = p)
}

# random generation for the categorical distribution
# @param n number of observations
# @param eta the linear predictor (of length or ncol ncat)
# @return a vector of category indices
rcategorical <- function(n, eta) {
  if (is.null(dim(eta))) {
    eta <- matrix(eta, nrow = 1)
  }
  n <- as.integer(as_one_numeric(n))
  if (!n %in% c(1L, NROW(eta))) {
    stop2("'n' must match the number of rows of 'eta'.")
  }
  qcategorical(runif(NROW(eta)), eta = eta)
}

# density of the multinomial distribution with the softmax transform
# @param x positive integers not greater than ncat
# @param eta the linear predictor (of length or ncol ncat)
# @param log return values on the log scale?
dmultinomial <- function(x, eta, log = FALSE) {
  if (is.null(dim(eta))) {
    eta <- matrix(eta, nrow = 1)
  }
  if (length(dim(eta)) != 2L) {
    stop2("eta must be a numeric vector or matrix.")
  }
  log_prob <- log_softmax(eta)
  size <- sum(x)
  x <- data2draws(x, dim = dim(eta))
  out <- lgamma(size + 1) + rowSums(x * log_prob - lgamma(x + 1))
  if (!log) {
    out <- exp(out)
  }
  out
}

# density of the dirichlet-multinomial distribution with the softmax transform
# @param x positive integers not greater than ncat
# @param eta the linear predictor (of length or ncol ncat)
# @param phi the dispersion parameter (i.e., sum of dirichlet alphas)
# @param log return values on the log scale?
ddirichletmultinomial <- function(x, eta, phi, log = FALSE) {
  require_package("extraDistr")
  if (is.null(dim(eta))) {
    eta <- matrix(eta, nrow = 1)
  }
  if (length(dim(eta)) != 2L) {
    stop2("eta must be a numeric vector or matrix.")
  }
  alpha <- softmax(eta) * phi
  size <- sum(x)
  extraDistr::ddirmnom(x, size = size, alpha = alpha, log = log)
}

# density of the cumulative distribution
#
# @param x Integer vector containing response category indices to return the
#   "densities" (probability masses) for.
# @param eta Vector (length S, with S denoting the number of posterior draws) of
#   linear predictor draws.
# @param thres Matrix (S x `ncat - 1`, with S denoting the number of posterior
#   draws and `ncat` denoting the number of response categories) of threshold
#   draws.
# @param disc Vector (length S, with S denoting the number of posterior draws,
#   or length 1 for recycling) of discrimination parameter draws.
# @param link Character vector (length 1) giving the name of the link function.
#
# @return A matrix (S x `length(x)`) containing the values of the inverse-link
#   function applied to `disc * (thres - eta)`.
dcumulative <- function(x, eta, thres, disc = 1, link = "logit") {
  eta <- disc * (thres - eta)
  if (link == "identity") {
    out <- eta
  } else {
    out <- inv_link_cumulative(eta, link = link)
  }
  out[, x, drop = FALSE]
}

# generic inverse link function for the cumulative family
#
# @param x Matrix (S x `ncat - 1`, with S denoting the number of posterior draws
#   and `ncat` denoting the number of response categories) with values of
#   `disc * (thres - eta)` for one observation (see dcumulative()) or an array
#   (S x N x `ncat - 1`) containing the same values as the matrix just
#   described, but for N observations.
# @param link Character vector (length 1) giving the name of the link function.
#
# @return If `x` is a matrix, then a matrix (S x `ncat`, with S denoting the
#   number of posterior draws and `ncat` denoting the number of response
#   categories) containing the values of the inverse-link function applied to
#   `x`. If `x` is an array, then an array (S x N x `ncat`) containing the same
#   values as the matrix just described, but for N observations.
inv_link_cumulative <- function(x, link) {
  x <- inv_link(x, link)
  ndim <- length(dim(x))
  dim_noncat <- dim(x)[-ndim]
  ones_arr <- array(1, dim = c(dim_noncat, 1))
  zeros_arr <- array(0, dim = c(dim_noncat, 1))
  abind::abind(x, ones_arr) - abind::abind(zeros_arr, x)
}

# generic link function for the cumulative family
#
# @param x Matrix (S x `ncat`, with S denoting the number of posterior draws and
#   `ncat` denoting the number of response categories) of probabilities for the
#   response categories or an array (S x N x `ncat`) containing the same values
#   as the matrix just described, but for N observations.
# @param link Character string (length 1) giving the name of the link function.
#
# @return If `x` is a matrix, then a matrix (S x `ncat - 1`, with S denoting the
#   number of posterior draws and `ncat` denoting the number of response
#   categories) containing the values of the link function applied to `x`. If
#   `x` is an array, then an array (S x N x `ncat - 1`) containing the same
#   values as the matrix just described, but for N observations.
link_cumulative <- function(x, link) {
  ndim <- length(dim(x))
  ncat <- dim(x)[ndim]
  dim_noncat <- dim(x)[-ndim]
  nthres <- dim(x)[ndim] - 1
  marg_noncat <- seq_along(dim(x))[-ndim]
  dim_t <- c(nthres, dim_noncat)
  x <- apply(slice(x, ndim, -ncat, drop = FALSE), marg_noncat, cumsum)
  x <- aperm(array(x, dim = dim_t), perm = c(marg_noncat + 1, 1))
  link(x, link)
}

# density of the sratio distribution
#
# @param x Integer vector containing response category indices to return the
#   "densities" (probability masses) for.
# @param eta Vector (length S, with S denoting the number of posterior draws) of
#   linear predictor draws.
# @param thres Matrix (S x `ncat - 1`, with S denoting the number of posterior
#   draws and `ncat` denoting the number of response categories) of threshold
#   draws.
# @param disc Vector (length S, with S denoting the number of posterior draws,
#   or length 1 for recycling) of discrimination parameter draws.
# @param link Character vector (length 1) giving the name of the link function.
#
# @return A matrix (S x `length(x)`) containing the values of the inverse-link
#   function applied to `disc * (thres - eta)`.
dsratio <- function(x, eta, thres, disc = 1, link = "logit") {
  eta <- disc * (thres - eta)
  if (link == "identity") {
    out <- eta
  } else {
    out <- inv_link_sratio(eta, link = link)
  }
  out[, x, drop = FALSE]
}

# generic inverse link function for the sratio family
#
# @param x Matrix (S x `ncat - 1`, with S denoting the number of posterior draws
#   and `ncat` denoting the number of response categories) with values of
#   `disc * (thres - eta)` for one observation (see dsratio()) or an array
#   (S x N x `ncat - 1`) containing the same values as the matrix just
#   described, but for N observations.
# @param link Character vector (length 1) giving the name of the link function.
#
# @return If `x` is a matrix, then a matrix (S x `ncat`, with S denoting the
#   number of posterior draws and `ncat` denoting the number of response
#   categories) containing the values of the inverse-link function applied to
#   `x`. If `x` is an array, then an array (S x N x `ncat`) containing the same
#   values as the matrix just described, but for N observations.
inv_link_sratio <- function(x, link) {
  x <- inv_link(x, link)
  ndim <- length(dim(x))
  dim_noncat <- dim(x)[-ndim]
  nthres <- dim(x)[ndim]
  marg_noncat <- seq_along(dim(x))[-ndim]
  ones_arr <- array(1, dim = c(dim_noncat, 1))
  dim_t <- c(nthres, dim_noncat)
  Sx_cumprod <- aperm(
    array(apply(1 - x, marg_noncat, cumprod), dim = dim_t),
    perm = c(marg_noncat + 1, 1)
  )
  abind::abind(x, ones_arr) * abind::abind(ones_arr, Sx_cumprod)
}

# generic link function for the sratio family
#
# @param x Matrix (S x `ncat`, with S denoting the number of posterior draws and
#   `ncat` denoting the number of response categories) of probabilities for the
#   response categories or an array (S x N x `ncat`) containing the same values
#   as the matrix just described, but for N observations.
# @param link Character string (length 1) giving the name of the link function.
#
# @return If `x` is a matrix, then a matrix (S x `ncat - 1`, with S denoting the
#   number of posterior draws and `ncat` denoting the number of response
#   categories) containing the values of the link function applied to `x`. If
#   `x` is an array, then an array (S x N x `ncat - 1`) containing the same
#   values as the matrix just described, but for N observations.
link_sratio <- function(x, link) {
  ndim <- length(dim(x))
  .F_k <- function(k) {
    if (k == 1) {
      prev_res <- list(F_k = NULL, S_km1_prod = 1)
    } else {
      prev_res <- .F_k(k - 1)
    }
    F_k <- slice(x, ndim, k, drop = FALSE) / prev_res$S_km1_prod
    .out <- list(
      F_k = abind::abind(prev_res$F_k, F_k),
      S_km1_prod = prev_res$S_km1_prod * (1 - F_k)
    )
    return(.out)
  }
  x <- .F_k(dim(x)[ndim] - 1)$F_k
  link(x, link)
}

# density of the cratio distribution
#
# @param x Integer vector containing response category indices to return the
#   "densities" (probability masses) for.
# @param eta Vector (length S, with S denoting the number of posterior draws) of
#   linear predictor draws.
# @param thres Matrix (S x `ncat - 1`, with S denoting the number of posterior
#   draws and `ncat` denoting the number of response categories) of threshold
#   draws.
# @param disc Vector (length S, with S denoting the number of posterior draws,
#   or length 1 for recycling) of discrimination parameter draws.
# @param link Character vector (length 1) giving the name of the link function.
#
# @return A matrix (S x `length(x)`) containing the values of the inverse-link
#   function applied to `disc * (thres - eta)`.
dcratio <- function(x, eta, thres, disc = 1, link = "logit") {
  eta <- disc * (eta - thres)
  if (link == "identity") {
    out <- eta
  } else {
    out <- inv_link_cratio(eta, link = link)
  }
  out[, x, drop = FALSE]
}

# generic inverse link function for the cratio family
#
# @param x Matrix (S x `ncat - 1`, with S denoting the number of posterior draws
#   and `ncat` denoting the number of response categories) with values of
#   `disc * (thres - eta)` for one observation (see dcratio()) or an array
#   (S x N x `ncat - 1`) containing the same values as the matrix just
#   described, but for N observations.
# @param link Character vector (length 1) giving the name of the link function.
#
# @return If `x` is a matrix, then a matrix (S x `ncat`, with S denoting the
#   number of posterior draws and `ncat` denoting the number of response
#   categories) containing the values of the inverse-link function applied to
#   `x`. If `x` is an array, then an array (S x N x `ncat`) containing the same
#   values as the matrix just described, but for N observations.
inv_link_cratio <- function(x, link) {
  x <- inv_link(x, link)
  ndim <- length(dim(x))
  dim_noncat <- dim(x)[-ndim]
  nthres <- dim(x)[ndim]
  marg_noncat <- seq_along(dim(x))[-ndim]
  ones_arr <- array(1, dim = c(dim_noncat, 1))
  dim_t <- c(nthres, dim_noncat)
  x_cumprod <- aperm(
    array(apply(x, marg_noncat, cumprod), dim = dim_t),
    perm = c(marg_noncat + 1, 1)
  )
  abind::abind(1 - x, ones_arr) * abind::abind(ones_arr, x_cumprod)
}

# generic link function for the cratio family
#
# @param x Matrix (S x `ncat`, with S denoting the number of posterior draws and
#   `ncat` denoting the number of response categories) of probabilities for the
#   response categories or an array (S x N x `ncat`) containing the same values
#   as the matrix just described, but for N observations.
# @param link Character string (length 1) giving the name of the link function.
#
# @return If `x` is a matrix, then a matrix (S x `ncat - 1`, with S denoting the
#   number of posterior draws and `ncat` denoting the number of response
#   categories) containing the values of the link function applied to `x`. If
#   `x` is an array, then an array (S x N x `ncat - 1`) containing the same
#   values as the matrix just described, but for N observations.
link_cratio <- function(x, link) {
  ndim <- length(dim(x))
  .F_k <- function(k) {
    if (k == 1) {
      prev_res <- list(F_k = NULL, F_km1_prod = 1)
    } else {
      prev_res <- .F_k(k - 1)
    }
    F_k <- 1 - slice(x, ndim, k, drop = FALSE) / prev_res$F_km1_prod
    .out <- list(
      F_k = abind::abind(prev_res$F_k, F_k),
      F_km1_prod = prev_res$F_km1_prod * F_k
    )
    return(.out)
  }
  x <- .F_k(dim(x)[ndim] - 1)$F_k
  link(x, link)
}

# density of the acat distribution
#
# @param x Integer vector containing response category indices to return the
#   "densities" (probability masses) for.
# @param eta Vector (length S, with S denoting the number of posterior draws) of
#   linear predictor draws.
# @param thres Matrix (S x `ncat - 1`, with S denoting the number of posterior
#   draws and `ncat` denoting the number of response categories) of threshold
#   draws.
# @param disc Vector (length S, with S denoting the number of posterior draws,
#   or length 1 for recycling) of discrimination parameter draws.
# @param link Character vector (length 1) giving the name of the link function.
#
# @return A matrix (S x `length(x)`) containing the values of the inverse-link
#   function applied to `disc * (thres - eta)`.
dacat <- function(x, eta, thres, disc = 1, link = "logit") {
  eta <- disc * (eta - thres)
  if (link == "identity") {
    out <- eta
  } else {
    out <- inv_link_acat(eta, link = link)
  }
  out[, x, drop = FALSE]
}

# generic inverse link function for the acat family
#
# @param x Matrix (S x `ncat - 1`, with S denoting the number of posterior draws
#   and `ncat` denoting the number of response categories) with values of
#   `disc * (thres - eta)` (see dacat()).
# @param link Character vector (length 1) giving the name of the link function.
#
# @return A matrix (S x `ncat`, with S denoting the number of posterior draws
#   and `ncat` denoting the number of response categories) containing the values
#   of the inverse-link function applied to `x`.
inv_link_acat <- function(x, link) {
  ndim <- length(dim(x))
  dim_noncat <- dim(x)[-ndim]
  nthres <- dim(x)[ndim]
  marg_noncat <- seq_along(dim(x))[-ndim]
  ones_arr <- array(1, dim = c(dim_noncat, 1))
  dim_t <- c(nthres, dim_noncat)
  if (link == "logit") {
    # faster evaluation in this case
    exp_x_cumprod <- aperm(
      array(apply(exp(x), marg_noncat, cumprod), dim = dim_t),
      perm = c(marg_noncat + 1, 1)
    )
    out <- abind::abind(ones_arr, exp_x_cumprod)
  } else {
    x <- inv_link(x, link)
    x_cumprod <- aperm(
      array(apply(x, marg_noncat, cumprod), dim = dim_t),
      perm = c(marg_noncat + 1, 1)
    )
    Sx_cumprod_rev <- apply(
      1 - slice(x, ndim, rev(seq_len(nthres)), drop = FALSE),
      marg_noncat, cumprod
    )
    Sx_cumprod_rev <- aperm(
      array(Sx_cumprod_rev, dim = dim_t),
      perm = c(marg_noncat + 1, 1)
    )
    Sx_cumprod_rev <- slice(
      Sx_cumprod_rev, ndim, rev(seq_len(nthres)), drop = FALSE
    )
    out <- abind::abind(ones_arr, x_cumprod) *
      abind::abind(Sx_cumprod_rev, ones_arr)
  }
  catsum <- array(apply(out, marg_noncat, sum), dim = dim_noncat)
  sweep(out, marg_noncat, catsum, "/")
}

# generic link function for the acat family
#
# @param x Matrix (S x `ncat`, with S denoting the number of posterior draws and
#   `ncat` denoting the number of response categories) of probabilities for the
#   response categories or an array (S x N x `ncat`) containing the same values
#   as the matrix just described, but for N observations.
# @param link Character string (length 1) giving the name of the link function.
#
# @return If `x` is a matrix, then a matrix (S x `ncat - 1`, with S denoting the
#   number of posterior draws and `ncat` denoting the number of response
#   categories) containing the values of the link function applied to `x`. If
#   `x` is an array, then an array (S x N x `ncat - 1`) containing the same
#   values as the matrix just described, but for N observations.
link_acat <- function(x, link) {
  ndim <- length(dim(x))
  ncat <- dim(x)[ndim]
  x <- slice(x, ndim, -1, drop = FALSE) / slice(x, ndim, -ncat, drop = FALSE)
  if (link == "logit") {
    # faster evaluation in this case
    out <- log(x)
  } else {
    x <- inv_odds(x)
    out <- link(x, link)
  }
  out
}

# density for ordinal distributions
# @param x positive integers not greater than ncat
# @param eta draws of the linear predictor
# @param thres draws of threshold parameters
# @param disc draws of the discrimination parameter
# @param family a character string naming the family
# @param link a character string naming the link
# @param log return values on the log scale?
# @return a vector (if length(x) == 1) or matrix of probabilities P(X = x)
dordinal <- function(x, eta, thres, disc = 1, family = NULL, link = "logit",
                     log = FALSE) {
  family <- as_one_character(family)
  link <- as_one_character(link)
  log <- as_one_logical(log)
  out <- do_call(
    paste0("d", family),
    nlist(x, eta, thres, disc, link)
  )
  if (length(x) == 1L) {
    out <- as.vector(out)
  }
  if (log) {
    out <- log(out)
  }
  out
}

# CDF for ordinal distributions
# @param q positive integers not greater than ncat
# @param eta draws of the linear predictor
# @param thres draws of threshold parameters
# @param disc draws of the discrimination parameter
# @param family a character string naming the family
# @param link a character string naming the link
# @return a vector (if length(q) == 1) or matrix of probabilities P(x <= q)
pordinal <- function(q, eta, thres, disc = 1, family = NULL, link = "logit") {
  family <- as_one_character(family)
  link <- as_one_character(link)
  ncat <- NCOL(thres) + 1L
  ndraws <- if (!is.null(dim(eta))) NROW(eta) else length(eta)
  q_max <- max(q)
  if (q_max > 0) {
    args <- nlist(x = seq_len(min(q_max, ncat)), eta, thres, disc, link)
    p <- do_call(paste0("d", family), args)
  } else {
    p <- matrix(0, nrow = ndraws, ncol = 0)
  }
  .fun <- function(j) {
    if (j <= 0) {
      return(rep(0, ndraws))
    }
    if (j >= ncat) {
      return(rep(1, ndraws))
    }
    rowSums(as.matrix(p[, 1:j, drop = FALSE]))
  }
  out <- cblapply(q, .fun)
  if (length(q) == 1L) {
    out <- as.vector(out)
  }
  out
}

# quantile function for ordinal distributions
# @param p vector of probabilities
# @param eta draws of the linear predictor
# @param thres draws of threshold parameters
# @param disc draws of the discrimination parameter
# @param family a character string naming the family
# @param link a character string naming the link
# @return a vector of category indices
qordinal <- function(p, eta, thres, disc = 1, family = NULL, link = "logit",
                     lower.tail = TRUE, log.p = FALSE) {
  p <- validate_p_dist(p, lower.tail = lower.tail, log.p = log.p)
  ncat <- NCOL(thres) + 1L
  F_all <- pordinal(
    seq_len(ncat), eta = eta, thres = thres, disc = disc,
    family = family, link = link
  )
  ndraws <- NROW(F_all)
  if (length(p) == 1L) {
    p <- rep(p, ndraws)
  }
  first_greater(F_all, target = p)
}

# random generation for ordinal distributions
# @param n number of observations
# @param eta draws of the linear predictor
# @param thres draws of threshold parameters
# @param disc draws of the discrimination parameter
# @param family a character string naming the family
# @param link a character string naming the link
# @return a vector of category indices
rordinal <- function(n, eta, thres, disc = 1, family = NULL, link = "logit") {
  n <- check_n_rdist(n, eta, thres, disc)
  qordinal(
    runif(n), eta = eta, thres = thres, disc = disc,
    family = family, link = link
  )
}

# helper functions to shift arbitrary distributions
dshifted <- function(dist, x, shift = 0, ...) {
  do_call(paste0("d", dist), list(x - shift, ...))
}

pshifted <- function(dist, q, shift = 0, ...) {
  do_call(paste0("p", dist), list(q - shift, ...))
}

qshifted <- function(dist, p, shift = 0, ...) {
  do_call(paste0("q", dist), list(p, ...)) + shift
}

rshifted <- function(dist, n, shift = 0, ...) {
  do_call(paste0("r", dist), list(n, ...)) + shift
}

# validate argument p in q<dist> functions
validate_p_dist <- function(p, lower.tail = TRUE, log.p = FALSE) {
  if (log.p) {
    p <- exp(p)
  }
  if (!lower.tail) {
    p <- 1 - p
  }
  if (isTRUE(any(p < 0)) || isTRUE(any(p > 1))) {
    p[p < 0 | p > 1] <- NaN
    warning2("NaNs produced")
  }
  p
}

# check if 'n' in r<dist> functions is valid
# @param n number of desired random draws
# @param .. parameter vectors or matrices (draws in rows)
# @return validated 'n'
check_n_rdist <- function(n, ...) {
  n <- as.integer(as_one_numeric(n))
  # matrices use NROW (number of draws), not length (nrow * ncol)
  max_len <- max(vapply(list(...), function(x) {
    if (!is.null(dim(x))) NROW(x) else length(x)
  }, integer(1)))
  if (max_len > 1L) {
    if (!n %in% c(1, max_len)) {
      stop2("'n' must match the maximum length of the parameter vectors.")
    }
    n <- max_len
  }
  n
}
