context("Generalized Poisson probability calculations")

# Independent reference using log weights on a fixed support: the truncated
# support for sigma < 1, and an oversized one for sigma >= 1, where the
# omitted mass is certified via the bound max(current ratio, lambda *
# exp(1 - lambda)) on all later ratios of successive terms
gp1_reference <- function(mu, sigma, K = 20000L) {
  theta <- mu / sigma
  lambda <- (sigma - 1) / sigma
  lpmf <- function(y) {
    log(theta) + (y - 1) * log(theta + lambda * y) - theta - lambda * y -
      lgamma(y + 1)
  }
  log_tail <- -Inf
  if (sigma < 1) {
    y <- 0:(ceiling(mu / (1 - sigma)) - 1)
  } else {
    y <- 0:K
    lr_inf <- if (lambda > 0) log(lambda) + 1 - lambda else -Inf
    r <- max(lpmf(K + 1) - lpmf(K), lr_inf)
    log_tail <- lpmf(K) + r - log1p(-exp(r))
    stopifnot(r < 0, log_tail < log(1e-14))
  }
  lp <- lpmf(y)
  list(y = y, lp = lp, log_tail = log_tail)
}

# points to evaluate: the start, the mean, and the far upper tail where
# 1 - F rounds to 0, kept far enough inside the reference support that the
# omitted mass is negligible relative to the tail probability there
gp1_points <- function(ref, mu) {
  far <- min(max(ref$y[ref$lp > -700]), length(ref$y) %/% 2) - 1L
  far_tail <- log_sum_exp_ref(ref$lp[ref$y > far])
  stopifnot(ref$log_tail < log(1e-14) + far_tail)
  unique(c(0L, as.integer(floor(mu)), as.integer(far)))
}

log_sum_exp_ref <- function(x) {
  if (!length(x)) return(-Inf)
  m <- max(x)
  m + log(sum(exp(x - m)))
}

# overdispersed, Poisson, and underdispersed cases with small and large mu,
# including an underdispersed support with more than 41 points
gp1_cases <- data.frame(
  mu = c(0.5, 25, 3, 0.5, 3, 25, 3, 8, 20, 25),
  sigma = c(3, 3, 1.5, 1, 1, 1, 0.71, 0.55, 0.51, 0.91)
)

test_that("gen_poisson1 CDF handles support boundaries and tail flags", {
  x <- c(-Inf, -2, -0.1, 0, 0.9, 1.8, Inf, NA_real_, NaN)
  for (lower in c(TRUE, FALSE)) for (lp in c(TRUE, FALSE)) {
    expect_equal(brms:::pgen_poisson1(x, 2, 1, lower, lp),
                 ppois(x, 2, lower.tail = lower, log.p = lp))
    expect_equal(brms:::pgen_poisson1(matrix(x, 3), 2, 1, lower, lp),
                 matrix(ppois(x, 2, lower.tail = lower, log.p = lp), 3))
  }
  expect_equal(SW(brms:::qgen_poisson1(c(-1, 0, 1, 1.5), 3, 1.5)),
               c(NA, 0, Inf, NA))
})

test_that("gen_poisson1 respects the truncated support and Consul's conditions", {
  # the support of mu = 3 and sigma = 0.51 ends at 6
  expect_equal(brms:::pgen_poisson1(c(6, 7), 3, 0.51, lower.tail = FALSE),
               c(0, 0))
  expect_equal(brms:::dgen_poisson1(c(-1, 7), 3, 0.51), c(0, 0))
  expect_true(all(brms:::rgen_poisson1(100, 3, 0.51) <= 6))
  expect_equal(brms:::qgen_poisson1(1, 3, 0.51), 6)
  # mu = 0.5 admits only sigma > 0.875 and sigma < 0.5 is never valid
  mu <- c(0.5, 3, 20, 3)
  sigma <- c(0.51, 0.51, 0.49, 1.5)
  expect_warning(d <- brms:::dgen_poisson1(0:3, mu, sigma),
                 "Consul's conditions")
  expect_equal(is.nan(d), c(TRUE, FALSE, TRUE, FALSE))
  expect_error(brms:::dgen_poisson1(1, 0, 1), "mu must be positive")
  expect_error(brms:::dgen_poisson1(1, 1, 0), "sigma must be positive")
})

test_that("gen_poisson1 log_lik applies censoring, truncation, and weights", {
  # both branches of the upper tail: finite support and complement
  for (sigma in c(0.71, 1.5)) {
    ref <- gp1_reference(3, sigma)
    p <- exp(ref$lp)
    for (bounds in list(c(-Inf, Inf), c(0, Inf), c(-Inf, 5), c(0, 5), c(0.2, 5))) {
      for (cens in c(0, -1, 1, 2)) {
        prep <- structure(list(
          family = brmsfamily("gen_poisson1"),
          dpars = list(mu = c(3, 3), sigma = sigma),
          data = list(Y = 1, cens = cens, rcens = 3, weights = 2.5)),
          class = "brmsprep")
        if (is.finite(bounds[1])) prep$data$lb <- bounds[1]
        if (is.finite(bounds[2])) prep$data$ub <- bounds[2]
        mass <- switch(as.character(cens),
          "0" = p[2], "-1" = sum(p[ref$y <= 1]),
          "1" = sum(p[ref$y > 1]),
          "2" = sum(p[ref$y > 1 & ref$y <= 3]))
        norm <- 1
        if (any(is.finite(bounds))) {
          norm <- sum(p[ref$y >= ceiling(bounds[1]) & ref$y <= bounds[2]])
        }
        expect_equal(brms:::log_lik_gen_poisson1(1, prep),
                     rep(2.5 * (log(mass) - log(norm)), 2), tolerance = 1e-10,
                     info = paste(sigma, bounds[1], bounds[2], cens))
      }
    }
  }
  dat <- data.frame(y = 0:5, c = c(0, 1))
  sc <- stancode(y | trunc(lb = 0, ub = 5) ~ 1, data = dat,
                 family = brmsfamily("gen_poisson1"))
  expect_match(sc, "gen_poisson1_lcdf(lb[n] - 1", fixed = TRUE)
  sc <- stancode(y | cens(c) ~ 1, data = dat, family = brmsfamily("gen_poisson1"))
  expect_match(sc, "gen_poisson1_lccdf(Y[n] | mu[n], sigma)", fixed = TRUE)
})

test_that("gen_poisson1 tails agree with independent sums on the log scale", {
  for (i in seq_len(nrow(gp1_cases))) {
    mu <- gp1_cases$mu[i]
    sigma <- gp1_cases$sigma[i]
    ref <- gp1_reference(mu, sigma)
    x <- gp1_points(ref, mu)
    lcdf <- vapply(x, function(y) log_sum_exp_ref(ref$lp[ref$y <= y]), 1)
    lccdf <- vapply(x, function(y) log_sum_exp_ref(ref$lp[ref$y > y]), 1)
    # the unrenormalized PMF may sum to slightly more than 1
    lcdf <- pmin(lcdf, 0)
    expect_equal(brms:::pgen_poisson1(x, mu, sigma, log.p = TRUE), lcdf,
                 tolerance = 1e-10, info = paste(mu, sigma))
    expect_equal(
      brms:::pgen_poisson1(x, mu, sigma, lower.tail = FALSE, log.p = TRUE),
      lccdf, tolerance = 1e-10, info = paste(mu, sigma)
    )
    cdf <- cumsum(exp(ref$lp))
    probs <- c(0.01, 0.25, 0.5, 0.75, 0.99)
    q <- brms:::qgen_poisson1(probs, mu, sigma)
    qref <- vapply(probs, function(p) which(cdf >= p)[1] - 1, numeric(1))
    # Use quantile inequalities when a reference CDF rounds to the target.
    resolved <- abs(cdf[qref + 1] - probs) > 1e-12
    expect_equal(q[resolved], qref[resolved], info = paste(mu, sigma))
    expect_true(all(brms:::pgen_poisson1(q, mu, sigma) >= probs - 1e-12))
    expect_true(all(brms:::pgen_poisson1(q - 1, mu, sigma) < probs + 1e-12))
  }
  expect_true(is.na(brms:::gen_poisson1_upper_sum(5, 3, 1.5, M = 1)))
})

test_that("gen_poisson1 upper tail falls back to the complement for long sums", {
  # the direct sum would need more than 1000 terms for sigma > 4.4, so small
  # upper tails come from the complement, whose error on the log scale grows
  # like the rounding error of the lower sum divided by P(Y > y)
  expect_true(brms:::gen_poisson1_short_tail(3, 1000))
  expect_false(brms:::gen_poisson1_short_tail(4.5, 1000))
  for (case in list(c(3, 7), c(25, 10))) {
    ref <- gp1_reference(case[1], case[2])
    # P(Y >= y) on the reference support
    surv <- rev(cumsum(rev(exp(ref$lp))))
    x <- vapply(c(1e-3, 1e-5, 1e-7), function(p) {
      ref$y[which(surv <= p)[1]] - 1
    }, numeric(1))
    lccdf <- vapply(x, function(y) log_sum_exp_ref(ref$lp[ref$y > y]), 1)
    actual <- brms:::pgen_poisson1(x, case[1], case[2], lower.tail = FALSE,
                                   log.p = TRUE)
    expect_true(all(abs(actual - lccdf) <= 1e-14 / exp(lccdf)),
                info = paste(case, collapse = " "))
  }
})

test_that("compiled gen_poisson1 Stan functions match independent references", {
  skip_on_cran()
  skip_if_not_installed("cmdstanr")
  skip_if(is.null(tryCatch(cmdstanr::cmdstan_path(), error = function(e) NULL)))
  chunk <- system.file("chunks", "fun_gen_poisson1.stan", package = "brms")
  # lccdf_only = 1 skips lpmf and lcdf, which reject invalid (mu, sigma) too
  code <- c("functions {", readLines(chunk), "}",
    "data { int N; array[N] int y; vector[N] mu; vector[N] sigma;",
    "int lccdf_only; }",
    "generated quantities { vector[N] lpmf; vector[N] lcdf; vector[N] lccdf;",
    "real upper_sum = gen_poisson1_upper_sum(5, 3, 1.5, 1);",
    "for (n in 1:N) {",
    "lpmf[n] = y[n] >= 0 && !lccdf_only ?",
    "  gen_poisson1_lpmf(y[n] | mu[n], sigma[n]) : 0;",
    "lcdf[n] = lccdf_only ? 0 : gen_poisson1_lcdf(y[n] | mu[n], sigma[n]);",
    "lccdf[n] = gen_poisson1_lccdf(y[n] | mu[n], sigma[n]); } }")
  sf <- tempfile(fileext = ".stan")
  writeLines(code, sf)
  mod <- cmdstanr::cmdstan_model(sf, quiet = TRUE)
  d <- do.call(rbind, lapply(seq_len(nrow(gp1_cases)), function(i) {
    ref <- gp1_reference(gp1_cases$mu[i], gp1_cases$sigma[i])
    y <- c(-2L, -1L, gp1_points(ref, gp1_cases$mu[i]))
    data.frame(mu = gp1_cases$mu[i], sigma = gp1_cases$sigma[i], y = y)
  }))
  data <- list(N = nrow(d), y = d$y, mu = d$mu, sigma = d$sigma,
               lccdf_only = 0)
  fit <- mod$sample(data = data, fixed_param = TRUE, chains = 1,
    iter_sampling = 1, refresh = 0, show_messages = FALSE, sig_figs = 18)
  draws <- posterior::as_draws_matrix(fit$draws())
  for (what in c("lpmf", "lcdf", "lccdf")) {
    ref <- vapply(seq_len(nrow(d)), function(i) {
      if (d$y[i] < 0) return(switch(what, lpmf = 0, lcdf = -Inf, lccdf = 0))
      r <- gp1_reference(d$mu[i], d$sigma[i])
      switch(what,
        lpmf = r$lp[r$y == d$y[i]],
        lcdf = log_sum_exp_ref(r$lp[r$y <= d$y[i]]),
        lccdf = log_sum_exp_ref(r$lp[r$y > d$y[i]])
      )
    }, numeric(1))
    actual <- as.numeric(draws[1, sprintf("%s[%d]", what, seq_len(nrow(d)))])
    expect_identical(is.infinite(actual), is.infinite(ref), info = what)
    expect_equal(actual[is.infinite(ref)], ref[is.infinite(ref)], info = what)
    expect_true(all(abs(actual[is.finite(ref)] - ref[is.finite(ref)]) <= 1e-8),
                info = what)
  }
  # the direct sum needs more than one term here and returns NaN
  expect_true(is.nan(as.numeric(draws[1, "upper_sum"])))
  # mu = Inf makes the terms NaN, which must not keep the tail sum running
  fit <- mod$sample(data = list(N = 1, y = 8, mu = Inf, sigma = 1.5,
    lccdf_only = 0), fixed_param = TRUE, chains = 1, iter_sampling = 1,
    refresh = 0, show_messages = FALSE)
  expect_true(is.nan(as.numeric(fit$draws("lccdf[1]"))))
  # mu = 1.5 and sigma = 0.55 violate Consul's conditions with a support ending
  # at 3; lccdf must reject inside and past the support, as a censored
  # observation may be the only one evaluated at these parameters
  for (y in c(1, 5)) {
    fit <- mod$sample(data = list(N = 1, y = y, mu = 1.5, sigma = 0.55,
      lccdf_only = 1), fixed_param = TRUE, chains = 1, iter_sampling = 1,
      refresh = 0, show_messages = FALSE)
    expect_true(any(grepl("sigma must satisfy", fit$output()[[1]])),
                info = paste("y =", y))
  }
})
