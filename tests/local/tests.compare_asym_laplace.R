source("setup_tests_local.R")

####### HELPERS #######

#' Generate the former brms likelihood in this function only.
#' @param formula Model formula shared by the two fits.
#' @param data Simulated observations.
#' @param priors Priors shared by the two fits.
#' @param legacy_functions Former Stan density and tail functions.
#' @return Stan code with the former observation-by-observation likelihood.
legacy_stancode <- function(formula, data, priors, legacy_functions) {
  testthat::local_mocked_bindings(
    stan_log_lik_asym_laplace = function(bterms, ...) {
      p <- brms:::stan_log_lik_dpars(bterms, reqn = TRUE)
      brms:::sdist("asym_laplace", p$mu, p$sigma, p$quantile, vec = FALSE)
    },
    .package = "brms"
  )
  brms::stancode(
    formula, data, family = brms::asym_laplace(), prior = priors, backend = "rstan",
    stanvars = brms::stanvar(scode = legacy_functions, block = "functions")
  )
}

#' Compare posterior estimates and sampling times on the brms scale.
#' @param draws Number of warm-up draws and of retained draws per chain.
#' @param R Number of simulated data sets per scenario.
#' @return Tables of estimates, posterior agreement and sampling times.
compare_asym_laplace <- function(draws = 500, R = 10) {
  legacy_functions <- paste(
    readLines("asym_laplace_legacy.stan"), collapse = "\n"
  )
  scenarios <- data.frame(
    scenario = c("Median, small sample", "Lower quantile, large sample",
                 "Upper quantile, varying scale", "Cens"),
    n = c(120, 4000, 500, 500),
    quantile = c(0.5, 0.1, 0.9, 0.25)
  )
  estimates <- times <- list()

  for (i in seq_len(nrow(scenarios))) {
    scenario <- scenarios[i, ]
    n <- scenario$n
    tau <- scenario$quantile
    varying_scale <- i == 3
    censored <- i == 4
    models <- list()
    for (replicate in seq_len(R)) {
      seed <- 2000 + 100 * i + replicate
      set.seed(seed)
      x <- seq(-1, 1, length.out = n)
      sigma <- if (varying_scale) exp(log(0.8) + 0.4 * x) else 0.8
      y <- brms::rasym_laplace(n, mu = 1 + 0.7 * x, sigma = sigma,
                              quantile = tau)
      data <- data.frame(x = x, y = y)
      formula <- brms::bf(y ~ x, quantile = tau)
      priors <- c(brms::prior(normal(0, 5), class = "Intercept"),
                  brms::prior(normal(0, 2.5), class = "b"))
      truth <- c(b_Intercept = 1, b_x = 0.7, sigma = 0.8)
      stan_variables <- c("b_Intercept", "b[1]", "sigma")

      # Regress log(sigma) on x in the varying-scale scenario.
      if (varying_scale) {
        formula <- brms::bf(y ~ x, sigma ~ x, quantile = tau)
        priors <- c(priors,
                    brms::prior(normal(0, 1), class = "Intercept",
                                    dpar = "sigma"),
                    brms::prior(normal(0, 2.5), class = "b",
                                    dpar = "sigma"))
        truth <- c(b_Intercept = 1, b_x = 0.7,
                   b_sigma_Intercept = log(0.8), b_sigma_x = 0.4, sigma_at_x0 = 0.8)
        stan_variables <- c("b_Intercept", "b[1]", "b_sigma_Intercept", "b_sigma[1]")
      } else {
        priors <- c(priors, brms::set_prior("exponential(1)", class = "sigma"))
      }

      # Record the limit for observations outside the measurement range.
      if (censored) {
        data$cens <- ifelse(y < -1, -1L, ifelse(y > 4, 1L, 0L))
        data$y <- pmax(-1, pmin(4, y))
        formula <- brms::bf(y | cens(cens) ~ x, quantile = tau)
      }

      family <- brms::asym_laplace()
      stan_data <- brms::standata(formula, data, family = family, prior = priors)
      if (replicate == 1) {
        # The formula and priors are the same for both R.
        code <- c(
          legacy = legacy_stancode(formula, data, priors, legacy_functions),
          native = brms::stancode(
            formula, data, family = family, prior = priors, backend = "rstan"
          )
        )
      }

      # Alternate the order of the fits. Time the chains separately from compilation.
      methods <- names(code)
      if (replicate %% 2 == 0) {
        methods <- rev(methods)
      }
      for (method in methods) {
        cat('Scenario=', scenario$scenario, ", repeat=", replicate, ", method=", method, '\n')
        # Compile at first use, not using brms to avoid recompilation.
        if (replicate == 1) {
          models[[method]] <- rstan::stan_model(model_code = code[[method]])
        }
        fit <- rstan::sampling(
          models[[method]], data = stan_data, seed = seed, chains = 3, cores = 3,
          warmup = draws, iter = 2 * draws, refresh = 0,
          open_progress = FALSE 
        )
        # Get sigma at x = 0 for each draw, on the same scale as brms sigma.
        samples <- as.array(fit)[, , stan_variables, drop = FALSE]
        posterior <- posterior::rename_variables(
          posterior::as_draws_array(samples), b_x = "b[1]"
        )
        if (varying_scale) {
          posterior <- posterior::mutate_variables(
            posterior::rename_variables(posterior, b_sigma_x = "b_sigma[1]"),
            sigma_at_x0 = exp(b_sigma_Intercept)
          )
        }
        summary <- posterior::summarise_draws(
          posterior, "mean", "sd", "quantile2", "mcse_mean", "rhat", "ess_bulk"
        )
        diagnostic <- do.call(rbind, rstan::get_sampler_params(fit, inc_warmup = FALSE))
        elapsed <- rstan::get_elapsed_time(fit)
        seconds <- sum(elapsed[, "sample"])
        estimates[[length(estimates) + 1L]] <- data.frame(
          scenario = scenario$scenario, replicate, method,
          truth = unname(truth[summary$variable]), summary
        )
        times[[length(times) + 1L]] <- data.frame(
          scenario = scenario$scenario, replicate, method,
          warmup_seconds = sum(elapsed[, "warmup"]), sampling_seconds = seconds,
          min_bulk_ess_per_second = min(summary$ess_bulk) / seconds,
          divergences = sum(diagnostic[, "divergent__"]),
          max_treedepth_reached = sum(diagnostic[, "treedepth__"] >= 10)
        )
      }
    }
  }

  estimates <- do.call(rbind, estimates)
  times <- do.call(rbind, times)
  # Express the difference in posterior means relative to the true value.
  agreement <- merge(
    subset(estimates, method == "legacy", c(scenario, replicate, variable, truth, mean)),
    subset(estimates, method == "native", c(scenario, replicate, variable, mean)),
    by = c("scenario", "replicate", "variable"), 
    suffixes = c("_legacy", "_native")
  )
  agreement$difference <- agreement$mean_native - agreement$mean_legacy
  agreement$standardised_difference <- agreement$difference / abs(agreement$truth)
  list(estimates = estimates, agreement = agreement, times = times)
}

####### END OF HELPERS #######
set.seed(123)
test_that("native and former asymmetric Laplace fits agree", {
  comparison <- compare_asym_laplace(R = 5) # change this for more. tested w/ 10. note there r 4 scenarios and 2 methods x 3 chains
  for (table in comparison) {
    print(table, row.names = FALSE)
  }
  # Allow differences of less than 5% of the true parameter magnitude.
  difference <- comparison$agreement$standardised_difference
  expect_true(all(is.finite(difference)))
  expect_lt(max(abs(difference)), 0.05)
})
