context("Tests for miscellaneous functions")

test_that("require_package checks the package version", {
  expect_true(require_package("stats", version = getNamespaceVersion("stats")))
  expect_error(require_package("stats", version = "999.0.0"),
               "Please install package 'stats' version")
  # versions are compared as versions, not as strings
  expect_error(require_package("stats", version = "10.0.0"),
               "Please install package 'stats' version")
})

test_that("p performs correct indexing", {
  expect_equal(p(1:10), 1:10)
  x <- rnorm(10)
  expect_equal(p(x, i = 3), x[3])
  A <- matrix(x, nrow = 5)
  expect_equal(p(A, i = 3), A[3, , drop = FALSE])
  expect_equal(p(A, i = 2, row = FALSE), A[, 2, drop = FALSE])
})

test_that("rmNULL removes all NULL entries", {
  expect_equal(rmNULL(list(a = NULL, b = 1, c = list(NULL, 1))),
               list(b = 1, c = list(1)))
  expect_equal(rmNULL(list(a = NULL, b = 1, c = NULL)),
               list(b = 1))
})

test_that("rename returns an error on duplicated names", {
  expect_error(rename(c(letters[1:4],"a()","a["), check_dup = TRUE), fixed = TRUE,
               paste("Occured for: 'a', 'a()', 'a['"))
  expect_error(rename(c("aDb","a/b","b"), check_dup = TRUE), fixed = TRUE,
               paste("Occured for: 'aDb', 'a/b'"))
  expect_error(rename(c("log(a,b)","logab","bac","ba"), check_dup = TRUE), fixed = TRUE,
               paste("Occured for: 'log(a,b)', 'logab'"))
})

test_that("rename perform correct renaming", {
  names <- c("acd", "a[23]", "b__")
  expect_equal(
    rename(names, c("[", "]", "__"), c(".", ".", ":")),
    c("acd", "a.23.", "b:")
  )
  expect_equal(
    rename(names, c("^\\[", "\\]", "__$"), c(".", ".", ":"), fixed = FALSE),
    c("acd", "a[23.", "b:")
  )
})

test_that("collapse_lists performs correct collapsing after names", {
  x <- list(a = "a <- ", b = "b <- ")
  y <- list(b = "cauchy(1,2)", c = "normal(0,1)", a = "gamma(1,1)")
  expect_equal(collapse_lists(list()), list())
  expect_equal(collapse_lists(x, y),
               list(a = "a <- gamma(1,1)", b = "b <- cauchy(1,2)",
                    c = "normal(0,1)"))
  expect_equal(collapse_lists(ls = list(c(x, c = "c <- "), y)),
               list(a = "a <- gamma(1,1)", b = "b <- cauchy(1,2)",
                    c = "c <- normal(0,1)"))
})

test_that("nlist works correctly", {
  x <- 1
  y <- 2:3
  exlist <- list(x = x, y = y)
  expect_equal(nlist(x = x, y = y), exlist)
  expect_equal(nlist(x, y), exlist)
  expect_equal(nlist(x = x, y), exlist)
  expect_identical(nlist(x, b = 2, sqrt(4)), list(x = 1, b = 2, `sqrt(4)` = 2))
  expect_identical(names(nlist()), character(0))
  f <- function(...) nlist(x, ...)
  expect_identical(do.call(f, list(z = 1:3)), list(x = 1, z = 1:3))
  expect_identical(names(do.call(f, list(1, z = 2))), c("x", "1", "z"))
})

test_that("nlist does not deparse named values passed via do.call()", {
  skip_on_cran()
  x <- 1
  f <- function(...) nlist(x, ...)
  # non-integer doubles: deparsing 1e6 of them takes several seconds
  big <- sqrt(seq_len(1e6))
  expect_lt(system.time(do.call(f, list(z = big)))[["elapsed"]], 1)
})

test_that("use_alias works correctly", {
  a <- 2
  b <- 3
  expect_warning(use_alias(a, b), fixed = TRUE,
                 "'b' is deprecated. Please use argument 'a' instead.")
  dots <- list(c = 1)
  expect_warning(use_alias(a, dots$c), fixed = TRUE,
                 "'c' is deprecated. Please use argument 'a' instead.")
  expect_equal(use_alias(a, dots$c, warn = FALSE), dots$c)
})

test_that("rhs keeps attributes", {
  form <- structure(y~x, test = TRUE)
  expect_equal(attributes(form), attributes(rhs(form)))
})

test_that("lsp works correctly", {
  expect_true(all(
    c("log", "log10", "log1p", "log2", "logb", "logical") %in%
      lsp("base", pattern = "^log")
  ))
  expect_equal(
    lsp("brms", pattern = "^inv_logit"),
    c("inv_logit", "inv_logit_scaled")
  )
})

test_that("projpred helpers handle varying numbers of trials", {
  dat <- data.frame(y = 1:4, n = c(5, 10, 5, 10), x = c(0.1, 0.5, -0.2, 1))
  bterms <- brmsterms(bf(y | trials(n) ~ x, family = binomial()))
  # varying numbers of trials need the numbers of trials of each
  # observation from projpred ('trials_var')
  expect_equal(
    brms:::latent_oscale_unsupported("binomial", bterms, data = dat,
                                     trials = c(5, 10)),
    "numbers of trials that vary between observations"
  )
  expect_null(
    brms:::latent_oscale_unsupported("binomial", bterms, data = dat,
                                     trials = c(5, 10), trials_var = ~ I(n))
  )
  expect_null(
    brms:::latent_oscale_unsupported("binomial", bterms, data = dat,
                                     trials = 5)
  )
  # the names of the columns of 'data_oscale' are those of deparse1() in
  # projpred, also for expressions longer than the width of deparse()
  x <- quote(I(n_trials_a + n_trials_b + n_trials_c + n_trials_d +
                 n_trials_e + n_trials_f + n_trials_g + n_trials_h))
  expect_true(length(deparse(x)) > 1L)
  expect_equal(
    brms:::oscale_var_label(x),
    paste0("I(n_trials_a + n_trials_b + n_trials_c + n_trials_d + ",
           "n_trials_e + n_trials_f + n_trials_g + n_trials_h)")
  )
})
