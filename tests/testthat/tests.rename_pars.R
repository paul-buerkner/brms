context("Tests for renaming helper functions")

test_that("make_index_names returns correct 1 and 2 dimensional indices", {
  expect_equal(make_index_names(rownames = 1:2), c("[1]", "[2]"))
  expect_equal(make_index_names(rownames = 1:2, colnames = 1:3, dim = 1),
               c("[1]", "[2]"))
  expect_equal(make_index_names(rownames = c("a","b"), colnames = 1:3, dim = 2),
               c("[a,1]", "[b,1]", "[a,2]", "[b,2]", "[a,3]", "[b,3]"))
})

test_that("SDs of special priors are named after the included coefficients", {
  dat <- data.frame(y = rnorm(20), x1 = rnorm(20), x2 = rnorm(20),
                    x3 = rnorm(20), z = sample(1:4, 20, TRUE))
  bterms <- brmsterms(bf(y ~ x1 + x2 + x3 + mo(z)))
  data <- validate_data(dat, bterms = bterms)
  bframe <- brmsframe(bterms, data)
  bprior <- prior(R2D2()) + prior(normal(0, 1), class = b, coef = x2) +
    prior(normal(0, 1), class = b, coef = moz)
  prior <- .validate_prior(bprior, bframe = bframe, sample_prior = "no")
  bframe_mu <- bframe$dpars$mu

  pars <- c("b[1]", "b[2]", "b[3]", "sdb[1]", "sdb[2]", "bsp[1]")
  out <- rename_fe(bframe_mu, pars = pars, prior = prior)
  sdb_names <- unlist(lapply(out, function(x) x$fnames))
  expect_true(all(c("sdb_x1", "sdb_x3") %in% sdb_names))
  expect_false("sdb_x2" %in% sdb_names)

  # there is no 'sdbsp' if all coefficients of 'bsp' are excluded
  out <- rename_sp(bframe_mu, pars = pars, prior = prior)
  sp_names <- unlist(lapply(out, function(x) x$fnames))
  expect_false(any(grepl("^sdbsp", sp_names)))
})
