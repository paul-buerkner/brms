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
                    x3 = rnorm(20), z = 1:4)
  bprior <- prior(R2D2()) + prior(normal(0, 1), coef = x2) +
    prior(normal(0, 1), coef = moz)
  fit <- brm(y ~ x1 + x2 + x3 + mo(z), dat, prior = bprior, empty = TRUE)
  bframe <- brmsframe(fit$formula, data = fit$data)$dpars$mu
  pars <- c("b[1]", "b[2]", "b[3]", "sdb[1]", "sdb[2]", "bsp[1]")
  out <- c(
    rename_fe(bframe, pars = pars, prior = fit$prior),
    rename_sp(bframe, pars = pars, prior = fit$prior)
  )
  nms <- unlist(lapply(out, "[[", "fnames"))
  expect_equal(grep("^sdb", nms, value = TRUE), c("sdb_x1", "sdb_x3"))
})
