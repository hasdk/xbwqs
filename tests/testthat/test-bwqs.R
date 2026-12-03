# bwqs() on a small problem: labels, diagnostics and the optional pointwise log-likelihood.
set.seed(3)
n <- 120
dat <- data.frame(a = rnorm(n), b = rnorm(n), z = rnorm(n))
dat$y <- 0.8 * (stats::ecdf(dat$b)(dat$b) * 4) + 0.3 * dat$z + rnorm(n)

fit <- suppressWarnings(bwqs(dat, out = "y", exp = c("b", "a"), cov = "z", family = "gaussian",
                             iter = 300, warmup = 150, seed = 1))
fit_ll <- suppressWarnings(bwqs(dat, out = "y", exp = c("b", "a"), cov = "z", family = "gaussian",
                                iter = 300, warmup = 150, seed = 1, log_lik = TRUE))

test_that("weights are labeled in the order of exp and diagnostics are returned", {
  expect_equal(fit$error_flag, 0)
  expect_equal(rownames(fit$mixweights), c("b", "a"))
  expect_gt(fit$mixweights["b", "mean"], fit$mixweights["a", "mean"])
  expect_named(fit$diagnostics, c("divergent", "max_treedepth_hits", "iterations"))
})

test_that("the pointwise log-likelihood is saved only when requested, without changing the draws", {
  expect_false(any(grepl("^log_lik", names(fit$bwqs_fit))))
  expect_equal(sum(grepl("^log_lik", names(fit_ll$bwqs_fit))), n)
  expect_identical(as.matrix(fit$bwqs_fit, pars = "coef"), as.matrix(fit_ll$bwqs_fit, pars = "coef"))
})

test_that("outcomes are checked against the family", {
  bad <- dat; bad$y <- bad$y + 5
  expect_error(bwqs(bad, out = "y", exp = c("a", "b"), family = "binomial"), "coded 0 or 1")
  expect_error(bwqs(bad, out = "y", exp = c("a", "b"), family = "poisson"), "non-negative integer")
  expect_error(bwqs(dat, out = "y", exp = c("a", "b"), family = "gamma"), "not recognized")
})
