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

test_that("default priors do not depend on the units of the outcome; legacy priors do", {
  set.seed(5)
  m <- 300
  d2 <- data.frame(a = rnorm(m), b = rnorm(m), ga = rnorm(m, 39, 1.5))
  idx <- stats::ecdf(d2$b)(d2$b) * 4
  y_g <- 3300 - 50 * idx + 150 * (d2$ga - 39) + rnorm(m, 0, 300)    # outcome in grams
  fit_units <- function(y, prior) {
    d2$y <- y
    f <- suppressWarnings(bwqs(d2, out = "y", exp = c("a", "b"), cov = "ga", family = "gaussian",
                               iter = 1000, warmup = 500, seed = 2, prior = prior))
    f$coefs["coef", c("mean", "sd")]
  }
  g <- fit_units(y_g, "default"); kg <- fit_units(y_g / 1000, "default")
  expect_lt(abs(g$mean - 1000 * kg$mean), 0.5 * g$sd)
  g_legacy <- fit_units(y_g, "legacy")
  expect_lt(abs(g_legacy$mean), 0.5 * abs(g$mean))                  # shrunk toward 0 in grams
})

test_that("the legacy priors keep the hierarchical Dirichlet concentration parameters", {
  fit_legacy <- suppressWarnings(bwqs(dat, out = "y", exp = c("b", "a"), cov = "z", family = "gaussian",
                                      iter = 300, warmup = 150, seed = 1, prior = "legacy"))
  expect_true(any(grepl("^Dir_alpha", names(fit_legacy$bwqs_fit))))
  expect_false(any(grepl("^Dir_alpha", names(fit$bwqs_fit))))
  expect_error(bwqs(dat, out = "y", exp = c("a", "b"), family = "gaussian", prior = "flat"))
})
