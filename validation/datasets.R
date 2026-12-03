# Fixed datasets for validating changes to the package against reference results.
# Each element is a list with the fitting function, its arguments and a label.
# The datasets are small so that every case runs in seconds to minutes at the default settings.

make_exposures <- function(n, K, rho = 0.3, seed) {
  set.seed(seed)
  S <- matrix(rho, K, K); diag(S) <- 1
  X <- exp(matrix(rnorm(n * K), n, K) %*% chol(S))
  colnames(X) <- paste0("X", 1:K)
  X
}

validation_cases <- function() {
  n <- 300
  X <- make_exposures(n, K = 4, seed = 11)
  set.seed(12)
  C1 <- rnorm(n); C2 <- factor(sample(c("a", "b", "c"), n, replace = TRUE))
  R <- apply(X, 2, function(x) stats::ecdf(x)(x) * 4)              # scaled ranks, as in quantile_split
  idx <- drop(R %*% c(0.5, 0.3, 0.2, 0))
  lin <- 0.4 * C1 + 0.3 * (C2 == "b")
  base <- data.frame(X, C1 = C1, C2 = C2)

  gauss <- base; gauss$y <- 1 + 0.5 * idx + lin + rnorm(n)
  gauss_null <- base; gauss_null$y <- 1 + lin + rnorm(n)
  binom <- base; binom$y <- rbinom(n, 1, plogis(-1 + 0.6 * idx + lin))
  pois <- base; pois$y <- rpois(n, exp(0.2 + 0.3 * idx + lin))

  set.seed(13)
  cohort <- sample(c("site1", "site2", "site3"), n, replace = TRUE)
  slope <- c(site1 = 0.3, site2 = 0.5, site3 = 0.7)[cohort]
  hier <- base; hier$cohort <- cohort; hier$y <- 1 + slope * idx + lin + rnorm(n)
  hier_bin <- base; hier_bin$cohort <- cohort; hier_bin$y <- rbinom(n, 1, plogis(-1 + slope * idx + lin))

  set.seed(14)
  sim <- gen_dbwqs_simdata(C = 4, K = 3, J = 2, N = 200)
  comp <- sim$obsdata

  ex <- colnames(X)
  list(
    list(label = "bwqs_gaussian_cov", fun = "bwqs",
         args = list(data = gauss, out = "y", exp = ex, cov = c("C1", "C2"), family = "gaussian")),
    list(label = "bwqs_gaussian_null_cov", fun = "bwqs",
         args = list(data = gauss_null, out = "y", exp = ex, cov = c("C1", "C2"), family = "gaussian")),
    list(label = "bwqs_gaussian_nocov", fun = "bwqs",
         args = list(data = gauss, out = "y", exp = ex, family = "gaussian")),
    list(label = "bwqs_binomial_cov", fun = "bwqs",
         args = list(data = binom, out = "y", exp = ex, cov = c("C1", "C2"), family = "binomial")),
    list(label = "bwqs_poisson_cov", fun = "bwqs",
         args = list(data = pois, out = "y", exp = ex, cov = c("C1", "C2"), family = "poisson")),
    list(label = "hbwqs_gaussian_cov", fun = "hbwqs",
         args = list(data = hier, out = "y", exp = ex, cov = c("C1", "C2"), cohort = "cohort",
                     family = "gaussian")),
    list(label = "hbwqs_binomial_nocov", fun = "hbwqs",
         args = list(data = hier_bin, out = "y", exp = ex, cohort = "cohort", family = "binomial")),
    list(label = "dbwqs_cov", fun = "dbwqs",
         args = list(data = comp, out = paste0("Y", 1:4), exp = paste0("Ex", 1:3),
                     cov = paste0("Cov", 1:2)))
  )
}
