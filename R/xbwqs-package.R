#' The 'xbwqs' package.
#'
#' Bayesian weighted quantile sum regression (BWQS) for continuous, binary and count outcomes,
#' and its extensions: Dirichlet BWQS for compositional outcomes and hierarchical BWQS for
#' mixtures measured across cohorts. The Stan models are compiled when the package is installed.
#'
#' @name xbwqs-package
#' @aliases xbwqs
#' @useDynLib xbwqs, .registration = TRUE
#' @import methods
#' @import Rcpp
#' @importFrom rstan sampling
#' @importFrom rstantools rstan_config
#' @importFrom RcppParallel RcppParallelLibs
#' @importFrom utils globalVariables
#'
#' @references
#' Stan Development Team (2024). RStan: the R interface to Stan. https://mc-stan.org
"_PACKAGE"

# column names used inside ggplot2::aes() in ccomp_plot()
utils::globalVariables(c("SampleID", "value", "Comp"))
