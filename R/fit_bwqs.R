#' Bayesian Weighted Quantile Sum regression models.
#'
#' Fits the Bayesian Weighted Quantile Sum (BWQS) regression for continuous, binary or count outcomes. The function \code{bwqs} uses the package \code{rstan} which allows the connection with the STAN software written in C++ for bayesian inference; for further information, please consult https://mc-stan.org/.
#'
#'
#' @param data Data frame containing outcomes, exposures and covariates.
#' @param out Character vector of outcome name corresponding to the one in `data`.
#' @param exp Character vector of exposure names included in the mixture, corresponding to those in `data`.
#' @param cov Character vector covariate names, corresponding to those in `data`. Note that the categorical covariates need to be included as factors in `data`; otherwise, they will be treated as numeric in the model.
#' @param family Character representing the outcome distribution used in the model. Currently, the supported outcome distributions include: `gaussian` for continuous, `binomial` for binary, and `poisson` for count outcomes. For compositional or proportion outcomes, please consult the `dbwqs()` function.
#' @param q Integer specifying how exposure variables will be ranked, e.g. in quartiles
#' (\code{q = 4}), deciles (\code{q = 10}), or percentiles (\code{q = 100}). Default is \code{q=4}.
#' @param chains Integer specifying the number of chains in Hamiltonian Monte Carlo algorithm.
#' Default value \code{chains = 1}.
#' @param iter Integer specifying the number of iterations in HMC algorithm. Default value is \code{iter = 2000}. This value is chosen to make testing faster; it is recommended to use 10000 iterations in a full analysis.
#' @param warmup Integer spcifying the number of warmup iterations in HMC algorithm. Default value is \code{warmup = 1000}.
#' @param thin Integer specifying the thinning parameter in Hamiltonian Monte Carlo algorithm. Default value is \code{thin=1}.
#' @param seed Integer value to fix the seed for reproducibility of results.
#' @param verbose Boolean value indicating if user wants to display additional information during fitting. Default value is \code{verbose=FALSE}.
#' @param max_treedepth Integer specifying maximum tree depth for HMC algorithm. Default value is \code{max_treedepth = 10} (20 before version 1.1).
#' @param adapt_delta Numeric value specifying the target average acceptance probability for HMC algorithm. Default value is \code{adapt_delta = 0.95} (0.999999 before version 1.1). Increase it if the fit reports divergent transitions.
#' @param log_lik Logical; if `TRUE`, the pointwise log-likelihood `log_lik` is saved for every draw, as needed for example by the `loo` package. Default `FALSE`.
#' @param cores Number of cores used to run chains in parallel. Default `getOption("mc.cores", 1L)`.
#' @param prior Character, `"default"` or `"legacy"`. The default priors are weakly informative and scaled to the data, so that results do not depend on the units of the outcome or the covariates: with \eqn{s_y} the standard deviation of a continuous outcome (1 for binary and count outcomes), \eqn{s_x} that of the scaled exposure ranks and \eqn{s_z} that of each covariate, the intercept at the means of the index and the covariates is normal with mean the outcome mean (0 for binary and count outcomes) and standard deviation \eqn{2.5 s_y}, the mixture coefficient is normal(0, \eqn{2.5 s_y / s_x}), each covariate coefficient is normal(0, \eqn{2.5 s_y / s_z}), the residual standard deviation is exponential with rate \eqn{1 / s_y}, and the weights are Dirichlet(1, ..., 1). `"legacy"` uses the priors of version 1.0: normal(0, 10) for the intercept and all coefficients on the scale of the data, inverse-gamma(0.01, 0.01) for the residual standard deviation, and Dirichlet weights with gamma(2, 2) concentration parameters.
#'
#' @return
#' \code{bwqs} returns a list containing the following elements:
#' - `bwqs_fit`: An \code{S4} object with all details of the Hamiltonian Monte Carlo, all the extractions from the posterior distribution and all values of the parameters.
#' - `coefs`: Table with the statistics of the regression coefficients: mean, standard deviation, lower and upper values for the 80% and 95% credible interval, effective sample size, and Rhat.
#' - `mixweights`: Table with the statistics of the mixture weights: mean, standard error of the mean,
#' standard deviation, lower and upper values for the 80% and 95% credible interval, effective sample size, and Rhat.
#' - `diagnostics`: List with the number of divergent transitions and of iterations that reached the maximum tree depth, after warmup and summed over chains. Stan's warnings are no longer suppressed.
#' - `error_flag`: Flag indicating whether the fitting process was successful (0:success / -1: failed).
#'
#' @author
#' Hachem Saddiki
#'
#' @import rstan
#'
#' @export
bwqs <- function(data, out, exp, cov=NULL, family, q=4, chains=1,
                  seed=99221, warmup=1000, iter=2000, thin=1, verbose=F,
                  max_treedepth = 10, adapt_delta = 0.95, log_lik = FALSE, cores = getOption("mc.cores", 1L), prior = c("default", "legacy")){
  # assert dataframe
  data <- as.data.frame(data)
  prior <- match.arg(prior)

  # scaled exposure ranks, covariate design matrix and outcome
  exp_q <- quantile_split(data, mix_name = exp, q = q)
  cov_m <- covariate_matrix(data, cov)
  data_stan <- c(list(N = nrow(data),         # sample size
                      K = length(exp),        # number of exposures in the mixture
                      M = ncol(cov_m),        # number of covariates
                      X_matr = exp_q,         # scaled exposure ranks
                      Z_matr = cov_m,         # covariates
                      compute_log_lik = as.integer(log_lik),  # pointwise log-likelihood
                      prior_set = as.integer(prior == "default")),  # 1: default priors, 0: version 1.0
                 outcome_data(data[[out]], family))

  # sample from the precompiled Stan model with NUTS
  if(verbose){print('Starting BWQS model fitting ...')}

  bwqs_fit = rstan::sampling(stanmodels[["bwqs"]],
                             data = data_stan,
                             warmup = warmup,
                             iter = iter,
                             thin = thin,
                             chains = chains,
                             seed = seed,
                             cores = cores,
                             control = list(max_treedepth = max_treedepth,
                                            adapt_delta = adapt_delta))

  # return error code -1 if bwqs fit failed
  if(fit_failed(bwqs_fit)){
    return(list(error_flag=-1))
  } else{
    if(verbose){
      print('BWQS model fitting finished.')
    }
    # extract effect estimates of intercept and slope
    coefs <- data.frame(summary(bwqs_fit, pars=c('intercept','coef'), probs=c(0.025,0.975,0.1,0.9))$summary)
    colnames(coefs)[4:7] <- c('CrI95_low', 'CrI95_high','CrI80_low', 'CrI80_high')

    # extract estimated exposure mixture weights
    mixweights <- data.frame(summary(bwqs_fit, pars=c('w'), probs=c(0.025,0.975,0.1,0.9))$summary)
    colnames(mixweights)[4:7] <- c('CrI95_low', 'CrI95_high','CrI80_low', 'CrI80_high')
    rownames(mixweights) <- exp

    return(list(bwqs_fit = bwqs_fit, diagnostics = sampler_diagnostics(bwqs_fit, max_treedepth), coefs = coefs,
                mixweights = mixweights, error_flag=0))
  }
}


