#' Hierarchical Bayesian Weighted Quantile Sum regression models for cross-cohort mixtures.
#'
#' Fits the Hierarchical Bayesian Weighted Quantile Sum (HBWQS) regression for analyzing the effect of exposure mixtures across multiple cohort on continuous, binary or count outcomes. The function \code{bwqs} uses the package \code{rstan} which allows the connection with the STAN software written in C++ for bayesian inference; for further information, please consult https://mc-stan.org/.
#'
#'
#' @param data Data frame containing outcome, exposures and covariates measured in multiple cohorts. The data frame should also include a column with cohort indices for each row in `data`.
#' @param out Character vector of outcome name corresponding to the one in `data`.
#' @param exp Character vector of exposure names included in the mixture, corresponding to those in `data`.
#' @param cov Character vector covariate names, corresponding to those in `data`. Note that the categorical covariates need to be included as factors in `data`; otherwise, they will be treated as numeric in the model.
#' @param cohort Character representing the name of the column in `data` that identifies the cohort of each row. Cohort identifiers can be numeric codes (e.g. `2, 5, 9`), character labels, or a factor; they are mapped internally to consecutive integers `1..J`. Alternatively, a vector of cohort identifiers with one entry per row of `data` is accepted. If `NULL` (default), all rows are treated as a single cohort.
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
#' @param max_treedepth Integer specifying maximum tree depth for HMC algorithm. Default value is \code{max_treedepth=20}.
#' @param adapt_delta Numeric value specifying the target average acceptance probability for HMC algorithm. Default value is \code{adapt_delta = 0.999999}.
#' @param log_lik Logical; if `TRUE`, the pointwise log-likelihood `log_lik` is saved for every draw, as needed for example by the `loo` package. Default `FALSE`.
#' @param cores Number of cores used to run chains in parallel. Default `getOption("mc.cores", 1L)`.
#' @param prior Character, `"default"` or `"legacy"`. The default priors are weakly informative and scaled to the data, as in [bwqs()]: cohort intercepts at the means of the index and the covariates are normal around a mean with a normal(outcome mean or 0, \eqn{2.5 s_y}) prior and an SD with an exponential prior of mean \eqn{s_y}; cohort slopes are normal around a mean with a normal(0, \eqn{2.5 s_y / s_x}) prior and an SD with an exponential prior of mean \eqn{s_y / s_x}; covariate coefficients are normal(0, \eqn{2.5 s_y / s_z}); the residual standard deviation is exponential with mean \eqn{s_y}; and the weights are Dirichlet(1, ..., 1). `"legacy"` uses the priors of version 1.0: normal(0, 10) for the means of the cohort intercepts and slopes, inverse-gamma(0.1, 0.1) for their standard deviations, normal(0, 50) for the covariate coefficients, inverse-gamma(0.01, 0.01) for the residual standard deviation, and Dirichlet weights with gamma(2, 2) concentration parameters.
#'
#' @return
#' \code{hbwqs} returns a list containing the following elements:
#' - `hbwqs_fit`: An \code{S4} object with all details of the Hamiltonian Monte Carlo, all the extractions
#' from the posterior distribution and all values of the parameters.
#' - `cohort_slopes`: Table with the statistics of the cohort-specific regression coefficients: mean, standard deviation, lower and upper values for the 80% and 95% credible interval, effective sample size, and Rhat. Rows are named after the cohort identifiers.
#' - `cohort_intercepts`: Table with the statistics of the cohort-specific intercepts: mean, standard error of the mean,
#' standard deviation, lower and upper values for the 80% and 95% credible interval, effective sample size, and Rhat. Rows are named after the cohort identifiers.
#' - `mixweights`: Table with the statistics of the mixture weights: mean, standard error of the mean,
#' standard deviation, lower and upper values for the 80% and 95% credible interval, effective sample size, and Rhat.
#' - `diagnostics`: List with the number of divergent transitions and of iterations that reached the maximum tree depth, after warmup and summed over chains. Stan's warnings are no longer suppressed.
#' - `error_flag`: Flag indicating whether the fitting process was successful (0:success / -1: failed).
#'
#' @author
#' Hachem Saddiki
#'
#' @import rstan
#' @import fastDummies
#'
#' @export
hbwqs <- function(data, out, exp, cov=NULL, cohort=NULL, family, q=4, chains=1,
                 seed=99221, warmup=1000, iter=2000, thin=1, verbose=F,
                 max_treedepth=20,  adapt_delta = 0.999999, log_lik = FALSE, cores = getOption("mc.cores", 1L), prior = c("default", "legacy")){
  # assert dataframe
  data <- as.data.frame(data)
  prior <- match.arg(prior)

  # scaled exposure ranks, covariate design matrix and outcome
  exp_q <- quantile_split(data, mix_name = exp, q = q)
  cov_m <- covariate_matrix(data, cov)

  # map cohort identifiers to consecutive integer indices 1..J for STAN
  cohort_info <- cohort_index(data, cohort)

  data_stan <- c(list(N = nrow(data),                  # sample size
                      J = length(cohort_info$labels),  # number of cohorts
                      K = length(exp),                 # number of exposures in the mixture
                      M = ncol(cov_m),                 # number of covariates
                      X_matr = exp_q,                  # scaled exposure ranks
                      Z_matr = cov_m,                  # covariates
                      cohort = cohort_info$index,      # cohort of each observation
                      compute_log_lik = as.integer(log_lik),  # pointwise log-likelihood
                      prior_set = as.integer(prior == "default")),  # 1: default priors, 0: version 1.0
                 outcome_data(data[[out]], family))

  # sample from the precompiled Stan model with NUTS
  if(verbose){print('Starting HBWQS model fitting ...')}

  hbwqs_fit = rstan::sampling(stanmodels[["hbwqs"]],
                              data = data_stan,
                              warmup = warmup,
                              iter = iter,
                              thin = thin,
                              chains = chains,
                              seed = seed,
                              cores = cores,
                              control = list(max_treedepth = max_treedepth,
                                             adapt_delta = adapt_delta))

  # return error code -1 if dbwqs fit failed
  if(fit_failed(hbwqs_fit)){
    return(list(error_flag=-1))
  } else{
    if(verbose){
      print('HBWQS model fitting finished.')
    }
    # extract effect estimates cohort-specific intercepts and slopes
    cohort_slopes <- data.frame(summary(hbwqs_fit, pars=c('b'), probs=c(0.025,0.975,0.1,0.9))$summary)
    cohort_intercepts <- data.frame(summary(hbwqs_fit, pars=c('a'), probs=c(0.025,0.975,0.1,0.9))$summary)
    colnames(cohort_slopes)[4:7] <- colnames(cohort_intercepts)[4:7] <- c('CrI95_low', 'CrI95_high','CrI80_low', 'CrI80_high')
    rownames(cohort_slopes) <- rownames(cohort_intercepts) <- cohort_info$labels

    # extract estimated exposure mixture weights
    mixweights <- data.frame(summary(hbwqs_fit, pars=c('w'), probs=c(0.025,0.975,0.1,0.9))$summary)
    colnames(mixweights)[4:7] <- c('CrI95_low', 'CrI95_high','CrI80_low', 'CrI80_high')
    rownames(mixweights) <- exp

    return(list(hbwqs_fit = hbwqs_fit, diagnostics = sampler_diagnostics(hbwqs_fit, max_treedepth), cohort_slopes=cohort_slopes, cohort_intercepts=cohort_intercepts,
                mixweights=mixweights, error_flag=0))
  }
}

#' Map cohort identifiers to consecutive integer indices.
#'
#' @param data Data frame passed to `hbwqs()`.
#' @param cohort `NULL`, the name of a column in `data`, or a vector with one
#'   cohort identifier per row of `data`.
#'
#' @return List with `index` (integer vector with values in `1..J`) and
#'   `labels` (character vector of the `J` cohort identifiers, in index order).
#' @noRd
cohort_index <- function(data, cohort){
  if(is.null(cohort)){
    values <- rep(1L, nrow(data))
  } else if(is.character(cohort) && length(cohort) == 1){
    if(!cohort %in% colnames(data)){
      stop("Cohort column '", cohort, "' not found in `data`.", call. = FALSE)
    }
    values <- data[[cohort]]
  } else if(length(cohort) == nrow(data)){
    values <- cohort
  } else{
    stop("`cohort` must be the name of a column in `data` or a vector with one entry per row of `data`.",
         call. = FALSE)
  }
  if(anyNA(values)){
    stop("Cohort identifiers contain missing values.", call. = FALSE)
  }
  cohort_f <- factor(values)
  list(index = as.integer(cohort_f), labels = levels(cohort_f))
}


