// Hierarchical Bayesian weighted quantile sum (HBWQS) regression across cohorts, for continuous,
// binary and count outcomes, with or without covariates. Cohort-specific intercepts and mixture
// slopes, shared mixture weights.
data {
  int<lower=1> N;                                    // number of observations
  int<lower=1> J;                                    // number of cohorts
  int<lower=2> K;                                    // number of exposures in the mixture
  int<lower=0> M;                                    // number of covariates (0 if none)
  int<lower=1, upper=3> family;                      // 1: gaussian, 2: binomial, 3: poisson
  matrix[N, K] X_matr;                               // scaled exposure ranks
  matrix[N, M] Z_matr;                               // covariates
  array[N] int<lower=1, upper=J> cohort;             // cohort of each observation
  vector[family == 1 ? N : 0] y_real;                // continuous outcome (family 1)
  array[family == 1 ? 0 : N] int<lower=0> y_int;     // binary or count outcome (families 2 and 3)
  int<lower=0, upper=1> compute_log_lik;             // 1: return pointwise log-likelihood
}
parameters {
  vector[J] a;                                       // cohort-specific intercepts
  vector[J] b;                                       // cohort-specific mixture slopes
  real mu_a;                                         // mean of the intercepts
  real<lower=0> sigma_a;                             // SD of the intercepts
  real mu_b;                                         // mean of the slopes
  real<lower=0> sigma_b;                             // SD of the slopes
  vector[M] delta;                                   // covariate coefficients
  simplex[K] w;                                      // mixture weights
  array[family == 1 ? 1 : 0] real<lower=0> sigma;    // residual standard deviation (family 1)
  vector<lower=0.0001>[K] Dir_alpha;                 // Dirichlet concentration of the weights
}
model {
  vector[N] eta = a[cohort] + b[cohort] .* (X_matr * w) + Z_matr * delta;
  // priors
  mu_a ~ normal(0, 10);
  mu_b ~ normal(0, 10);
  sigma_a ~ inv_gamma(0.1, 0.1);
  sigma_b ~ inv_gamma(0.1, 0.1);
  Dir_alpha ~ gamma(2, 2);
  w ~ dirichlet(Dir_alpha);
  if (family == 1) sigma ~ inv_gamma(0.01, 0.01);
  delta ~ normal(0, 50);
  a ~ normal(mu_a, sigma_a);
  b ~ normal(mu_b, sigma_b);
  // likelihood
  if (family == 1) {
    y_real ~ normal(eta, sigma[1]);
  } else if (family == 2) {
    y_int ~ bernoulli_logit(eta);
  } else {
    y_int ~ poisson_log(eta);
  }
}
generated quantities {
  vector[compute_log_lik ? N : 0] log_lik;
  if (compute_log_lik) {
    vector[N] eta = a[cohort] + b[cohort] .* (X_matr * w) + Z_matr * delta;
    for (n in 1:N) {
      if (family == 1) log_lik[n] = normal_lpdf(y_real[n] | eta[n], sigma[1]);
      else if (family == 2) log_lik[n] = bernoulli_logit_lpmf(y_int[n] | eta[n]);
      else log_lik[n] = poisson_log_lpmf(y_int[n] | eta[n]);
    }
  }
}
