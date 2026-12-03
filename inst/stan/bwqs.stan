// Bayesian weighted quantile sum (BWQS) regression for continuous, binary and count outcomes,
// with or without covariates.
data {
  int<lower=1> N;                                    // number of observations
  int<lower=2> K;                                    // number of exposures in the mixture
  int<lower=0> M;                                    // number of covariates (0 if none)
  int<lower=1, upper=3> family;                      // 1: gaussian, 2: binomial, 3: poisson
  matrix[N, K] X_matr;                               // scaled exposure ranks
  matrix[N, M] Z_matr;                               // covariates
  vector[family == 1 ? N : 0] y_real;                // continuous outcome (family 1)
  array[family == 1 ? 0 : N] int<lower=0> y_int;     // binary or count outcome (families 2 and 3)
  int<lower=0, upper=1> compute_log_lik;             // 1: return pointwise log-likelihood
}
parameters {
  real intercept;                                    // intercept
  real coef;                                         // mixture index coefficient
  vector[M] delta;                                   // covariate coefficients
  simplex[K] w;                                      // mixture weights
  array[family == 1 ? 1 : 0] real<lower=0.0001> sig; // residual standard deviation (family 1)
  vector<lower=0.0001>[K] Dir_alpha;                 // Dirichlet concentration of the weights
}
model {
  vector[N] eta = intercept + coef * (X_matr * w) + Z_matr * delta;
  // priors
  if (family == 1) sig ~ inv_gamma(0.01, 0.01);
  intercept ~ normal(0, 10);
  coef ~ normal(0, 10);
  delta ~ normal(0, 10);
  Dir_alpha ~ gamma(2, 2);
  w ~ dirichlet(Dir_alpha);
  // likelihood
  if (family == 1) {
    y_real ~ normal(eta, sig[1]);
  } else if (family == 2) {
    y_int ~ bernoulli_logit(eta);
  } else {
    y_int ~ poisson_log(eta);
  }
}
generated quantities {
  vector[compute_log_lik ? N : 0] log_lik;
  if (compute_log_lik) {
    vector[N] eta = intercept + coef * (X_matr * w) + Z_matr * delta;
    for (n in 1:N) {
      if (family == 1) log_lik[n] = normal_lpdf(y_real[n] | eta[n], sig[1]);
      else if (family == 2) log_lik[n] = bernoulli_logit_lpmf(y_int[n] | eta[n]);
      else log_lik[n] = poisson_log_lpmf(y_int[n] | eta[n]);
    }
  }
}
