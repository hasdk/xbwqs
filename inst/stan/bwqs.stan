// Bayesian weighted quantile sum (BWQS) regression for continuous, binary and count outcomes,
// with or without covariates.
//
// Parameterization: the mixture index and the covariates are centered for sampling
// (X_c = X - column means, Z_c = Z - column means), and the intercept on the original scale is
// intercept = alpha_c - coef * xbar' w - zbar' delta. For fixed coef, w and delta this is a shift
// of alpha_c, so the Jacobian is 1 and the prior on intercept defines the same posterior as the
// uncentered model.
//
// Priors (prior_set = 1, the default): weakly informative and scaled to the data, so that results
// do not depend on the units of the outcome or the covariates. With s_y the SD of a continuous
// outcome (1 otherwise), s_x the SD of the exposure ranks and s_z the SD of each covariate:
// alpha_c ~ normal(mean of y for a continuous outcome, 0 otherwise; 2.5 s_y),
// coef ~ normal(0, 2.5 s_y / s_x), delta ~ normal(0, 2.5 s_y / s_z), sig ~ exponential(1 / s_y)
// and w ~ dirichlet(1, ..., 1).
// Priors of version 1.0 (prior_set = 0, "legacy"): intercept, coef and delta ~ normal(0, 10),
// sig ~ inv_gamma(0.01, 0.01), and w ~ dirichlet(Dir_alpha) with Dir_alpha ~ gamma(2, 2).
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
  int<lower=0, upper=1> prior_set;                   // 1: scaled default priors, 0: version 1.0 priors
}
transformed data {
  row_vector[K] xbar;                                // column means of the exposure ranks
  matrix[N, K] X_c;                                  // centered exposure ranks
  row_vector[M] zbar;                                // column means of the covariates
  matrix[N, M] Z_c;                                  // centered covariates
  for (k in 1:K) xbar[k] = mean(X_matr[, k]);
  X_c = X_matr - rep_matrix(xbar, N);
  for (m in 1:M) zbar[m] = mean(Z_matr[, m]);
  Z_c = Z_matr - rep_matrix(zbar, N);
  // scales of the default priors
  real y_loc = family == 1 ? mean(y_real) : 0;
  real s_y = family == 1 ? sd(y_real) : 1;
  real s_x = 0;
  vector[M] s_z;
  for (k in 1:K) s_x += sd(X_matr[, k]) / K;
  for (m in 1:M) s_z[m] = sd(Z_matr[, m]) > 0 ? sd(Z_matr[, m]) : 1;
}
parameters {
  real alpha_c;                                      // intercept at the means of the index and covariates
  real coef;                                         // mixture index coefficient
  vector[M] delta;                                   // covariate coefficients
  simplex[K] w;                                      // mixture weights
  array[family == 1 ? 1 : 0] real<lower=0.0001> sig; // residual standard deviation (family 1)
  vector<lower=0.0001>[prior_set == 0 ? K : 0] Dir_alpha;  // Dirichlet concentration (version 1.0 priors)
}
transformed parameters {
  real intercept = alpha_c - coef * (xbar * w) - zbar * delta;  // intercept on the original scale
}
model {
  vector[N] alpha_n = alpha_c + coef * (X_c * w);
  // priors
  if (prior_set == 1) {
    alpha_c ~ normal(y_loc, 2.5 * s_y);
    coef ~ normal(0, 2.5 * s_y / s_x);
    delta ~ normal(0, 2.5 * s_y ./ s_z);
    if (family == 1) sig ~ exponential(1 / s_y);
    w ~ dirichlet(rep_vector(1, K));
  } else {
    if (family == 1) sig ~ inv_gamma(0.01, 0.01);
    intercept ~ normal(0, 10);
    coef ~ normal(0, 10);
    delta ~ normal(0, 10);
    Dir_alpha ~ gamma(2, 2);
    w ~ dirichlet(Dir_alpha);
  }
  // likelihood
  if (family == 1) {
    y_real ~ normal_id_glm(Z_c, alpha_n, delta, sig[1]);
  } else if (family == 2) {
    y_int ~ bernoulli_logit_glm(Z_c, alpha_n, delta);
  } else {
    y_int ~ poisson_log_glm(Z_c, alpha_n, delta);
  }
}
generated quantities {
  vector[compute_log_lik ? N : 0] log_lik;
  if (compute_log_lik) {
    vector[N] eta = alpha_c + coef * (X_c * w) + Z_c * delta;
    for (n in 1:N) {
      if (family == 1) log_lik[n] = normal_lpdf(y_real[n] | eta[n], sig[1]);
      else if (family == 2) log_lik[n] = bernoulli_logit_lpmf(y_int[n] | eta[n]);
      else log_lik[n] = poisson_log_lpmf(y_int[n] | eta[n]);
    }
  }
}
