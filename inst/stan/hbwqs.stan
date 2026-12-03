// Hierarchical Bayesian weighted quantile sum (HBWQS) regression across cohorts, for continuous,
// binary and count outcomes, with or without covariates. Cohort-specific intercepts and mixture
// slopes, shared mixture weights.
//
// Priors (prior_set = 1, the default): weakly informative and scaled to the data, so that results
// do not depend on the units of the outcome or the covariates. With s_y, s_x and s_z as in
// bwqs.stan, and a_c the cohort intercepts at the means of the index and the covariates
// (a_c = a + b * xbar' w + zbar' delta, a shift of a for fixed b, w and delta):
// a_c ~ normal(mu_a, sigma_a), mu_a ~ normal(mean of y or 0, 2.5 s_y), sigma_a ~ exponential(1 / s_y);
// b ~ normal(mu_b, sigma_b), mu_b ~ normal(0, 2.5 s_y / s_x), sigma_b ~ exponential(s_x / s_y);
// delta ~ normal(0, 2.5 s_y / s_z), sigma ~ exponential(1 / s_y) and w ~ dirichlet(1, ..., 1).
// Priors of version 1.0 (prior_set = 0, "legacy"): mu_a, mu_b ~ normal(0, 10), sigma_a,
// sigma_b ~ inv_gamma(0.1, 0.1), a ~ normal(mu_a, sigma_a), b ~ normal(mu_b, sigma_b),
// delta ~ normal(0, 50), sigma ~ inv_gamma(0.01, 0.01), w ~ dirichlet(Dir_alpha) and
// Dir_alpha ~ gamma(2, 2).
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
  int<lower=0, upper=1> prior_set;                   // 1: scaled default priors, 0: version 1.0 priors
}
transformed data {
  row_vector[K] xbar;                                // column means of the exposure ranks
  row_vector[M] zbar;                                // column means of the covariates
  real y_loc = family == 1 ? mean(y_real) : 0;       // scales of the default priors
  real s_y = family == 1 ? sd(y_real) : 1;
  real s_x = 0;
  vector[M] s_z;
  for (k in 1:K) xbar[k] = mean(X_matr[, k]);
  for (m in 1:M) zbar[m] = mean(Z_matr[, m]);
  for (k in 1:K) s_x += sd(X_matr[, k]) / K;
  for (m in 1:M) s_z[m] = sd(Z_matr[, m]) > 0 ? sd(Z_matr[, m]) : 1;
}
parameters {
  vector[prior_set == 0 ? J : 0] a_leg;              // cohort intercepts (version 1.0 priors)
  vector[prior_set == 0 ? J : 0] b_leg;              // cohort slopes (version 1.0 priors)
  vector[prior_set == 1 ? J : 0] a_raw;              // standardized cohort intercepts (default priors)
  vector[prior_set == 1 ? J : 0] b_raw;              // standardized cohort slopes (default priors)
  real mu_a;                                         // mean of the intercepts
  real<lower=0> sigma_a;                             // SD of the intercepts
  real mu_b;                                         // mean of the slopes
  real<lower=0> sigma_b;                             // SD of the slopes
  vector[M] delta;                                   // covariate coefficients
  simplex[K] w;                                      // mixture weights
  array[family == 1 ? 1 : 0] real<lower=0> sigma;    // residual standard deviation (family 1)
  vector<lower=0.0001>[prior_set == 0 ? K : 0] Dir_alpha;  // Dirichlet concentration (version 1.0 priors)
}
transformed parameters {
  vector[J] a;                                       // cohort-specific intercepts
  vector[J] b;                                       // cohort-specific mixture slopes
  if (prior_set == 1) {
    // non-centered: the default priors let sigma_a and sigma_b approach 0, where the centered
    // form has funnel-shaped geometry
    b = mu_b + sigma_b * b_raw;
    a = mu_a + sigma_a * a_raw - b * (xbar * w) - zbar * delta;
  } else {
    a = a_leg;
    b = b_leg;
  }
}
model {
  vector[N] eta = a[cohort] + b[cohort] .* (X_matr * w) + Z_matr * delta;
  // priors
  if (prior_set == 1) {
    // a_c = mu_a + sigma_a * a_raw, the intercepts at the means, is normal(mu_a, sigma_a)
    mu_a ~ normal(y_loc, 2.5 * s_y);
    sigma_a ~ exponential(1 / s_y);
    mu_b ~ normal(0, 2.5 * s_y / s_x);
    sigma_b ~ exponential(s_x / s_y);
    a_raw ~ std_normal();
    b_raw ~ std_normal();
    delta ~ normal(0, 2.5 * s_y ./ s_z);
    if (family == 1) sigma ~ exponential(1 / s_y);
    w ~ dirichlet(rep_vector(1, K));
  } else {
    mu_a ~ normal(0, 10);
    mu_b ~ normal(0, 10);
    sigma_a ~ inv_gamma(0.1, 0.1);
    sigma_b ~ inv_gamma(0.1, 0.1);
    Dir_alpha ~ gamma(2, 2);
    w ~ dirichlet(Dir_alpha);
    if (family == 1) sigma ~ inv_gamma(0.01, 0.01);
    delta ~ normal(0, 50);
    a_leg ~ normal(mu_a, sigma_a);
    b_leg ~ normal(mu_b, sigma_b);
  }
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
