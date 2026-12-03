data {
  int<lower=0> N;     // total number of observations
  int<lower=0> J;     // number of cohorts
  int<lower=0> K;     // number of elements in exposure mixture
  int<lower=0> M;     // number of other covariates
  matrix[N,K] X_matr; // exposure matrix
  matrix[N,M] Z_matr; // covariates matrix
  array[N] int cohort;      // cohort indicator vector
  array[N] int<lower=0, upper=1> y;        // binary outcome
}
parameters {
  vector[J] a;            // cohort-specific intercepts
  vector[J] b;            // cohort-specific slopes
  real mu_a;              // overall intercept mean
  real<lower=0> sigma_a;  // overall intercept sd
  real mu_b;              // overall slope mean
  real<lower=0> sigma_b;  // overall slope sd
  vector[M] delta;        // covariates coefs
  simplex[K] w;           // exposure mixture weights
  vector<lower = 0.0001>[K] Dir_alpha; // alphas parameters of the weights
}
transformed parameters {
  vector[N] mu;
  mu = a[cohort] + b[cohort].*(X_matr*w) + Z_matr*delta;
}
model {
  mu_a ~ normal(0, 10);
  mu_b ~ normal(0, 10);
  sigma_a ~ inv_gamma(0.1,0.1);
  sigma_b ~ inv_gamma(0.1,0.1);
  Dir_alpha ~ gamma(2, 2);    // each alpha inside Dir_alpha is ~ gamma(2, 2)
  w ~ dirichlet(Dir_alpha);
  delta ~ normal(0,50);

  a ~ normal(mu_a, sigma_a);
  b ~ normal(mu_b, sigma_b);
  y ~ bernoulli_logit(mu);
}
generated quantities {
  vector[N] log_lik;
  for (nn in 1:N)
    log_lik[nn] = bernoulli_logit_lpmf(y[nn]| mu[nn]);
}

