data {
  int<lower=1> N;       // total number of observations
  int<lower=2> K;       // number of elements in the exposure mixture
  int<lower=1> M;       // number of other covariates
  matrix[N, K] X_matr;  // exposure matrix
  matrix[N, M] Z_matr;  // Other covariates matrix
  array[N] int<lower=0, upper=1> y;            // binary outcome
}

parameters {
  real intercept;           // intercept
  real coef;                // mixture index coefficient
  vector[M] delta;          // other covariates coefficients
  simplex[K] w;             // weights for the exposure mixture
  vector<lower = 0.0001>[K] Dir_alpha; // alphas parameters of the weights
}

transformed parameters {
  vector[N] Xb;
  Xb = intercept + coef * (X_matr*w) + Z_matr * delta;
}

model {
  // Priors
  intercept ~ normal(0,10);
  coef ~ normal(0,10);
  delta ~ normal(0,10);
  Dir_alpha ~ gamma(2, 2);    // each alpha inside Dir_alpha is ~ gamma(2, 2)
  w ~ dirichlet(Dir_alpha);
  y ~ bernoulli_logit(Xb);
}
generated quantities{
  // calculate likelihood
  vector[N] log_lik;
  for(n in 1:N){
    log_lik[n] = bernoulli_logit_lpmf(y[n]| Xb[n]);
  }
}

