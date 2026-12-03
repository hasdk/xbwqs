// Dirichlet Bayesian weighted quantile sum (DBWQS) regression for compositional outcomes, with or
// without covariates. Multinomial-logit link with the first outcome category as reference.
// The mixture index and the covariate terms are computed as local variables, so only the model
// parameters and abs_coefs are saved for each draw.
//
// Priors (prior_set = 1, the default): weakly informative on the log-ratio scale and scaled to
// the exposures and covariates. With s_x the SD of the exposure ranks, s_z the SD of each
// covariate and intercepts_c the intercepts at the means of the index and the covariates
// (a shift of intercepts for fixed rel_coefs, w and delta): intercepts_c ~ normal(0, 2.5),
// rel_coefs ~ normal(0, 2.5 / s_x), delta ~ normal(0, 2.5 / s_z), phi ~ gamma(0.01, 0.01) and
// w ~ dirichlet(1, ..., 1).
// Priors of version 1.0 (prior_set = 0, "legacy"): intercepts, rel_coefs and delta ~ normal(0, 10),
// phi ~ gamma(0.01, 0.01), w ~ dirichlet(Dir_alpha) and Dir_alpha ~ gamma(2, 2).
functions {
  // Dirichlet log density with mean softmax(mu) and precision phi
  real dirichlet_logit_lpdf(vector y, vector mu, real phi) {
    return dirichlet_lpdf(y | softmax(mu) * phi);
  }
}
data {
  int<lower=1> N;                    // number of observations
  int<lower=2> C;                    // number of outcome categories
  int<lower=2> K;                    // number of exposures in the mixture
  int<lower=0> M;                    // number of covariates (0 if none)
  array[N] vector[C] Y;              // compositional outcome
  matrix[N, K] X_matr;               // scaled exposure ranks
  matrix[N, M] Z_matr;               // covariates
  int<lower=0, upper=1> prior_set;   // 1: scaled default priors, 0: version 1.0 priors
}
transformed data {
  row_vector[K] xbar;                // column means of the exposure ranks
  row_vector[M] zbar;                // column means of the covariates
  real s_x = 0;                      // scales of the default priors
  vector[M] s_z;
  for (k in 1:K) xbar[k] = mean(X_matr[, k]);
  for (m in 1:M) zbar[m] = mean(Z_matr[, m]);
  for (k in 1:K) s_x += sd(X_matr[, k]) / K;
  for (m in 1:M) s_z[m] = sd(Z_matr[, m]) > 0 ? sd(Z_matr[, m]) : 1;
}
parameters {
  vector[C - 1] rel_coefs;           // mixture index coefficients (relative to the reference)
  vector[C - 1] intercepts;          // intercepts (relative to the reference)
  real<lower=0.1> phi;               // precision
  matrix[M, C - 1] delta;            // covariate coefficients
  simplex[K] w;                      // mixture weights
  vector<lower=0.0001>[prior_set == 0 ? K : 0] Dir_alpha; // Dirichlet concentration (version 1.0 priors)
}
model {
  vector[N] S_bwqs = X_matr * w;
  matrix[N, C - 1] Zprod = Z_matr * delta;
  // priors
  phi ~ gamma(0.01, 0.01);
  if (prior_set == 1) {
    vector[C - 1] intercepts_c = intercepts + rel_coefs * (xbar * w) + (zbar * delta)';
    intercepts_c ~ normal(0, 2.5);
    rel_coefs ~ normal(0, 2.5 / s_x);
    for (m in 1:M) delta[m] ~ normal(0, 2.5 / s_z[m]);
    w ~ dirichlet(rep_vector(1, K));
  } else {
    intercepts ~ normal(0, 10);
    rel_coefs ~ normal(0, 10);
    Dir_alpha ~ gamma(2, 2);
    w ~ dirichlet(Dir_alpha);
    to_vector(delta) ~ normal(0, 10);
  }
  // likelihood
  {
    array[N] vector[C] mu;
    for (n in 1:N) {
      mu[n][1] = 0;  // reference category
      mu[n][2:C] = intercepts + rel_coefs .* S_bwqs[n] + Zprod[n]';
      target += dirichlet_logit_lpdf(Y[n] | mu[n], phi);
    }
  }
}
// effect of a one-unit increase in the mixture index on the reference proportion
generated quantities {
  vector<lower=0.0001>[C] abs_coefs;
  {
    vector[N] S_bwqs = X_matr * w;
    matrix[N, C - 1] Zprod = Z_matr * delta;
    vector[N] ref_prop_i;
    for (n in 1:N) {
      real num = 1.0;
      real denom = 1.0;
      for (c in 1:(C - 1)) {
        num += exp(intercepts[c] + rel_coefs[c] * S_bwqs[n] + Zprod[n, c]);
        denom += exp(intercepts[c] + rel_coefs[c] * (S_bwqs[n] + 1) + Zprod[n, c]);
      }
      ref_prop_i[n] = num / denom;
    }
    abs_coefs[1] = mean(ref_prop_i);
  }
  abs_coefs[2:C] = exp(rel_coefs) * abs_coefs[1];
}
