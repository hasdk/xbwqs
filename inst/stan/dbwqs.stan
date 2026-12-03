// Dirichlet Bayesian weighted quantile sum (DBWQS) regression for compositional outcomes, with or
// without covariates. Multinomial-logit link with the first outcome category as reference.
// The mixture index and the covariate terms are computed as local variables, so only the model
// parameters and abs_coefs are saved for each draw.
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
}
parameters {
  vector[C - 1] rel_coefs;           // mixture index coefficients (relative to the reference)
  vector[C - 1] intercepts;          // intercepts (relative to the reference)
  real<lower=0.1> phi;               // precision
  matrix[M, C - 1] delta;            // covariate coefficients
  simplex[K] w;                      // mixture weights
  vector<lower=0.0001>[K] Dir_alpha; // Dirichlet concentration of the weights
}
model {
  vector[N] S_bwqs = X_matr * w;
  matrix[N, C - 1] Zprod = Z_matr * delta;
  // priors
  phi ~ gamma(0.01, 0.01);
  intercepts ~ normal(0, 10);
  rel_coefs ~ normal(0, 10);
  Dir_alpha ~ gamma(2, 2);
  w ~ dirichlet(Dir_alpha);
  to_vector(delta) ~ normal(0, 10);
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
