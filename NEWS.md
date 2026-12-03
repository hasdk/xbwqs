# xbwqs 1.1.0

## Priors

* The default priors are now weakly informative and scaled to the data, so that results no
  longer depend on the units of the outcome or the covariates. In version 1.0, normal(0, 10)
  priors on the scale of the data could shrink estimates strongly: on a birth-weight outcome in
  grams, the mixture effect was estimated at about a quarter of its value, and at its full value
  with the same outcome in kilograms. The mixture weights now have a flat Dirichlet(1, ..., 1)
  prior. See the `prior` argument of `bwqs()`, `hbwqs()` and `dbwqs()` for the priors.
* `prior = "legacy"` uses the priors of version 1.0 (with the Dirichlet prior on the weights that
  two HBWQS models lacked, see below).
* When the mixture coefficient is close to 0, the data carry little information about the
  weights, and their posterior is close to the prior (equal weights on average).

## Bug fixes

* `quantile_split()` returned the exposure columns in the order of the data rather than the order
  of `mix_name`, while `bwqs()`, `hbwqs()` and `dbwqs()` label the weights in the order of `exp`.
  When the two orders differed, weights were reported under the wrong exposure names. Columns now
  follow `mix_name`.
* The HBWQS models with covariates and a continuous or binary outcome lacked the Dirichlet prior
  on the mixture weights, `w ~ dirichlet(Dir_alpha)`, which every other model has. Results of
  `hbwqs()` with covariates and `family = "gaussian"` or `"binomial"` change accordingly.
* Stan's warnings (divergent transitions, maximum tree depth, low effective sample size) were
  suppressed. They are now shown, and each fitting function returns a `diagnostics` element.

## Speed

* The Stan models are compiled once, when the package is installed, instead of in every R
  session.
* The fourteen Stan models are consolidated into three programs (`bwqs`, `hbwqs`, `dbwqs`), with
  the outcome family passed as data.
* The BWQS model is reparameterized for sampling (centered mixture index and covariates, Stan's
  GLM likelihoods) without changing the posterior.
* The linear predictor and other per-observation quantities are no longer saved for every draw,
  and the pointwise log-likelihood is computed only on request.
* `bwqs()` and `dbwqs()` use `adapt_delta = 0.95` and `max_treedepth = 10` by default instead of
  `0.999999` and `20`. `hbwqs()` keeps the previous settings.

On the validation datasets in `validation/`, with `prior = "legacy"`, posteriors agree with
version 1.0 within Monte Carlo error (except for the HBWQS model whose prior was fixed), and
`bwqs()` fits take a small fraction of the previous time.

## Interface changes

* New argument `log_lik = FALSE` in `bwqs()` and `hbwqs()`. Set `log_lik = TRUE` to save the
  pointwise log-likelihood, which was always saved before.
* New argument `cores` in all fitting functions, to run chains in parallel.
* New argument `prior` in all fitting functions (see Priors).
* The residual standard deviation of Gaussian models is reported as `sig[1]` (`bwqs()`) or
  `sigma[1]` (`hbwqs()`).
* The BWQS fit includes `alpha_c`, the intercept at the means of the mixture index and the
  covariates; `intercept` is reported as before.
* `bwqs()` and `hbwqs()` check that binary outcomes are coded 0 or 1 and count outcomes are
  non-negative integers.
* `quantile_split()` stops with an error for names not found in the data and for `q` outside
  (0, 100], and returns a matrix.

# xbwqs 1.0

* First release: `bwqs()`, `hbwqs()` and `dbwqs()`.
