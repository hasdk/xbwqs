# R/xbwqs
R package implementing Bayesian Weighted Quantile Sum Regression (BWQS) models and their extensions. The current version of the package contains three core functions:
  1. `bwqs()`: BWQS for evaluating the association between exposure mixtures and a single outcome of interest which can be continuous (Gaussian), binary (Bernoulli), or count (Poisson).
  2. `dbwqs()`: Dirichlet BWQS for evaluating the association between exposure mixtures and a compositional (multivariate) outcome consisting of proportions summing to 1. 
  3. `hbwqs()`: Hiearchical BWQS for evaluating the association between exposure mixtures and a single outcome of interest across multiple cohorts specified by the user. The same outcome types as `bwqs()` are supported.
  
# Installation 
Install the most recent version of `xbwqs` from GitHub via the `remotes` package:
<code>
library(remotes)
remotes::install_github('hasdk/xbwqs')
</code>

The Stan models are compiled when the package is installed, which takes a few minutes and requires a C++ toolchain (on macOS, the Xcode command line tools; on Windows, Rtools). Fitting a model does not compile anything.

# Usage notes

- The default priors are weakly informative and scaled to the data, so results do not depend on the units of the outcome or the covariates. `prior = "legacy"` reproduces the priors of version 1.0, which were set on the scale of the data and could shrink estimates strongly for outcomes measured in large units (for example grams).
- When the mixture coefficient is close to 0, the weights are poorly informed by the data and their posterior stays close to the prior.

- Each fitting function returns a `diagnostics` element with the number of divergent transitions and of iterations that reached the maximum tree depth. If there are divergent transitions, refit with a larger `adapt_delta`, for example `adapt_delta = 0.99`.
- `bwqs()` and `dbwqs()` use `adapt_delta = 0.95` and `max_treedepth = 10` by default; `hbwqs()` uses `adapt_delta = 0.999999` and `max_treedepth = 20`.
- The pointwise log-likelihood is saved only with `log_lik = TRUE` (in `bwqs()` and `hbwqs()`), for example to compare models with the `loo` package.
- Several chains can run in parallel with `cores`, for example `chains = 4, cores = 4`.

# Troubleshooting

### Stan models fail to compile (`rstan` / `StanHeaders` version mismatch)

`xbwqs` requires `rstan` 2.39 or newer. At the time of writing, CRAN distributes `rstan` 2.32.7 together with `StanHeaders` 2.39. These two versions are incompatible: `StanHeaders` 2.39 requires the C++17 standard, while `rstan` 2.32.7 compiles models with C++14. With this combination, the Stan models fail to compile when `xbwqs` is installed, and the error typically includes lines such as:

<code>
error: 'void_t' is not a member of 'std'
</code>

To check which versions you have installed:
<code>
packageVersion("rstan")
packageVersion("StanHeaders")
</code>

**Fix:** install the newer `rstan` from the Stan R-universe, then restart R:
<code>
install.packages("rstan", repos = c("https://stan-dev.r-universe.dev", getOption("repos")))
</code>

On Windows, close all other R sessions (e.g., RStudio, or VS Code with the R extension) before installing; otherwise the `rstan` files may be locked and the installation fails with a "Permission denied" error, leaving the old version in place. If running the command from a PowerShell prompt via `Rscript -e`, save it in an `.R` file and run `Rscript file.R` instead, since PowerShell strips the inner quotes.

# References

Please cite the references below when using the `xbwqs` package:

- Saddiki H, Warren JL, Lesseur C, Colicino E. “Compositional outcomes and environmental mixtures: the Dirichlet Bayesian Weighted Quantile Sum Regression” (2026). Environmetrics; doi: 10.1002/env.70120.
- Colicino E, Ascari R, Saddiki H, Mercedes-Nieves F, Pedretti NF, Huddleston K, Wright RO, Wright RJ. "Cross-cohort mixture analysis: a data integration approach with applciations on gestational age and DNA-methylation derived gestational age" (2024). Biometrical Journal; doi: 10.1002/bimj.202300270. PMID: 39473136.
- Colicino E, Pedretti NF, Busgang SA, Gennings C. "Per- and poly-fluoroalkyl substances and bone mineral density: Results from the Bayesian weighted quantile sum regression" (2020). Environmental Epidemiology; doi: 10.1097/EE9.0000000000000092. PMID: 32613152; PMCID: PMC7289141.
