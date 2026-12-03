# Validation

Scripts for checking that changes to the package leave the posteriors unchanged, and for
measuring run time. They are excluded from the package build.

1. Install the version to check, then from the package root run
   `Rscript validation/run_validation.R <tag>`, which fits every case in `datasets.R` and saves
   summaries, draws, diagnostics and run times in `validation/results/<tag>/`.
2. Compare two runs with `Rscript validation/compare.R <reference tag> <new tag>`, or add
   `exact` to require identical draws (for changes that should not alter the computation at all).

Results are written to `validation/results/`, which is not tracked by git. To recreate the
reference results of version 1.0, install the package at commit `fa3b9a2` and run
`Rscript validation/run_validation.R reference-1.0`.
