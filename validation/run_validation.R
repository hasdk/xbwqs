# Fit every validation case with the installed version of the package and save, for each case,
# posterior summaries of the model parameters, the draws, sampler diagnostics and run time.
#
# Usage (from the package root, with the version to validate installed):
#   Rscript validation/run_validation.R <tag> [chains] [extra arguments as name=value ...]
# e.g. Rscript validation/run_validation.R reference-1.0
#      Rscript validation/run_validation.R branch 2 adapt_delta=0.95 max_treedepth=10 seed=1
suppressPackageStartupMessages({library(xbwqs); library(rstan)})
source("validation/datasets.R")

args <- commandArgs(trailingOnly = TRUE)
tag <- if (length(args) >= 1) args[1] else "run"
chains <- if (length(args) >= 2) as.integer(args[2]) else 2
extra <- list()
for (a in args[-(1:2)]) { kv <- strsplit(a, "=", fixed = TRUE)[[1]]; extra[[kv[1]]] <- type.convert(kv[2], as.is = TRUE) }

# per-observation quantities are excluded from the comparison
per_obs <- "^(Xb|mu|log_lik|S_bwqs|Zprod|num_i|denom_i|ref_prop_i)\\["

out_dir <- file.path("validation", "results", tag)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
for (cs in validation_cases()) {
  fitter <- get(cs$fun, envir = asNamespace("xbwqs"))
  call_args <- c(cs$args, list(chains = chains, seed = 2468))
  call_args[names(extra)] <- extra                 # e.g. seed, adapt_delta, max_treedepth
  call_args <- call_args[names(call_args) %in% names(formals(fitter))]
  t0 <- proc.time()[["elapsed"]]
  res <- do.call(fitter, call_args)
  secs <- proc.time()[["elapsed"]] - t0
  fit <- res[[grep("_fit$", names(res))]]
  s <- summary(fit)$summary
  s <- s[!grepl(per_obs, rownames(s)) & rownames(s) != "lp__", , drop = FALSE]
  pars <- rownames(s)
  draws <- as.matrix(fit, pars = unique(sub("\\[.*$", "", pars)))
  draws <- draws[, colnames(draws) %in% pars, drop = FALSE]
  sp <- get_sampler_params(fit, inc_warmup = FALSE)
  diag <- c(divergent = sum(sapply(sp, function(x) sum(x[, "divergent__"]))),
            max_treedepth_hits = sum(sapply(sp, function(x) sum(x[, "treedepth__"] >= fit@stan_args[[1]]$control$max_treedepth %||% 10))),
            seconds = secs)
  saveRDS(list(label = cs$label, summary = s, draws = draws, diagnostics = diag,
               version = as.character(packageVersion("xbwqs")), args = call_args[setdiff(names(call_args), "data")]),
          file.path(out_dir, paste0(cs$label, ".rds")))
  cat(sprintf("%-24s %6.1f s  divergent %d  treedepth hits %d\n", cs$label, secs, diag[["divergent"]],
              diag[["max_treedepth_hits"]]))
}
