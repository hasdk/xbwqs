# Compare validation results of two runs.
#   Rscript validation/compare.R <reference tag> <new tag> [exact]
# A parameter agrees if its posterior means differ by at most 4 combined Monte Carlo standard
# errors and its posterior SDs differ by at most 15%. With "exact", draws must be identical.
args <- commandArgs(trailingOnly = TRUE)
ref_dir <- file.path("validation", "results", args[1]); new_dir <- file.path("validation", "results", args[2])
exact <- length(args) >= 3 && args[3] == "exact"
rows <- list()
for (f in list.files(ref_dir, pattern = "\\.rds$")) {
  if (!file.exists(file.path(new_dir, f))) next
  a <- readRDS(file.path(ref_dir, f)); b <- readRDS(file.path(new_dir, f))
  # since version 1.1 the residual SD of Gaussian models is an array of length one
  for (nm in c("sig[1]", "sigma[1]")) {
    rownames(b$summary)[rownames(b$summary) == nm] <- sub("\\[1\\]$", "", nm)
    colnames(b$draws)[colnames(b$draws) == nm] <- sub("\\[1\\]$", "", nm)
  }
  common <- intersect(rownames(a$summary), rownames(b$summary))
  if (exact) {
    cols <- intersect(colnames(a$draws), colnames(b$draws))
    same <- isTRUE(all.equal(unname(a$draws[, cols]), unname(b$draws[, cols]), tolerance = 0))
    rows[[f]] <- data.frame(case = a$label, parameters = length(cols), identical_draws = same)
    next
  }
  sa <- a$summary[common, , drop = FALSE]; sb <- b$summary[common, , drop = FALSE]
  z <- (sb[, "mean"] - sa[, "mean"]) / sqrt(sa[, "se_mean"]^2 + sb[, "se_mean"]^2)
  sd_ratio <- sb[, "sd"] / sa[, "sd"]
  # Dir_alpha is prior-dominated and mixes slowly; alpha_c is an internal sampling parameter
  # whose definition depends on the parameterization
  main <- !grepl("^(Dir_alpha|alpha_c)", common)
  rows[[f]] <- data.frame(case = a$label, parameters = sum(main),
                          max_abs_z = round(max(abs(z[main])), 2),
                          sd_ratio_range = sprintf("%.2f-%.2f", min(sd_ratio[main]), max(sd_ratio[main])),
                          agree = all(abs(z[main]) <= 4 & abs(sd_ratio[main] - 1) <= 0.15),
                          seconds_ref = round(a$diagnostics[["seconds"]], 1),
                          seconds_new = round(b$diagnostics[["seconds"]], 1),
                          divergent_new = b$diagnostics[["divergent"]])
}
print(do.call(rbind, rows), row.names = FALSE)
