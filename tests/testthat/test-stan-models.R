# Every Stan model places the hierarchical Dirichlet prior on the mixture weights.
stan_files <- list.files(system.file("stan", package = "xbwqs"), pattern = "\\.stan$", full.names = TRUE)

test_that("every model contains the Dirichlet prior on the weights", {
  expect_gt(length(stan_files), 0)
  for (f in stan_files) {
    code <- paste(readLines(f), collapse = "\n")
    expect_true(grepl("w ~ dirichlet(Dir_alpha)", code, fixed = TRUE), label = basename(f))
  }
})

test_that("every model is compiled into the package", {
  expect_setequal(names(xbwqs:::stanmodels), sub("\\.stan$", "", basename(stan_files)))
})
