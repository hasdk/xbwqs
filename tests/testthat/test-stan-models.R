# Every Stan model places the hierarchical Dirichlet prior on the mixture weights.
model_names <- ls(asNamespace("xbwqs"), pattern = "^(bwqs|hbwqs|dbwqs)_(no)?covmod")

test_that("every model contains the Dirichlet prior on the weights", {
  expect_gt(length(model_names), 0)
  for (m in model_names) {
    code <- get(m, envir = asNamespace("xbwqs"))
    expect_true(grepl("w ~ dirichlet(Dir_alpha)", code, fixed = TRUE), label = m)
  }
})
