# quantile_split() returns scaled ranks in the order of `mix_name`, so that weights reported by
# the fitting functions are labeled with the right exposure.
df <- data.frame(b = c(1, 2, 3, 4), a = c(40, 30, 20, 10), z = c(5, 5, 6, 7))

test_that("columns follow the order of mix_name, not the order of the data", {
  q <- quantile_split(df, mix_name = c("a", "b"), q = 4)
  expect_equal(colnames(q), c("a", "b"))
  expect_equal(unname(q[, "a"]), c(4, 3, 2, 1))
  expect_equal(unname(q[, "b"]), c(1, 2, 3, 4))
})

test_that("ranks are the empirical distribution function times q; ties share the largest rank", {
  q <- quantile_split(df, mix_name = "z", q = 4)
  expect_equal(dim(q), c(4L, 1L))
  expect_equal(unname(q[, 1]), c(2, 2, 3, 4))
})

test_that("NULL mix_name quantizes every column", {
  expect_equal(colnames(quantile_split(df, q = 10)), c("b", "a", "z"))
})

test_that("invalid inputs give informative errors", {
  expect_error(quantile_split(df, mix_name = c("a", "w")), "not found in `data`: w")
  expect_error(quantile_split(df, mix_name = "a", q = 0), "must be in")
  expect_error(quantile_split(df, mix_name = "a", q = 101), "must be in")
})
