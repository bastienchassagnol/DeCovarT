test_that("Lawson-Hanson NNLS matches support enumeration up to 12 types", {
  set.seed(1)
  for (n_types in c(3L, 7L, 12L)) {
    a <- matrix(stats::rexp(50 * n_types), 50)
    y <- drop(a %*% pmax(stats::rnorm(n_types), 0)) + stats::rnorm(50, 0, 0.3)
    expect_equal(
      .nnls_lawson_hanson(a, y),
      .nnls_free_scale(a, y)$weights,
      tolerance = 1e-6
    )
  }
})

test_that("the free-scale start accepts more than 12 cell types", {
  set.seed(2)
  a <- matrix(stats::rexp(200 * 16), 200)
  y <- drop(a %*% c(rep(0.1, 10), rep(0, 6)))
  start <- .nnls_free_scale(a, y)
  expect_equal(sum(start$p), 1)
  expect_true(all(start$p >= 0))
})
