# Expected values: tools/helpers/make_tests_m7a.py (Python, independent of the
# R code; see the header of that file).

test_that("mixexp_fast gives the median of a mixture", {
  expect_equal(mixexp_fast(c(0.4, 0.6), c(12, 4)), 5.9059696469098908, tolerance = 1e-12)
  expect_equal(mixexp_fast(c(0.2, 0.3, 0.5), c(3, 8, 15)), 8.772536738283689, tolerance = 1e-12)
  expect_equal(mixexp_fast(c(0.5, 0.5), c(7, 7)), 7)
})

test_that("mixexp_fast gives the median of a component", {
  expect_equal(mixexp_fast(c(0.3, 0.7), c(10, NA), overall = 8), c(10, 7.30593490244968),
               tolerance = 1e-12)
  expect_equal(mixexp_fast(c(0.2, 0.3, 0.5), c(3, NA, 15), overall = 8.772536738283689),
               c(3, 8, 15), tolerance = 1e-9)
  m <- mixexp_fast(c(0.3, 0.7), c(10, NA), overall = 8)
  expect_equal(mixexp_fast(c(0.3, 0.7), m), 8, tolerance = 1e-12)
})

test_that("mixexp_fast checks its input", {
  expect_error(mixexp_fast(1, 5), "two or more")
  expect_error(mixexp_fast(c(0.3, 0.6), c(5, 6)), "adding up to 1")
  expect_error(mixexp_fast(c(0.3, 0.7), c(5, 6, 7)), "one value per component")
  expect_error(mixexp_fast(c(0.3, 0.7), c(5, NA)), "no missing value")
  expect_error(mixexp_fast(c(0.3, 0.7), c(NA, NA), overall = 5), "exactly one")
  expect_error(mixexp_fast(c(0.3, 0.7), c(5, -1)), "positive")
  expect_error(mixexp_fast(c(0.9, 0.1), c(1, NA), overall = 10), "No median")
})
