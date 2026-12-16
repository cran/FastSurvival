test_that("print.gsbound_fast prints a header and the bounds", {
  b <- gsbound_fast(c(0.5, 0.75, 1))
  out <- utils::capture.output(v <- withVisible(print(b)))
  expect_false(v$visible)
  expect_identical(v$value, b)
  expect_identical(out[1L],
                   "Group sequential bounds with 3 looks, by the normal approximation")
  expect_match(out[2L], "^ *look +info.frac")
  expect_true(any(grepl("nominal.p", out)))
})

test_that("print.gsbound_fast says when the bounds come from simulated trials", {
  z <- cbind(c(5, 4, 3, 2, 1, 0, -1, -2, -3, -4), c(9, 8, 7, 6, 5, 4, 3, 2, 1, 0))
  b <- simbound_fast(z, alpha = 0.3, sf.eff = "user", param.eff = c(1 / 3, 1),
                     info.frac = c(0.5, 1), direction = "upper")
  out <- utils::capture.output(print(b))
  expect_identical(out[1L], paste("Group sequential bounds with 2 looks, from 10",
                                  "trials simulated under the null hypothesis"))
  expect_true(any(grepl("alpha.empirical.se", out)))
  one <- gsbound_fast(1)
  expect_identical(utils::capture.output(print(one))[1L],
                   "Group sequential bounds with 1 look, by the normal approximation")
})

test_that("print.gsbound_fast shows the observed information", {
  b <- gsbound_fast(info = c(205, 285, 393), info.max = 387)
  out <- utils::capture.output(print(b))
  expect_identical(out[1L],
                   "Group sequential bounds with 3 looks, by the normal approximation")
  expect_match(out[2L], "^ *look +info +info.frac +alpha.spent")
  expect_false(any(grepl("info.max|final", out)))
})
