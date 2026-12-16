# print() of the value of pfsos_fast() and pwexp_fast(); the output is
# captured and checked.

test_that("print.simargs_fast prints the arguments and the details", {
  x <- pfsos_fast(c(4, 6), c(12, 16))
  out <- capture.output(res <- print(x))
  expect_identical(res, x)
  expect_match(out[1], "from pfsos_fast\\(model = \"fleischer\"\\)")
  expect_true(any(grepl("h01.hazard = list\\(0.1155, 0.0722\\)", out)))
  expect_true(any(grepl("prob.progression", out)))
  y <- pwexp_fast(c(6, 12), c(0.8, 0.5), prefix = "d")
  out <- capture.output(print(y, digits = 3))
  expect_true(any(grepl("d.time = c\\(0, 6, Inf\\)", out)))
})
