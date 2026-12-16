test_that("print.size_fast shows the solution, the design and the probabilities", {
  gen <- list(nsim = 200, n = c(80, 80), a.time = c(0, 8), a.rate = 20,
              e.median = list(10, 16), seed = 11)
  r <- size_fast(gen, looks = list(fraction = c(0.5, 1)), power = 0.7)
  out <- capture.output(res <- print(r))
  expect_identical(res, r)
  expect_true(any(grepl("Design solved by simulation for the final number of events", out)))
  expect_true(any(grepl(sprintf("Solution: %s", format(signif(r$solution, 4))), out,
                        fixed = TRUE)))
  expect_true(any(grepl("Power for H1:", out, fixed = TRUE)))
  expect_true(any(grepl("Sample size: 80 + 80; end of accrual: 8", out, fixed = TRUE)))
  expect_true(any(grepl("Looks:", out, fixed = TRUE)))
  expect_true(any(grepl("Probabilities:", out, fixed = TRUE)))
  # calendar looks and the follow-up as the unknown
  r2 <- size_fast(list(nsim = 100, n = c(40, 80), a.time = c(0, 6), a.rate = 20,
                       e.median = list(10, 16), seed = 13),
                  looks = list(time = 18), power = 0.6, solve.for = "n")
  out2 <- capture.output(print(r2))
  expect_true(any(grepl("final number of events: calendar looks; follow-up: -", out2,
                        fixed = TRUE)))
})
