test_that("print.combtest_fast prints the settings and the probabilities", {
  z <- data.frame(sim = rep(1:4, each = 2), look = rep(1:2, 4),
                  logrank.z = c(-2.9, -3.1, -1.0, -2.4, 0.3, -0.2, -1.8, -2.6))
  r <- combtest_fast(list(H1 = z, H2 = z), bounds = c(2.8, 2.0), weights = c(1, 1),
                     increments = FALSE)
  out <- utils::capture.output(v <- withVisible(print(r)))
  expect_false(v$visible)
  expect_identical(v$value, r)
  expect_identical(out[1L], paste("Closed inverse normal combination test (bonferroni",
                                  "intersection tests) applied to 4 simulated trials with 2",
                                  "looks"))
  expect_identical(out[2L], "Weights: 1, 1")
  expect_identical(out[3L], "Information fractions: 0.5, 1.0")
  expect_identical(out[4L], "Bounds: 2.8, 2.0")
  expect_match(out[5L], "quantity +probability +se")
  expect_true(any(grepl("^ *any ", out)))
  r1 <- combtest_fast(z[z$sim == 1 & z$look == 1, ], bounds = 2.0, weights = 1,
                      increments = FALSE)
  expect_match(utils::capture.output(print(r1))[1L],
               "to 1 simulated trial with 1 look$")
  rf <- combtest_fast(list(H1 = z, H2 = z), bounds = c(0.01, 0.004), weights = c(1, 1),
                      increments = FALSE, intersection = "simes", combination = "fisher")
  outf <- utils::capture.output(print(rf))
  expect_identical(outf[1L], paste("Closed Fisher combination test (simes intersection",
                                   "tests) applied to 4 simulated trials with 2 looks"))
  expect_identical(outf[4L], "Critical values: 0.010, 0.004")
})
