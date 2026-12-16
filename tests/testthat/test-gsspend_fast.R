# Expected values: DesignComplexSurvival 0.4.0,
# inst/validation/python/results/gs_spend.csv
# The values of the first block were computed again, independently, by
# tools/dcs_port/py/gsref.py of FastSurvival and agree within
# 1e-10.

test_that("gsspend_fast matches the reference values", {
  tt <- c(0.25, 0.5, 0.75, 1)
  expect_equal(gsspend_fast(tt, 0.025, "OF"),
               c(7.36680843586938e-06, 0.0015253227579888986, 0.009649324953511989,
                 0.024999999999999894), tolerance = 1e-12)
  expect_equal(gsspend_fast(tt, 0.025, "Pocock"),
               c(0.00893435048771971, 0.015502862673956938, 0.020699723481071745, 0.025),
               tolerance = 1e-12)
  expect_equal(gsspend_fast(tt, 0.025, "HSD", -4),
               c(0.0008014650820021247, 0.0029800730505529396, 0.008902143502800693, 0.025),
               tolerance = 1e-12)
  expect_equal(gsspend_fast(tt, 0.025, "HSD", 0), 0.025 * tt, tolerance = 1e-14)
  expect_equal(gsspend_fast(tt, 0.025, "power", 3), 0.025 * tt^3, tolerance = 1e-14)
  expect_equal(gsspend_fast(tt, 0.025, "user", c(0.1, 0.3, 0.6, 1)),
               0.025 * c(0.1, 0.3, 0.6, 1))
  expect_equal(gsspend_fast(0, 0.025, "OF"), 0)
})

test_that("gsspend_fast checks its input", {
  expect_error(gsspend_fast(0.5, 0.025, "HSD"), "param")
  expect_error(gsspend_fast(1.5, 0.025, "OF"), "between 0 and 1")
  expect_error(gsspend_fast(c(0.5, 1), 0.025, "user", c(0.6, 0.5)), "nondecreasing")
  expect_error(gsspend_fast(0.5, 1.2, "OF"), "alpha")
})
