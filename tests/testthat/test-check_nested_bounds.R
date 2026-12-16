test_that(".check_nested_bounds accepts nested bounds and rejects others", {
  lev <- c(0.025, 0.0125, 0)
  b <- rbind(c(2.16, 2.20), c(2.42, 2.48), c(Inf, Inf))
  expect_true(.check_nested_bounds(lev, b, "H1"))
  # A bound of Inf (no alpha spent at a look) does not count
  expect_true(.check_nested_bounds(c(0.01, 0.02), rbind(c(Inf, 2.3), c(Inf, 2.1)), "H1"))
  bad <- rbind(c(2.16, 2.20), c(2.42, 2.10))
  expect_error(.check_nested_bounds(c(0.025, 0.0125), bad, "OS"),
               "efficacy bound of OS at its look 2 is larger at a larger level")
})
