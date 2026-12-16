test_that("print.statediagram_fast prints the states, the transitions and the notes", {
  sd <- statediagram_fast(list(n = c(150, 150), h01.median = list(6, 9),
                               h02.median = 24, switch.prop = list(0.3, 0),
                               h12.switch.median = 30, d.median = 60))
  out <- utils::capture.output(v <- withVisible(print(sd)))
  expect_false(v$visible)
  expect_identical(v$value, sd)
  expect_identical(out[1L], "States and transitions of the illness-death model (2 groups)")
  expect_identical(out[2L], "States:")
  expect_true(all(c("Group 1:", "Group 2:") %in% out))
  expect_identical(sum(out == "  Dropout (censors all the endpoints): median 60"), 2L)
  expect_true(any(grepl("switch.prop", out, fixed = TRUE)))
  # Without subgroups there is no column of the cells
  expect_false(any(grepl("cell", out, fixed = TRUE)))

  sc <- statediagram_fast(list(n = c(100, 100), prevalence = c(0.4, 0.6),
                               e.hazard = list(list(0.1, 0.08), 0.06)))
  oc <- utils::capture.output(print(sc))
  expect_identical(oc[1L],
                   "States and transitions of the single endpoint (2 groups, 2 subgroup cells)")
  expect_true(any(grepl("cell", oc[-1L], fixed = TRUE)))

  d <- simdata_fast(nsim = 5, n = c(50, 50), a.time = c(0, 10), a.rate = 10,
                    e.median = list(10, 14), seed = 45, adaptable = TRUE)
  a <- adapt_fast(d, cutoff = 5, arms = c(TRUE, FALSE))
  oa <- utils::capture.output(print(statediagram_fast(a, stage = 1)))
  expect_identical(oa[1L],
                   "States and transitions of the single endpoint (2 groups, stage 1 of adapt_fast())")
})
