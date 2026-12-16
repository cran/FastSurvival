test_that("print.graph_fast prints the weights and the transition matrix", {
  g <- graph_fast(c(PFS = 0.8, OS = 0.2), matrix(c(0, 1, 1, 0), 2))
  out <- utils::capture.output(v <- withVisible(print(g)))
  expect_false(v$visible)
  expect_identical(v$value, g)
  expect_identical(out[1L], "Graph of 2 hypotheses (total initial weight 1)")
  expect_identical(out[2L], "Initial weights:")
  expect_true(any(out == "Transition matrix:"))
  expect_identical(utils::capture.output(print(graph_fast(0.5)))[1L],
                   "Graph of 1 hypothesis (total initial weight 0.5)")
})
