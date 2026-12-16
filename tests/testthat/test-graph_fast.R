test_that("graph_fast stores the weights and the transition matrix", {
  g <- graph_fast(c(PFS = 0.8, OS = 0.2), matrix(c(0, 1, 1, 0), 2))
  expect_s3_class(g, "graph_fast")
  expect_identical(g$weights, c(PFS = 0.8, OS = 0.2))
  expect_identical(dimnames(g$transition), list(c("PFS", "OS"), c("PFS", "OS")))
  expect_identical(unname(g$transition), matrix(c(0, 1, 1, 0), 2))
  g3 <- graph_fast(c(1, 0, 0), rbind(c(0, 1, 0), c(0, 0, 1), c(0, 0, 0)))
  expect_identical(names(g3$weights), c("H1", "H2", "H3"))
  expect_identical(names(graph_fast(1)$weights), "H1")
  expect_identical(graph_fast(0.5)$transition, matrix(0, 1, 1,
                                                       dimnames = list("H1", "H1")))
})

test_that("graph_fast checks its input", {
  expect_error(graph_fast(c(0.6, 0.6), matrix(0, 2, 2)), "add up to at most 1")
  expect_error(graph_fast(c(-0.1, 0.5), matrix(0, 2, 2)), "nonnegative")
  expect_error(graph_fast(c(0.5, 0.5)), "'transition' must be given")
  expect_error(graph_fast(c(0.5, 0.5), matrix(c(0.1, 1, 1, 0), 2)), "zero diagonal")
  expect_error(graph_fast(c(0.5, 0.5), matrix(c(0, 1.2, 1, 0), 2)), "between")
  expect_error(graph_fast(c(0.3, 0.3, 0.3), rbind(c(0, 0.6, 0.6), c(0, 0, 1),
                                                  c(1, 0, 0))), "row sums")
  expect_error(graph_fast(c(0.5, 0.5), matrix(0, 3, 3)), "2 by 2")
  expect_error(graph_fast(c(0.5, 0.5), matrix(0, 2, 2), names = c("A", "A")),
               "distinct names")
  expect_error(graph_fast(rep(0.01, 31), matrix(0, 31, 31)), "At most 30")
})
