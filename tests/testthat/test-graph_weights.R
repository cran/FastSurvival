# Expected values: canonical_weights() of tools/graphtest/graph_reference.py
# (independent implementation of the update of Bretz et al. 2009, Algorithm 1)

test_that(".graph_weights gives the weights of the graph for a set", {
  w0 <- c(0.5, 0.5, 0, 0)
  g0 <- rbind(c(0, 0, 1, 0), c(0, 0, 0, 1), c(0, 1, 0, 0), c(1, 0, 0, 0))
  expect_equal(.graph_weights(w0, g0, c(TRUE, TRUE, TRUE, TRUE)), w0)
  expect_equal(.graph_weights(w0, g0, c(FALSE, TRUE, TRUE, TRUE)), c(0, 0.5, 0.5, 0))
  expect_equal(.graph_weights(w0, g0, c(FALSE, FALSE, TRUE, TRUE)), c(0, 0, 0.5, 0.5))
  expect_equal(.graph_weights(w0, g0, c(FALSE, FALSE, FALSE, TRUE)), c(0, 0, 0, 1))
  w1 <- c(0.3, 0.2, 0.5)
  g1 <- rbind(c(0, 0.5, 0.5), c(0.4, 0, 0.6), c(0.7, 0.3, 0))
  expect_equal(.graph_weights(w1, g1, c(FALSE, TRUE, TRUE)), c(0, 0.35, 0.65),
               tolerance = 1e-14)
  expect_equal(.graph_weights(w1, g1, c(TRUE, FALSE, TRUE)), c(0.38, 0, 0.62),
               tolerance = 1e-14)
  expect_equal(.graph_weights(w1, g1, c(TRUE, TRUE, FALSE)),
               c(0.6499999999999999, 0.35, 0), tolerance = 1e-14)
  expect_equal(.graph_weights(w1, g1, c(TRUE, FALSE, FALSE)), c(1, 0, 0),
               tolerance = 1e-14)
})
