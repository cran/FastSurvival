test_that("plot.graphtest_fast adds the probabilities of rejection to the graph", {
  # Benefit-positive statistics 2.5, 1.0, 2.3 and -0.5: the local level 0.0125
  # (bound 2.241) rejects both hypotheses in trials 1 and 3
  z <- data.frame(sim = 1:4, look = 1, cutoff = 1,
                  logrank.z = c(-2.5, -1.0, -2.3, 0.5))
  z2 <- transform(z, logrank.z = c(-2.5, -1.0, -1.0, 0.5))
  g <- graph_fast(c(H1 = 0.6, H2 = 0.4), matrix(c(0, 1, 1, 0), 2))
  res <- graphtest_fast(list(H1 = z, H2 = z2), g, info.frac = 1)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)

  v <- withVisible(plot(res))
  expect_false(v$visible)
  nd <- v$value$nodes
  expect_identical(names(nd), c("hypothesis", "x", "y", "radius", "weight", "level",
                                "probability"))
  expect_equal(nd$probability, res$summary$probability[1:2])
  expect_equal(nd$probability, c(0.5, 0.25))
  expect_equal(nd$level, c(0.015, 0.01))
  # The same graph as plot.graph_fast() with alpha
  pg <- plot(g, alpha = 0.025)
  expect_equal(v$value$edges, pg$edges)
  expect_equal(nd[, names(pg$nodes)], pg$nodes)

  r2 <- plot(res, layout = rbind(c(0, 0), c(0, 3)), main = "Rejections")
  expect_equal(r2$nodes$y, c(0, 3))
  expect_error(plot(res, layout = matrix(0, 3, 2)), "one per hypothesis")
})
