test_that("plot.graph_fast places two hypotheses side by side with bent arrows", {
  g <- graph_fast(c(PFS = 0.8, OS = 0.2), matrix(c(0, 1, 1, 0), 2))
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)

  v <- withVisible(plot(g))
  expect_false(v$visible)
  nd <- v$value$nodes
  ed <- v$value$edges
  expect_identical(names(nd), c("hypothesis", "x", "y", "radius", "weight", "level"))
  expect_identical(nd$hypothesis, c("PFS", "OS"))
  expect_equal(nd$x, c(-1, 1))
  expect_equal(nd$y, c(0, 0))
  expect_equal(nd$radius, c(0.44, 0.44))
  expect_equal(nd$weight, c(0.8, 0.2))
  expect_true(all(is.na(nd$level)))

  expect_identical(names(ed), c("from", "to", "weight", "curved", "x0", "y0",
                                "x1", "y1", "label.x", "label.y"))
  expect_identical(ed$from, c("PFS", "OS"))
  expect_identical(ed$to, c("OS", "PFS"))
  expect_equal(ed$weight, c(1, 1))
  expect_identical(ed$curved, c(TRUE, TRUE))
  # The arrows start and end on the circles
  ctr <- function(h) unname(as.matrix(nd[match(h, nd$hypothesis), c("x", "y")]))
  d0 <- sqrt(rowSums((cbind(ed$x0, ed$y0) - ctr(ed$from))^2))
  d1 <- sqrt(rowSums((cbind(ed$x1, ed$y1) - ctr(ed$to))^2))
  expect_equal(d0, c(0.44, 0.44), tolerance = 1e-8)
  expect_equal(d1, c(0.44, 0.44), tolerance = 1e-8)
  # PFS -> OS is bent to the right of its direction (below), OS -> PFS above
  expect_true(ed$label.y[1L] < 0 && ed$y0[1L] < 0 && ed$y1[1L] < 0)
  expect_true(ed$label.y[2L] > 0 && ed$y0[2L] > 0 && ed$y1[2L] > 0)

  # The initial local levels
  nl <- plot(g, alpha = 0.025, main = "Local levels")$nodes
  expect_equal(nl$level, c(0.02, 0.005))
})

test_that("plot.graph_fast takes positions from layout", {
  g4 <- graph_fast(c(0.5, 0.5, 0, 0),
                   rbind(c(0, 0, 1, 0), c(0, 0, 0, 1), c(0, 1, 0, 0), c(1, 0, 0, 0)),
                   names = c("PFS_A", "PFS_B", "OS_A", "OS_B"))
  xy <- rbind(PFS_A = c(0, 1), PFS_B = c(2, 1), OS_A = c(0, 0), OS_B = c(2, 0))
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)

  r <- plot(g4, layout = xy)
  expect_equal(r$nodes$x, c(0, 2, 0, 2))
  expect_equal(r$nodes$y, c(1, 1, 0, 0))
  expect_equal(r$nodes$radius, rep(0.22, 4))
  ed <- r$edges
  expect_identical(paste(ed$from, ed$to),
                   c("PFS_A OS_A", "PFS_B OS_B", "OS_A PFS_B", "OS_B PFS_A"))
  expect_identical(ed$curved, rep(FALSE, 4))
  # A straight arrow: from the bottom of PFS_A to the top of OS_A
  expect_equal(c(ed$x0[1L], ed$y0[1L], ed$x1[1L], ed$y1[1L]), c(0, 0.78, 0, 0.22),
               tolerance = 1e-8)
  # The weights are outside the circles, and the two weights of the crossing
  # arrows are at different places
  for (i in seq_len(nrow(ed))) {
    dc <- sqrt((r$nodes$x - ed$label.x[i])^2 + (r$nodes$y - ed$label.y[i])^2)
    expect_true(all(dc > 0.22))
  }
  expect_false(isTRUE(all.equal(c(ed$label.x[3L], ed$label.y[3L]),
                                c(ed$label.x[4L], ed$label.y[4L]))))

  # Rows named by the hypotheses are taken by name; a data frame also works
  r2 <- plot(g4, layout = as.data.frame(xy[c(4, 3, 2, 1), ]), radius = 0.3)
  expect_equal(r2$nodes$x, c(0, 2, 0, 2))
  expect_equal(r2$nodes$radius, rep(0.3, 4))
})

test_that("plot.graph_fast draws graphs without arrows and with one hypothesis", {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  r1 <- plot(graph_fast(0.5))
  expect_equal(r1$nodes$x, 0)
  expect_equal(r1$nodes$radius, 0.4)
  expect_identical(nrow(r1$edges), 0L)

  bonf <- graph_fast(rep(1 / 3, 3), matrix(0, 3, 3))
  rb <- plot(bonf)
  expect_identical(nrow(rb$edges), 0L)
  # Three hypotheses on the unit circle, clockwise from the upper left
  th <- pi / 2 + pi / 3 - 2 * pi * (0:2) / 3
  expect_equal(rb$nodes$x, cos(th))
  expect_equal(rb$nodes$y, sin(th))

  holm <- graph_fast(rep(1 / 3, 3), matrix(0.5, 3, 3) - diag(0.5, 3))
  rh <- plot(holm, digits = 2)
  expect_identical(nrow(rh$edges), 6L)
  expect_true(all(rh$edges$curved))
})

test_that("plot.graph_fast checks its input", {
  g <- graph_fast(c(PFS = 0.8, OS = 0.2), matrix(c(0, 1, 1, 0), 2))
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_error(plot(g, alpha = 2), "'alpha' must be a number between 0 and 1")
  expect_error(plot(g, layout = matrix(0, 3, 2)), "'layout' must be a numeric matrix with 2 rows")
  expect_error(plot(g, layout = matrix(0, 2, 2)), "must be distinct")
  expect_error(plot(g, radius = -1), "'radius' must be a positive number")
  expect_error(plot(g, layout = rbind(c(0, 0), c(0.5, 0)), radius = 0.3),
               "circles of the hypotheses overlap")
  expect_error(plot(g, digits = 0), "'digits' must be a positive whole number")
  expect_error(plot(g, cex = 0), "'cex' must be a positive number")
})
