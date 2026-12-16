# Largest of |x - center| / half width and |y - center| / half height: 1 on
# the boundary of a box
on_box <- function(x, y, b) {
  pmax(abs(x - b$x) / (b$width / 2), abs(y - b$y) / (b$height / 2))
}

test_that("plot.statediagram_fast draws the illness-death model of each group", {
  sd <- statediagram_fast(list(n = c(150, 150), h01.median = list(6, 9),
                               h02.median = list(20, 24)))
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  mar <- graphics::par("mar")

  v <- withVisible(plot(sd))
  expect_false(v$visible)
  expect_equal(graphics::par("mar"), mar)
  bx <- v$value$boxes
  ar <- v$value$arrows
  expect_identical(names(bx), c("group", "state", "name", "x", "y", "width", "height",
                                "reached"))
  expect_identical(names(ar), c("group", "from", "to", "label", "x0", "y0", "x1", "y1",
                                "label.x", "label.y"))
  expect_identical(bx$group, rep(1:2, each = 3))
  expect_identical(bx$state, rep(c("0", "1", "2"), 2))
  # A triangle: 0 upper left, 1 upper right, 2 below
  expect_equal(bx$x[1:3], c(0, 5, 2.5))
  expect_equal(bx$y[1:3], c(2, 2, 0))
  expect_true(all(bx$reached))
  expect_identical(paste(ar$from, ar$to), rep(c("0 1", "0 2", "1 2"), 2))
  expect_identical(ar$label[4:6], c("median 9", "median 24", "median 24"))
  # The arrows start and end on the boxes
  b_from <- bx[match(paste(ar$group, ar$from), paste(bx$group, bx$state)), ]
  b_to <- bx[match(paste(ar$group, ar$to), paste(bx$group, bx$state)), ]
  expect_equal(on_box(ar$x0, ar$y0, b_from), rep(1, 6), tolerance = 1e-8)
  expect_equal(on_box(ar$x1, ar$y1, b_to), rep(1, 6), tolerance = 1e-8)
  expect_equal(c(ar$x0[1L], ar$y0[1L], ar$x1[1L], ar$y1[1L]), c(0.75, 2, 4.25, 2))

  # One group, with names of the states
  r1 <- plot(sd, group = 2, labels = c("0" = "Progression-free", "2" = "Death"),
             main = "Experimental")
  expect_identical(r1$boxes$group, rep(2L, 3))
  expect_identical(r1$boxes$name, c("Progression-free", "Intermediate event", "Death"))
})

test_that("plot.statediagram_fast draws switching and states not reached", {
  sw <- statediagram_fast(list(n = c(150, 150), h01.median = list(6, 9),
                               h02.median = 24, switch.prop = list(0.3, 0),
                               h1s.hazard = list(0.1, 0), h12.switch.median = 30,
                               d.median = 60, switch.start = 6))
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  r <- plot(sw)
  bx <- r$boxes
  ar <- r$arrows
  # The states without a switch at the top, 1s at the bottom and 2 between
  b1 <- bx[bx$group == 1, ]
  expect_identical(b1$state, c("0", "1", "2", "1s"))
  expect_equal(b1$x, c(0, 5, 2.5, 5))
  expect_equal(b1$y, c(3, 3, 1.5, 0))
  a1 <- ar[ar$group == 1, ]
  expect_identical(paste(a1$from, a1$to), c("0 1", "0 2", "1 2", "1 1s", "1s 2"))
  expect_identical(a1$label[4L], "p = 0.3\nhazard 0.1")
  # No switching in group 2: the state 1s is not reached
  expect_identical(bx$reached[bx$group == 2], c(TRUE, TRUE, TRUE, FALSE))
  expect_identical(paste(ar$from[ar$group == 2], ar$to[ar$group == 2]),
                   c("0 1", "0 2", "1 2"))
  # The labels are outside the boxes
  for (i in seq_len(nrow(ar))) {
    expect_true(all(on_box(ar$label.x[i], ar$label.y[i], b1) > 1))
  }

  # A single endpoint: two states side by side
  se <- statediagram_fast(list(n = 100, e.dist = "weibull", e.shape = 1.5, e.scale = 10))
  rs <- plot(se)
  expect_equal(rs$boxes$x, c(0, 5))
  expect_equal(rs$boxes$y, c(0, 0))
  expect_identical(rs$arrows$label, "Weibull\n(shape 1.5, scale 10)")
})

test_that("plot.statediagram_fast checks its input", {
  sd <- statediagram_fast(list(n = c(150, 150), h01.median = list(6, 9),
                               h02.median = list(20, 24)))
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_error(plot(sd, group = 3), "'group' must be distinct group numbers from 1 to 2")
  expect_error(plot(sd, group = c(1, 1)), "'group' must be distinct")
  expect_error(plot(sd, labels = c(x = "A")), "'labels' must be a named character vector")
  expect_error(plot(sd, labels = "A"), "'labels' must be a named character vector")
  expect_error(plot(sd, cex = 0), "'cex' must be a positive number")
})
