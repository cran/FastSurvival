#' Points of an arrow between two shapes of a diagram
#'
#' Gives the points of a straight or bent arrow from the shape around
#' \code{p0} to the shape around \code{p1}: the quadratic Bezier curve from
#' \code{p0} to \code{p1} whose control point is moved from the midpoint to
#' the right of the direction by \code{bend} times the distance, cut where it
#' leaves the first shape and where it enters the second. The two cuts are
#' found by bisection, so that the ends of the arrow lie on the boundaries of
#' the shapes. Used by the plots of \code{graph_fast()},
#' \code{graphtest_fast()} and \code{statediagram_fast()}.
#'
#' @param p0,p1 Centers of the two shapes (\code{c(x, y)}).
#' @param inside0,inside1 Functions of \code{x} and \code{y} that are
#'   \code{TRUE} inside the first and the second shape.
#' @param bend Displacement of the control point as a fraction of the
#'   distance between the centers (0 for a straight arrow; a positive value
#'   bends the arrow to the right of its direction).
#' @param n Number of points.
#' @return A list with the coordinates \code{x} and \code{y} of \code{n}
#'   points from the boundary of the first shape to that of the second.
#' @noRd
.arrow_path <- function(p0, p1, inside0, inside1, bend = 0, n = 201L) {
  d <- p1 - p0
  len <- sqrt(sum(d^2))
  ctrl <- (p0 + p1) / 2 + bend * c(d[2L], -d[1L])
  at <- function(t) {
    c((1 - t)^2 * p0[1L] + 2 * t * (1 - t) * ctrl[1L] + t^2 * p1[1L],
      (1 - t)^2 * p0[2L] + 2 * t * (1 - t) * ctrl[2L] + t^2 * p1[2L])
  }
  mid <- at(0.5)
  if (len <= 0 || inside0(mid[1L], mid[2L]) || inside1(mid[1L], mid[2L])) {
    stop("The shapes of the diagram overlap.", call. = FALSE)
  }
  # Bisection between a point inside a shape and a point outside it
  cut <- function(inside, t_in, t_out) {
    for (it in seq_len(60L)) {
      tm <- (t_in + t_out) / 2
      pt <- at(tm)
      if (inside(pt[1L], pt[2L])) t_in <- tm else t_out <- tm
    }
    t_out
  }
  t0 <- cut(inside0, 0, 0.5)
  t1 <- cut(inside1, 1, 0.5)
  t <- seq(t0, t1, length.out = n)
  list(x = (1 - t)^2 * p0[1L] + 2 * t * (1 - t) * ctrl[1L] + t^2 * p1[1L],
       y = (1 - t)^2 * p0[2L] + 2 * t * (1 - t) * ctrl[2L] + t^2 * p1[2L])
}
