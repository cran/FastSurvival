#' Positions of the labels of the arrows of a diagram
#'
#' Places the label of each arrow on the arrow, at the first of the fractions
#' 0.5, 0.4, 0.6, 0.3, 0.7, 0.25, 0.75, 0.2 and 0.8 of its length at which
#' the box of the label overlaps no shape and no label placed before, and
#' no point of another arrow is in the box or within 1.5 line heights of it;
#' when there is no such place, at the one with the fewest overlaps with
#' shapes and labels and then with the fewest points of other arrows. The
#' sizes of the labels are those on the current plot. Used by the plots of
#' \code{graph_fast()}, \code{graphtest_fast()} and
#' \code{statediagram_fast()}.
#'
#' @param paths A list of arrows, each a list with the coordinates \code{x}
#'   and \code{y} (\code{.arrow_path()}).
#' @param labels The labels, one per arrow.
#' @param cex Size of the labels.
#' @param rects \code{NULL}, or a matrix with the columns \code{xleft},
#'   \code{ybottom}, \code{xright} and \code{ytop} of rectangular shapes.
#' @param circles \code{NULL}, or a matrix with the columns \code{x},
#'   \code{y} and \code{r} of circular shapes.
#' @return A matrix with one row per arrow and the columns \code{x} and
#'   \code{y} (the center of the label) and \code{w} and \code{h} (the width
#'   and the height of its box).
#' @noRd
.place_labels <- function(paths, labels, cex, rects = NULL, circles = NULL) {
  out <- matrix(NA_real_, length(paths), 4L,
                dimnames = list(NULL, c("x", "y", "w", "h")))
  placed <- if (is.null(rects)) matrix(numeric(0), 0L, 4L) else
    matrix(as.numeric(rects), ncol = 4L)
  circ <- if (is.null(circles)) matrix(numeric(0), 0L, 3L) else
    matrix(as.numeric(circles), ncol = 3L)
  pad_x <- 0.4 * graphics::strwidth("0", cex = cex)
  pad_y <- 0.4 * graphics::strheight("0", cex = cex)
  # margin between a label and the other arrows
  m <- 1.5 * graphics::strheight("0", cex = cex)
  for (i in seq_along(paths)) {
    p <- paths[[i]]
    w <- graphics::strwidth(labels[i], cex = cex) + 2 * pad_x
    h <- graphics::strheight(labels[i], cex = cex) + 2 * pad_y
    s <- c(0, cumsum(sqrt(diff(p$x)^2 + diff(p$y)^2)))
    # the points of the other arrows
    ox <- unlist(lapply(paths[-i], `[[`, "x"))
    oy <- unlist(lapply(paths[-i], `[[`, "y"))
    pos <- NULL
    best <- Inf
    for (f in c(0.5, 0.4, 0.6, 0.3, 0.7, 0.25, 0.75, 0.2, 0.8)) {
      k <- which.min(abs(s - f * s[length(s)]))
      xl <- p$x[k] - w / 2
      xr <- p$x[k] + w / 2
      yb <- p$y[k] - h / 2
      yt <- p$y[k] + h / 2
      n_box <- sum(xl < placed[, 3L] & xr > placed[, 1L] & yb < placed[, 4L] &
                     yt > placed[, 2L])
      # a circle overlaps the box when the point of the box nearest to its
      # center is inside it
      cx <- pmin(pmax(circ[, 1L], xl), xr)
      cy <- pmin(pmax(circ[, 2L], yb), yt)
      n_circ <- sum((cx - circ[, 1L])^2 + (cy - circ[, 2L])^2 < circ[, 3L]^2)
      n_pts <- sum(ox > xl - m & ox < xr + m & oy > yb - m & oy < yt + m)
      score <- 1e6 * (n_box + n_circ) + n_pts
      if (score < best) {
        best <- score
        pos <- c(p$x[k], p$y[k])
      }
      if (score == 0) {
        break
      }
    }
    out[i, ] <- c(pos, w, h)
    placed <- rbind(placed, c(pos[1L] - w / 2, pos[2L] - h / 2,
                              pos[1L] + w / 2, pos[2L] + h / 2))
  }
  out
}
