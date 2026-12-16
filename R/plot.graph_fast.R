#' Plot the Graph of a Graphical Multiple Testing Procedure
#'
#' @description
#' Draws the graph of a \code{\link{graph_fast}} object: each hypothesis as a
#' circle with its name and its initial weight (or, with \code{alpha}, its
#' initial local level \code{alpha * w_i}), and each transition with a
#' positive weight \code{g_ij} as an arrow from \code{H_i} to \code{H_j} with
#' its weight, as in the figures of Bretz et al. (2009).
#'
#' @details
#' By default the hypotheses are placed on a circle, clockwise from the
#' upper left (two hypotheses side by side). Any other placement is given by
#' \code{layout}. When two hypotheses pass levels to each other, the two
#' arrows are bent apart; the other arrows are straight. The weight of an
#' arrow is written on it, moved along the arrow when it would overlap a
#' circle or another weight. The text in the circles is made smaller when
#' it does not fit. The plot uses base graphics, so that it can be combined
#' with \code{par()}, \code{layout()} and the graphics devices as usual.
#'
#' @param x An object of class \code{"graph_fast"}.
#' @param alpha \code{NULL} (default) to show the initial weights, or the
#'   one-sided familywise error rate to show the initial local levels.
#' @param layout \code{NULL} (default) for positions on a circle, or a
#'   numeric matrix (or data frame) with one row per hypothesis and two
#'   columns, the x and y coordinates; rows named by the hypotheses are taken
#'   by name, other rows in the order of the hypotheses.
#' @param radius Radius of the circles in the units of \code{layout}.
#'   Defaults to 0.22 times the smallest distance between two hypotheses
#'   (0.4 for one hypothesis).
#' @param digits Number of significant digits of the weights.
#' @param cex Size of the text.
#' @param ... Further arguments of \code{plot()}, such as \code{main} or
#'   \code{xlab}.
#'
#' @return A list, invisibly, with the data frames \code{nodes} (one row per
#'   hypothesis: \code{hypothesis}, the center \code{x} and \code{y},
#'   \code{radius}, \code{weight} and \code{level}, the initial local level or
#'   \code{NA}) and \code{edges} (one row per arrow: \code{from}, \code{to},
#'   \code{weight}, \code{curved}, the start \code{x0}, \code{y0} and the end
#'   \code{x1}, \code{y1} on the circles, and the position \code{label.x},
#'   \code{label.y} of the weight).
#'
#' @references
#' Bretz F, Maurer W, Brannath W, Posch M (2009). A graphical approach to
#' sequentially rejective multiple test procedures. Statistics in Medicine
#' 28:586-604.
#'
#' @seealso \code{\link{graph_fast}}, \code{\link{plot.graphtest_fast}}
#'
#' @examples
#' # PFS and OS with weights 0.8 and 0.2 and full recycling
#' g <- graph_fast(c(PFS = 0.8, OS = 0.2), matrix(c(0, 1, 1, 0), 2))
#' plot(g)
#' plot(g, alpha = 0.025)
#'
#' # Two experimental arms on PFS and OS, with PFS above OS
#' g4 <- graph_fast(c(0.5, 0.5, 0, 0),
#'                  rbind(c(0, 0, 1, 0), c(0, 0, 0, 1), c(0, 1, 0, 0),
#'                        c(1, 0, 0, 0)),
#'                  names = c("PFS_A", "PFS_B", "OS_A", "OS_B"))
#' xy <- rbind(PFS_A = c(0, 1), PFS_B = c(2, 1), OS_A = c(0, 0), OS_B = c(2, 0))
#' plot(g4, layout = xy)
#'
#' # With the native pipe
#' graph_fast(c(H1 = 0.5, H2 = 0.5, H3 = 0),
#'            rbind(c(0, 0.5, 0.5), c(0.5, 0, 0.5), c(0, 1, 0))) |>
#'   plot()
#'
#' @export
plot.graph_fast <- function(x, alpha = NULL, layout = NULL, radius = NULL,
                            digits = 3, cex = 1, ...) {
  if (!is.null(alpha)) {
    .check_prob(alpha, "alpha")
  }
  .draw_graph(x, alpha = alpha, prob = NULL, layout = layout, radius = radius,
              digits = digits, cex = cex, dots = list(...))
}
