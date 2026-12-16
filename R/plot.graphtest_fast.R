#' Plot the Results of a Graphical Multiple Testing Procedure
#'
#' @description
#' Draws the graph of the procedure applied by \code{\link{graphtest_fast}}
#' as \code{\link{plot.graph_fast}} does with \code{alpha}, and writes under
#' the initial local level of each hypothesis its estimated probability of
#' rejection (in blue).
#'
#' @details
#' The probabilities are those of the element \code{summary} of \code{x}.
#' The probabilities of rejecting at least one and all of the hypotheses, and
#' the Monte Carlo standard errors, are printed by
#' \code{\link{print.graphtest_fast}}.
#'
#' @param x An object of class \code{"graphtest_fast"}.
#' @inheritParams plot.graph_fast
#'
#' @return A list, invisibly, with the data frames \code{nodes} and
#'   \code{edges} of \code{\link{plot.graph_fast}}; \code{nodes} has the
#'   column \code{probability}.
#'
#' @seealso \code{\link{graphtest_fast}}, \code{\link{plot.graph_fast}}
#'
#' @examples
#' z <- data.frame(sim = 1:4, look = 1, cutoff = 1,
#'                 logrank.z = c(-2.5, -1.0, -2.3, 0.5))
#' g <- graph_fast(c(H1 = 0.5, H2 = 0.5), matrix(c(0, 1, 1, 0), 2))
#' res <- graphtest_fast(list(H1 = z, H2 = z), g, info.frac = 1)
#' plot(res)
#'
#' @export
plot.graphtest_fast <- function(x, layout = NULL, radius = NULL, digits = 3,
                                cex = 1, ...) {
  m <- length(x$graph$weights)
  # the first rows of the summary are the hypotheses, in the order of the graph
  prob <- x$summary$probability[seq_len(m)]
  .draw_graph(x$graph, alpha = x$alpha, prob = prob, layout = layout,
              radius = radius, digits = digits, cex = cex, dots = list(...))
}
