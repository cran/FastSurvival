#' Print the Graph of a Graphical Multiple Testing Procedure
#'
#' @description
#' Prints the initial weights and the transition matrix of a
#' \code{\link{graph_fast}} object.
#'
#' @param x An object of class \code{"graph_fast"}.
#' @param digits Number of significant digits.
#' @param ... Not used.
#'
#' @return \code{x}, invisibly.
#'
#' @examples
#' print(graph_fast(c(PFS = 0.8, OS = 0.2), matrix(c(0, 1, 1, 0), 2)))
#'
#' @export
print.graph_fast <- function(x, digits = 4, ...) {
  m <- length(x$weights)
  cat(sprintf("Graph of %d hypothes%s (total initial weight %s)\n", m,
              if (m == 1L) "is" else "es", format(sum(x$weights), digits = digits)))
  cat("Initial weights:\n")
  print(signif(x$weights, digits))
  cat("Transition matrix:\n")
  print(signif(x$transition, digits))
  invisible(x)
}
