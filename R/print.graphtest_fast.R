#' Print the Results of a Graphical Multiple Testing Procedure
#'
#' @description
#' Prints the probabilities of rejecting each hypothesis, at least one and all
#' of them, and of stopping for futility, estimated by
#' \code{\link{graphtest_fast}}, with their Monte Carlo standard errors.
#'
#' @param x An object of class \code{"graphtest_fast"}.
#' @param digits Number of significant digits.
#' @param ... Not used.
#'
#' @return \code{x}, invisibly.
#'
#' @examples
#' z <- data.frame(sim = 1:4, look = 1, cutoff = 1,
#'                 logrank.z = c(-2.5, -1.0, -2.3, 0.5))
#' g <- graph_fast(c(H1 = 0.5, H2 = 0.5), matrix(c(0, 1, 1, 0), 2))
#' print(graphtest_fast(list(H1 = z, H2 = z), g, info.frac = 1))
#'
#' @export
print.graphtest_fast <- function(x, digits = 4, ...) {
  cat(sprintf("Graphical procedure applied to %d simulated trial%s (alpha %s, %s)\n",
              x$nsim, if (x$nsim == 1L) "" else "s", format(x$alpha),
              if (x$look.back) "with look back" else "current looks only"))
  s <- x$summary
  s$probability <- signif(s$probability, digits)
  s$se <- signif(s$se, digits)
  print(s, row.names = FALSE)
  n_lev <- if (identical(x$info.type, "observed")) {
    nrow(x$levels)
  } else {
    nrow(unique(x$bounds[, c("hypothesis", "level")]))
  }
  lev <- if (n_lev == 1L) "level" else "levels"
  if (identical(x$info.type, "observed")) {
    cat(sprintf("Bounds at the observed information of each trial, at %d %s\n",
                n_lev, lev))
  } else {
    cat(sprintf("Bounds computed at %d %s\n", n_lev, lev))
  }
  invisible(x)
}
