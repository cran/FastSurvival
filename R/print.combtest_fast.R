#' Print the Results of a Closed Combination Test
#'
#' @description
#' Prints the probabilities of rejecting each hypothesis, at least one and
#' all of them, estimated by \code{\link{combtest_fast}}, with their Monte
#' Carlo standard errors, after the combination test, the intersection test,
#' the weights, the information fractions, and the bounds (the critical values
#' for the Fisher combination test).
#'
#' @param x An object of class \code{"combtest_fast"}.
#' @param digits Number of significant digits.
#' @param ... Not used.
#'
#' @return \code{x}, invisibly.
#'
#' @examples
#' z <- data.frame(sim = rep(1:4, each = 2), look = rep(1:2, 4),
#'                 logrank.z = c(-2.9, -3.1, -1.0, -2.4, 0.3, -0.2, -1.8, -2.6))
#' print(combtest_fast(list(H1 = z, H2 = z), bounds = c(2.8, 2.0),
#'                     weights = c(1, 1), increments = FALSE))
#'
#' @export
print.combtest_fast <- function(x, digits = 4, ...) {
  nlook <- length(x$bounds)
  fisher <- identical(x$combination, "fisher")
  cat(sprintf(paste0("Closed %s combination test (%s intersection tests) applied to %d ",
                     "simulated trial%s with %d look%s\n"),
              if (fisher) "Fisher" else "inverse normal", x$intersection, x$nsim,
              if (x$nsim == 1L) "" else "s", nlook, if (nlook == 1L) "" else "s"))
  fmt <- function(v) paste(format(signif(v, digits)), collapse = ", ")
  cat(sprintf("Weights: %s\n", fmt(x$weights)))
  cat(sprintf("Information fractions: %s\n", fmt(x$info.frac)))
  cat(sprintf("%s: %s\n", if (fisher) "Critical values" else "Bounds", fmt(x$bounds)))
  s <- x$summary
  s$probability <- signif(s$probability, digits)
  s$se <- signif(s$se, digits)
  print(s, row.names = FALSE)
  invisible(x)
}
