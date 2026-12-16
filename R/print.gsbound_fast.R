#' Print Group Sequential Bounds
#'
#' @description
#' Prints the bounds of \code{\link{gsbound_fast}} or
#' \code{\link{simbound_fast}} with a line that says how they were obtained.
#'
#' @param x An object of class \code{"gsbound_fast"}.
#' @param digits Number of significant digits.
#' @param ... Further arguments passed to \code{print.data.frame()}.
#'
#' @return \code{x}, invisibly.
#'
#' @examples
#' print(gsbound_fast(c(0.5, 0.75, 1)))
#'
#' @export
print.gsbound_fast <- function(x, digits = 4, ...) {
  method <- attr(x, "method")
  how <- if (identical(method, "simulation")) {
    sprintf("from %d trials simulated under the null hypothesis", attr(x, "nsim"))
  } else {
    "by the normal approximation"
  }
  cat(sprintf("Group sequential bounds with %d look%s, %s\n", nrow(x),
              if (nrow(x) == 1L) "" else "s", how))
  y <- x
  attr(y, "method") <- NULL
  attr(y, "nsim") <- NULL
  class(y) <- "data.frame"
  print(y, digits = digits, row.names = FALSE, ...)
  invisible(x)
}
