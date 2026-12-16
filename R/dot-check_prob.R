#' Check a probability strictly between 0 and 1
#'
#' The code is taken from DesignComplexSurvival 0.4.0, which has the
#' same author; only the names of the exported functions that it calls
#' and of the options are changed (tools/dcs_port/check_port.py checks
#' this).
#'
#' @param x Value to check.
#' @param name Argument name for messages.
#' @return \code{TRUE} invisibly; an error otherwise.
#' @noRd
.check_prob <- function(x, name) {
  if (!is.numeric(x) || length(x) != 1L || is.na(x) || x <= 0 || x >= 1) {
    stop(sprintf("'%s' must be a number between 0 and 1.", name), call. = FALSE)
  }
  invisible(TRUE)
}
