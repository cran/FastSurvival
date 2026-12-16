#' Check information fractions
#'
#' The code is taken from DesignComplexSurvival 0.4.0, which has the
#' same author; only the names of the exported functions that it calls
#' and of the options are changed (tools/dcs_port/check_port.py checks
#' this).
#'
#' @param x Value to check.
#' @return \code{TRUE} invisibly; an error otherwise.
#' @noRd
.check_info_frac <- function(x) {
  if (!is.numeric(x) || length(x) < 1L || anyNA(x) || any(x <= 0) ||
      any(x > 1 + 1e-12) || (length(x) > 1L && any(diff(x) <= 0)) ||
      abs(x[length(x)] - 1) > 1e-10) {
    stop("'info.frac' must be strictly increasing, positive and end at 1.",
         call. = FALSE)
  }
  invisible(TRUE)
}
