#' Arguments of a plot with the defaults replaced by those given
#'
#' The code is taken from DesignComplexSurvival 0.4.0, which has the
#' same author; only the names of the exported functions that it calls
#' and of the options are changed (tools/dcs_port/check_port.py checks
#' this).
#'
#' @param defaults Named list of the default arguments of \code{plot()}.
#' @param dots Named list of the arguments given in \code{...}.
#' @return The list \code{defaults} with the elements of \code{dots} replacing
#'   or added to those of the same name.
#' @noRd
.plot_args <- function(defaults, dots) {
  defaults[names(dots)] <- dots
  defaults
}
