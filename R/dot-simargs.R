#' Arguments of simdata_fast() with their details
#'
#' @param args Named list of arguments of \code{\link{simdata_fast}}.
#' @param details Data frame with the details of each group and cell.
#' @param from Label of the call that gave the arguments, for
#'   \code{print()}.
#' @return \code{args} with the attributes \code{"details"} and
#'   \code{"from"} and the class \code{"simargs_fast"}.
#' @noRd
.simargs <- function(args, details, from) {
  structure(args, details = details, from = from, class = "simargs_fast")
}
