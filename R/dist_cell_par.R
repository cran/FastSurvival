#' Shape and scale of the survival distribution per subgroup cell
#'
#' Resolves \code{e.shape} and \code{e.scale} (or \code{d.shape} and
#' \code{d.scale} of the dropout) of one group of \code{simdata_fast()} into
#' one \code{c(shape, scale)} pair per subgroup cell. A list holds one element
#' per cell; anything else is shared by the cells. For the exponential
#' distribution (\code{code = 0}) the pairs are \code{c(1, 1)} and are not
#' used.
#'
#' @param shape_grp,scale_grp The \code{e.shape} and \code{e.scale} (or
#'   \code{d.shape} and \code{d.scale}) of the group.
#' @param n_cell Number of subgroup cells (1 without subgroups).
#' @param code Distribution code: 0 exponential, 1 Weibull, 2 lognormal,
#'   3 log-logistic.
#' @param prefix \code{"e"} (default) for the survival times or \code{"d"}
#'   for the dropout, used in the error messages.
#' @return A list of \code{n_cell} numeric vectors of length two.
#' @noRd
dist_cell_par <- function(shape_grp, scale_grp, n_cell, code, prefix = "e") {
  if (code == 0L) return(rep(list(c(1, 1)), n_cell))
  pick <- function(x, cc, nm) {
    if (is.list(x)) {
      if (length(x) != n_cell) {
        stop("A per-cell list for '", nm, "' must have one element per ",
             "subgroup cell (", n_cell, " here) but has ", length(x),
             if (n_cell == 1L) "; per-cell values require 'prevalence'" else "",
             ".")
      }
      x <- x[[cc]]
    }
    if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x <= 0) {
      stop("Each '", nm, "' value must be a single positive number")
    }
    as.numeric(x)
  }
  lapply(seq_len(n_cell), function(cc) {
    c(pick(shape_grp, cc, paste0(prefix, ".shape")),
      pick(scale_grp, cc, paste0(prefix, ".scale")))
  })
}
