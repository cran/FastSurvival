#' Numeric vectors per group and subgroup cell
#'
#' Checks an argument given as numeric vectors per group and subgroup cell
#' (as the piecewise hazards of \code{\link{simdata_fast}}) and puts it in the
#' form used by \code{.tree_map()}: a numeric vector (all groups), or a list
#' with one element per group, each a numeric vector or a list with one
#' numeric vector per subgroup cell.
#'
#' @param x A numeric vector, or a list with one element per group (a numeric
#'   vector or a list of numeric vectors).
#' @param name Argument name for messages.
#' @return \code{x} in the form described above.
#' @noRd
.tree_vectors <- function(x, name) {
  bad <- function() {
    stop(sprintf(paste0("'%s' must be a numeric vector, or a list with one element per ",
                        "group, each a numeric vector or a list of numeric vectors (one ",
                        "per subgroup cell)."), name), call. = FALSE)
  }
  vec <- function(v) is.numeric(v) && length(v) > 0L && !anyNA(v)
  if (!is.list(x)) {
    if (!vec(x)) {
      bad()
    }
    return(as.numeric(x))
  }
  if (length(x) == 0L) {
    bad()
  }
  lapply(x, function(e) {
    if (vec(e)) {
      return(as.numeric(e))
    }
    if (is.list(e) && length(e) > 0L && all(vapply(e, vec, logical(1)))) {
      return(lapply(e, as.numeric))
    }
    bad()
  })
}
