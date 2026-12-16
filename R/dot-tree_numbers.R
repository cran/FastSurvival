#' Numbers per group and subgroup cell
#'
#' Checks an argument given as numbers per group and subgroup cell and puts it
#' in the form used by \code{.tree_map()}: a single number (all groups), or a
#' list with one element per group, each a number or a list with one number
#' per subgroup cell.
#'
#' @param x A number, a numeric vector (one value per group), or a list with
#'   one element per group (a number or a list of numbers).
#' @param name Argument name for messages.
#' @return \code{x} in the form described above.
#' @noRd
.tree_numbers <- function(x, name) {
  bad <- function() {
    stop(sprintf(paste0("'%s' must be numbers (one per group), or a list with one element ",
                        "per group, each a number or a list of numbers (one per subgroup ",
                        "cell)."), name), call. = FALSE)
  }
  num1 <- function(v) is.numeric(v) && length(v) == 1L && !is.na(v)
  if (!is.list(x)) {
    if (!is.numeric(x) || length(x) == 0L || anyNA(x)) {
      bad()
    }
    return(if (length(x) == 1L) as.numeric(x) else as.list(as.numeric(x)))
  }
  if (length(x) == 0L) {
    bad()
  }
  lapply(x, function(e) {
    if (num1(e)) {
      return(as.numeric(e))
    }
    if (is.list(e) && length(e) > 0L && all(vapply(e, num1, logical(1)))) {
      return(lapply(e, as.numeric))
    }
    bad()
  })
}
