#' Apply a function to the values of each group and subgroup cell
#'
#' Applies \code{f} to the values of each group (and subgroup cell) of the
#' arguments in \code{args}, each in the form of \code{.tree_numbers()} or
#' \code{.tree_vectors()}. A value that is not a list is used for all groups
#' and cells. Lists must have the same number of groups and, within a group,
#' of cells.
#'
#' @param f Function called with the values of one group (or cell) as named
#'   arguments.
#' @param args Named list of arguments.
#' @return The values of \code{f}, each wrapped in a list of class
#'   \code{"fs_leaf"}, in a list with the structure of the arguments (a single
#'   wrapped value when no argument is a list).
#' @noRd
.tree_map <- function(f, args) {
  node <- vapply(args, is.list, logical(1))
  if (!any(node)) {
    return(structure(list(do.call(f, args)), class = "fs_leaf"))
  }
  n <- unique(lengths(args[node]))
  if (length(n) != 1L) {
    stop(paste0("The arguments must have the same number of groups and, within a group, ",
                "the same number of subgroup cells."), call. = FALSE)
  }
  lapply(seq_len(n), function(i) {
    .tree_map(f, lapply(args, function(a) if (is.list(a)) a[[i]] else a))
  })
}
