#' Pick one value of each group and subgroup cell
#'
#' @param tree Value of \code{.tree_map()}.
#' @param nm Name of the element of the values of \code{f} to pick.
#' @return The element \code{nm} of each value, with the structure of
#'   \code{tree} (lists of groups and cells).
#' @noRd
.tree_pick <- function(tree, nm) {
  if (inherits(tree, "fs_leaf")) {
    return(tree[[1L]][[nm]])
  }
  lapply(tree, .tree_pick, nm = nm)
}
