#' Data frame of the values of each group and subgroup cell
#'
#' @param tree Value of \code{.tree_map()}.
#' @param to_df Function that gives a data frame from the value of \code{f}
#'   of one group or cell.
#' @return The data frames of all groups and cells, bound by rows, with the
#'   columns \code{group} and \code{cell} first (each left out when all its
#'   values are missing: values for all groups, or no subgroup cells).
#' @noRd
.tree_rows <- function(tree, to_df) {
  one <- function(t, group, cell) {
    d <- to_df(t[[1L]])
    cbind(data.frame(group = rep(group, nrow(d)), cell = rep(cell, nrow(d))), d)
  }
  if (inherits(tree, "fs_leaf")) {
    out <- one(tree, NA_integer_, NA_integer_)
  } else {
    out <- do.call(rbind, lapply(seq_along(tree), function(g) {
      e <- tree[[g]]
      if (inherits(e, "fs_leaf")) {
        return(one(e, g, NA_integer_))
      }
      do.call(rbind, lapply(seq_along(e), function(k) one(e[[k]], g, k)))
    }))
  }
  keep <- c(group = !all(is.na(out$group)), cell = !all(is.na(out$cell)))
  out <- out[, c(names(keep)[keep], setdiff(names(out), c("group", "cell"))), drop = FALSE]
  rownames(out) <- NULL
  out
}
