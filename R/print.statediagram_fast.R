#' Print the States and Transitions of the Data Generation
#'
#' @description
#' Prints the states, the transitions of each group with the arguments and
#' values that give them, and the notes of a
#' \code{\link{statediagram_fast}} object.
#'
#' @param x An object of class \code{"statediagram_fast"}.
#' @param digits Number of significant digits of the values.
#' @param ... Not used.
#'
#' @return \code{x}, invisibly.
#'
#' @examples
#' print(statediagram_fast(list(n = c(150, 150), h01.median = list(6, 9),
#'                              h02.median = list(20, 24))))
#'
#' @export
print.statediagram_fast <- function(x, digits = 4, ...) {
  cat(sprintf("States and transitions of the %s (%d group%s%s%s)\n",
              if (x$model == "single") "single endpoint" else "illness-death model",
              x$groups, if (x$groups == 1L) "" else "s",
              if (x$cells > 1L) sprintf(", %d subgroup cells", x$cells) else "",
              if (x$stage > 0) sprintf(", stage %d of adapt_fast()", x$stage) else ""))
  cat("States:\n")
  print(x$states, row.names = FALSE)
  cols <- c("cell", "from", "to", "argument", "value", "start", "end", "clock")
  if (x$cells == 1L) {
    cols <- cols[-1L]
  }
  for (g in seq_len(x$groups)) {
    cat(sprintf("Group %d:\n", g))
    tr <- x$transitions[x$transitions$group == g, cols, drop = FALSE]
    if (nrow(tr) == 0L) {
      cat("  (no transitions)\n")
    } else {
      tr$value <- signif(tr$value, digits)
      print(tr, row.names = FALSE)
    }
    nt <- x$notes$note[x$notes$group == g]
    if (length(nt) > 0L) {
      cat(paste0("  ", nt, "\n"), sep = "")
    }
  }
  invisible(x)
}
