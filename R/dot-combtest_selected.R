#' Hypotheses selected at the looks of a closed combination test
#'
#' Checks the argument \code{selected} of \code{combtest_fast()} and returns
#' the selection of every simulated trial, hypothesis and look. All the
#' hypotheses are selected at the first look. An element of \code{selected}
#' is a logical vector with one value per hypothesis (the same for all
#' simulated trials) or a logical matrix with one row per simulated trial and
#' one column per hypothesis; names, if any, must be those of the hypotheses
#' and are matched. One element is used for all the looks after the first,
#' and a list gives one element per look after the first. A hypothesis that
#' is not selected at a look cannot be selected at a later look.
#'
#' @param selected The argument \code{selected} of \code{combtest_fast()}.
#' @param nsim Number of simulated trials.
#' @param hyp_names Names of the hypotheses.
#' @param nlook Number of looks.
#' @return A logical array with dimensions \code{nsim}, the number of
#'   hypotheses and \code{nlook}.
#' @noRd
.combtest_selected <- function(selected, nsim, hyp_names, nlook) {
  m <- length(hyp_names)
  sel <- array(TRUE, c(nsim, m, nlook))
  if (is.null(selected)) {
    return(sel)
  }
  if (nlook < 2L) {
    stop("'selected' needs at least two looks.", call. = FALSE)
  }
  if (!is.list(selected) || is.data.frame(selected)) {
    selected <- rep(list(selected), nlook - 1L)
  }
  if (length(selected) != nlook - 1L) {
    stop(sprintf("'selected' must be a list with one element per look after the first (%d).",
                 nlook - 1L), call. = FALSE)
  }
  msg <- sprintf(paste0("Each element of 'selected' must be a logical vector with one value ",
                        "per hypothesis (%d) or a logical matrix with one row per simulated ",
                        "trial (%d) and one column per hypothesis, without missing values."),
                 m, nsim)
  for (k in seq_len(nlook - 1L)) {
    s <- selected[[k]]
    if (!is.logical(s) || anyNA(s)) {
      stop(msg, call. = FALSE)
    }
    if (is.matrix(s)) {
      if (nrow(s) != nsim || ncol(s) != m) {
        stop(msg, call. = FALSE)
      }
      nm <- colnames(s)
    } else {
      if (length(s) != m) {
        stop(msg, call. = FALSE)
      }
      nm <- names(s)
      s <- matrix(s, nsim, m, byrow = TRUE, dimnames = list(NULL, nm))
    }
    if (!is.null(nm)) {
      if (anyDuplicated(nm) > 0L || !setequal(nm, hyp_names)) {
        stop("The names of the hypotheses in 'selected' must be those of 'data'.",
             call. = FALSE)
      }
      s <- s[, hyp_names, drop = FALSE]
    }
    sel[, , k + 1L] <- s
    if (any(sel[, , k + 1L] & !sel[, , k])) {
      stop("A hypothesis that is not selected at a look cannot be selected at a later look.",
           call. = FALSE)
    }
  }
  sel
}
