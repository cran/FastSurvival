#' One Hypothesis per Arm of the Output of pairwise_fast()
#'
#' The output of \code{pairwise_fast()} holds the comparisons of all the
#' experimental arms with the control, one value of the column \code{arm}
#' each. This internal function splits such data into one element per arm, so
#' that \code{graphtest_fast()} and \code{combtest_fast()} take them as one
#' hypothesis per comparison (for example in
#' \code{pairwise_fast(...) |> combtest_fast(...)}). A data frame with two or
#' more arms becomes a list named by the arms (\code{"2"}, \code{"3"}); in a
#' named list, an element with two or more arms is replaced by its arms, named
#' \code{"<name>.<arm>"}. Other data are returned unchanged.
#'
#' @param data A data frame or a list of data frames.
#'
#' @return \code{data}, or a list with the arms in the increasing order of
#'   \code{arm} (the rows of each arm in their order in \code{data}).
#'
#' @noRd
.split_arms <- function(data) {
  several <- function(d) {
    is.data.frame(d) && "arm" %in% names(d) && length(unique(d$arm)) > 1L
  }
  by_arm <- function(d) {
    arms <- sort(unique(d$arm))
    out <- lapply(arms, function(a) d[d$arm == a, , drop = FALSE])
    names(out) <- as.character(arms)
    out
  }
  if (is.data.frame(data)) {
    return(if (several(data)) by_arm(data) else data)
  }
  if (!is.list(data) || is.null(names(data)) ||
      !any(vapply(data, several, logical(1)))) {
    return(data)
  }
  out <- list()
  for (nm in names(data)) {
    if (several(data[[nm]])) {
      s <- by_arm(data[[nm]])
      names(s) <- paste(nm, names(s), sep = ".")
      out <- c(out, s)
    } else {
      out[nm] <- list(data[[nm]])
    }
  }
  out
}
