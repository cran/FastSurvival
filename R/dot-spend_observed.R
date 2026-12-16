#' Alpha spent at the observed information
#'
#' Cumulative alpha spent at looks with observed information, for
#' \code{gsbound_fast(info = )} and \code{graphtest_fast(info.type =
#' "observed")}. At an interim look the spending function is evaluated at
#' \code{min(info / info.max, 1)}, so that an interim look with at least the
#' maximum information spends all of \code{alpha} (the later looks then
#' spend nothing); at the final look all of \code{alpha} is spent. With
#' \code{sf.eff = "user"}, \code{param.eff} holds the cumulative
#' proportions of \code{alpha} at the looks and \code{info.max} is not used.
#'
#' @param info Matrix of the observed information, one row per trial and
#'   one column per look (\code{NA} for a look that was not reached).
#' @param info.max Maximum (planned) information.
#' @param alpha Total alpha.
#' @param sf.eff,param.eff Spending function and its parameter (see
#'   \code{\link{gsspend_fast}}).
#' @param final Whether the last column is the final look.
#' @return Matrix of the dimensions of \code{info} with the cumulative alpha.
#' @noRd
.spend_observed <- function(info, info.max, alpha, sf.eff, param.eff, final) {
  n <- nrow(info)
  k <- ncol(info)
  if (identical(sf.eff, "user")) {
    a <- gsspend_fast(seq_len(k) / k, alpha, "user", param.eff)
    a <- matrix(a, n, k, byrow = TRUE)
  } else {
    tt <- pmin(info / info.max, 1)
    tt[is.na(tt)] <- 0
    a <- matrix(gsspend_fast(as.vector(tt), alpha, sf.eff, param.eff), n, k)
    # all of alpha at t = 1 exactly (not up to rounding), so that the later
    # looks spend nothing
    a[tt >= 1] <- alpha
  }
  if (final) {
    a[, k] <- alpha
  }
  a
}
