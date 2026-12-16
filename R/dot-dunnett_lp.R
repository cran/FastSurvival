#' Matrices of the Dunnett probabilities shared by the intersections
#'
#' At one look, the threshold of the Dunnett probability of an intersection
#' (\code{.dunnett_p()}) is the largest statistic of its selected hypotheses,
#' that is, the statistic of one hypothesis. For each factor \code{lambda},
#' the matrix of \code{pnorm((z - lambda * gh$x) / sqrt(1 - lambda^2),
#' log.p = TRUE)} is therefore computed once, for every selected hypothesis
#' of every trial, the first time it is needed, and each intersection takes
#' the rows of its thresholds. The elements are computed from the same
#' numbers by the same operations as in \code{.dunnett_p()}, so that the
#' values do not change.
#'
#' @param z Matrix of the stage-wise statistics at the look, one row per
#'   simulated trial and one column per hypothesis.
#' @param sel Logical matrix of the same shape: the selected hypotheses.
#' @param lambda Factors of the correlations, one per hypothesis.
#' @param gh Gauss-Hermite rule from \code{.gauss_hermite()}.
#' @return A function of a factor \code{lam}, the rows of trials and, for
#'   each, the column of a selected hypothesis, that returns the matrix of
#'   these trials (one row per trial and one column per point of the rule).
#' @noRd
.dunnett_lp <- function(z, sel, lambda, gh) {
  pos <- matrix(NA_integer_, nrow(z), ncol(z))
  pos[sel] <- seq_len(sum(sel))
  zv <- z[sel]
  q <- length(gh$x)
  ul <- unique(lambda)
  mats <- vector("list", length(ul))
  function(lam, rows, top) {
    u <- match(lam, ul)
    if (is.null(mats[[u]])) {
      s <- sqrt(1 - lam^2)
      arg <- (zv - rep(lam * gh$x, each = length(zv))) / s
      dim(arg) <- c(length(zv), q)
      mats[[u]] <<- stats::pnorm(arg, log.p = TRUE)
    }
    mats[[u]][pos[cbind(rows, top)], , drop = FALSE]
  }
}
