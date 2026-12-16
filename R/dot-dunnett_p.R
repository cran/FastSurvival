#' Upper tail of the maximum of correlated standard normal variables
#'
#' For each simulated trial, the probability that the maximum of the
#' standard normal variables of the selected hypotheses exceeds \code{c}, when
#' the correlation of the variables of hypotheses i and j is
#' \code{lambda[i] * lambda[j]} (the correlation of Dunnett (1955) for
#' comparisons with a shared control). With \code{X_i = lambda_i U +
#' sqrt(1 - lambda_i^2) E_i} for independent standard normal \code{U} and
#' \code{E_i}, the probability is the integral over \code{U} of
#' \code{1 - prod_i pnorm((c - lambda_i u) / sqrt(1 - lambda_i^2))}, computed
#' with the Gauss-Hermite rule \code{gh} (128 points give errors below 1e-12
#' for allocation ratios up to 3, tools/combtest/dunnett_check.py). The
#' product is summed on the log scale and the complement taken by
#' \code{expm1()}, so that small probabilities keep their relative accuracy.
#' A probability above 0.5 is instead computed as \code{1 - F} from the
#' integral \code{F} of the product, so that it never exceeds 1: the weights
#' add up to 1 only up to rounding (in a way that depends on the linear
#' algebra library), and for a very small \code{c} the sum of the complements
#' could exceed 1, which would make \code{qnorm()} return \code{NaN} (found by
#' inst/validation/validate_adapt.R). With one selected hypothesis the
#' probability is \code{pnorm(c, lower.tail = FALSE)}.
#'
#' To save time, only the trials with another number of selected hypotheses
#' than one are integrated, the matrix of \code{pnorm(log.p = TRUE)} is
#' computed once for each distinct value of \code{lambda} (and dropped after
#' its last hypothesis) but added for each hypothesis in their order as
#' before, the factor \code{sel[, j]} is not multiplied when the hypothesis
#' is selected in all these trials, and \code{-expm1()} is computed only for
#' the trials whose probability is computed from it. Each trial thus gets
#' the same arithmetic as when every term is computed for every trial, and
#' the values do not change (with a matrix-vector product that sums each
#' row in the same order whatever the other rows, as the reference BLAS of
#' R; tools/combtest/dunnett_same_values.py and dunnett_same_values.R).
#'
#' With \code{lp_get}, the matrix of \code{pnorm(log.p = TRUE)} of a ratio is
#' taken from the matrices that \code{\link{combtest_fast}} computes once per
#' look for each hypothesis whose statistic can be the threshold
#' (\code{.dunnett_lp()}), instead of being computed again for each
#' intersection. Its elements are computed from the same numbers by the same
#' operations, so that the values do not change
#' (tools/combtest/shared_same_values.R).
#'
#' @param c Thresholds, one per simulated trial.
#' @param lambda Factors of the correlations, one per hypothesis (below 1).
#' @param sel Logical matrix with one row per simulated trial and one column
#'   per hypothesis: the hypotheses whose variables enter the maximum (at
#'   least one per row).
#' @param gh Gauss-Hermite rule from \code{.gauss_hermite()}.
#' @param lp_get \code{NULL}, or a function of a factor \code{lambda} and the
#'   positions of trials in \code{c} that returns the matrix of
#'   \code{pnorm((c - lambda * gh$x) / sqrt(1 - lambda^2), log.p = TRUE)} of
#'   these trials (one row per trial and one column per point of the rule).
#' @return The probabilities, one per simulated trial.
#' @noRd
.dunnett_p <- function(c, lambda, sel, gh, lp_get = NULL) {
  one <- rowSums(sel) == 1L
  out <- numeric(length(c))
  out[one] <- stats::pnorm(c[one], lower.tail = FALSE)
  multi <- !one
  if (!any(multi)) {
    return(out)
  }
  cm <- c[multi]
  sm <- sel[multi, , drop = FALSE]
  n <- length(cm)
  q <- length(gh$x)
  hit <- colSums(sm) > 0L
  ul <- unique(lambda[hit])
  id <- match(lambda, ul)
  last <- vapply(seq_along(ul), function(u) max(which(hit & id == u)), integer(1))
  lp <- vector("list", length(ul))
  acc <- matrix(0, n, q)
  for (j in which(hit)) {
    u <- id[j]
    if (is.null(lp[[u]])) {
      if (is.null(lp_get)) {
        s <- sqrt(1 - lambda[j]^2)
        arg <- (cm - rep(lambda[j] * gh$x, each = n)) / s
        dim(arg) <- c(n, q)
        lp[[u]] <- stats::pnorm(arg, log.p = TRUE)
      } else {
        lp[[u]] <- lp_get(lambda[j], which(multi))
      }
    }
    acc <- if (all(sm[, j])) acc + lp[[u]] else acc + sm[, j] * lp[[u]]
    if (j == last[u]) {
      lp[u] <- list(NULL)
    }
  }
  low <- as.vector(exp(acc) %*% gh$w)
  big <- low < 0.5
  res <- 1 - low
  if (!all(big)) {
    res[!big] <- as.vector(-expm1(acc[!big, , drop = FALSE]) %*% gh$w)
  }
  out[multi] <- res
  out
}
