#' Proportions of alpha spent by bounds of Haybittle-Peto type
#'
#' Computes, under the null hypothesis, the cumulative probabilities of
#' crossing the fixed interim efficacy bounds \code{qnorm(1 - p1)} by each
#' interim look, as proportions of \code{alpha}, with 1 at the last look. Used
#' by \code{gsbound_fast(sf.eff = "HP")}, which then computes the bounds with
#' \code{sf.eff = "user"} and these proportions.
#'
#' @param alpha One-sided type I error.
#' @param p1 Nominal one-sided p-value of the interim bounds (between 0 and
#'   \code{alpha}).
#' @param corr Correlation matrix of the statistics under the null
#'   hypothesis.
#' @return Nondecreasing cumulative proportions of \code{alpha}, one per look,
#'   ending at 1.
#' @noRd
.hp_props <- function(alpha, p1, corr) {
  k <- nrow(corr)
  if (!is.numeric(p1) || length(p1) != 1L || is.na(p1) || !(p1 > 0) ||
      !(p1 < alpha)) {
    stop(paste0("'param.eff' must be the nominal one-sided p-value of the interim ",
                "bounds, between 0 and 'alpha', for sf.eff = \"HP\"."), call. = FALSE)
  }
  if (k == 1L) {
    return(1)
  }
  b <- stats::qnorm(p1, lower.tail = FALSE)
  cum <- vapply(seq_len(k - 1L), function(j) {
    1 - .pmvn(rep(-Inf, j), rep(b, j), rep(0, j),
              corr[seq_len(j), seq_len(j), drop = FALSE])
  }, numeric(1))
  if (cum[k - 1L] >= alpha) {
    stop(paste0("The interim bounds of sf.eff = \"HP\" spend all of 'alpha' before ",
                "the last look; use a smaller 'param.eff'."), call. = FALSE)
  }
  c(cum / alpha, 1)
}
