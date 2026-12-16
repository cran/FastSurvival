#' Hazards of the model of Fleischer et al. (2009) for one group
#'
#' @param median.pfs,median.os Medians of PFS and OS of the group.
#' @return Named numeric vector: the medians, \code{h01}, \code{h02},
#'   \code{h12} (equal to \code{h02}), the Pearson correlation \code{corr} of
#'   PFS and OS and the probability \code{prob.progression} that progression
#'   comes before death.
#' @noRd
.pfsos_fleischer <- function(median.pfs, median.os) {
  if (!is.finite(median.pfs) || !is.finite(median.os) || median.pfs <= 0 ||
      median.os <= 0) {
    stop("The medians must be positive and finite.", call. = FALSE)
  }
  if (median.os < median.pfs) {
    stop("'median.os' must not be smaller than 'median.pfs'.", call. = FALSE)
  }
  lam <- log(2) / median.pfs
  h02 <- log(2) / median.os
  h01 <- lam - h02
  c(median.pfs = median.pfs, median.os = median.os, h01 = h01, h02 = h02, h12 = h02,
    corr = h02 / lam, prob.progression = h01 / lam)
}
