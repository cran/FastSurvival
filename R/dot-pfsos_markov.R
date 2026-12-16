#' Constant hazards of the illness-death model for one group
#'
#' Finds \code{h01}, \code{h02} and \code{h12} of the illness-death model
#' with constant hazards from the medians of PFS and OS and either
#' \code{h12} or the Pearson correlation \code{corr} of PFS and OS (see the
#' Details of \code{\link{pfsos_fast}}).
#'
#' @param median.pfs,median.os Medians of PFS and OS of the group.
#' @param corr Pearson correlation of PFS and OS, or \code{NULL}.
#' @param h12 Hazard of death after progression, or \code{NULL}.
#' @return Named numeric vector as \code{.pfsos_fleischer()}.
#' @noRd
.pfsos_markov <- function(median.pfs, median.os, corr = NULL, h12 = NULL) {
  if (!is.finite(median.pfs) || !is.finite(median.os) || median.pfs <= 0 ||
      median.os <= 0) {
    stop("The medians must be positive and finite.", call. = FALSE)
  }
  if (median.os < median.pfs) {
    stop("'median.os' must not be smaller than 'median.pfs'.", call. = FALSE)
  }
  lam <- log(2) / median.pfs
  m <- median.os
  a <- max(0.5 - exp(-lam * m), 0)
  # S_OS(m) = exp(-lam m) + h01 g(h12), with g(h) the integral over (0, m) of
  # exp(-lam u - h (m - u)), written with expm1() for h near lam
  g <- function(h) {
    x <- (lam - h) * m
    exp(-lam * m) * m * (if (x == 0) 1 else expm1(x) / x)
  }
  rho <- function(h, h01) {
    p <- h01 / lam
    (1 / lam) / sqrt(1 / lam^2 + (2 * p - p^2) / h^2)
  }
  if (!is.null(h12)) {
    if (!is.finite(h12) || h12 <= 0) {
      stop("'h12' must be positive and finite.", call. = FALSE)
    }
    h01 <- a / g(h12)
    if (h01 > lam * (1 + 1e-12)) {
      stop(sprintf(paste0("No illness-death model with constant hazards has the medians %g ",
                          "and %g and h12 = %g (h02 would be negative); a smaller h12 is ",
                          "needed."), median.pfs, median.os, h12), call. = FALSE)
    }
    h01 <- min(h01, lam)
  } else {
    if (!is.finite(corr) || corr <= 0 || corr > 1) {
      stop("'corr' must be in (0, 1].", call. = FALSE)
    }
    if (!(a > 0)) {
      stop("'corr' needs 'median.os' larger than 'median.pfs'.", call. = FALSE)
    }
    # h12 at which h02 = 0: g is decreasing from (1 - exp(-lam m)) / lam > a / lam
    hi <- lam
    while (g(hi) > a / lam) {
      hi <- 2 * hi
    }
    h_max <- stats::uniroot(function(h) g(h) - a / lam, c(0, hi),
                            f.lower = g(0) - a / lam, tol = 1e-14 * hi)$root
    r_max <- rho(h_max, lam)
    if (corr > r_max) {
      stop(sprintf(paste0("'corr' must be at most %.6g for the medians %g and %g (the ",
                          "correlation when no death occurs before progression)."),
                   r_max, median.pfs, median.os), call. = FALSE)
    }
    h12 <- if (corr == r_max) {
      h_max
    } else {
      stats::uniroot(function(h) rho(h, min(a / g(h), lam)) - corr, c(0, h_max),
                     f.lower = -corr, f.upper = r_max - corr, tol = 1e-14 * h_max)$root
    }
    h01 <- min(a / g(h12), lam)
  }
  c(median.pfs = median.pfs, median.os = median.os, h01 = h01, h02 = lam - h01,
    h12 = h12, corr = rho(h12, h01), prob.progression = h01 / lam)
}
