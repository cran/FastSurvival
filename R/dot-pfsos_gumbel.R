#' Gumbel copula of PFS and OS for one group
#'
#' Finds the parameter \code{theta} of the Gumbel copula of the latent times
#' of the illness-death model (\code{gumbel.theta} of \code{simdata_fast()})
#' and the marginal hazards of the latent times from the medians of PFS and
#' OS and Kendall's tau of PFS and OS (see the Details of
#' \code{\link{pfsos_fast}}).
#'
#' @param median.pfs,median.os Medians of PFS and OS of the group.
#' @param tau Kendall's tau of PFS and OS.
#' @return Named numeric vector: the medians, \code{tau}, \code{theta},
#'   \code{h01}, \code{h02}, and the probability \code{prob.progression}
#'   that progression comes before death.
#' @noRd
.pfsos_gumbel <- function(median.pfs, median.os, tau) {
  if (!is.finite(median.pfs) || !is.finite(median.os) || median.pfs <= 0 ||
      median.os <= 0) {
    stop("The medians must be positive and finite.", call. = FALSE)
  }
  if (median.os <= median.pfs) {
    stop("'median.os' must be larger than 'median.pfs' with model = \"gumbel\".",
         call. = FALSE)
  }
  r <- median.pfs / median.os
  if (!is.finite(tau) || tau >= 1 || tau < r * (1 - 1e-12)) {
    stop(sprintf(paste0("'tau' must be in [%.6g, 1) for the medians %g and %g (the ",
                        "lower end is the value for independent latent times)."),
                 r, median.pfs, median.os), call. = FALSE)
  }
  # Kendall's tau 1 - (1 - r^theta) / theta increases in theta from r at
  # theta = 1 to 1; it is at least tau at theta = 1 / (1 - tau).
  lr <- log(r)
  f <- function(th) 1 - (-expm1(th * lr)) / th - tau
  theta <- if (tau <= r) {
    1
  } else {
    hi <- 1 / (1 - tau)
    stats::uniroot(f, c(1, hi), f.lower = r - tau, f.upper = f(hi),
                   tol = 1e-14 * hi)$root
  }
  lam <- log(2) / median.pfs
  # h01 = (lam^theta - h02^theta)^(1 / theta) = lam (1 - r^theta)^(1 / theta)
  p <- -expm1(theta * lr)
  c(median.pfs = median.pfs, median.os = median.os, tau = tau, theta = theta,
    h01 = lam * p^(1 / theta), h02 = log(2) / median.os, prob.progression = p)
}
