#' Bounds of a group sequential design (computation)
#'
#' The computation of \code{\link{gsbound_fast}}: efficacy bounds by alpha
#' spending and fixed or beta-spending futility bounds, with the arguments and
#' the value (a data frame without a class) of \code{gsbound_fast()}.
#'
#' The code is taken from \code{gs_bounds()} of DesignComplexSurvival 0.4.0,
#' which has the same author; only the names of the exported functions that
#' it calls are changed (tools/dcs_port/check_port.py checks this).
#'
#' @inheritParams gsbound_fast
#' @return A data frame with one row per look (see \code{\link{gsbound_fast}}).
#' @noRd
.gs_bounds <- function(info.frac, alpha = 0.025, sf.eff = "OF", param.eff = NULL,
                      futility = c("none", "fixed", "beta"), fut.bound = NULL,
                      sf.fut = "OF", param.fut = NULL, beta = 0.1,
                      binding = FALSE, mean = NULL, corr = NULL,
                      sigma.alt = NULL) {
  futility <- match.arg(futility)
  .check_info_frac(info.frac)
  .check_prob(alpha, "alpha")
  if (!is.logical(binding) || length(binding) != 1L || is.na(binding)) {
    stop("'binding' must be TRUE or FALSE.", call. = FALSE)
  }
  k_max <- length(info.frac)
  if (is.null(corr)) {
    corr <- sqrt(outer(info.frac, info.frac, pmin) / outer(info.frac, info.frac, pmax))
  }
  .check_sigma(corr, k_max, "corr")
  a_cum <- gsspend_fast(info.frac, alpha, sf.eff, param.eff)
  a_inc <- diff(c(0, a_cum))
  lower <- rep(-Inf, k_max)
  upper <- rep(Inf, k_max)
  b_cum <- rep(NA_real_, k_max)
  if (futility == "fixed") {
    if (!is.numeric(fut.bound) || length(fut.bound) != k_max - 1L || anyNA(fut.bound)) {
      stop("'fut.bound' must have one value per interim look.", call. = FALSE)
    }
    lower[seq_len(k_max - 1L)] <- fut.bound
  }
  if (futility == "beta") {
    if (!is.numeric(mean) || length(mean) != k_max || anyNA(mean)) {
      stop("'mean' must have one value per look when futility = \"beta\".",
           call. = FALSE)
    }
    if (is.null(sigma.alt)) {
      sigma.alt <- corr
    }
    .check_sigma(sigma.alt, k_max, "sigma.alt")
    .check_prob(beta, "beta")
    b_cum <- gsspend_fast(info.frac, beta, sf.fut, param.fut)
  }
  b_inc <- diff(c(0, b_cum))
  for (k in seq_len(k_max)) {
    prev <- seq_len(k - 1L)
    lp <- if (binding) lower[prev] else rep(-Inf, k - 1L)
    upper[k] <- .solve_upper(k, lp, upper[prev], a_inc[k], corr)
    if (k < k_max) {
      if (futility == "beta") {
        lower[k] <- .solve_lower(k, lower[prev], upper[seq_len(k)], b_inc[k],
                                 mean, sigma.alt)
      }
      if (lower[k] > upper[k]) {
        lower[k] <- upper[k]
      }
    }
  }
  lower[k_max] <- upper[k_max]
  data.frame(look = seq_len(k_max), info.frac = info.frac, alpha.spent = a_cum,
             beta.spent = b_cum, upper = upper, lower = lower,
             nominal.p = stats::pnorm(upper, lower.tail = FALSE))
}
