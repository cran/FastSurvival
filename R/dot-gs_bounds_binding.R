#' Bounds with binding futility bounds that may stop every trial
#'
#' The computation of \code{.gs_bounds()} with \code{binding = TRUE}, look by
#' look with the same calls of \code{.solve_upper()} and
#' \code{.solve_lower()}, so that the bounds are the same whenever
#' \code{.gs_bounds()} finds them, for \code{graphtest_fast()} and
#' \code{size_fast()}. Where \code{.gs_bounds()} stops with an error because
#' the binding futility bounds leave too little probability of continuing,
#' the bounds here are:
#' \itemize{
#'   \item when the futility bound at an interim look k is not below the
#'     efficacy bound there, every trial stops at look k (it crosses the
#'     efficacy bound or falls below the futility bound), and the later
#'     looks get the efficacy bound \code{-Inf} and no futility bound;
#'   \item when the probability under the null hypothesis of continuing to
#'     look k is not larger than the alpha to spend at look k, every trial
#'     that continues to look k is rejected there: look k and the later
#'     looks get the efficacy bound \code{-Inf} and no futility bound.
#' }
#' At this level no alpha is spent at these looks beyond the probability of
#' reaching them, which is at most the alpha to spend. In the graphical
#' procedure a trial can reach such a look at this level only after its
#' statistics at the earlier looks stayed above the futility bounds while
#' the hypothesis had smaller levels, so that the test of this level has
#' already rejected (see Details of \code{graphtest_fast()}). The bounds of
#' larger levels are not larger: their probability of continuing is smaller
#' and their alpha to spend larger.
#'
#' The correlations are \code{sqrt(t_j / t_k)} of \code{info.frac}, also for
#' the beta spending (the covariance under the alternative of
#' \code{.gs_bounds()} by default).
#'
#' @param info.frac Information fractions (checked by the caller).
#' @param alpha Level (positive).
#' @param sf.eff,param.eff Alpha spending function and its parameter, or
#'   \code{"HP"} with the nominal p-value of the interim bounds.
#' @param futility \code{"fixed"} or \code{"beta"}.
#' @param fut.bound For \code{"fixed"}: the futility bounds at the interim
#'   looks (\code{-Inf} for none).
#' @param sf.fut,param.fut,beta,mean For \code{"beta"}: the beta spending
#'   function, its parameter, the total beta and the mean of the statistics
#'   under the alternative.
#' @return A list with \code{upper} and \code{lower} (one value per look;
#'   \code{lower} is \code{-Inf} where there is no futility bound and equals
#'   \code{upper} at the last look unless every trial stopped before), the
#'   cumulative \code{beta.spent} (\code{NA} for \code{"fixed"}) and
#'   \code{stop.look}, the look after which no trial continues (\code{NA}
#'   when the bounds are those of \code{.gs_bounds()}).
#' @noRd
.gs_bounds_binding <- function(info.frac, alpha, sf.eff, param.eff,
                               futility = c("fixed", "beta"), fut.bound = NULL,
                               sf.fut = "OF", param.fut = NULL, beta = 0.1, mean = NULL) {
  futility <- match.arg(futility)
  k_max <- length(info.frac)
  corr <- sqrt(outer(info.frac, info.frac, pmin) / outer(info.frac, info.frac, pmax))
  if (identical(sf.eff, "HP")) {
    param.eff <- .hp_props(alpha, param.eff, corr)
    sf.eff <- "user"
  }
  a_cum <- gsspend_fast(info.frac, alpha, sf.eff, param.eff)
  a_inc <- diff(c(0, a_cum))
  lower <- rep(-Inf, k_max)
  upper <- rep(Inf, k_max)
  b_cum <- rep(NA_real_, k_max)
  if (futility == "fixed") {
    lower[seq_len(k_max - 1L)] <- fut.bound
  } else {
    b_cum <- gsspend_fast(info.frac, beta, sf.fut, param.fut)
  }
  b_inc <- diff(c(0, b_cum))
  stop_look <- NA_integer_
  for (k in seq_len(k_max)) {
    if (!is.na(stop_look)) {
      # no trial continues to look k
      upper[k] <- -Inf
      lower[k] <- -Inf
      next
    }
    prev <- seq_len(k - 1L)
    upper[k] <- tryCatch(
      .solve_upper(k, lower[prev], upper[prev], a_inc[k], corr),
      error = function(e) {
        # every trial that continues to look k is rejected there when the
        # probability of continuing is not larger than the alpha to spend
        p_cont <- .pmvn(lower[prev], upper[prev], rep(0, k - 1L),
                        corr[prev, prev, drop = FALSE])
        if (p_cont <= a_inc[k] * (1 + 1e-8)) -Inf else stop(e)
      })
    if (upper[k] == -Inf) {
      lower[k] <- -Inf
      stop_look <- k
      next
    }
    if (k < k_max) {
      if (futility == "beta") {
        lower[k] <- .solve_lower(k, lower[prev], upper[seq_len(k)], b_inc[k], mean, corr)
      }
      if (lower[k] > upper[k]) {
        lower[k] <- upper[k]
      }
      # the futility bound reaches the efficacy bound: every trial stops
      if (lower[k] >= upper[k]) {
        stop_look <- k
      }
    }
  }
  if (is.na(stop_look)) {
    lower[k_max] <- upper[k_max]
  }
  list(upper = upper, lower = lower, beta.spent = b_cum, stop.look = stop_look)
}
