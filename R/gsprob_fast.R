#' Stopping Probabilities of a Group Sequential Design
#'
#' @description
#' For statistics with a multivariate normal distribution, computes at each
#' look the probability of continuing to the look and then crossing the
#' efficacy bound (\code{prob.upper}) or falling below the futility bound
#' (\code{prob.lower}). With the bounds of \code{\link{gsbound_fast}} and the
#' mean and covariance of the statistics under a scenario, this gives the
#' analytic counterpart of the stopping probabilities that
#' \code{\link{simsummary_fast}} estimates from simulated trials.
#'
#' @details
#' The statistics are on the scale on which a large value favors the
#' treatment, as the bounds of \code{\link{gsbound_fast}}; the log-rank
#' statistic \code{logrank.z} of \code{\link{analysis_fast}} has the opposite
#' sign.
#'
#' Rectangle probabilities are computed with \code{mvtnorm::pmvnorm()}. The
#' Miwa algorithm, which is deterministic, is used for rectangles of at most
#' three coordinates and when the covariance matrix is that of a Markov
#' sequence (its inverse is tridiagonal), as for statistics with independent
#' increments. For four or more coordinates with other covariance matrices,
#' the Miwa algorithm was found to be inaccurate, and for nine or more
#' coordinates with two finite limits for some coordinate (futility bounds at
#' eight or more earlier looks), for which mvtnorm leaves out terms of the
#' inclusion-exclusion of the Miwa algorithm, the Genz-Bretz algorithm is
#' used, with a fixed seed, so that the results are reproducible and the
#' random number generator of the session is not changed, and with an
#' absolute error tolerance of 1e-5 for each rectangle, which can be changed
#' with \code{options(FastSurvival.genz_abseps = ...)}. The number of grid
#' points of the Miwa algorithm (default 128) can be changed with
#' \code{options(FastSurvival.miwa_steps = ...)}.
#'
#' The function is the same as \code{gs_prob()} of the DesignComplexSurvival
#' package (version 0.4.0), which has the same author, except that the names
#' of the columns of the result have a dot in place of the underscore
#' (\code{prob.upper}, \code{prob.lower}, \code{cum.upper} and
#' \code{cum.lower} for \code{prob_upper}, \code{prob_lower},
#' \code{cum_upper} and \code{cum_lower}).
#'
#' @param lower Futility bounds (\code{-Inf} for none). At the last look the
#'   bound is usually equal to the efficacy bound.
#' @param upper Efficacy bounds (\code{Inf} for none).
#' @param mean Mean vector (recycled if of length 1).
#' @param sigma Covariance matrix.
#'
#' @return A data frame with \code{look}, \code{prob.upper},
#'   \code{prob.lower} and their cumulative sums \code{cum.upper} and
#'   \code{cum.lower}.
#'
#' @seealso \code{\link{gsbound_fast}}, \code{\link{simsummary_fast}}
#'
#' @examples
#' b <- gsbound_fast(c(0.5, 1))
#' corr <- matrix(c(1, sqrt(0.5), sqrt(0.5), 1), 2)
#' gsprob_fast(b$lower, b$upper, mean = 0, sigma = corr)
#' gsprob_fast(b$lower, b$upper, mean = c(2, 2.9), sigma = corr)
#'
#' @export
gsprob_fast <- function(lower, upper, mean = 0, sigma) {
  k_max <- length(upper)
  if (!is.numeric(upper) || !is.numeric(lower) || length(lower) != k_max ||
      anyNA(lower) || anyNA(upper)) {
    stop("'lower' and 'upper' must be numeric vectors of the same length.",
         call. = FALSE)
  }
  if (length(mean) == 1L) {
    mean <- rep(mean, k_max)
  }
  if (!is.numeric(mean) || length(mean) != k_max || anyNA(mean)) {
    stop("'mean' must have length 1 or one value per look.", call. = FALSE)
  }
  .check_sigma(sigma, k_max, "sigma")
  pu <- numeric(k_max)
  pl <- numeric(k_max)
  for (k in seq_len(k_max)) {
    prev <- seq_len(k - 1L)
    sig <- sigma[seq_len(k), seq_len(k), drop = FALSE]
    mu <- mean[seq_len(k)]
    if (is.finite(upper[k])) {
      pu[k] <- .pmvn(c(lower[prev], upper[k]), c(upper[prev], Inf), mu, sig)
    }
    if (is.finite(lower[k])) {
      pl[k] <- .pmvn(c(lower[prev], -Inf), c(upper[prev], lower[k]), mu, sig)
    }
  }
  data.frame(look = seq_len(k_max), prob.upper = pu, prob.lower = pl,
             cum.upper = cumsum(pu), cum.lower = cumsum(pl))
}
