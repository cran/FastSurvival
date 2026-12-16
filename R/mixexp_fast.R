#' Medians of a Mixture of Exponential Distributions
#'
#' @description
#' Gives the median of a mixture of exponential distributions with given
#' proportions and medians, or the median of one component for which the
#' mixture has a given median. This helps to choose the medians of the
#' subgroup cells of \code{\link{simdata_fast}} (with \code{prevalence}) that
#' give a population the planned median.
#'
#' @details
#' The survival function of the mixture is
#' \code{S(t) = sum_k prop_k 2^(-t / median_k)}. Without \code{overall}, the
#' median of the mixture (the root of \code{S(t) = 1/2}, between the
#' smallest and the largest median) is found by \code{uniroot()}. With
#' \code{overall}, the missing median \code{median_j} is
#' \code{-overall log(2) / log(r / prop_j)}, where
#' \code{r = 1/2 - sum_(k != j) prop_k 2^(-overall / median_k)}; there is
#' such a median when \code{0 < r < prop_j}. The function
#' \code{solveMixtureExponentialDistribution()} of the TrialSimulator package
#' does the same for two components.
#'
#' @param prop Proportions of the components (two or more, positive, adding
#'   up to 1).
#' @param median Medians of the components; with \code{overall}, exactly one
#'   of them is \code{NA}.
#' @param overall Median of the mixture, or \code{NULL} (default).
#'
#' @return Without \code{overall}, the median of the mixture; with
#' \code{overall}, \code{median} with the missing value filled in.
#'
#' @seealso \code{\link{simdata_fast}}, \code{\link{pfsos_fast}}
#'
#' @examples
#' # Median of a population in which a proportion of 0.3 of the patients
#' # have a median of 10 months and the others a median of 6 months
#' mixexp_fast(prop = c(0.3, 0.7), median = c(10, 6))
#' # Median of the second subgroup for an overall median of 8 months
#' mixexp_fast(prop = c(0.3, 0.7), median = c(10, NA), overall = 8)
#'
#' @export
mixexp_fast <- function(prop, median, overall = NULL) {
  k <- length(prop)
  if (!is.numeric(prop) || k < 2L || anyNA(prop) || any(prop <= 0) ||
      abs(sum(prop) - 1) > 1e-8) {
    stop("'prop' must be two or more positive proportions adding up to 1.", call. = FALSE)
  }
  if (!(is.numeric(median) || all(is.na(median))) || length(median) != k) {
    stop("'median' must have one value per component.", call. = FALSE)
  }
  median <- as.numeric(median)
  ok <- !is.na(median)
  if (any(!is.finite(median[ok])) || any(median[ok] <= 0)) {
    stop("The medians must be positive and finite.", call. = FALSE)
  }
  if (is.null(overall)) {
    if (!all(ok)) {
      stop("'median' must have no missing value when 'overall' is not given.", call. = FALSE)
    }
    if (all(median == median[1L])) {
      return(median[1L])
    }
    s <- function(t) sum(prop * 2^(-t / median)) - 0.5
    rng <- range(median)
    return(stats::uniroot(s, rng, tol = 1e-14 * rng[2L])$root)
  }
  if (!is.numeric(overall) || length(overall) != 1L || !is.finite(overall) || overall <= 0) {
    stop("'overall' must be a positive number.", call. = FALSE)
  }
  if (sum(!ok) != 1L) {
    stop("'median' must have exactly one missing value (NA) when 'overall' is given.",
         call. = FALSE)
  }
  j <- which(!ok)
  r <- 0.5 - sum(prop[ok] * 2^(-overall / median[ok]))
  if (!(r > 0 && r < prop[j])) {
    stop(sprintf(paste0("No median of component %d gives the median %g of the mixture ",
                        "with the other medians."), j, overall), call. = FALSE)
  }
  median[j] <- -overall * log(2) / log(r / prop[j])
  median
}
