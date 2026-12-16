#' Piecewise exponential hazards from survival probabilities for one group
#'
#' @param time Positive increasing times.
#' @param surv Survival probabilities at \code{time}, in (0, 1] and not
#'   increasing.
#' @return A list with the hazards \code{hazard}, the breakpoints
#'   \code{time} (\code{c(0, time[-J], Inf)}) and a data frame
#'   \code{details} with one row per interval.
#' @noRd
.pwexp_leaf <- function(time, surv) {
  if (length(time) != length(surv)) {
    stop("'time' and 'surv' must have the same length.", call. = FALSE)
  }
  if (any(!is.finite(time)) || any(time <= 0) || any(diff(time) <= 0)) {
    stop("'time' must be positive, finite and increasing.", call. = FALSE)
  }
  if (any(!is.finite(surv)) || any(surv <= 0) || any(surv > 1) || any(diff(surv) > 0)) {
    stop("'surv' must be in (0, 1] and must not increase.", call. = FALSE)
  }
  j <- length(time)
  start <- c(0, time[-j])
  hz <- 0 - diff(log(c(1, surv))) / (time - start)
  list(hazard = hz, time = c(start, Inf),
       details = data.frame(start = start, end = time, surv = surv, hazard = hz))
}
