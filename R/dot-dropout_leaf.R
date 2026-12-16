#' Dropout distribution of one group or subgroup cell
#'
#' Gives the parameters of the dropout distribution of \code{dropout_fast()}
#' for the times and cumulative proportions of dropout of one group (or
#' subgroup cell).
#'
#' @param time Positive increasing times.
#' @param prob Cumulative proportions of dropout at \code{time}.
#' @param dist \code{"weibull"} (two times), \code{"exponential"} (one
#'   time), or \code{"piecewise"}.
#' @return A list with the parameters (\code{shape} and \code{scale},
#'   \code{hazard}, or \code{hazard} and \code{time}, the breakpoints ending
#'   at \code{Inf}) and \code{details}, a data frame with one row (one row per
#'   interval for \code{"piecewise"}).
#' @noRd
.dropout_leaf <- function(time, prob, dist) {
  k <- c(weibull = 2L, exponential = 1L)[dist]
  if (!is.na(k) && length(time) != k) {
    stop(sprintf("With dist = \"%s\", 'time' and 'prob' must have %s.", dist,
                 if (k == 2L) "two values (two times)" else "one value (one time)"),
         call. = FALSE)
  }
  if (length(time) != length(prob)) {
    stop("'time' and 'prob' must have the same length.", call. = FALSE)
  }
  if (any(!is.finite(time)) || any(time <= 0) || any(diff(time) <= 0)) {
    stop("'time' must be positive, finite and increasing.", call. = FALSE)
  }
  if (dist == "piecewise") {
    if (any(!is.finite(prob)) || any(prob < 0) || any(prob >= 1) || any(diff(prob) < 0)) {
      stop("'prob' must be in [0, 1) and must not decrease.", call. = FALSE)
    }
    pw <- .pwexp_leaf(time, 1 - prob)
    d <- pw$details
    return(list(hazard = pw$hazard, time = pw$time,
                details = data.frame(start = d$start, end = d$end, prob = prob,
                                     hazard = d$hazard)))
  }
  if (any(!is.finite(prob)) || any(prob <= 0) || any(prob >= 1)) {
    stop("'prob' must be in (0, 1).", call. = FALSE)
  }
  # Cumulative hazards of the dropout at the times
  ch <- 0 - log1p(0 - prob)
  if (dist == "exponential") {
    hz <- ch / time
    return(list(hazard = hz,
                details = data.frame(time = time, prob = prob, hazard = hz,
                                     median = log(2) / hz)))
  }
  if (diff(prob) <= 0) {
    stop("With dist = \"weibull\", 'prob' must increase.", call. = FALSE)
  }
  # S(t) = exp(-(t / scale)^shape) through the two points, as
  # weibullDropout() of the TrialSimulator package
  shape <- diff(log(ch)) / diff(log(time))
  scale <- exp(log(time[1L]) - log(ch[1L]) / shape)
  list(shape = shape, scale = scale,
       details = data.frame(time1 = time[1L], prob1 = prob[1L], time2 = time[2L],
                            prob2 = prob[2L], shape = shape, scale = scale,
                            median = scale * log(2)^(1 / shape)))
}
