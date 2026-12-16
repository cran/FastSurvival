#' Calendar Times at Which Numbers of Events Are Reached
#'
#' @description
#' For each target number of events, the calendar time at which the mean
#' number of events over the simulated trials reaches the target, and the
#' distribution over the simulated trials of the calendar time at which the
#' trial reaches it. This is the simulation counterpart of
#' \code{ms_event_time()} of DesignComplexSurvival, which gives the time at
#' which the expected number of events reaches the target.
#'
#' @details
#' The calendar time of an event is \code{accrual_time} plus the observed
#' time. The mean number of events by time \code{t} is the number of events
#' of all simulated trials at or before \code{t} divided by the number of
#' trials, a step function, so that the first time at which it reaches
#' \code{d} is the \code{ceiling(d * nsim)}-th smallest calendar time of the
#' events of all trials together (\code{NA} when the trials have fewer events
#' in total). The time of a trial is the first calendar time at which its
#' number of events reaches the target, that is the time of its
#' \code{ceiling(d)}-th event, as in \code{\link{cutoff_fast}}; the trials
#' with fewer events are left out of its mean, standard deviation and
#' quantiles (\code{stats::quantile()} of type 7), and \code{reached} gives
#' their share. The mean of these times is in general not the time at which
#' the mean number of events reaches the target.
#'
#' @param data Simulated data from \code{\link{simdata_fast}} (or
#'   \code{\link{adapt_fast}}), with the columns \code{sim},
#'   \code{accrual_time} and the columns named by \code{tte.col} and
#'   \code{event.col}.
#' @param events Target numbers of events (positive numbers).
#' @param tte.col Name of the column of the observed time. Defaults to
#'   \code{"tte"}; in the illness-death model, for example,
#'   \code{"e2_tte"} for the terminal endpoint.
#' @param event.col Name of the column of the event indicator (0 or 1).
#'   Defaults to \code{"event"}.
#' @param event.subset \code{NULL} (default), or a logical vector with one
#'   element per row of \code{data}: only the events of the rows with
#'   \code{TRUE} are counted (as in \code{\link{cutoff_fast}}).
#' @param probs Probabilities of the quantiles of the times of the trials.
#'
#' @return A data frame with one row per target: \code{events}, the
#'   calendar time \code{time} at which the mean number of events reaches
#'   it, the share \code{reached} of the trials that reach it, the mean
#'   \code{time.mean} and the standard deviation \code{time.sd} of their
#'   times, and one column per element of \code{probs} with the quantiles
#'   (\code{time.q5} for 0.05, and so on). The attribute \code{nsim} holds
#'   the number of simulated trials.
#'
#' @seealso \code{\link{cutoff_fast}}, \code{\link{size_fast}}
#'
#' @examples
#' d <- simdata_fast(nsim = 500, n = c(200, 200), a.time = c(0, 20),
#'                   a.rate = 20, e.median = list(12, 12 / 0.7), seed = 1)
#' eventtime_fast(d, events = c(150, 300))
#'
#' # The terminal endpoint of an illness-death model
#' di <- simdata_fast(nsim = 200, n = c(150, 150), a.time = c(0, 15),
#'                    a.rate = 20, h01.median = list(6, 9),
#'                    h02.median = list(24, 30), seed = 2)
#' eventtime_fast(di, events = 100, tte.col = "e2_tte", event.col = "e2_event")
#'
#' @export
eventtime_fast <- function(data, events, tte.col = "tte", event.col = "event",
                           event.subset = NULL,
                           probs = c(0.05, 0.25, 0.5, 0.75, 0.95)) {
  ec <- .event_calendar(data, tte.col, event.col, event.subset)
  if (!is.numeric(events) || length(events) < 1L || anyNA(events) ||
      any(!is.finite(events)) || any(events <= 0)) {
    stop("'events' must be positive numbers.", call. = FALSE)
  }
  if (!is.numeric(probs) || length(probs) < 1L || anyNA(probs) || any(probs < 0) ||
      any(probs > 1)) {
    stop("'probs' must be numbers between 0 and 1.", call. = FALSE)
  }
  nsim <- ec$nsim
  events <- as.numeric(events)

  # Time at which the mean number of events reaches each target
  j <- ceiling(round(events * nsim, 6))
  time <- rep(NA_real_, length(events))
  ok <- j <= length(ec$times)
  time[ok] <- ec$times[j[ok]]

  # Time of each trial: its ceiling(d)-th event
  kd <- ceiling(round(events, 8))
  ku <- sort(unique(kd))
  cut <- cutoff_fast(data, event.looks = ku, event.subset = event.subset,
                     tte.col = tte.col, event.col = event.col)
  q_names <- paste0("time.q", as.character(100 * probs))
  rows <- lapply(seq_along(events), function(i) {
    ti <- cut[, match(kd[i], ku)]
    ti <- ti[!is.na(ti)]
    qs <- if (length(ti) > 0L) {
      stats::quantile(ti, probs = probs, names = FALSE, type = 7)
    } else {
      rep(NA_real_, length(probs))
    }
    out <- data.frame(events = events[i], time = time[i], reached = length(ti) / nsim,
                      time.mean = if (length(ti) > 0L) mean(ti) else NA_real_,
                      time.sd = if (length(ti) > 1L) stats::sd(ti) else NA_real_)
    out[q_names] <- as.list(qs)
    out
  })
  res <- do.call(rbind, rows)
  rownames(res) <- NULL
  attr(res, "nsim") <- nsim
  res
}
