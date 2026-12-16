#' Calendar times of the events of simulated trials
#'
#' Checks the columns of simulated data and returns the calendar times
#' (\code{accrual_time} plus the observed time) of the counted events of all
#' simulated trials together, sorted, with the number of simulated trials.
#' The mean number of events by calendar time \code{t} over the simulated
#' trials is the number of these times at or before \code{t} divided by the
#' number of trials.
#'
#' @param data Simulated data with the columns \code{sim},
#'   \code{accrual_time}, \code{tte.col} and \code{event.col}.
#' @param tte.col,event.col Names of the columns of the observed time and the
#'   event indicator.
#' @param event.subset \code{NULL}, or a logical vector with one element per
#'   row of \code{data}: only the events of the rows with \code{TRUE} are
#'   counted.
#' @return A list with the sorted calendar times \code{times} and the number
#'   of simulated trials \code{nsim}.
#' @noRd
.event_calendar <- function(data, tte.col, event.col, event.subset = NULL) {
  if (!is.character(tte.col) || length(tte.col) != 1L || is.na(tte.col) ||
      !is.character(event.col) || length(event.col) != 1L || is.na(event.col)) {
    stop("'tte.col' and 'event.col' must be single character strings.", call. = FALSE)
  }
  need <- c("sim", "accrual_time", tte.col, event.col)
  if (!is.data.frame(data) || nrow(data) == 0L || !all(need %in% names(data))) {
    stop(sprintf("'data' must be a data frame with rows and the columns %s.",
                 paste0("'", need, "'", collapse = ", ")), call. = FALSE)
  }
  tte <- data[[tte.col]]
  ev <- data[[event.col]]
  if (anyNA(data$sim) || anyNA(data$accrual_time) || anyNA(tte) || !is.numeric(tte) ||
      any(tte < 0) || !(is.numeric(ev) || is.logical(ev)) || anyNA(ev) ||
      !all(ev == 0 | ev == 1)) {
    stop(sprintf(paste0("The columns 'sim', 'accrual_time' and '%s' of 'data' must have no ",
                        "missing values ('%s' nonnegative), and '%s' must be 0 or 1."),
                 tte.col, tte.col, event.col), call. = FALSE)
  }
  use <- ev == 1
  if (!is.null(event.subset)) {
    if (!is.logical(event.subset) || length(event.subset) != nrow(data) ||
        anyNA(event.subset)) {
      stop("'event.subset' must be a logical vector with one element per row of 'data'.",
           call. = FALSE)
    }
    use <- use & event.subset
  }
  times <- sort(as.numeric(data$accrual_time[use]) + as.numeric(tte[use]))
  list(times = times, nsim = length(unique(data$sim)))
}
