#' Looks at calendar times in the output of an analysis
#'
#' The output of \code{analysis_fast()} and \code{pairwise_fast()} gives in
#' \code{look.value} the number of events of an event-driven look but the
#' calendar time of a look of \code{time.looks} (also through
#' \code{cutoff.looks} from \code{cutoff_fast(time.looks = )}), whose cutoff
#' is that calendar time. A look is taken to be at a calendar time when all
#' its rows with a finite cutoff have the cutoff equal to \code{look.value};
#' the cutoff of an event-driven look is the calendar time of an event, which
#' equals the number of events only by chance.
#'
#' @param x A data frame with the columns \code{look}, \code{look.value}
#'   and \code{cutoff}.
#' @return \code{TRUE} when a look of \code{x} is at a calendar time;
#'   \code{FALSE} otherwise, also when a column is missing.
#' @noRd
.calendar_looks <- function(x) {
  if (!is.data.frame(x) || !all(c("look", "look.value", "cutoff") %in% names(x))) {
    return(FALSE)
  }
  lv <- as.numeric(x$look.value)
  ct <- as.numeric(x$cutoff)
  ok <- is.finite(lv) & is.finite(ct) & !is.na(x$look)
  if (!any(ok)) {
    return(FALSE)
  }
  same <- abs(ct[ok] - lv[ok]) <= 1e-9 * pmax(1, abs(lv[ok]))
  any(tapply(same, x$look[ok], all))
}
