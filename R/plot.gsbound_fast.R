#' Plot Group Sequential Bounds
#'
#' @description
#' Plots the efficacy bounds and, when there are any, the futility bounds of
#' \code{\link{gsbound_fast}} or \code{\link{simbound_fast}} on the scale of
#' the standardized statistic, of the nominal one-sided p-value or of the
#' hazard ratio.
#'
#' @details
#' The bounds are on the scale on which a large statistic favors the
#' treatment. On the hazard ratio scale a bound \code{z} at a look with
#' \code{d} events is shown as \code{exp(-z / sqrt(p0 p1 d))}, where
#' \code{p0} and \code{p1} are the allocation proportions of the control and
#' the treatment group (the Schoenfeld approximation, as in
#' \code{ms_test(fut_scale = "hr")} of DesignComplexSurvival), so that the
#' efficacy bound is the largest hazard ratio that crosses it. When
#' \code{x} has the columns \code{events}, \code{hr.upper} and
#' \code{hr.lower} (\code{\link{gsbound_fast}} with \code{events}) and
#' \code{events} is not given, its numbers of events are used for the
#' horizontal axis and its hazard ratios, with the allocation given to
#' \code{gsbound_fast()}, for \code{scale = "hr"}. The futility bounds of
#' the interim looks are marked with triangles; in the output of
#' \code{gsbound_fast(info = , final = FALSE)} all the looks are interim
#' looks.
#'
#' @param x An object of class \code{"gsbound_fast"}.
#' @param scale \code{"z"} (default), \code{"p"} or \code{"hr"}.
#' @param events Optional numbers of events at the looks, used for the
#'   horizontal axis instead of the information fractions, and required for
#'   \code{scale = "hr"} unless \code{x} has the column \code{events}.
#' @param alloc Allocation ratio (control, treatment) for \code{scale = "hr"}.
#' @param ... Further arguments of \code{plot()}, such as \code{main} or
#'   \code{ylim}.
#'
#' @return A data frame of the plotted values (\code{look}, \code{x},
#'   \code{upper}, \code{lower}), invisibly.
#'
#' @examples
#' b <- gsbound_fast(c(0.5, 0.75, 1), futility = "beta", sf.fut = "HSD",
#'                   param.fut = -2, mean = c(0.8, 1.9, 2.8))
#' plot(b)
#' plot(b, scale = "hr", events = c(100, 150, 200))
#'
#' # Hazard ratios computed by gsbound_fast() with the events
#' h <- gsbound_fast(c(0.5, 0.75, 1), futility = "fixed", fut.bound = c(1, 0.9),
#'                   fut.scale = "hr", events = c(100, 150, 200), alloc = c(1, 2))
#' plot(h, scale = "hr")
#'
#' @export
plot.gsbound_fast <- function(x, scale = c("z", "p", "hr"), events = NULL,
                              alloc = c(1, 1), ...) {
  scale <- match.arg(scale)
  k <- nrow(x)
  stored <- is.null(events) && all(c("events", "hr.upper", "hr.lower") %in% names(x))
  if (stored) {
    events <- x$events
  }
  if (!is.null(events) && (!is.numeric(events) || length(events) != k ||
                           anyNA(events) || any(events <= 0))) {
    stop("'events' must have one positive value per look.", call. = FALSE)
  }
  if (scale == "hr" && is.null(events)) {
    stop("'events' must be given for scale = \"hr\".", call. = FALSE)
  }
  if (!is.numeric(alloc) || length(alloc) != 2L || anyNA(alloc) ||
      any(alloc <= 0)) {
    stop("'alloc' must be two positive numbers.", call. = FALSE)
  }
  p <- alloc / sum(alloc)
  xv <- if (is.null(events)) x$info.frac else events
  fin <- is.finite(x$lower)
  z_lower <- ifelse(fin, x$lower, NA_real_)
  to_hr <- function(z) exp(-z / sqrt(p[1L] * p[2L] * events))
  d <- switch(scale,
              z = data.frame(look = x$look, x = xv, upper = x$upper,
                             lower = z_lower),
              p = data.frame(look = x$look, x = xv,
                             upper = stats::pnorm(x$upper, lower.tail = FALSE),
                             lower = stats::pnorm(z_lower, lower.tail = FALSE)),
              hr = if (stored) {
                data.frame(look = x$look, x = xv, upper = x$hr.upper,
                           lower = x$hr.lower)
              } else {
                data.frame(look = x$look, x = xv, upper = to_hr(x$upper),
                           lower = to_hr(z_lower))
              })
  d$upper[!is.finite(d$upper)] <- NA_real_
  # interim looks: all of them in the output of gsbound_fast(info, final =
  # FALSE)
  k_int <- if (isFALSE(attr(x, "final"))) k else k - 1L
  fut <- any(!is.na(d$lower[seq_len(k_int)]))
  col <- .plot_colors()
  xlab <- if (is.null(events)) "Information fraction" else "Number of events"
  ylab <- switch(scale, z = "Standardized statistic",
                 p = "Nominal one-sided p-value", hr = "Hazard ratio")
  r <- range(c(d$upper, if (fut) d$lower), na.rm = TRUE)
  y <- if (scale == "p") {
    c(r[1L] / (r[2L] / r[1L])^0.4, r[2L])
  } else if (scale == "hr") {
    c(r[1L] - 0.4 * diff(r), r[2L])
  } else {
    c(r[1L], r[2L] + 0.4 * diff(r))
  }
  args <- .plot_args(list(x = range(d$x), y = y, type = "n", xlab = xlab,
                          ylab = ylab, log = if (scale == "p") "y" else ""),
                     list(...))
  do.call(graphics::plot, args)
  graphics::lines(d$x, d$upper, type = "b", pch = 19, col = col[["efficacy"]])
  if (fut) {
    i <- which(!is.na(d$lower))
    graphics::lines(d$x[i], d$lower[i], col = col[["futility"]])
    j <- i[i <= k_int]
    graphics::points(d$x[j], d$lower[j], pch = 17, col = col[["futility"]])
  }
  leg <- c("Efficacy bound", if (fut) "Futility bound")
  graphics::legend(if (scale == "z") "topright" else "bottomright", legend = leg,
                   col = c(col[["efficacy"]], if (fut) col[["futility"]]),
                   lty = 1, pch = c(19, if (fut) 17), bty = "n")
  invisible(d)
}
