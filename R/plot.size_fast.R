#' Plot the Power of the Candidate Designs of a Design Solved by Simulation
#'
#' @description
#' Plots the simulated power of the candidate designs that
#' \code{\link{size_fast}} evaluated against the unknown of the design, with
#' intervals from the Monte Carlo error, the target power, the solution and
#' its interval.
#'
#' @details
#' Each candidate of \code{x$curve} is drawn with the interval of its power
#' plus or minus \code{qnorm((1 + x$conf.level) / 2)} standard errors. The
#' search of \code{size_fast()} also evaluates candidates far from the
#' solution, so that by default only the candidates between half and one and
#' a half times the solution are shown (all of them when fewer than three
#' are there); \code{xlim} sets another range. With \code{solve.for =
#' "followup"} the horizontal axis is the follow-up after the end of accrual
#' of the candidates (column \code{followup} of \code{x$curve}).
#'
#' @param x An object of class \code{"size_fast"}.
#' @param ... Further arguments of \code{plot()}, such as \code{main},
#'   \code{xlim} or \code{ylim}.
#'
#' @return A data frame of the plotted candidates (\code{value}, \code{power},
#'   \code{se} and the ends \code{lower} and \code{upper} of their intervals),
#'   invisibly.
#'
#' @examples
#' gen <- list(nsim = 200, n = c(150, 150), a.time = c(0, 15), a.rate = 20,
#'             e.median = list(12, 12 / 0.65), seed = 1)
#' res <- size_fast(gen, looks = list(fraction = c(0.5, 1)), power = 0.8)
#' plot(res)
#'
#' @export
plot.size_fast <- function(x, ...) {
  dots <- list(...)
  cv <- x$curve
  xv <- if (identical(x$solve.for, "followup")) cv$followup else cv$value
  d <- data.frame(value = xv, power = cv$power, se = cv$se)
  d <- d[!is.na(d$value) & !is.na(d$power), , drop = FALSE]
  q <- stats::qnorm((1 + x$conf.level) / 2)
  d$lower <- d$power - q * d$se
  d$upper <- d$power + q * d$se
  if (!is.null(dots$xlim)) {
    keep <- d$value >= min(dots$xlim) & d$value <= max(dots$xlim)
  } else {
    keep <- d$value >= 0.5 * x$solution & d$value <= 1.5 * x$solution
    if (sum(keep) < 3L) keep <- rep(TRUE, nrow(d))
  }
  d <- d[keep, , drop = FALSE]
  rownames(d) <- NULL
  if (!nrow(d)) {
    stop("No evaluated candidate lies in the range of the plot.", call. = FALSE)
  }
  col <- .plot_colors()
  iv <- x$interval[!is.na(x$interval)]
  xlab <- switch(x$solve.for, events = "Final number of events",
                 followup = "Follow-up after the end of accrual",
                 n = "Total sample size", a.duration = "Accrual duration")
  args <- .plot_args(list(x = range(c(d$value, x$solution)),
                          y = range(c(d$lower, d$upper, x$target.power)), type = "n",
                          xlab = xlab, ylab = "Power"), dots)
  do.call(graphics::plot, args)
  graphics::abline(h = x$target.power, lty = 2, col = col[["alpha"]])
  graphics::abline(v = x$solution, col = col[["efficacy"]])
  if (length(iv)) {
    graphics::abline(v = iv, lty = 3, col = col[["efficacy"]])
  }
  w <- d$se > 0
  if (any(w)) {
    graphics::segments(d$value[w], d$lower[w], d$value[w], d$upper[w], col = col[["mean"]])
  }
  graphics::points(d$value, d$power, pch = 19, col = col[["mean"]])
  graphics::legend("bottomright",
                   legend = c("Candidate design", "Target power", "Solution",
                              "Interval of the solution"),
                   col = c(col[["mean"]], col[["alpha"]], col[["efficacy"]], col[["efficacy"]]),
                   lty = c(1, 2, 1, 3), pch = c(19, NA, NA, NA), bty = "n")
  invisible(d)
}
