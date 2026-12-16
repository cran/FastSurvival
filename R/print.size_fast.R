#' Print a Design Solved by Simulation
#'
#' @description
#' Prints the solution of \code{\link{size_fast}} with its interval from the
#' Monte Carlo error, the power of the target and the design at the
#' solution (sample size, end of accrual, final number of events,
#' follow-up), the looks, the futility bounds by beta spending (when there
#' are any) and the probabilities of rejection.
#'
#' @param x An object of class \code{"size_fast"}.
#' @param digits Number of significant digits.
#' @param ... Not used.
#'
#' @return \code{x}, invisibly.
#'
#' @examples
#' gen <- list(nsim = 500, n = c(100, 100), a.time = c(0, 10), a.rate = 20,
#'             e.median = list(12, 12 / 0.6), seed = 1)
#' res <- size_fast(gen, looks = list(fraction = 1), power = 0.8)
#' print(res)
#'
#' @export
print.size_fast <- function(x, digits = 4, ...) {
  what <- switch(x$solve.for, events = "final number of events",
                 followup = "follow-up after the end of accrual", n = "total sample size",
                 a.duration = "accrual duration")
  f <- function(v) format(signif(v, digits))
  cat(sprintf("Design solved by simulation for the %s (%d simulated trials)\n", what,
              as.integer(x$nsim)))
  cat(sprintf("Solution: %s (%s%% interval from the Monte Carlo error: %s to %s)\n",
              f(x$solution), format(100 * x$conf.level), f(x$interval[["lower"]]),
              if (is.na(x$interval[["upper"]])) "not reached" else f(x$interval[["upper"]])))
  cat(sprintf("Power for %s: %s (target %s, standard error %s)\n", x$target, f(x$power),
              f(x$target.power), f(x$se)))
  cat(sprintf("Sample size: %s; end of accrual: %s; final number of events: %s; follow-up: %s\n",
              paste(x$n, collapse = " + "), f(x$accrual.end),
              if (is.na(x$events)) "calendar looks" else format(x$events),
              if (is.null(x$followup)) "-" else f(x$followup)))
  cat("Looks:\n")
  lk <- x$looks
  num <- vapply(lk, is.numeric, logical(1))
  lk[num] <- lapply(lk[num], function(v) signif(v, digits))
  print(lk, row.names = FALSE)
  if (!is.null(x$futility)) {
    cat("Futility bounds by beta spending:\n")
    fu <- x$futility
    num <- vapply(fu, is.numeric, logical(1))
    fu[num] <- lapply(fu[num], function(v) signif(v, digits))
    print(fu, row.names = FALSE)
  }
  cat("Probabilities:\n")
  s <- x$summary
  s$probability <- signif(s$probability, digits)
  s$se <- signif(s$se, digits)
  print(s, row.names = FALSE)
  invisible(x)
}
