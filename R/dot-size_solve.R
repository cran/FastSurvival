#' Smallest value of a design parameter that meets a condition
#'
#' Brackets the smallest value of \code{x} for which \code{ok(x)} is
#' \code{TRUE}, by halving or doubling from \code{start} within
#' \code{[lower, upper]} (or by the factor \code{grow}), and narrows the
#' bracket by bisection, assuming that
#' \code{ok()} is monotone (\code{FALSE} below and \code{TRUE} above some
#' value), as \code{.solve_power()} of DesignComplexSurvival does. For whole
#' numbers the result is the smallest \code{x} with \code{ok(x)}; otherwise
#' the upper end of a bracket narrower than \code{rel_tol} times the width of
#' the first bracket.
#'
#' @param ok Function of \code{x} returning \code{TRUE} or \code{FALSE}.
#' @param start Starting value.
#' @param lower,upper Range of \code{x} (\code{lower} positive).
#' @param integer Whether \code{x} is a whole number.
#' @param rel_tol Relative width of the final bracket (not whole numbers).
#' @param grow Factor by which the bracket is widened (2, as halving and
#'   doubling; a smaller factor near a known value).
#' @return A list with \code{value} and \code{status}: \code{"ok"};
#'   \code{"lower"} when \code{ok(lower)} already holds (\code{value} is
#'   \code{lower}); or \code{"upper"} when \code{ok(upper)} does not hold
#'   (\code{value} is \code{NA}).
#' @noRd
.size_solve <- function(ok, start, lower, upper, integer, rel_tol = 1e-3, grow = 2) {
  x <- min(max(start, lower), upper)
  if (ok(x)) {
    hi <- x
    repeat {
      if (hi <= lower) {
        return(list(value = hi, status = "lower"))
      }
      lo <- if (integer) max(lower, min(hi - 1, floor(hi / grow))) else max(lower, hi / grow)
      if (!ok(lo)) {
        break
      }
      hi <- lo
    }
  } else {
    lo <- x
    repeat {
      if (lo >= upper) {
        return(list(value = NA_real_, status = "upper"))
      }
      hi <- if (integer) min(upper, max(lo + 1, ceiling(lo * grow))) else min(upper, lo * grow)
      if (ok(hi)) {
        break
      }
      lo <- hi
    }
  }
  tol <- rel_tol * (hi - lo)
  while ((integer && hi - lo > 1) || (!integer && hi - lo > tol)) {
    mid <- if (integer) (lo + hi) %/% 2 else (lo + hi) / 2
    if (ok(mid)) {
      hi <- mid
    } else {
      lo <- mid
    }
  }
  list(value = hi, status = "ok")
}
