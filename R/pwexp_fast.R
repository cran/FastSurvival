#' Piecewise Exponential Hazards from Survival Probabilities
#'
#' @description
#' Gives the hazards of a piecewise exponential distribution whose survival
#' function takes the given values at the given times, as arguments of
#' \code{\link{simdata_fast}} (\code{e.hazard} and \code{e.time}, or those of
#' another piecewise exponential specification chosen by \code{prefix}), for
#' one or more groups and subgroup cells.
#'
#' @details
#' With times \code{t_1 < ... < t_J} and survival probabilities
#' \code{S_1 >= ... >= S_J}, the hazard in \code{(t_(j-1), t_j]} is
#' \code{-(log S_j - log S_(j-1)) / (t_j - t_(j-1))}, with \code{t_0 = 0} and
#' \code{S_0 = 1}. The hazard of the last interval continues after
#' \code{t_J}, since the breakpoints of \code{simdata_fast()} end at
#' \code{Inf}: the breakpoints are \code{c(0, t_1, ..., t_(J-1), Inf)}. (The
#' function \code{solvePiecewiseConstantExponentialDistribution()} of the
#' TrialSimulator package gives the same hazards; its generator censors the
#' times at \code{t_J}.) Equal survival probabilities give a hazard of 0.
#'
#' \code{time} and \code{surv} are numeric vectors, or lists with one element
#' per group, in which an element can be a list with one vector per subgroup
#' cell, as the hazards of \code{simdata_fast()}. A vector is used for all
#' groups and cells. For the survival times of a single endpoint
#' (\code{prefix = "e"}) in a trial with two or more groups,
#' \code{simdata_fast()} needs one element per group, so give \code{surv}
#' (or \code{time}) as a list with one element per group, also when the
#' groups have the same values. The breakpoints are returned only when some group or
#' cell has two or more intervals (with one interval, the hazard is
#' constant).
#'
#' @param time Positive increasing times.
#' @param surv Survival probabilities at \code{time}, in (0, 1] and not
#'   increasing.
#' @param prefix The specification of \code{simdata_fast()}:
#'   \code{"e"} (default; \code{e.hazard} and \code{e.time}), \code{"d"},
#'   \code{"d1"}, \code{"h01"}, \code{"h02"}, \code{"h12"},
#'   \code{"h12.switch"}, \code{"h1s"}, \code{"h0s"}, \code{"h01.switch"} or
#'   \code{"h02.switch"}.
#'
#' @return An object of class \code{"simargs_fast"}: a named list with
#' \code{<prefix>.hazard} and, when some group has two or more intervals,
#' \code{<prefix>.time}, with the attribute \code{"details"}, a data frame
#' with one row per interval of each group (and cell): \code{group} and
#' \code{cell} (when there are groups or cells), \code{start}, \code{end},
#' \code{surv} (the survival probability at \code{end}) and \code{hazard}.
#'
#' @seealso \code{\link{simdata_fast}}, \code{\link{pfsos_fast}}
#'
#' @examples
#' x <- pwexp_fast(time = c(0.4, 1.2, 4, 5.5, 9),
#'                 surv = c(0.9, 0.75, 0.64, 0.42, 0.28))
#' x
#' # Survival of 0.8 and 0.5 at 6 and 12 months (control) and 0.85 and 0.6
#' x <- pwexp_fast(time = c(6, 12), surv = list(c(0.8, 0.5), c(0.85, 0.6)))
#' d <- do.call(simdata_fast, c(list(nsim = 10, n = c(100, 100), a.time = c(0, 10),
#'                                   a.rate = 20, seed = 1), x))
#'
#' @export
pwexp_fast <- function(time, surv, prefix = "e") {
  families <- c("e", "d", "d1", "h01", "h02", "h12", "h12.switch", "h1s", "h0s",
                "h01.switch", "h02.switch")
  if (!is.character(prefix) || length(prefix) != 1L || !(prefix %in% families)) {
    stop(sprintf("'prefix' must be one of %s.",
                 paste0("\"", families, "\"", collapse = ", ")), call. = FALSE)
  }
  args <- list(time = .tree_vectors(time, "time"), surv = .tree_vectors(surv, "surv"))
  tree <- .tree_map(.pwexp_leaf, args)
  details <- .tree_rows(tree, function(v) v$details)
  out <- list(.tree_pick(tree, "hazard"))
  nm <- paste0(prefix, ".hazard")
  if (any(details$start > 0)) {
    out[[2L]] <- .tree_pick(tree, "time")
    nm <- c(nm, paste0(prefix, ".time"))
  }
  names(out) <- nm
  .simargs(out, details, sprintf("pwexp_fast(prefix = \"%s\")", prefix))
}
