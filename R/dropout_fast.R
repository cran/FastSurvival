#' Dropout Distribution from Proportions of Dropout
#'
#' @description
#' Gives the dropout arguments of \code{\link{simdata_fast}} whose cumulative
#' proportion of dropout takes the given values at the given times: a
#' Weibull distribution through two times (\code{d.dist}, \code{d.shape} and
#' \code{d.scale}), an exponential distribution through one time
#' (\code{d.hazard}), or a piecewise exponential distribution through any
#' number of times (\code{d.hazard} and \code{d.time}), for one or more
#' groups and subgroup cells.
#'
#' @details
#' With the cumulative proportions \code{p_1 < p_2} at the times
#' \code{t_1 < t_2}, the Weibull distribution with survival function
#' \code{exp(-(t / b)^a)} has \code{a = (log H_2 - log H_1) / (log t_2 -
#' log t_1)} and \code{b = t_1 / H_1^(1 / a)}, where \code{H_j = -log(1 -
#' p_j)}, as \code{weibullDropout()} of the TrialSimulator package. A shape
#' above 1 gives a dropout hazard that increases with time. The exponential
#' distribution has the hazard \code{H_1 / t_1}. The piecewise exponential
#' distribution is that of \code{\link{pwexp_fast}} with the survival
#' probabilities \code{1 - p_j} (\code{prefix = "d"}): its hazard after the
#' last time is that of the last interval.
#'
#' \code{time} and \code{prob} are numeric vectors, or lists with one element
#' per group, in which an element can be a list with one vector per subgroup
#' cell, as the hazards of \code{simdata_fast()}. A vector is used for all
#' groups and cells. The proportions are those of dropout alone (without the
#' events), at times since randomization.
#'
#' @param time Positive increasing times: two for \code{"weibull"}, one for
#'   \code{"exponential"}, and one or more for \code{"piecewise"}.
#' @param prob Cumulative proportions of dropout at \code{time}: in (0, 1)
#'   and increasing for \code{"weibull"}, in (0, 1) for
#'   \code{"exponential"}, and in [0, 1) and not decreasing for
#'   \code{"piecewise"}.
#' @param dist The distribution of the dropout: \code{"weibull"} (default),
#'   \code{"exponential"}, or \code{"piecewise"}.
#'
#' @return An object of class \code{"simargs_fast"}: a named list with
#' \code{d.dist = "weibull"}, \code{d.shape} and \code{d.scale}
#' (\code{"weibull"}), \code{d.hazard} (\code{"exponential"}), or
#' \code{d.hazard} and, when some group has two or more intervals,
#' \code{d.time} (\code{"piecewise"}), with the attribute \code{"details"},
#' a data frame with one row per group (and cell), or per interval for
#' \code{"piecewise"}: \code{group} and \code{cell} (when there are groups or
#' cells), the input, and the parameters (with the median of the dropout
#' time for \code{"weibull"} and \code{"exponential"}).
#'
#' @seealso \code{\link{simdata_fast}}, \code{\link{pwexp_fast}}
#'
#' @examples
#' # 5 percent of dropout by month 12 and 15 percent by month 24
#' x <- dropout_fast(time = c(12, 24), prob = c(0.05, 0.15))
#' x
#' d <- do.call(simdata_fast, c(list(nsim = 10, n = c(100, 100), a.time = c(0, 12),
#'                                   a.rate = 200 / 12, e.median = list(12, 16),
#'                                   seed = 1), x))
#' # 10 percent by month 12 in the control group and 5 percent in the
#' # treatment group (exponential)
#' dropout_fast(time = 12, prob = list(0.10, 0.05), dist = "exponential")
#' # Piecewise exponential through three times
#' dropout_fast(time = c(6, 12, 24), prob = c(0.02, 0.05, 0.15),
#'              dist = "piecewise")
#'
#' @export
dropout_fast <- function(time, prob, dist = c("weibull", "exponential", "piecewise")) {
  dist <- match.arg(dist)
  args <- list(time = .tree_vectors(time, "time"), prob = .tree_vectors(prob, "prob"))
  tree <- .tree_map(function(time, prob) .dropout_leaf(time, prob, dist), args)
  details <- .tree_rows(tree, function(v) v$details)
  from <- sprintf("dropout_fast(dist = \"%s\")", dist)
  if (dist == "weibull") {
    out <- list(d.dist = "weibull", d.shape = .tree_pick(tree, "shape"),
                d.scale = .tree_pick(tree, "scale"))
  } else if (dist == "exponential") {
    out <- list(d.hazard = .tree_pick(tree, "hazard"))
  } else {
    out <- list(d.hazard = .tree_pick(tree, "hazard"))
    # The breakpoints only when some group or cell has two or more intervals
    if (any(details$start > 0)) {
      out$d.time <- .tree_pick(tree, "time")
    }
  }
  .simargs(out, details, from)
}
