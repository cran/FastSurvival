#' Power of one candidate design of size_fast()
#'
#' Cuts the simulated trials at the looks (event-driven or calendar),
#' analyzes them with \code{analyze}, and applies the graphical test with
#' \code{\link{graphtest_fast}}, with the information fractions of each
#' hypothesis taken as its mean number of events at the looks divided by
#' that at the last look (over the trials that reach the look; the
#' counterpart of the expected numbers of events of DesignComplexSurvival).
#' With \code{test_args$info.type = "observed"} the bounds of each trial are
#' computed at its numbers of events instead, with \code{info.max} the mean
#' number of events at the last look.
#'
#' @param data Simulated data.
#' @param ev_looks Event targets of the looks of the trigger endpoint, or
#'   \code{NULL} for calendar looks.
#' @param time_looks Calendar times of the looks (used when \code{ev_looks}
#'   is \code{NULL}).
#' @param analyze Function of the data and the matrix of the cutoffs that
#'   returns the analysis output (a data frame for one hypothesis, or a list
#'   named by the hypotheses).
#' @param graph Object of class \code{"graph_fast"}.
#' @param test_args Further arguments of \code{graphtest_fast()}.
#' @param tte.col,event.col Columns of the trigger endpoint.
#' @param fut_beta \code{NULL}, or the futility bounds by beta spending as
#'   prepared by \code{size_fast()}: the hypothesis and its index, the beta
#'   spending function and its parameter, \code{binding}, \code{beta}, the
#'   initial level of the hypothesis, its alpha spending function and
#'   parameter, and its \code{col}, \code{scale} and \code{direction}. The
#'   futility bounds of the candidate are computed with the mean of the
#'   statistic of the hypothesis at each look (benefit-positive scale, over
#'   the trials that reach the look) as the mean under the alternative.
#' @return A list with the \code{summary} of \code{graphtest_fast()}
#'   (\code{NULL} when the mean numbers of events do not increase over the
#'   looks, a design without power), its \code{bounds}, a data frame
#'   \code{looks} with the targets, the mean cutoffs, the share of trials
#'   reaching each look and the mean numbers of events of each hypothesis,
#'   and \code{futility}, the futility bounds by beta spending (\code{NULL}
#'   without them).
#' @noRd
.size_power <- function(data, ev_looks, time_looks, analyze, graph, test_args,
                        tte.col, event.col, fut_beta = NULL) {
  hyp <- names(graph$weights)
  cut <- if (!is.null(ev_looks)) {
    cutoff_fast(data, event.looks = ev_looks, tte.col = tte.col, event.col = event.col)
  } else {
    cutoff_fast(data, time.looks = time_looks)
  }
  res <- analyze(data, cut)
  if (is.data.frame(res)) {
    if (length(hyp) != 1L) {
      stop("'analyze' must return a list named by the hypotheses of the graph.", call. = FALSE)
    }
    res <- stats::setNames(list(res), hyp)
  }
  if (!is.list(res) || is.null(names(res)) || !setequal(names(res), hyp) ||
      length(res) != length(hyp)) {
    stop(sprintf("'analyze' must return a data frame or a list named %s.",
                 paste(hyp, collapse = ", ")), call. = FALSE)
  }
  res <- res[hyp]
  nlook <- ncol(cut)
  ev_mean <- matrix(NA_real_, nlook, length(hyp))
  for (i in seq_along(hyp)) {
    d <- res[[i]]
    if (!is.data.frame(d) || !all(c("sim", "look", "cutoff", "n.event") %in% names(d))) {
      stop(sprintf(paste0("The analysis output of %s must be a data frame with the columns ",
                          "'sim', 'look', 'cutoff' and 'n.event'."), hyp[i]), call. = FALSE)
    }
    ok <- !is.na(d$cutoff) & !is.na(d$n.event)
    m <- tapply(as.numeric(d$n.event[ok]), factor(d$look[ok], levels = seq_len(nlook)), mean)
    ev_mean[, i] <- as.numeric(m)
  }
  looks <- data.frame(look = seq_len(nlook),
                      events = if (is.null(ev_looks)) NA_real_ else as.numeric(ev_looks),
                      time = if (is.null(ev_looks)) as.numeric(time_looks) else NA_real_,
                      cutoff.mean = unname(colMeans(cut, na.rm = TRUE)),
                      reached = unname(colMeans(!is.na(cut))))
  for (i in seq_along(hyp)) {
    looks[[paste0("n.event.", hyp[i])]] <- ev_mean[, i]
  }
  ifr <- lapply(seq_along(hyp), function(i) ev_mean[, i] / ev_mean[nlook, i])
  usable <- all(vapply(ifr, function(f) {
    all(is.finite(f)) && all(f > 0) && (length(f) == 1L || all(diff(f) > 0))
  }, logical(1)))
  if (!usable) {
    return(list(summary = NULL, bounds = NULL, looks = looks, futility = NULL))
  }
  fut_df <- NULL
  if (!is.null(fut_beta)) {
    # Mean statistic of the hypothesis at the looks (benefit-positive scale)
    fi <- fut_beta$index
    d <- res[[fi]]
    if (!(fut_beta$col %in% names(d))) {
      stop(sprintf("The analysis output of %s must have the column '%s'.", hyp[fi],
                   fut_beta$col), call. = FALSE)
    }
    zz <- as.numeric(d[[fut_beta$col]])
    if (fut_beta$scale == "p") {
      zz <- stats::qnorm(zz, lower.tail = FALSE)
    } else if (fut_beta$direction == "lower") {
      zz <- -zz
    }
    ok <- !is.na(d$cutoff) & !is.na(zz)
    zm <- as.numeric(tapply(zz[ok], factor(d$look[ok], levels = seq_len(nlook)), mean))
    if (any(!is.finite(zm))) {
      return(list(summary = NULL, bounds = NULL, looks = looks, futility = NULL))
    }
    tt <- ifr[[fi]]
    if (fut_beta$binding) {
      gb <- .gs_bounds_binding(tt, alpha = fut_beta$level, sf.eff = fut_beta$sf.eff,
                               param.eff = fut_beta$param.eff, futility = "beta",
                               sf.fut = fut_beta$sf.fut, param.fut = fut_beta$param.fut,
                               beta = fut_beta$beta, mean = zm)
    } else {
      gb <- gsbound_fast(tt, alpha = fut_beta$level, sf.eff = fut_beta$sf.eff,
                         param.eff = fut_beta$param.eff, futility = "beta",
                         sf.fut = fut_beta$sf.fut, param.fut = fut_beta$param.fut,
                         beta = fut_beta$beta, mean = zm)
    }
    fb <- gb$lower[seq_len(nlook - 1L)]
    fb[!is.finite(fb)] <- NA_real_
    test_args$futility <- list(hypothesis = fut_beta$hypothesis, bound = fb,
                               binding = fut_beta$binding)
    fut_df <- data.frame(look = seq_len(nlook), info.frac = tt, z.mean = zm,
                         beta.spent = gb$beta.spent, lower = c(fb, NA_real_))
  }
  if (identical(test_args$info.type, "observed")) {
    # bounds at the numbers of events of each trial, with the maximum
    # information of each hypothesis at its mean number of events at the
    # last look
    gt <- do.call(graphtest_fast, c(list(data = res, graph = graph,
                                         info.max = ev_mean[nlook, ]), test_args))
  } else {
    gt <- do.call(graphtest_fast, c(list(data = res, graph = graph, info.frac = ifr),
                                    test_args))
  }
  list(summary = gt$summary, bounds = gt$bounds, looks = looks, futility = fut_df)
}
