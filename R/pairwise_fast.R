#' Pairwise comparisons of each experimental arm against a shared control
#'
#' Runs the two-group analysis of \code{\link{analysis_fast}} once for each
#' experimental arm against a common control arm, on multi-arm simulated data
#' such as the output of \code{\link{simdata_fast}} with a length-greater-than-two
#' \code{n}. The contrasts are analyzed at a shared set of looks, and the results
#' are stacked into one long data frame with an \code{arm} column, optionally with
#' a Bonferroni-adjusted p-value across the contrasts.
#'
#' @details
#' Three timing regimes are supported, exactly one of which must be requested.
#'
#' With \code{time.looks}, every contrast is analyzed at the same fixed calendar
#' time or times, so all contrasts share the same data cutoff by construction.
#'
#' With \code{event.looks}, the analysis is event-driven and \code{primary} names
#' the experimental arm whose control-versus-arm comparison defines the data
#' cutoff. The primary contrast is analyzed at the requested cumulative event
#' counts, its per-simulation calendar cutoffs are recorded, and then every
#' contrast, including the primary one, is analyzed at those same cutoffs. This
#' reproduces the standard design in which the primary event-driven analysis
#' fixes a single data cutoff at which all comparisons are performed. For a
#' simulation in which the primary event target is not reached at a look, that
#' look is marked with \code{reached = FALSE}, and its counts and statistics are
#' \code{NA} for every contrast. The shared cutoffs are computed by \code{\link{cutoff_fast}} on the
#' events of the control and primary arms.
#'
#' With \code{event.looks} and \code{cutoff.by = "each"}, each contrast is
#' instead analyzed at its own cutoffs, the calendar times of the requested
#' event counts of the control arm and that experimental arm, so that the
#' contrasts are analyzed at different calendar times (\code{primary} is not
#' needed and is ignored). A look whose target is not reached in a simulation
#' is marked with \code{reached = FALSE} for that contrast only.
#'
#' With \code{cutoff.looks}, every contrast is analyzed at the supplied
#' per-simulation calendar cutoffs, for example those returned by
#' \code{\link{cutoff_fast}} for a combination of event and calendar-time rules.
#' A look that is not reached in a simulation (\code{NA} cutoff) is marked with
#' \code{reached = FALSE} and \code{NA} counts and statistics, as in the
#' event-driven regime. This differs from \code{\link{analysis_fast}}, which
#' analyzes the full data at an unreached look; in
#' \code{\link{simsummary_fast}} an unreached look of \code{pairwise_fast}
#' output therefore never crosses a boundary.
#'
#' The Bonferroni option multiplies each p-value by the number of contrasts and
#' caps it at one, controlling the family-wise error rate across the
#' control-versus-arm comparisons at each look. Multiplicity across looks is a
#' separate matter handled by group sequential boundaries in
#' \code{\link{simsummary_fast}}, not by this adjustment; given the output of
#' this function, \code{simsummary_fast} summarizes each arm separately (the
#' Bonferroni-adjusted p-values can be used there through
#' \code{p.col = "p.adj"}).
#'
#' This is a single-endpoint helper: it analyzes the columns named by
#' \code{tte.col} and \code{event.col} (by default \code{tte} and
#' \code{event}) and does not support subgroups. Comparisons for a second
#' endpoint are obtained by calling \code{pairwise_fast} again with that
#' endpoint's columns. With \code{event.looks}, the events of the primary
#' contrast are counted on the same columns.
#'
#' @param data A data frame of simulated trial data with columns \code{sim},
#'   \code{group}, \code{accrual_time}, and the columns named by
#'   \code{tte.col} and \code{event.col} (by default \code{tte} and
#'   \code{event}), as produced by \code{\link{simdata_fast}}.
#' @param control The group label of the control arm.
#' @param event.looks A numeric vector of target cumulative event counts for the
#'   primary contrast, one per look. Mutually exclusive with \code{time.looks}
#'   and \code{cutoff.looks}; requires \code{primary}.
#' @param time.looks A numeric vector of calendar times, one per look. Mutually
#'   exclusive with \code{event.looks} and \code{cutoff.looks}.
#' @param cutoff.looks A numeric matrix of per-simulation calendar cutoffs with
#'   one row per simulated trial and one column per look, as returned by
#'   \code{\link{cutoff_fast}}. Mutually exclusive with \code{event.looks} and
#'   \code{time.looks}. See \code{\link{analysis_fast}} for how the rows are
#'   matched to the simulations. It can also be a function of one argument,
#'   as in \code{\link{analysis_fast}}, which is applied to the whole
#'   \code{data} (all arms) before the contrasts are formed.
#' @param primary The group label of the experimental arm whose control-versus-arm
#'   comparison defines the shared calendar cutoff. Required with
#'   \code{event.looks} and ignored with \code{time.looks} and
#'   \code{cutoff.looks}.
#' @param arms A vector of experimental arm labels to compare against the control.
#'   Defaults to every group other than \code{control}.
#' @param stat The test statistic passed to \code{\link{analysis_fast}} (for
#'   example \code{"logrank"}, \code{"coxph"}, or \code{"rmst"}).
#' @param adjust Multiplicity adjustment across contrasts. Either \code{"none"}
#'   (default) or \code{"bonferroni"}, which adds a \code{p.adj} column.
#' @param p.col The name of the p-value column to adjust. By default it is the
#'   column matching the chosen \code{stat} (for example \code{"logrank.p"}).
#' @param tte.col A single character string naming the column of \code{data}
#'   with the observed time to event. Defaults to \code{"tte"}, as in
#'   \code{\link{analysis_fast}} and \code{\link{cutoff_fast}}.
#' @param event.col A single character string naming the column of
#'   \code{data} with the event indicator. Defaults to \code{"event"}.
#' @param cutoff.by With \code{event.looks}, how the cutoffs of the contrasts
#'   are determined: \code{"primary"} (default) analyzes every contrast at the
#'   cutoffs of the primary contrast, and \code{"each"} analyzes each contrast
#'   at the cutoffs given by the events of its own two arms. \code{"each"}
#'   cannot be used with \code{time.looks} or \code{cutoff.looks}. It follows
#'   \code{...} and is matched only by its full name.
#' @param ... Further arguments passed to \code{\link{analysis_fast}}, such as
#'   \code{side}, \code{conf.level}, \code{tau}, \code{rho}, and \code{gamma}.
#'   The argument \code{by.subgroup} is not supported.
#'
#' @return A data frame with one row per contrast, look, and simulation. The
#'   first column is \code{arm} (the experimental arm compared against
#'   \code{control}), followed by the columns returned by
#'   \code{\link{analysis_fast}}: \code{sim}, \code{look}, \code{look.value},
#'   \code{cutoff}, \code{reached}, the enrollment and event counts, and the
#'   statistic columns for the chosen \code{stat}. When \code{adjust =
#'   "bonferroni"} a \code{p.adj} column is appended.
#'
#' @examples
#' # Three-arm trial: control (group 1) and two experimental arms.
#' dfk <- simdata_fast(
#'   nsim     = 100,
#'   n        = c(120, 120, 120),
#'   a.time   = c(0, 12),
#'   a.rate   = 360 / 12,
#'   e.median = list(12, 16, 20),
#'   seed     = 8
#' )
#'
#' # Fixed calendar look at month 30, Bonferroni across the two contrasts.
#' pw <- pairwise_fast(dfk, control = 1, time.looks = 30,
#'                     stat = "logrank", side = 1, adjust = "bonferroni")
#' head(pw)
#'
#' # Event-driven: arm 3 is the primary contrast and its 200th control-plus-arm-3
#' # event fixes the cutoff at which both contrasts are analyzed.
#' pw2 <- pairwise_fast(dfk, control = 1, event.looks = 200, primary = 3,
#'                      stat = "logrank", side = 1, adjust = "bonferroni")
#' head(pw2)
#'
#' # Each contrast at the 200th event of its own two arms.
#' pw3 <- pairwise_fast(dfk, control = 1, event.looks = 200, cutoff.by = "each",
#'                      stat = "logrank", side = 1)
#' tapply(pw3$cutoff, pw3$arm, mean)
#'
#' # A cutoff rule given as a function of the data, in a chain with the
#' # native pipe
#' dfk |>
#'   pairwise_fast(control = 1, side = 1, adjust = "bonferroni",
#'                 cutoff.looks = function(x) cutoff_fast(x, time.looks = 30)) |>
#'   head()
#'
#' @seealso \code{\link{simdata_fast}}, \code{\link{analysis_fast}},
#'   \code{\link{cutoff_fast}}
#'
#' @export
pairwise_fast <- function(data, control,
                          event.looks = NULL, time.looks = NULL,
                          primary = NULL, arms = NULL,
                          stat = "logrank",
                          adjust = c("none", "bonferroni"),
                          p.col = NULL, cutoff.looks = NULL,
                          tte.col = "tte", event.col = "event", ...,
                          cutoff.by = c("primary", "each")) {
  adjust <- match.arg(adjust)
  cutoff.by <- match.arg(cutoff.by)
  dots <- list(...)
  if (isTRUE(dots$by.subgroup)) {
    stop("pairwise_fast() does not support 'by.subgroup'; it compares each arm ",
         "against the control on the pooled population.")
  }
  if (!is.character(tte.col) || length(tte.col) != 1L ||
      !is.character(event.col) || length(event.col) != 1L) {
    stop("'tte.col' and 'event.col' must be single character strings")
  }
  if (is.null(data[["sim"]]) || is.null(data[["group"]]) ||
      is.null(data[[tte.col]]) || is.null(data[[event.col]]) ||
      is.null(data[["accrual_time"]])) {
    stop("'data' must have 'sim', 'group', 'accrual_time', '", tte.col,
         "', and '", event.col, "' columns, as produced by simdata_fast().")
  }

  # A function of the data gives the cutoffs of all arms (for a chain with |>)
  if (is.function(cutoff.looks)) {
    cutoff.looks <- cutoff.looks(data)
    if (!is.numeric(cutoff.looks)) {
      stop("the function given as 'cutoff.looks' must return a numeric ",
           "matrix or vector, such as the result of cutoff_fast()")
    }
  }
  has_event  <- !is.null(event.looks)
  has_time   <- !is.null(time.looks)
  has_cutoff <- !is.null(cutoff.looks)
  if (has_event + has_time + has_cutoff != 1L) {
    stop("Supply exactly one of 'event.looks', 'time.looks', or ",
         "'cutoff.looks'.")
  }
  each <- identical(cutoff.by, "each")
  if (each && !has_event) {
    stop("'cutoff.by = \"each\"' requires 'event.looks'; with 'time.looks' ",
         "or 'cutoff.looks' every contrast is analyzed at the same cutoffs.")
  }

  groups <- sort(unique(data$group))
  if (!control %in% groups) {
    stop("'control' (", control, ") is not among the group labels in 'data'.")
  }
  if (is.null(arms)) arms <- setdiff(groups, control)
  arms <- sort(unique(arms))
  if (length(arms) < 1L) {
    stop("No experimental arms to compare against the control.")
  }
  if (any(arms == control)) {
    stop("'arms' must not include the control group.")
  }
  if (!all(arms %in% groups)) {
    stop("'arms' contains labels not present in 'data': ",
         paste(setdiff(arms, groups), collapse = ", "))
  }

  # Resolve the p-value column to adjust from the analysis output names.
  p_col_of <- function(nms) {
    if (!is.null(p.col)) {
      if (!p.col %in% nms) {
        stop("'p.col' (", p.col, ") is not a column of the analysis output.")
      }
      return(p.col)
    }
    cand <- grep("\\.p(\\.rah)?$", nms, value = TRUE)
    # Primary p-value column of each statistic
    p_map <- c(logrank = "logrank.p", coxph = "cox.p", rmst = "rmst.p",
               maxcombo = "maxcombo.p", ahsw = "ahsw.p.rah",
               milestone = "milestone.p", rmw = "rmw.p", ahr = "ahr.p",
               medsurv = "medsurv.p", wkm = "wkm.p", wmst = "wmst.p")
    pref <- intersect(unname(p_map[intersect(stat, names(p_map))]), cand)
    if (length(pref) == 1L) return(pref)
    if (length(pref) == 0L && length(cand) == 1L) return(cand)
    stop("Could not determine the p-value column automatically; supply 'p.col'. ",
         "Candidates: ", paste(cand, collapse = ", "))
  }

  add_bonferroni <- function(out) {
    if (adjust == "none") return(out)
    pc <- p_col_of(names(out))
    out[["p.adj"]] <- pmin(1, out[[pc]] * length(arms))
    out
  }

  # ---- Fixed calendar looks: all contrasts share the same time.looks --------
  if (has_time) {
    blocks <- lapply(arms, function(j) {
      sub <- data[data$group %in% c(control, j), , drop = FALSE]
      res <- analysis_fast(sub, control = control, time.looks = time.looks,
                           stat = stat, tte.col = tte.col,
                           event.col = event.col, ...)
      cbind(arm = j, res)
    })
    out <- do.call(rbind, blocks)
    out <- out[order(out$look, out$arm, out$sim), , drop = FALSE]
    rownames(out) <- NULL
    return(add_bonferroni(out))
  }

  # ---- Event-driven: the primary contrast defines the shared cutoff ---------
  if (has_event && !each) {
    if (is.null(primary)) {
      stop("With 'event.looks', 'primary' must name the experimental arm whose ",
           "event-driven analysis defines the shared calendar cutoff.")
    }
    if (length(primary) != 1L || !primary %in% arms) {
      stop("'primary' must be a single experimental arm listed in 'arms'.")
    }
    # Calendar time of each target event of the primary contrast (control plus
    # primary arm), per simulation; NA where the target is not reached.
    cutoff.looks <- cutoff_fast(
      data, event.looks = event.looks,
      event.subset = data$group %in% c(control, primary),
      tte.col = tte.col, event.col = event.col
    )
  }

  # ---- Per-simulation cutoffs shared by every contrast ----------------------
  id_cols <- c("arm", "sim", "look", "look.value", "cutoff", "reached")
  blocks <- lapply(arms, function(j) {
    in_j <- data$group %in% c(control, j)
    sub  <- data[in_j, , drop = FALSE]
    # With cutoff.by = "each", the cutoffs of the contrast come from the
    # events of its own two arms.
    cut_j <- if (each) {
      cutoff_fast(data, event.looks = event.looks, event.subset = in_j,
                  tte.col = tte.col, event.col = event.col)
    } else {
      cutoff.looks
    }
    res <- analysis_fast(sub, control = control, cutoff.looks = cut_j,
                         stat = stat, tte.col = tte.col,
                         event.col = event.col, ...)
    out_j <- cbind(arm = j, res)
    # A look whose shared trigger was not met carries no statistics.
    if (any(!out_j$reached)) {
      blank_cols <- setdiff(names(out_j), id_cols)
      out_j[!out_j$reached, blank_cols] <- NA
    }
    out_j
  })
  out <- do.call(rbind, blocks)
  out <- out[order(out$look, out$arm, out$sim), , drop = FALSE]
  rownames(out) <- NULL
  add_bonferroni(out)
}
