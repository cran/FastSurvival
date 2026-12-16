#' Checks and conversions of the arguments of the illness-death model
#'
#' Checks the clocks and the switching arguments of the illness-death model
#' of \code{simdata_fast()}, converts the medians to hazards, and tells
#' whether the switching rules of 2.0.0, the censoring of the first endpoint
#' only, or switching from a calendar time are used (\code{new_rules}) and
#' whether there is dropout. The dropout of \code{d.dist} other than
#' \code{"exponential"} is given the hazard 1 (its times are made from the
#' unit exponential draws of the dropout) and counts as a rule of
#' \code{new_rules}. Used by \code{simdata_fast_id()} and
#' \code{simdata_fast_trial()}.
#'
#' @inheritParams simdata_fast
#' @return A list with the hazards (\code{h01.hazard}, \code{h02.hazard},
#'   \code{h12.hazard}, \code{h12.switch.hazard}, \code{h1s.hazard},
#'   \code{h0s.hazard}, \code{h01.switch.hazard}, \code{h02.switch.hazard},
#'   \code{d.hazard}, \code{d1.hazard}), \code{new_rules},
#'   \code{has_dropout}, and \code{d_dist} (the code of \code{d.dist}: 0
#'   exponential, 1 Weibull, 2 lognormal, 3 log-logistic).
#' @param gumbel.theta,switch.prop,h12.time As in \code{simdata_fast()}: the
#'   Gumbel copula (\code{gumbel.theta}, added in 2.1.0) cannot be combined
#'   with \code{h12.*} and the switching rules, and counts as a rule of
#'   \code{new_rules}.
#' @noRd
id_hazard_args <- function(h01.hazard, h01.median, h02.hazard, h02.median,
                           h12.hazard, h12.median, h12.switch.hazard,
                           h12.switch.median, switch.clock, h12.switch.clock,
                           e1.censor.switch, h1s.hazard, h1s.median,
                           h0s.hazard, h0s.median, h01.switch.hazard,
                           h01.switch.median, h02.switch.hazard,
                           h02.switch.median, switch.aft.factor, d.hazard,
                           d.median, d1.hazard, d1.median, d1.time,
                           switch.start, d.dist = "exponential",
                           d.shape = NULL, d.scale = NULL, d.time = NULL,
                           gumbel.theta = NULL, switch.prop = NULL,
                           h12.time = NULL) {
  if (!(identical(switch.clock, "reset") ||
        identical(switch.clock, "forward"))) {
    stop("'switch.clock' must be \"reset\" or \"forward\"")
  }
  if (!(identical(h12.switch.clock, "switch") ||
        identical(h12.switch.clock, "same"))) {
    stop("'h12.switch.clock' must be \"switch\" or \"same\"")
  }
  if (!is.logical(e1.censor.switch) || length(e1.censor.switch) != 1L ||
      is.na(e1.censor.switch)) {
    stop("'e1.censor.switch' must be TRUE or FALSE")
  }
  # The Gumbel copula of the latent times (gumbel.theta, added in 2.1.0)
  # gives the time of the terminal event also after the intermediate event,
  # so that the hazards after it and the switching rules are not used.
  if (!is.null(gumbel.theta)) {
    with_copula <- list(h12.hazard, h12.median, h12.time, switch.prop,
                        h12.switch.hazard, h12.switch.median, h1s.hazard,
                        h1s.median, h0s.hazard, h0s.median,
                        h01.switch.hazard, h01.switch.median,
                        h02.switch.hazard, h02.switch.median,
                        switch.aft.factor)
    if (!all(vapply(with_copula, is.null, logical(1L))) ||
        !identical(switch.clock, "reset") ||
        !identical(h12.switch.clock, "switch") ||
        isTRUE(e1.censor.switch) || switch.start > 0) {
      stop("'gumbel.theta' cannot be combined with 'h12.*' or the switching ",
           "rules ('switch.prop', 'h12.switch.*', 'h1s.*', 'h0s.*', ",
           "'h01.switch.*', 'h02.switch.*', 'switch.aft.factor', ",
           "'switch.clock', 'h12.switch.clock', 'e1.censor.switch', ",
           "'switch.start'): with the copula the terminal event after the ",
           "intermediate event is at the latent time of 'h02.*'")
    }
  }

  # Resolve transition hazards (exactly one of hazard or median per quantity).
  if (!is.null(h01.hazard) && !is.null(h01.median)) {
    stop("Specify exactly one of 'h01.hazard' and 'h01.median'")
  }
  if (is.null(h01.hazard) && is.null(h01.median)) {
    stop("One of 'h01.hazard' or 'h01.median' must be supplied for the ",
         "illness-death model")
  }
  if (!is.null(h01.median)) h01.hazard <- convert_median_to_hazard(h01.median)

  if (!is.null(h02.hazard) && !is.null(h02.median)) {
    stop("Specify exactly one of 'h02.hazard' and 'h02.median'")
  }
  if (is.null(h02.hazard) && is.null(h02.median)) {
    stop("One of 'h02.hazard' or 'h02.median' must be supplied for the ",
         "illness-death model")
  }
  if (!is.null(h02.median)) h02.hazard <- convert_median_to_hazard(h02.median)

  if (!is.null(h12.hazard) && !is.null(h12.median)) {
    stop("Specify exactly one of 'h12.hazard' and 'h12.median'")
  }
  if (!is.null(h12.median)) h12.hazard <- convert_median_to_hazard(h12.median)

  if (!is.null(h12.switch.hazard) && !is.null(h12.switch.median)) {
    stop("Specify exactly one of 'h12.switch.hazard' and 'h12.switch.median'")
  }
  if (!is.null(h12.switch.median)) {
    h12.switch.hazard <- convert_median_to_hazard(h12.switch.median)
  }

  # Hazards of the switching rules (at most one of hazard and median each)
  one_of <- function(hz, md, nm) {
    if (!is.null(hz) && !is.null(md)) {
      stop("Specify exactly one of '", nm, ".hazard' and '", nm, ".median'")
    }
    if (!is.null(md)) convert_median_to_hazard(md) else hz
  }
  h1s.hazard <- one_of(h1s.hazard, h1s.median, "h1s")
  h0s.hazard <- one_of(h0s.hazard, h0s.median, "h0s")
  h01.switch.hazard <- one_of(h01.switch.hazard, h01.switch.median,
                              "h01.switch")
  h02.switch.hazard <- one_of(h02.switch.hazard, h02.switch.median,
                              "h02.switch")
  d1.hazard <- one_of(d1.hazard, d1.median, "d1")
  if (is.null(d1.hazard) && !is.null(d1.time)) {
    stop("'d1.time' requires 'd1.hazard' or 'd1.median'")
  }
  if (is.null(h0s.hazard) &&
      (!is.null(h01.switch.hazard) || !is.null(h02.switch.hazard))) {
    stop("'h01.switch.*' and 'h02.switch.*' are used only with 'h0s.*' ",
         "(switching before the intermediate event)")
  }
  if (isTRUE(e1.censor.switch) && is.null(h0s.hazard)) {
    stop("'e1.censor.switch' applies to switching before the intermediate ",
         "event, which needs 'h0s.*'")
  }
  if (!is.null(switch.aft.factor) && !is.null(h12.switch.hazard)) {
    stop("Specify at most one of 'switch.aft.factor' and ",
         "'h12.switch.hazard' (or 'h12.switch.median')")
  }
  # A dropout distribution other than the exponential (d.dist, added in
  # 2.1.0) is generated from the unit exponential draws (hazard 1) of the
  # dropout by the kernel of the subgroups, as d1.*.
  d_dist <- dropout_dist_code(d.dist, d.shape, d.scale, d.hazard, d.median,
                              d.time)
  if (d_dist > 0L) d.hazard <- 1
  new_rules <- !is.null(h1s.hazard) || !is.null(h0s.hazard) ||
    !is.null(switch.aft.factor) || identical(switch.clock, "forward") ||
    identical(h12.switch.clock, "same") || isTRUE(e1.censor.switch) ||
    !is.null(d1.hazard) || switch.start > 0 || d_dist > 0L ||
    !is.null(gumbel.theta)

  has_dropout <- !is.null(d.hazard) || !is.null(d.median)
  if (!is.null(d.hazard) && !is.null(d.median)) {
    stop("Specify exactly one of 'd.hazard' and 'd.median'")
  }
  if (!is.null(d.median)) d.hazard <- convert_median_to_hazard(d.median)

  list(h01.hazard = h01.hazard, h02.hazard = h02.hazard,
       h12.hazard = h12.hazard, h12.switch.hazard = h12.switch.hazard,
       h1s.hazard = h1s.hazard, h0s.hazard = h0s.hazard,
       h01.switch.hazard = h01.switch.hazard,
       h02.switch.hazard = h02.switch.hazard, d.hazard = d.hazard,
       d1.hazard = d1.hazard, new_rules = new_rules,
       has_dropout = has_dropout, d_dist = d_dist)
}
