#' Model of the generation in one enrollment stream
#'
#' Checks the arguments of the model of \code{simdata_fast()} (a single
#' endpoint, or the illness-death model with its switching rules) and converts
#' the medians to hazards, for the generation in one enrollment stream per
#' simulated trial. Used by \code{trial_spec()} for the call of
#' \code{simdata_fast()} and by \code{adapt_fast()} for the specifications of
#' the patients enrolled after a cutoff; the arguments are those of
#' \code{simdata_fast()} that \code{adapt_fast()} can change, and
#' \code{switch.start}. Moved from \code{simdata_fast_trial()} in 2.1.0. The
#' dropout of \code{d.dist} other than \code{"exponential"} is given the
#' hazard 1, and its code, shape, and scale are passed to
#' \code{trial_cells()} (\code{d_dist}, \code{d.shape}, \code{d.scale} in
#' \code{cell_args}). The Gumbel copula of the latent times
#' (\code{gumbel.theta}, added in 2.1.0) is checked by \code{id_hazard_args()}
#' and passed to \code{trial_cells()}.
#'
#' @inheritParams simdata_fast
#' @return A list with \code{idm} (\code{TRUE} for the illness-death model),
#'   \code{code} (the distribution of a single endpoint: 0 exponential, 1
#'   Weibull, 2 lognormal, 3 log-logistic), \code{has_dropout},
#'   \code{has_d1} (the censoring of the first endpoint only is given),
#'   \code{spec_args} (the specifications that tell whether a call with a
#'   total \code{n} has two groups), \code{cell_args} (the arguments of
#'   \code{trial_cells()}), and \code{switch.start}.
#' @noRd
trial_model <- function(e.hazard, e.median, e.time, e.dist, e.shape, e.scale,
                        d.hazard, d.median, d.time,
                        h01.hazard, h01.median, h01.time,
                        h02.hazard, h02.median, h02.time,
                        h12.hazard, h12.median, h12.time,
                        switch.prop,
                        h12.switch.hazard, h12.switch.median,
                        h12.switch.time, switch.clock,
                        h1s.hazard, h1s.median, h1s.time,
                        h12.switch.clock, switch.aft.factor,
                        h0s.hazard, h0s.median, h0s.time,
                        h01.switch.hazard, h01.switch.median,
                        h01.switch.time,
                        h02.switch.hazard, h02.switch.median,
                        h02.switch.time, e1.censor.switch,
                        d1.hazard, d1.median, d1.time, switch.start,
                        d.dist = "exponential", d.shape = NULL,
                        d.scale = NULL, gumbel.theta = NULL) {
  idm <- !is.null(h01.hazard) || !is.null(h01.median) ||
    !is.null(h02.hazard) || !is.null(h02.median)

  # ---- Specifications of the model ----------------------------------------
  if (idm) {
    if (!is.null(e.hazard) || !is.null(e.median) || !is.null(e.time) ||
        !is.null(e.shape) || !is.null(e.scale) ||
        !identical(e.dist, "exponential")) {
      stop("Specify the illness-death model with 'h01.*' / 'h02.*', not ",
           "'e.hazard' / 'e.median' / 'e.dist'.")
    }
    a <- id_hazard_args(
      h01.hazard = h01.hazard, h01.median = h01.median,
      h02.hazard = h02.hazard, h02.median = h02.median,
      h12.hazard = h12.hazard, h12.median = h12.median,
      h12.switch.hazard = h12.switch.hazard,
      h12.switch.median = h12.switch.median, switch.clock = switch.clock,
      h12.switch.clock = h12.switch.clock, e1.censor.switch = e1.censor.switch,
      h1s.hazard = h1s.hazard, h1s.median = h1s.median,
      h0s.hazard = h0s.hazard, h0s.median = h0s.median,
      h01.switch.hazard = h01.switch.hazard,
      h01.switch.median = h01.switch.median,
      h02.switch.hazard = h02.switch.hazard,
      h02.switch.median = h02.switch.median,
      switch.aft.factor = switch.aft.factor, d.hazard = d.hazard,
      d.median = d.median, d1.hazard = d1.hazard, d1.median = d1.median,
      d1.time = d1.time, switch.start = switch.start, d.dist = d.dist,
      d.shape = d.shape, d.scale = d.scale, d.time = d.time,
      gumbel.theta = gumbel.theta, switch.prop = switch.prop,
      h12.time = h12.time)
    d_dist            <- a$d_dist
    h01.hazard        <- a$h01.hazard
    h02.hazard        <- a$h02.hazard
    h12.hazard        <- a$h12.hazard
    h12.switch.hazard <- a$h12.switch.hazard
    h1s.hazard        <- a$h1s.hazard
    h0s.hazard        <- a$h0s.hazard
    h01.switch.hazard <- a$h01.switch.hazard
    h02.switch.hazard <- a$h02.switch.hazard
    d.hazard          <- a$d.hazard
    d1.hazard         <- a$d1.hazard
    has_dropout       <- a$has_dropout
    spec_args <- list(h01.hazard = h01.hazard, h02.hazard = h02.hazard,
                      h12.hazard = h12.hazard,
                      h12.switch.hazard = h12.switch.hazard,
                      switch.prop = switch.prop, d.hazard = d.hazard,
                      h1s.hazard = h1s.hazard, h0s.hazard = h0s.hazard,
                      h01.switch.hazard = h01.switch.hazard,
                      h02.switch.hazard = h02.switch.hazard,
                      switch.aft.factor = switch.aft.factor,
                      d1.hazard = d1.hazard, d.shape = d.shape,
                      d.scale = d.scale, gumbel.theta = gumbel.theta)
    code <- 0L
  } else {
    id_only <- list(h12.hazard, h12.median, h12.time, switch.prop,
                    h12.switch.hazard, h12.switch.median, h12.switch.time,
                    h1s.hazard, h1s.median, h1s.time, switch.aft.factor,
                    h0s.hazard, h0s.median, h0s.time,
                    h01.switch.hazard, h01.switch.median, h01.switch.time,
                    h02.switch.hazard, h02.switch.median, h02.switch.time,
                    d1.hazard, d1.median, d1.time, gumbel.theta)
    if (!all(vapply(id_only, is.null, logical(1L))) ||
        !identical(switch.clock, "reset") ||
        !identical(h12.switch.clock, "switch") ||
        !identical(e1.censor.switch, FALSE) || switch.start > 0) {
      stop("The arguments of the transitions and the switching rules ",
           "('h12.*', 'switch.*', 'h1s.*', 'h0s.*', 'h01.switch.*', ",
           "'h02.switch.*', 'e1.censor.switch', 'd1.*', 'switch.start', ",
           "'gumbel.theta') are used only with the illness-death model ",
           "('h01.*' / 'h02.*')")
    }
    code <- match(e.dist, c("exponential", "weibull", "lognormal",
                            "loglogistic")) - 1L
    if (code > 0L) {
      if (!is.null(e.hazard) || !is.null(e.median) || !is.null(e.time)) {
        stop("With 'e.dist = \"", e.dist, "\"', give 'e.shape' and ",
             "'e.scale' instead of 'e.hazard', 'e.median', and 'e.time'")
      }
      if (is.null(e.shape) || is.null(e.scale)) {
        stop("'e.shape' and 'e.scale' must be supplied with 'e.dist = \"",
             e.dist, "\"'")
      }
    } else {
      if (!is.null(e.shape) || !is.null(e.scale)) {
        stop("'e.shape' and 'e.scale' are used with 'e.dist' other than ",
             "\"exponential\"")
      }
      if (!is.null(e.hazard) && !is.null(e.median)) {
        stop("Specify exactly one of 'e.hazard' and 'e.median', not both")
      }
      if (is.null(e.hazard) && is.null(e.median)) {
        stop("One of 'e.hazard' or 'e.median' must be supplied")
      }
      if (!is.null(e.median)) e.hazard <- convert_median_to_hazard(e.median)
    }
    # A dropout distribution other than the exponential (d.dist) is made
    # from the unit exponential draws (hazard 1) of the dropout.
    d_dist <- dropout_dist_code(d.dist, d.shape, d.scale, d.hazard, d.median,
                                d.time)
    if (d_dist > 0L) d.hazard <- 1
    if (!is.null(d.hazard) && !is.null(d.median)) {
      stop("Specify exactly one of 'd.hazard' and 'd.median', not both")
    }
    if (!is.null(d.median)) d.hazard <- convert_median_to_hazard(d.median)
    has_dropout <- !is.null(d.hazard)
    spec_args <- list(e.hazard = e.hazard, d.hazard = d.hazard,
                      e.shape = e.shape, e.scale = e.scale,
                      d.shape = d.shape, d.scale = d.scale)
  }

  # The arguments of trial_cells(), with the hazards converted from medians
  cell_args <- if (idm) {
    list(h01.hazard = h01.hazard, h01.time = h01.time,
         h02.hazard = h02.hazard, h02.time = h02.time,
         h12.hazard = h12.hazard, h12.time = h12.time,
         switch.prop = switch.prop, h12.switch.hazard = h12.switch.hazard,
         h12.switch.time = h12.switch.time, d.hazard = d.hazard,
         d.time = d.time, h1s.hazard = h1s.hazard, h1s.time = h1s.time,
         h0s.hazard = h0s.hazard, h0s.time = h0s.time,
         h01.switch.hazard = h01.switch.hazard,
         h01.switch.time = h01.switch.time,
         h02.switch.hazard = h02.switch.hazard,
         h02.switch.time = h02.switch.time,
         switch.aft.factor = switch.aft.factor, switch.clock = switch.clock,
         h12.switch.clock = h12.switch.clock,
         e1.censor.switch = e1.censor.switch, d1.hazard = d1.hazard,
         d1.time = d1.time, switch.start = switch.start, d_dist = d_dist,
         d.shape = d.shape, d.scale = d.scale, gumbel.theta = gumbel.theta)
  } else {
    list(e.hazard = e.hazard, e.time = e.time, e.shape = e.shape,
         e.scale = e.scale, d.hazard = d.hazard, d.time = d.time,
         d_dist = d_dist, d.shape = d.shape, d.scale = d.scale)
  }
  list(idm = idm, code = code, has_dropout = has_dropout,
       has_d1 = idm && !is.null(d1.hazard), spec_args = spec_args,
       cell_args = cell_args, switch.start = switch.start)
}
