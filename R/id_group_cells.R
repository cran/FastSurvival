#' Cell specifications of one group of the illness-death model
#'
#' Builds the specification of every subgroup cell of group \code{g} for
#' the kernels of the illness-death model (\code{simdata_core_id_sub()} and
#' \code{simdata_core_trial()}): the piecewise-exponential
#' pre-computations of the transition, switching, and dropout hazards, the
#' switching probability, the acceleration factor, the flags of the
#' switching rules, and the censoring of the first endpoint only. The
#' hazards have already been converted from medians
#' (\code{id_hazard_args()}). Moved from \code{simdata_fast_id_sub()} in
#' 2.1.0.
#'
#' @inheritParams simdata_fast
#' @param g Group (1-based).
#' @param n_cell Number of subgroup cells (1 without subgroups).
#' @param cell_spec A function of (\code{x}, \code{g}, \code{cc},
#'   \code{nm}) giving the element of the argument \code{x} (named
#'   \code{nm}) for group \code{g} and cell \code{cc}.
#' @param has_dropout \code{TRUE} when a dropout hazard is given.
#' @param d_dist Code of \code{d.dist} (0 exponential, 1 Weibull, 2
#'   lognormal, 3 log-logistic); \code{d.shape} and \code{d.scale} are picked
#'   for the cell with \code{cell_spec} as the hazards.
#' @param gumbel.theta Parameter of the Gumbel copula of the latent times
#'   (added in 2.1.0), picked for the cell with \code{cell_spec}; \code{NULL}
#'   without the copula (element \code{gumbel_theta} 0).
#' @return A list with one specification (a list) per cell.
#' @noRd
id_group_cells <- function(g, n_cell, cell_spec, h01.hazard, h01.time,
                           h02.hazard, h02.time, h12.hazard, h12.time,
                           switch.prop, h12.switch.hazard, h12.switch.time,
                           has_dropout, d.hazard, d.time, h1s.hazard,
                           h1s.time, h0s.hazard, h0s.time, h01.switch.hazard,
                           h01.switch.time, h02.switch.hazard,
                           h02.switch.time, switch.aft.factor, switch.clock,
                           h12.switch.clock, e1.censor.switch, d1.hazard,
                           d1.time, switch.start, d_dist = 0L,
                           d.shape = NULL, d.scale = NULL,
                           gumbel.theta = NULL) {
  empty_spec <- list(hazard = 1, fin_time = numeric(0), cum_haz = numeric(0))
  lapply(seq_len(n_cell), function(cc) {
    h01 <- piecewise_precompute(cell_spec(h01.hazard, g, cc, "h01.hazard"),
                                cell_spec(h01.time, g, cc, "h01.time"),
                                "h01")
    h02 <- piecewise_precompute(cell_spec(h02.hazard, g, cc, "h02.hazard"),
                                cell_spec(h02.time, g, cc, "h02.time"),
                                "h02")
    # The post-event no-switch hazard defaults to the direct terminal hazard.
    h12 <- if (is.null(h12.hazard)) h02 else
      piecewise_precompute(cell_spec(h12.hazard, g, cc, "h12.hazard"),
                           cell_spec(h12.time, g, cc, "h12.time"),
                           "h12")
    sw <- if (is.null(switch.prop)) 0 else
      cell_spec(switch.prop, g, cc, "switch.prop")
    if (is.null(sw)) sw <- 0
    if (!is.numeric(sw) || length(sw) != 1L || !is.finite(sw) || sw < 0 ||
        sw > 1) {
      stop("Each 'switch.prop' value must be a single probability in [0, 1]")
    }
    # Switching rules of 2.0.0
    aft <- if (is.null(switch.aft.factor)) NULL else
      cell_spec(switch.aft.factor, g, cc, "switch.aft.factor")
    if (!is.null(aft) && (!is.numeric(aft) || length(aft) != 1L ||
                          !is.finite(aft) || aft <= 0)) {
      stop("Each 'switch.aft.factor' value must be a single positive ",
           "number")
    }
    h1s <- if (is.null(h1s.hazard)) NULL else
      piecewise_precompute(cell_spec(h1s.hazard, g, cc, "h1s.hazard"),
                           cell_spec(h1s.time, g, cc, "h1s.time"),
                           "h1s")
    h0s <- if (is.null(h0s.hazard)) NULL else
      piecewise_precompute(cell_spec(h0s.hazard, g, cc, "h0s.hazard"),
                           cell_spec(h0s.time, g, cc, "h0s.time"),
                           "h0s")
    post <- !is.null(h1s) && any(h1s$hazard > 0)
    pre  <- !is.null(h0s) && any(h0s$hazard > 0)
    if (pre && !is.null(aft)) {
      stop("'switch.aft.factor' cannot be combined with switching before ",
           "the intermediate event ('h0s.*'); give 'h12.switch.hazard' ",
           "(or 'h12.switch.median') instead")
    }
    if (pre && switch.start > 0) {
      stop("'switch.start' cannot be combined with switching before the ",
           "intermediate event ('h0s.*')")
    }
    if (pre && is.null(h12.switch.hazard)) {
      stop("'h12.switch.hazard' (or 'h12.switch.median') must be supplied ",
           "when any 'h0s.*' is positive")
    }
    if (post && is.null(aft) && is.null(h12.switch.hazard)) {
      stop("'h12.switch.hazard' (or 'h12.switch.median') or ",
           "'switch.aft.factor' must be supplied when any 'h1s.*' is ",
           "positive")
    }
    if (sw > 0 && is.null(aft) && is.null(h12.switch.hazard)) {
      stop("'h12.switch.hazard' (or 'h12.switch.median') must be supplied ",
           "when any 'switch.prop' is positive")
    }
    h12s <- if ((sw > 0 || pre || post) && !is.null(h12.switch.hazard)) {
      piecewise_precompute(
        cell_spec(h12.switch.hazard, g, cc, "h12.switch.hazard"),
        cell_spec(h12.switch.time, g, cc, "h12.switch.time"),
        "h12.switch")
    } else {
      empty_spec
    }
    # Hazards after a switch before the intermediate event (default: those
    # without the switch), and the switching hazards that are used.
    h01s <- if (!pre) empty_spec else if (is.null(h01.switch.hazard)) h01 else
      piecewise_precompute(
        cell_spec(h01.switch.hazard, g, cc, "h01.switch.hazard"),
        cell_spec(h01.switch.time, g, cc, "h01.switch.time"),
        "h01.switch")
    h02s <- if (!pre) empty_spec else if (is.null(h02.switch.hazard)) h02 else
      piecewise_precompute(
        cell_spec(h02.switch.hazard, g, cc, "h02.switch.hazard"),
        cell_spec(h02.switch.time, g, cc, "h02.switch.time"),
        "h02.switch")
    h0s_s <- if (pre) h0s else empty_spec
    h1s_s <- if (post) h1s else empty_spec
    d <- if (has_dropout) {
      piecewise_precompute(cell_spec(d.hazard, g, cc, "d.hazard"),
                           cell_spec(d.time, g, cc, "d.time"),
                           "d")
    } else {
      empty_spec
    }
    # Censoring of the first endpoint only (d1.*), used in the cells where
    # it is positive in some piece.
    d1 <- if (is.null(d1.hazard)) NULL else
      piecewise_precompute(cell_spec(d1.hazard, g, cc, "d1.hazard"),
                           cell_spec(d1.time, g, cc, "d1.time"),
                           "d1")
    has_d1 <- !is.null(d1) && any(d1$hazard > 0)
    d1_s   <- if (has_d1) d1 else empty_spec
    # Shape and scale of the dropout of d.dist (c(1, 1), unused, for the
    # exponential).
    d_par <- dist_cell_par(cell_spec(d.shape, g, cc, "d.shape"),
                           cell_spec(d.scale, g, cc, "d.scale"), 1L,
                           d_dist, "d")[[1L]]
    # Gumbel copula of the latent times (gumbel.theta), in every cell when
    # it is given.
    th <- 0
    if (!is.null(gumbel.theta)) {
      th <- cell_spec(gumbel.theta, g, cc, "gumbel.theta")
      if (!is.numeric(th) || length(th) != 1L || !is.finite(th) || th < 1) {
        stop("Each 'gumbel.theta' value must be a single number of at least 1")
      }
    }
    list(h01_haz = h01$hazard, h01_fin = h01$fin_time, h01_cum = h01$cum_haz,
         h02_haz = h02$hazard, h02_fin = h02$fin_time, h02_cum = h02$cum_haz,
         h12_haz = h12$hazard, h12_fin = h12$fin_time, h12_cum = h12$cum_haz,
         h12s_haz = h12s$hazard, h12s_fin = h12s$fin_time,
         h12s_cum = h12s$cum_haz,
         d_haz = d$hazard, d_fin = d$fin_time, d_cum = d$cum_haz,
         sw = as.numeric(sw),
         h0s_haz = h0s_s$hazard, h0s_fin = h0s_s$fin_time,
         h0s_cum = h0s_s$cum_haz,
         h01s_haz = h01s$hazard, h01s_fin = h01s$fin_time,
         h01s_cum = h01s$cum_haz,
         h02s_haz = h02s$hazard, h02s_fin = h02s$fin_time,
         h02s_cum = h02s$cum_haz,
         h1s_haz = h1s_s$hazard, h1s_fin = h1s_s$fin_time,
         h1s_cum = h1s_s$cum_haz,
         aft = if (is.null(aft)) 0 else as.numeric(aft),
         pre = pre, post = post,
         forward = identical(switch.clock, "forward"),
         h12s_same = identical(h12.switch.clock, "same"),
         censor_e1 = isTRUE(e1.censor.switch),
         d1_haz = d1_s$hazard, d1_fin = d1_s$fin_time, d1_cum = d1_s$cum_haz,
         has_d1 = has_d1, d_dist = as.integer(d_dist),
         d_shape = d_par[1L], d_scale = d_par[2L],
         gumbel_theta = as.numeric(th))
  })
}
