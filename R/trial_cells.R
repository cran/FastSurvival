#' Cell specifications of the groups in one enrollment stream
#'
#' Builds the specification of every subgroup cell of every group for
#' \code{simdata_core_trial()}: for a single endpoint the piecewise
#' exponential pre-computations (or the shape and scale of the distribution)
#' and the dropout, and for the illness-death model the cells of
#' \code{id_group_cells()}. The specifications follow the rules of
#' \code{simdata_fast()} with \code{G} groups: a specification is shared (not
#' a list) or a list with one element per group, and the element of a group is
#' shared or a list with one element per subgroup cell; with one group a list
#' is per cell. Used by \code{trial_spec()} for the call of
#' \code{simdata_fast()} and by \code{adapt_fast()} for each stage. Moved from
#' \code{simdata_fast_trial()} in 2.1.0.
#'
#' @inheritParams simdata_fast
#' @param G Number of groups.
#' @param n_cell Number of subgroup cells (1 without subgroups).
#' @param idm \code{TRUE} for the illness-death model.
#' @param code Distribution of a single endpoint (0 exponential, 1 Weibull, 2
#'   lognormal, 3 log-logistic).
#' @param has_dropout \code{TRUE} when a dropout hazard is given.
#' @param d_dist Code of \code{d.dist} (0 exponential, 1 Weibull, 2
#'   lognormal, 3 log-logistic), with \code{d.shape} and \code{d.scale}.
#' @param gumbel.theta Parameter of the Gumbel copula of the latent times of
#'   the illness-death model (added in 2.1.0), or \code{NULL}.
#' @return A list with one element per group, each a list with one
#'   specification (a list) per cell.
#' @noRd
trial_cells <- function(G, n_cell, idm, code, has_dropout,
                        e.hazard = NULL, e.time = NULL, e.shape = NULL,
                        e.scale = NULL, d.hazard = NULL, d.time = NULL,
                        h01.hazard = NULL, h01.time = NULL,
                        h02.hazard = NULL, h02.time = NULL,
                        h12.hazard = NULL, h12.time = NULL,
                        switch.prop = NULL, h12.switch.hazard = NULL,
                        h12.switch.time = NULL, h1s.hazard = NULL,
                        h1s.time = NULL, h0s.hazard = NULL, h0s.time = NULL,
                        h01.switch.hazard = NULL, h01.switch.time = NULL,
                        h02.switch.hazard = NULL, h02.switch.time = NULL,
                        switch.aft.factor = NULL, switch.clock = "reset",
                        h12.switch.clock = "switch", e1.censor.switch = FALSE,
                        d1.hazard = NULL, d1.time = NULL, switch.start = 0,
                        d_dist = 0L, d.shape = NULL, d.scale = NULL,
                        gumbel.theta = NULL) {
  pick_g <- function(x, g, nm) {
    if (G >= 2L && is.list(x)) {
      if (length(x) != G) {
        stop("For a simulation with ", G, " groups, ", spec_arg_label(nm),
             " must be a single (shared) specification or a list with one ",
             "element per group; it is a list of length ", length(x), ".")
      }
      return(x[[g]])
    }
    x
  }
  pick_c <- function(x, cc, nm) {
    if (!is.list(x)) return(x)
    if (length(x) != n_cell) {
      stop("A per-cell list for ", spec_arg_label(nm),
           " must have one element per subgroup cell (", n_cell,
           " here) but has ", length(x), ".")
    }
    x[[cc]]
  }
  cell_spec <- function(x, g, cc, nm) pick_c(pick_g(x, g, nm), cc, nm)

  empty_spec <- list(hazard = 1, fin_time = numeric(0), cum_haz = numeric(0))
  if (idm) {
    cells <- lapply(seq_len(G), function(g) {
      id_group_cells(
        g = g, n_cell = n_cell, cell_spec = cell_spec, h01.hazard = h01.hazard,
        h01.time = h01.time, h02.hazard = h02.hazard, h02.time = h02.time,
        h12.hazard = h12.hazard, h12.time = h12.time,
        switch.prop = switch.prop, h12.switch.hazard = h12.switch.hazard,
        h12.switch.time = h12.switch.time, has_dropout = has_dropout,
        d.hazard = d.hazard, d.time = d.time, h1s.hazard = h1s.hazard,
        h1s.time = h1s.time, h0s.hazard = h0s.hazard, h0s.time = h0s.time,
        h01.switch.hazard = h01.switch.hazard,
        h01.switch.time = h01.switch.time,
        h02.switch.hazard = h02.switch.hazard,
        h02.switch.time = h02.switch.time,
        switch.aft.factor = switch.aft.factor, switch.clock = switch.clock,
        h12.switch.clock = h12.switch.clock,
        e1.censor.switch = e1.censor.switch, d1.hazard = d1.hazard,
        d1.time = d1.time, switch.start = switch.start, d_dist = d_dist,
        d.shape = d.shape, d.scale = d.scale, gumbel.theta = gumbel.theta)
    })
  } else {
    cells <- lapply(seq_len(G), function(g) {
      par <- dist_cell_par(pick_g(e.shape, g, "e.shape"),
                           pick_g(e.scale, g, "e.scale"), n_cell, code)
      d_par <- dist_cell_par(pick_g(d.shape, g, "d.shape"),
                             pick_g(d.scale, g, "d.scale"), n_cell, d_dist,
                             "d")
      lapply(seq_len(n_cell), function(cc) {
        e <- if (code == 0L) {
          piecewise_precompute(cell_spec(e.hazard, g, cc, "e.hazard"),
                               cell_spec(e.time, g, cc, "e.time"), "e")
        } else {
          empty_spec
        }
        d <- if (has_dropout) {
          piecewise_precompute(cell_spec(d.hazard, g, cc, "d.hazard"),
                               cell_spec(d.time, g, cc, "d.time"), "d")
        } else {
          empty_spec
        }
        list(e_haz = e$hazard, e_fin = e$fin_time, e_cum = e$cum_haz,
             dist = as.integer(code), shape = par[[cc]][1L],
             scale = par[[cc]][2L],
             d_haz = d$hazard, d_fin = d$fin_time, d_cum = d$cum_haz,
             d_dist = as.integer(d_dist), d_shape = d_par[[cc]][1L],
             d_scale = d_par[[cc]][2L])
      })
    })
  }

  cells
}
