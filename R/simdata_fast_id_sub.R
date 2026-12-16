#' Illness-death simulation with subgroups
#'
#' Called by simdata_fast_id() when 'prevalence' is supplied. The hazards have
#' already been converted from medians. Every transition, switching, and dropout
#' specification follows the rules of 'e.hazard' with subgroups: in a two-group
#' simulation it is shared (not a list) or a list with one element per group,
#' and each group's element is shared or a list with one element per subgroup
#' cell; in a one-group simulation a list holds one element per cell. All
#' subjects share one accrual process, and the cells are assigned after accrual
#' (see simdata_core_id_sub()). The seed is already set by the caller. The
#' switching rules of 2.0.0 (h1s, h0s, h01.switch, h02.switch,
#' switch.aft.factor, and the clocks) and the censoring of the first endpoint
#' only of 2.1.0 (d1) are passed to the kernel as elements of the cell
#' specifications, and switching from a calendar time (switch.start) as one
#' value; simdata_fast_id() also calls this function, with one cell per
#' group, when they are used without subgroups. The same holds for the
#' dropout of d.dist other than "exponential" (added in 2.1.0), whose shape
#' and scale follow the rules of the hazards, and for the Gumbel copula of
#' the latent times (gumbel.theta, added in 2.1.0), which follows the rules
#' of switch.prop.
#'
#' @inheritParams simdata_fast
#' @param alloc_given \code{TRUE} when \code{alloc} was given in the call of
#'   \code{simdata_fast()}.
#' @param has_dropout \code{TRUE} when a dropout hazard is given.
#' @param d_dist Code of \code{d.dist} (0 exponential, 1 Weibull, 2
#'   lognormal, 3 log-logistic).
#' @return The data frame returned by \code{simdata_fast()} for the
#'   illness-death model.
#' @noRd
simdata_fast_id_sub <- function(nsim, n, alloc, alloc_given,
                                a.time, a.rate, a.prop,
                                h01.hazard, h01.time,
                                h02.hazard, h02.time,
                                h12.hazard, h12.time,
                                switch.prop,
                                h12.switch.hazard, h12.switch.time,
                                has_dropout, d.hazard, d.time,
                                prevalence, fixed.alloc,
                                h1s.hazard = NULL, h1s.time = NULL,
                                h0s.hazard = NULL, h0s.time = NULL,
                                h01.switch.hazard = NULL,
                                h01.switch.time = NULL,
                                h02.switch.hazard = NULL,
                                h02.switch.time = NULL,
                                switch.aft.factor = NULL,
                                switch.clock = "reset",
                                h12.switch.clock = "switch",
                                e1.censor.switch = FALSE,
                                d1.hazard = NULL, d1.time = NULL,
                                switch.start = 0, d_dist = 0L,
                                d.shape = NULL, d.scale = NULL,
                                gumbel.theta = NULL) {
  group_specific_prev <- is_group_specific_prev(prevalence)
  if (group_specific_prev) {
    spec_ctrl <- build_prevalence_spec(prevalence[["control"]])
    spec_trt  <- build_prevalence_spec(prevalence[["treatment"]])
    lev_c <- apply(spec_ctrl$level_table, 2L, max)
    lev_t <- apply(spec_trt$level_table, 2L, max)
    if (spec_ctrl$n_cell != spec_trt$n_cell || length(lev_c) != length(lev_t) ||
        any(lev_c != lev_t)) {
      stop("'control' and 'treatment' prevalence must use the same ",
           "number of factors and the same number of levels per factor")
    }
  } else {
    spec_ctrl <- build_prevalence_spec(prevalence)
    spec_trt  <- spec_ctrl
  }
  n_cell <- spec_ctrl$n_cell

  # Number of groups, as for 'e.hazard' with subgroups: a length-two 'n', an
  # explicit 'alloc', a group-specific prevalence, or a length-two list with a
  # list element (per-cell values within a group) gives two groups.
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
  any_nested <- any(vapply(spec_args, function(x) {
    is.list(x) && length(x) == 2L && any(vapply(x, is.list, logical(1L)))
  }, logical(1L)))
  if (length(n) == 2L) {
    two <- TRUE
  } else if (length(n) == 1L) {
    two <- group_specific_prev || alloc_given || any_nested
  } else {
    stop("'n' must be a scalar (total N) or a vector of length 2 (per-group)")
  }
  n_grp <- if (length(n) == 2L) n else if (two) split_total(n, alloc) else n
  n_grp_int <- if (two) as.integer(n_grp[1:2]) else as.integer(n_grp[1L])
  check_output_size(nsim, n_grp_int)
  # As for 'n', a whole number up to rounding error is rounded.
  nsim <- round(nsim)
  if (two) {
    for (nm in names(spec_args)) {
      x <- spec_args[[nm]]
      if (is.list(x) && length(x) != 2L) {
        stop("For a two-group simulation, ", spec_arg_label(nm),
             " must be a single ",
             "(shared) specification or a list of length 2 (one element per ",
             "group); it is a list of length ", length(x), ".")
      }
    }
  }

  # Group element (two-group lists are per group), then cell element (lists
  # within a group, or in a one-group simulation, are per cell).
  pick_g <- function(x, g) if (two && is.list(x)) x[[g]] else x
  pick_c <- function(x, cc, nm) {
    if (!is.list(x)) return(x)
    if (length(x) != n_cell) {
      stop("A per-cell list for ", spec_arg_label(nm),
           " must have one element per ",
           "subgroup cell (", n_cell, " here) but has ", length(x), ".")
    }
    x[[cc]]
  }
  cell_spec <- function(x, g, cc, nm) pick_c(pick_g(x, g), cc, nm)

  build_group <- function(g) {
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
  }
  spec_c <- build_group(1L)
  spec_t <- if (two) build_group(2L) else list()

  acc <- resolve_accrual_counts(n_grp_int, a.time, a.rate, a.prop)
  fixed_c <- if (fixed.alloc) {
    fixed_cell_counts(n_grp_int[1L], spec_ctrl$cell_prob)
  } else {
    integer(n_cell)
  }
  fixed_t <- if (fixed.alloc && two) {
    fixed_cell_counts(n_grp_int[2L], spec_trt$cell_prob)
  } else {
    integer(n_cell)
  }
  level_tab <- function(spec) {
    matrix(as.integer(spec$level_table), nrow = nrow(spec$level_table))
  }

  simdata_core_id_sub(
    as.integer(nsim), n_grp_int, as.numeric(acc$a.time_full),
    acc$acc_counts_c, acc$acc_counts_t,
    spec_c, spec_t, has_dropout,
    as.numeric(spec_ctrl$cum_prev), as.numeric(spec_trt$cum_prev),
    level_tab(spec_ctrl), level_tab(spec_trt),
    as.character(spec_ctrl$sub_names),
    isTRUE(fixed.alloc),
    as.integer(fixed_c), as.integer(fixed_t),
    !is.null(d1.hazard), as.numeric(switch.start)
  )
}
