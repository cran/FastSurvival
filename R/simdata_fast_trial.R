#' Generation in one enrollment stream per simulated trial
#'
#' Called by \code{simdata_fast()} with \code{adaptable = TRUE}, and for more
#' than two groups with the illness-death model or subgroups. The patients of
#' a simulated trial are enrolled in one stream and allocated to the groups
#' (see the section on the generation in one enrollment stream of
#' \code{?simdata_fast}); the kernel is \code{simdata_core_trial()}, whose
#' random numbers come from generators of each simulated trial made from
#' \code{seed} and \code{stream}, not from the dqrng stream of the session.
#' The specifications follow the rules of \code{simdata_fast()} with
#' \code{K = length(n)} groups: a specification is shared (not a list) or a
#' list with one element per group, and the element of a group is shared or a
#' list with one element per subgroup cell; with one group a list is per cell.
#' The specification is built by \code{trial_spec()}, which
#' \code{adapt_fast()} also uses to generate the data of the call again.
#'
#' @inheritParams simdata_fast
#' @param alloc_given \code{TRUE} when \code{alloc} was given in the call of
#'   \code{simdata_fast()}.
#' @return The data frame returned by \code{simdata_fast()}. With
#'   \code{adaptable = TRUE} it has the attribute \code{"generator"}, a list
#'   with the \code{seed} and \code{stream} used, the group sizes \code{n},
#'   and the arguments \code{args} of the call.
#' @noRd
simdata_fast_trial <- function(nsim, n, alloc, alloc_given,
                               a.time, a.rate, a.prop,
                               e.hazard, e.median, e.time,
                               e.dist, e.shape, e.scale,
                               d.hazard, d.median, d.time,
                               seed, stream, prevalence, fixed.alloc,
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
                               alloc.method, adaptable,
                               d.dist = "exponential", d.shape = NULL,
                               d.scale = NULL, gumbel.theta = NULL) {
  # The arguments of the call, kept with the data for adapt_fast().
  gen_args <- as.list(environment())
  sp <- trial_spec(gen_args)
  out <- simdata_core_trial(
    as.integer(sp$nsim), sp$n_grp, sp$a_time, sp$acc_cum, sp$alloc_method,
    sp$cum_alloc, sp$n_cell, sp$cum_prev, sp$cell_prob, sp$fixed_alloc,
    sp$level_table, sp$sub_names, if (sp$model$idm) 1L else 0L, sp$cells,
    sp$model$has_dropout, sp$model$has_d1, as.numeric(sp$model$switch.start),
    as.numeric(sp$seed), as.numeric(sp$stream), list())
  if (isTRUE(adaptable)) {
    attr(out, "generator") <- list(seed = sp$seed, stream = sp$stream,
                                   n = sp$n_grp, args = gen_args)
  }
  out
}
