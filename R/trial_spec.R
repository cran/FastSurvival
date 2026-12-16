#' Specification of the generation in one enrollment stream
#'
#' Builds, from the arguments of \code{simdata_fast_trial()}, the
#' specification of the call (stage 0) that \code{simdata_core_trial()}
#' takes: the groups, the subgroups, the cells (\code{trial_model()} and
#' \code{trial_cells()}), the accrual, the allocation, and the seed. Used by
#' \code{simdata_fast_trial()}, and by \code{adapt_fast()} with the arguments
#' kept in the attribute \code{"generator"}, so that the data of the call are
#' generated again in the same way. Moved from \code{simdata_fast_trial()} in
#' 2.1.0.
#'
#' @param args A named list of the arguments of \code{simdata_fast_trial()}.
#' @return A list with \code{nsim}, the group sizes \code{n_grp}, \code{G},
#'   \code{N}, the arguments of \code{simdata_core_trial()} (\code{a_time},
#'   \code{acc_cum}, \code{alloc_method}, \code{cum_alloc}, \code{n_cell},
#'   \code{cum_prev}, \code{cell_prob}, \code{fixed_alloc},
#'   \code{level_table}, \code{sub_names}, \code{cells}, \code{seed},
#'   \code{stream}), the model (\code{model}, the output of
#'   \code{trial_model()}), and \code{use_sub} and \code{gs_prev}
#'   (subgroups, and a prevalence of each of two groups).
#' @noRd
trial_spec <- function(args) {
  m <- do.call(trial_model, args[names(formals(trial_model))])
  nsim         <- args[["nsim"]]
  n            <- args[["n"]]
  alloc        <- args[["alloc"]]
  alloc_given  <- args[["alloc_given"]]
  a.time       <- args[["a.time"]]
  a.rate       <- args[["a.rate"]]
  a.prop       <- args[["a.prop"]]
  seed         <- args[["seed"]]
  stream       <- args[["stream"]]
  prevalence   <- args[["prevalence"]]
  fixed.alloc  <- args[["fixed.alloc"]]
  alloc.method <- args[["alloc.method"]]
  spec_args    <- m$spec_args

  # ---- Groups ---------------------------------------------------------------
  use_sub <- !is.null(prevalence)
  gs_prev <- use_sub && is_group_specific_prev(prevalence)
  if (length(n) >= 2L) {
    n_grp <- n
  } else if (alloc_given) {
    if (!is.numeric(alloc) || length(alloc) < 2L || any(!is.finite(alloc)) ||
        any(alloc <= 0)) {
      stop("'alloc' must be a numeric vector of at least two positive values")
    }
    n_grp <- accrual_cell_counts(as.integer(n), alloc / sum(alloc))
  } else {
    # Two groups when a specification is per group, as in the paths of 2.0.0:
    # without subgroups any list, with subgroups a length-two list with a list
    # element (per-cell values within a group) or a group-specific prevalence.
    any_list   <- any(vapply(spec_args, is.list, logical(1L)))
    any_nested <- any(vapply(spec_args, function(x) {
      is.list(x) && length(x) == 2L && any(vapply(x, is.list, logical(1L)))
    }, logical(1L)))
    two <- if (use_sub) gs_prev || any_nested else any_list
    n_grp <- if (two) split_total(n, alloc) else n
  }
  n_grp <- as.integer(round(n_grp))
  G <- length(n_grp)
  check_output_size(nsim, n_grp)
  nsim <- round(nsim)
  N <- sum(n_grp)

  # ---- Subgroups ------------------------------------------------------------
  if (gs_prev) {
    if (G != 2L) {
      stop("A group-specific 'prevalence' (control and treatment) requires ",
           "two groups")
    }
    specs <- list(build_prevalence_spec(prevalence[["control"]]),
                  build_prevalence_spec(prevalence[["treatment"]]))
    lev_c <- apply(specs[[1L]]$level_table, 2L, max)
    lev_t <- apply(specs[[2L]]$level_table, 2L, max)
    if (specs[[1L]]$n_cell != specs[[2L]]$n_cell ||
        length(lev_c) != length(lev_t) || any(lev_c != lev_t)) {
      stop("'control' and 'treatment' prevalence must use the same ",
           "number of factors and the same number of levels per factor")
    }
  } else if (use_sub) {
    specs <- rep(list(build_prevalence_spec(prevalence)), G)
  } else {
    specs <- NULL
  }
  n_cell <- if (use_sub) specs[[1L]]$n_cell else 1L
  level_table <- if (use_sub) {
    matrix(as.integer(specs[[1L]]$level_table),
           nrow = nrow(specs[[1L]]$level_table))
  } else {
    matrix(integer(0), nrow = 1L, ncol = 0L)
  }
  sub_names <- if (use_sub) specs[[1L]]$sub_names else character(0)
  cum_prev  <- lapply(seq_len(G), function(g) {
    if (use_sub) as.numeric(specs[[g]]$cum_prev) else 1
  })
  cell_prob <- lapply(seq_len(G), function(g) {
    if (use_sub) as.numeric(specs[[g]]$cell_prob) else 1
  })

  # ---- Cell specifications --------------------------------------------------
  cells <- do.call(trial_cells, c(list(G = G, n_cell = n_cell, idm = m$idm,
                                       code = m$code,
                                       has_dropout = m$has_dropout),
                                  m$cell_args))

  # ---- Accrual: the expected cumulative number enrolled -------------------
  acc <- resolve_karm_accrual(N, a.time, a.rate, a.prop)
  a_time_full <- acc$a.time_full
  # With rates the expected numbers come from the rates, so that they do not
  # depend on N (only the end of an open last interval does).
  acc_cum <- if (!is.null(a.rate)) {
    c(0, cumsum(a.rate * diff(a_time_full)))
  } else {
    N * c(0, cumsum(acc$a_int_prob))
  }
  acc_cum[length(acc_cum)] <- N

  # ---- Allocation ----------------------------------------------------------
  cum_alloc <- cumsum(n_grp) / N
  cum_alloc[G] <- 1

  # ---- Seed ----------------------------------------------------------------
  if (is.null(seed)) {
    # A seed from the current state of the dqrng generator.
    seed   <- floor(dqrng::dqrunif(1L) * 2^52)
    stream <- 0
  } else if (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed) ||
             abs(seed - round(seed)) > 1e-8 || abs(seed) > 2^53) {
    stop("'seed' must be a single whole number")
  }
  seed <- round(seed)
  if (is.null(stream)) stream <- 0

  list(nsim = nsim, n_grp = n_grp, G = G, N = N,
       a_time = as.numeric(a_time_full), acc_cum = as.numeric(acc_cum),
       alloc_method = if (identical(alloc.method, "simple")) 1L else 0L,
       cum_alloc = as.numeric(cum_alloc), n_cell = as.integer(n_cell),
       cum_prev = cum_prev, cell_prob = cell_prob,
       fixed_alloc = isTRUE(fixed.alloc), level_table = level_table,
       sub_names = as.character(sub_names), cells = cells, seed = seed,
       stream = stream, model = m, use_sub = use_sub, gs_prev = gs_prev)
}
