#' Survival times of a function of the user
#'
#' Replaces the survival times of a single-endpoint simulation of
#' \code{simdata_fast()} (generated with hazard 1) by the times returned by
#' \code{e.fun}, and computes the observed time, the event indicator, and the
#' calendar time again from them and the dropout times. The function is called
#' once, as \code{e.fun(group = , subgroup = , n = )}, with the group of every
#' row, the subgroup cell of every row (\code{NULL} without subgroups; the
#' cells are numbered in column-major order, the first factor varying
#' fastest, as the per-cell lists of \code{e.hazard}), and the number of rows.
#'
#' @param out The data frame of \code{simdata_fast()}.
#' @param e.fun The function of the user.
#' @param prevalence The \code{prevalence} of the call.
#' @return \code{out} with the columns \code{surv_time}, \code{tte},
#'   \code{event}, and \code{calendar_time} replaced.
#' @noRd
simdata_fast_efun <- function(out, e.fun, prevalence) {
  n_row <- nrow(out)
  cell  <- NULL
  if (!is.null(prevalence)) {
    spec <- build_prevalence_spec(
      if (is_group_specific_prev(prevalence)) prevalence[["control"]] else
        prevalence)
    n_lev <- apply(spec$level_table, 2L, max)
    mult  <- cumprod(c(1, n_lev))[seq_along(n_lev)]
    cell  <- rep(1L, n_row)
    for (f in seq_along(spec$sub_names)) {
      cell <- cell + (as.integer(out[[spec$sub_names[f]]]) - 1L) *
        as.integer(mult[f])
    }
  }
  tt <- e.fun(group = out$group, subgroup = cell, n = n_row)
  if (!is.numeric(tt) || length(tt) != n_row || anyNA(tt) || any(tt < 0)) {
    stop("'e.fun' must return a numeric vector of ", n_row, " non-negative ",
         "times (one per row: nsim * sum(n)); Inf is allowed")
  }
  tt <- as.numeric(tt)
  dr <- out$dropout_time
  out$surv_time     <- tt
  out$tte           <- pmin(tt, dr)
  out$event         <- as.integer(tt < dr | (tt == dr & is.finite(tt)))
  out$calendar_time <- out$accrual_time + out$tte
  out
}
