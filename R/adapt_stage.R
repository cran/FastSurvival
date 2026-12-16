#' Arguments of a stage of adapt_fast()
#'
#' Checks the arguments of \code{adapt_fast()} that describe the changes of
#' one stage and gives them as vectors (one value per simulated trial) and
#' matrices (one row per simulated trial). A vector of \code{arms},
#' \code{alloc}, \code{cells}, or \code{stop.followup} is shared by the
#' simulated trials, a matrix has one row (shared) or one row per simulated
#' trial, and the values of the simulated trials whose \code{cutoff} is
#' \code{NA} are not used.
#'
#' @inheritParams adapt_fast
#' @param sp The specification of the call of \code{simdata_fast()}
#'   (\code{trial_spec()}).
#' @param G_prev Number of groups before the stage.
#' @param cont,cur_alloc,cur_cells The groups that continue, the allocation
#'   ratios, and the subgroup cells allowed in each simulated trial after the
#'   stages before (matrices with one row per simulated trial), the defaults
#'   of \code{arms}, \code{alloc}, and \code{cells}.
#' @return A list with \code{n_groups}, \code{cutoff}, \code{arms},
#'   \code{target_mode} (0 the planned group sizes, 1 a total, 2 the group
#'   sizes of \code{n}), \code{total}, \code{n_arm}, \code{alloc},
#'   \code{a.rate}, \code{cells}, and \code{stop.followup}.
#' @noRd
adapt_stage <- function(sp, G_prev, cont, cur_alloc, cur_cells, cutoff, arms,
                        n, alloc, a.rate, cells, stop.followup) {
  nsim   <- sp$nsim
  n_cell <- sp$n_cell
  simple <- sp$alloc_method == 1L
  # A vector shared by the simulated trials, or a matrix with one row or one
  # row per simulated trial, as a matrix with one row per simulated trial.
  by_trial <- function(x, k, msg) {
    if (is.matrix(x)) {
      if (!nrow(x) %in% c(1L, nsim) || ncol(x) < 1L ||
          (!is.null(k) && ncol(x) != k)) {
        stop(msg)
      }
      if (nrow(x) == 1L) x <- x[rep(1L, nsim), , drop = FALSE]
    } else {
      if (length(x) < 1L || (!is.null(k) && length(x) != k)) stop(msg)
      x <- matrix(x, nsim, length(x), byrow = TRUE)
    }
    dimnames(x) <- NULL
    x
  }
  na_or <- function(x, type) {
    is.null(dim(x)) && (type(x) || (is.logical(x) && all(is.na(x))))
  }

  # ---- Cutoff ----------------------------------------------------------------
  cut_msg <- paste0("'cutoff' must be a single value or one value per ",
                    "simulated trial (nsim = ", nsim, "); for the output of ",
                    "cutoff_fast() choose one look, for example cut[, 1]")
  if (is.matrix(cutoff)) {
    if (ncol(cutoff) != 1L) stop(cut_msg)
    rn <- rownames(cutoff)
    if (!is.null(rn) && !identical(rn, as.character(seq_len(nsim)))) {
      stop("The rows of 'cutoff' must be the simulated trials 1 to ", nsim,
           ", as in the output of cutoff_fast() for these data")
    }
    cutoff <- cutoff[, 1L]
  }
  if (!na_or(cutoff, is.numeric) || !length(cutoff) %in% c(1L, nsim)) {
    stop(cut_msg)
  }
  cutoff <- rep_len(as.numeric(cutoff), nsim)
  cutoff[is.na(cutoff)] <- NA_real_
  if (any(!is.na(cutoff) & (!is.finite(cutoff) | cutoff < 0))) {
    stop("'cutoff' must be non-negative and finite, or NA for a simulated ",
         "trial that is not changed")
  }
  act <- !is.na(cutoff)

  # ---- Groups that continue ---------------------------------------------------
  arms_msg <- paste0("'arms' must be a logical vector with one value per ",
                     "group or a logical matrix with one row per simulated ",
                     "trial (nsim = ", nsim, ") and one column per group")
  if (is.null(arms)) {
    am <- cont
  } else {
    if (!is.logical(arms)) stop(arms_msg)
    am <- by_trial(arms, NULL, arms_msg)
  }
  Gs <- ncol(am)
  if (Gs < G_prev) {
    stop("'arms' has ", Gs, " groups, fewer than the ", G_prev, " groups of ",
         "the data; give a value for every group (FALSE for a group that ",
         "does not continue)")
  }
  if (anyNA(am[act, , drop = FALSE])) {
    stop("'arms' must not be NA in the simulated trials with a cutoff")
  }
  am[is.na(am)] <- FALSE
  none <- which(act & rowSums(am) == 0)
  if (length(none) > 0L) {
    stop("In simulated trial ", none[1L], ", no group continues ('arms'); ",
         "keep at least one group")
  }
  added <- Gs > G_prev
  if (added) {
    if (sp$gs_prev) {
      stop("With a prevalence of each group ('control' and 'treatment'), no ",
           "group can be added")
    }
    new_g <- seq.int(G_prev + 1L, Gs)
    off <- which(act & rowSums(!am[, new_g, drop = FALSE]) > 0)
    if (length(off) > 0L) {
      stop("In simulated trial ", off[1L], ", an added group does not ",
           "continue ('arms')")
    }
  }

  # ---- Sample size -------------------------------------------------------------
  n_msg <- paste0("'n' must be a total (a single whole number or one per ",
                  "simulated trial) or a matrix of group sizes with one row ",
                  "(or one row per simulated trial) and one column per group")
  whole <- function(v) {
    !anyNA(v) && all(is.finite(v)) && all(v >= 0) &&
      all(v <= .Machine$integer.max) && all(abs(v - round(v)) <= 1e-8)
  }
  total <- rep(NA_real_, nsim)
  n_arm <- matrix(NA_real_, nsim, Gs)
  if (is.null(n)) {
    if (added) {
      stop("Groups are added by 'arms'; give 'n', the total or the group ",
           "sizes after the change")
    }
    mode <- 0L
  } else if (is.matrix(n)) {
    if (simple) {
      stop("With 'alloc.method = \"simple\"' the group sizes are random; ",
           "give 'n' as a total (a single whole number or one per simulated ",
           "trial)")
    }
    if (!(is.numeric(n) || (is.logical(n) && all(is.na(n))))) stop(n_msg)
    n_arm <- by_trial(n, Gs, n_msg)
    storage.mode(n_arm) <- "double"
    if (!whole(n_arm[am & act])) stop(n_msg)
    n_arm <- round(n_arm)
    mode <- 2L
  } else {
    if (!na_or(n, is.numeric) || !length(n) %in% c(1L, nsim)) stop(n_msg)
    total <- rep_len(as.numeric(n), nsim)
    if (!whole(total[act])) stop(n_msg)
    total <- round(total)
    mode <- 1L
  }

  # ---- Allocation ratios -------------------------------------------------------
  uses_alloc <- mode == 1L || simple
  alloc_msg <- paste0("'alloc' must be a numeric vector with one ratio per ",
                      "group or a numeric matrix with one row (or one row per ",
                      "simulated trial) and one column per group")
  if (is.null(alloc)) {
    if (added && uses_alloc) {
      stop("Groups are added by 'arms'; give 'alloc', the allocation ratios ",
           "of all the groups after the change")
    }
    al <- cur_alloc
    if (ncol(al) < Gs) al <- cbind(al, matrix(NA_real_, nsim, Gs - ncol(al)))
  } else {
    if (!uses_alloc) {
      stop("'alloc' is used only with 'n' as a total or with ",
           "'alloc.method = \"simple\"'; otherwise the group sizes give the ",
           "allocation")
    }
    if (!is.numeric(alloc)) stop(alloc_msg)
    al <- by_trial(alloc, Gs, alloc_msg)
  }
  storage.mode(al) <- "double"
  if (uses_alloc) {
    v <- al[am & act]
    if (anyNA(v) || any(!is.finite(v)) || any(v <= 0)) {
      stop("'alloc' must be positive and finite for the groups that continue")
    }
  }

  # ---- Accrual rate ------------------------------------------------------------
  ar <- rep(NA_real_, nsim)
  if (!is.null(a.rate)) {
    ar_msg <- paste0("'a.rate' must be a single positive number or one per ",
                     "simulated trial (NA: the accrual goes on as before the ",
                     "cutoff)")
    if (!na_or(a.rate, is.numeric) || !length(a.rate) %in% c(1L, nsim)) {
      stop(ar_msg)
    }
    ar <- rep_len(as.numeric(a.rate), nsim)
    ar[is.na(ar)] <- NA_real_
    if (any(!is.na(ar) & (!is.finite(ar) | ar <= 0))) stop(ar_msg)
  }

  # ---- Subgroup cells -----------------------------------------------------------
  if (is.null(cells)) {
    cm <- cur_cells
  } else {
    if (!sp$use_sub) {
      stop("'cells' is used only with subgroups ('prevalence' in the call of ",
           "simdata_fast())")
    }
    cells_msg <- paste0("'cells' must be a logical vector with one value per ",
                        "subgroup cell (", n_cell, " here) or a logical ",
                        "matrix with one row per simulated trial and one ",
                        "column per cell")
    if (!is.logical(cells)) stop(cells_msg)
    cm <- by_trial(cells, n_cell, cells_msg)
    if (anyNA(cm[act, , drop = FALSE])) stop(cells_msg)
    cm[is.na(cm)] <- TRUE
    none <- which(act & rowSums(cm) == 0)
    if (length(none) > 0L) {
      stop("In simulated trial ", none[1L], ", 'cells' allows no subgroup ",
           "cell")
    }
  }

  # ---- Follow-up stopped at the cutoff ------------------------------------------
  sf_msg <- paste0("'stop.followup' must be TRUE or FALSE, a logical vector ",
                   "with one value per group, or a logical matrix with one ",
                   "row per simulated trial and one column per group")
  if (!is.logical(stop.followup)) stop(sf_msg)
  if (!is.matrix(stop.followup) && length(stop.followup) == 1L) {
    stop.followup <- rep(stop.followup, Gs)
  }
  sm <- by_trial(stop.followup, Gs, sf_msg)
  if (anyNA(sm[act, , drop = FALSE])) stop(sf_msg)
  sm[is.na(sm)] <- FALSE

  list(n_groups = Gs, cutoff = cutoff, arms = am, target_mode = mode,
       total = total, n_arm = n_arm, alloc = al, a.rate = ar, cells = cm,
       stop.followup = sm)
}
