#' Fast Modification of Simulated Trials After an Interim Analysis
#'
#' @description
#' Generates again the simulated trials of \code{\link{simdata_fast}} with
#' \code{adaptable = TRUE}, with changes after an interim analysis at a
#' calendar time of each simulated trial: the groups that continue (dropping
#' and adding groups), the sample size, the allocation ratios, the accrual
#' rate, the subgroup cells that are enrolled (enrichment), the stop of the
#' follow-up of the patients of some groups, and the specifications of the
#' patients enrolled after the interim analysis. The patients enrolled by the
#' cutoff keep their data, and the patients after it are generated with the
#' random numbers that they had in the original data (common random numbers).
#' All the simulated trials are changed in one call, with values per
#' simulated trial for the decisions of the interim analysis.
#'
#' @details
#' Each call adds a stage (1, 2, ...) to the data: the column \code{stage}
#' gives the stage in which each patient was enrolled (0 for the call of
#' \code{simdata_fast()}), and the attribute \code{"generator"} keeps the
#' specifications of all the stages, so that the output can be changed again
#' by another call of \code{adapt_fast()} with a later cutoff. The data are
#' generated again in C++ from the seed and all the stages (the rows of
#' \code{data} are not read), so that a stage that changes nothing gives the
#' data of \code{data} (with the column \code{stage}).
#'
#' In a simulated trial whose \code{cutoff} \eqn{c} is not \code{NA}, the
#' patients enrolled at or before \eqn{c} keep their data, except that with
#' \code{stop.followup} the patients of the groups given are censored at
#' \eqn{c} (the observed times, the event indicators, and the calendar times;
#' the latent times are kept). The patients after them are generated again
#' with the random numbers of their places in the order of enrollment:
#' \itemize{
#'   \item Accrual: with \code{a.rate}, the expected cumulative number
#'     enrolled increases at the rate \code{a.rate} from \eqn{c}; without it,
#'     the accrual goes on as before the cutoff, and with more patients than
#'     before, at the rate of its last interval. When all the patients were
#'     enrolled by \eqn{c}, the accrual starts again at \eqn{c}.
#'   \item Groups: with \code{alloc.method = "permuted"} in the call of
#'     \code{simdata_fast()} (the default), the group sizes after the change
#'     are, without \code{n}, the planned sizes for the groups that continue
#'     and the numbers enrolled by \eqn{c} for the others; with a total
#'     \code{n}, the patients after \eqn{c} are split over the groups that
#'     continue in the ratios \code{alloc} by the largest remainders; with a
#'     matrix \code{n}, the sizes of the groups that continue are given. The
#'     remaining patients of the groups are given to the patients after
#'     \eqn{c} in the order of their keys, as in \code{simdata_fast()}. With
#'     \code{alloc.method = "simple"}, the patients after \eqn{c} are
#'     randomized in the ratios \code{alloc} of the groups that continue, and
#'     the total is \code{n}, or without \code{n} the number enrolled by
#'     \eqn{c} plus the patients after \eqn{c} times the share of the groups
#'     that continue.
#'   \item Subgroup cells: drawn from the prevalence within the cells allowed
#'     by \code{cells}, or, with \code{fixed.alloc = TRUE}, given in fixed
#'     numbers of the final size of each group over the allowed cells. The
#'     accrual rate is not changed by \code{cells}; give \code{a.rate} for a
#'     slower accrual of a narrower population.
#'   \item Event times and dropout: from the specifications of the stage,
#'     given in \code{...} in the form of \code{simdata_fast()} for all the
#'     groups of the stage, the added groups included. A specification given
#'     replaces its family (for example \code{e.median} replaces
#'     \code{e.hazard}, \code{e.median}, \code{e.time}, \code{e.dist},
#'     \code{e.shape}, and \code{e.scale}, \code{d.median} replaces
#'     \code{d.hazard}, \code{d.median}, \code{d.time}, \code{d.dist},
#'     \code{d.shape}, and \code{d.scale}, and \code{h01.median} replaces
#'     \code{h01.hazard}, \code{h01.median}, and \code{h01.time}), and the
#'     families not given are those of the stage before. A shared
#'     specification applies to the added groups too, and a list with one
#'     element per group of the stage before is given again when groups are
#'     added.
#' }
#' The cutoff of a simulated trial must be later than its cutoff of the stage
#' before. The accrual up to the cutoff, the seed, the model (a single
#' endpoint or the illness-death model), the subgroups and their prevalence,
#' \code{fixed.alloc}, \code{alloc.method}, and \code{switch.start} are those
#' of the call of \code{simdata_fast()}. Whether there is a dropout
#' (\code{d.*}) and a censoring of the first endpoint only (\code{d1.*}) is
#' also that of the call; a hazard of 0 gives no dropout after the cutoff.
#' Data generated with \code{e.fun} cannot be changed. When a target of a
#' group, a total, or a fixed subgroup count is below the patients enrolled
#' by the cutoff, the error names the simulated trial and the stage. With
#' \code{fixed.alloc = TRUE}, the fixed subgroup counts of a group that
#' continues are those of its final size, so that a smaller final size of
#' the group (for example from a smaller total) can give such an error; a
#' group that does not continue keeps the subgroups of its patients enrolled
#' by the cutoff.
#'
#' The decisions of the interim analysis (which simulated trials drop which
#' group, the re-estimated sample sizes) are given as vectors and matrices
#' over the simulated trials, computed for example from the output of
#' \code{\link{analysis_fast}} at the cutoffs of \code{\link{cutoff_fast}}.
#' Changes that depend on the interim data can inflate the type I error of
#' the conventional tests of the final analysis; such designs need tests that
#' take the changes into account, such as the closed combination tests of
#' \code{\link{combtest_fast}}.
#'
#' In a chain with the native pipe, such as
#' \code{simdata_fast(...) |> adapt_fast(...)}, the data have no name from
#' which to compute the cutoff and the decisions. \code{cutoff} can then be a
#' function of one argument, which is applied to \code{data}, and
#' \code{arms}, \code{n}, \code{alloc}, \code{a.rate}, \code{cells}, and
#' \code{stop.followup} can be functions of two arguments, which are applied
#' to \code{data} and to the cutoff (the value given in \code{cutoff}, or the
#' value returned by its function) and return the values described for these
#' arguments. For example, with
#' \code{cutoff = function(x) cutoff_fast(x, event.looks = 60)}, the function
#' given in \code{arms} can compute the decisions from
#' \code{pairwise_fast(x, control = 1, cutoff.looks = cut)}, where \code{x}
#' and \code{cut} are its arguments.
#'
#' @param data A data frame from \code{\link{simdata_fast}} with
#'   \code{adaptable = TRUE} or from \code{adapt_fast()}; only its attribute
#'   \code{"generator"} is used.
#' @param cutoff Calendar time of the interim analysis of each simulated
#'   trial: a single value or one value per simulated trial (\code{NA} for a
#'   simulated trial that is not changed, such as one whose interim analysis
#'   is not reached), or a matrix with one column from
#'   \code{\link{cutoff_fast}} (for a matrix with several looks, choose one,
#'   for example \code{cut[, 1]}). Can also be a function of the data that
#'   returns such a value (see Details).
#' @param arms Logical: the groups whose enrollment continues after the
#'   cutoff, a vector with one value per group (shared by the simulated
#'   trials) or a matrix with one row per simulated trial and one column per
#'   group. Columns after the groups of the data add groups. Defaults to the
#'   groups that continue in each simulated trial (all the groups at the first
#'   change). Can also be a function of the data and the cutoff (see Details).
#' @param n Sample size after the change: \code{NULL} (default) for the
#'   planned group sizes, a total (a single whole number or one per simulated
#'   trial), or a matrix of the group sizes with one row (shared) or one row
#'   per simulated trial and one column per group (the values of the groups
#'   that do not continue are not used). Required when groups are added. With
#'   \code{alloc.method = "simple"}, only a total. Can also be a function of
#'   the data and the cutoff (see Details).
#' @param alloc Allocation ratios of the groups, a vector with one value per
#'   group or a matrix with one row (or one row per simulated trial) and one
#'   column per group, used with a total \code{n} and with
#'   \code{alloc.method = "simple"}. Defaults to the ratios of the stage
#'   before in each simulated trial (the group sizes of the call of
#'   \code{simdata_fast()} at the first change); required when groups are
#'   added and the ratios are used. Can also be a function of the data and the
#'   cutoff (see Details).
#' @param a.rate Accrual rate after the cutoff (patients per unit time), a
#'   single value or one value per simulated trial; \code{NULL} (default) or
#'   \code{NA} for the accrual of the stage before. Can also be a function of
#'   the data and the cutoff (see Details).
#' @param cells Logical: the subgroup cells enrolled after the cutoff, a vector
#'   with one value per cell (in the order of the cells of \code{prevalence},
#'   as in the per-cell lists of \code{simdata_fast()}) or a matrix with one
#'   row per simulated trial and one column per cell. Defaults to the cells
#'   of the stage before in each simulated trial (all the cells at the first
#'   change). Requires subgroups. Can also be a function of the data and the
#'   cutoff (see Details).
#' @param stop.followup Logical: the groups whose patients enrolled by the
#'   cutoff are censored at it, \code{TRUE} or \code{FALSE} for all the groups
#'   (default \code{FALSE}), a vector with one value per group, or a matrix
#'   with one row per simulated trial and one column per group. For example,
#'   \code{stop.followup = !arms} stops the follow-up of the dropped groups.
#'   Can also be a function of the data and the cutoff (see Details).
#' @param ... Specifications of the patients enrolled after the cutoff, named
#'   as the arguments of \code{\link{simdata_fast}}: \code{e.hazard},
#'   \code{e.median}, \code{e.time}, \code{e.dist}, \code{e.shape},
#'   \code{e.scale}, and \code{d.*} for a single endpoint, and \code{h01.*},
#'   \code{h02.*}, \code{h12.*}, \code{switch.prop}, \code{h12.switch.*},
#'   \code{switch.clock}, \code{h1s.*}, \code{h12.switch.clock},
#'   \code{switch.aft.factor}, \code{h0s.*}, \code{h01.switch.*},
#'   \code{h02.switch.*}, \code{e1.censor.switch}, \code{gumbel.theta},
#'   \code{d.*}, and \code{d1.*} for the illness-death model.
#'
#' @return A data frame with the columns of \code{simdata_fast()} and the
#'   integer column \code{stage}, the stage in which each patient was
#'   enrolled. The rows of a simulated trial are in the order of the groups
#'   and, within a group, of enrollment, and their number is the sample size
#'   of the simulated trial after the changes. The attribute
#'   \code{"generator"} is that of \code{data} with the stage added to its
#'   element \code{stages}, a list with one element per stage that holds the
#'   arguments of the stage as vectors and matrices over the simulated trials
#'   and the specifications \code{args} of the stage.
#'
#' @seealso \code{\link{simdata_fast}}, \code{\link{cutoff_fast}},
#'   \code{\link{analysis_fast}}, \code{\link{combtest_fast}}
#'
#' @examples
#' # Three groups (control first); the interim analysis is at 60 events.
#' d <- simdata_fast(nsim = 50, n = c(100, 100, 100), a.time = c(0, 12),
#'                   a.rate = 25, e.median = list(12, 16, 20), seed = 1,
#'                   adaptable = TRUE)
#' cut <- cutoff_fast(d, event.looks = 60)
#'
#' # Drop group 2 and stop the follow-up of its patients; the other groups
#' # keep their planned sizes.
#' arms <- c(TRUE, FALSE, TRUE)
#' a1 <- adapt_fast(d, cutoff = cut, arms = arms, stop.followup = !arms)
#' table(a1$group[a1$sim == 1], a1$stage[a1$sim == 1])
#'
#' # Keep the total of 300 by splitting the remaining patients over groups 1
#' # and 3, and enroll faster after the interim analysis
#' a2 <- adapt_fast(d, cutoff = cut, arms = arms, n = 300, a.rate = 40)
#' table(a2$group[a2$sim == 1])
#'
#' # The patients enrolled by the cutoff keep their data.
#' old <- d[d$sim == 1 & d$accrual_time <= cut[1, 1], ]
#' new <- a2[a2$sim == 1 & a2$accrual_time <= cut[1, 1], ]
#' all.equal(old$surv_time, new$surv_time)
#'
#' # Enrichment: from month 6 only subgroup 2 is enrolled, and a later change
#' # of the hazard of the treatment group in that subgroup
#' ds <- simdata_fast(nsim = 50, n = c(150, 150), a.time = c(0, 12),
#'                    a.rate = 25, e.median = list(12, list(14, 20)),
#'                    prevalence = c(0.5, 0.5), seed = 2, adaptable = TRUE)
#' e1 <- adapt_fast(ds, cutoff = 6, cells = c(FALSE, TRUE))
#' e2 <- adapt_fast(e1, cutoff = 9, e.median = list(12, list(14, 24)))
#' table(e2$subgroup, e2$stage)
#'
#' # In a chain with the native pipe: the cutoff is a function of the data,
#' # and the decision a function of the data and the cutoff (here the
#' # experimental group with the larger log-rank statistic is dropped)
#' drop_worse <- function(x, cut) {
#'   r1 <- pairwise_fast(x, control = 1, cutoff.looks = cut)
#'   z2 <- r1$logrank.z[r1$arm == 2]
#'   z3 <- r1$logrank.z[r1$arm == 3]
#'   cbind(TRUE, z2 <= z3, z3 < z2)
#' }
#' a3 <- d |>
#'   adapt_fast(cutoff = function(x) cutoff_fast(x, event.looks = 60),
#'              arms = drop_worse)
#' table(a3$group[a3$sim == 1], a3$stage[a3$sim == 1])
#'
#' @export
adapt_fast <- function(data, cutoff, arms = NULL, n = NULL, alloc = NULL,
                       a.rate = NULL, cells = NULL, stop.followup = FALSE,
                       ...) {
  gen <- attr(data, "generator")
  if (!is.data.frame(data) || !is.list(gen) || is.null(gen$args)) {
    stop("'data' has no attribute \"generator\": give the output of ",
         "simdata_fast() with 'adaptable = TRUE' or of adapt_fast()")
  }
  if (isTRUE(gen$e.fun)) {
    stop("'data' were generated with 'e.fun', whose survival times ",
         "adapt_fast() cannot generate again")
  }
  if (missing(cutoff)) stop("'cutoff' must be supplied")
  # Functions of the data (for a chain with |>): 'cutoff' is applied to the
  # data, and the decisions to the data and the cutoff
  if (is.function(cutoff)) {
    cutoff <- cutoff(data)
    if (!is.numeric(cutoff)) {
      stop("the function given as 'cutoff' must return a numeric vector or ",
           "matrix, such as the result of cutoff_fast()")
    }
  }
  of_data <- function(x) if (is.function(x)) x(data, cutoff) else x
  arms <- of_data(arms)
  n <- of_data(n)
  alloc <- of_data(alloc)
  a.rate <- of_data(a.rate)
  cells <- of_data(cells)
  stop.followup <- of_data(stop.followup)
  extra <- list(...)

  # The specification of the call of simdata_fast(), with the seed and the
  # stream that were used
  base_args <- gen$args
  base_args["seed"] <- list(gen$seed)
  base_args["stream"] <- list(gen$stream)
  sp <- trial_spec(base_args)
  nsim <- sp$nsim
  prev <- if (is.null(gen$stages)) list() else gen$stages

  # The groups that continue, the allocation ratios, the cells, and the
  # specifications of each simulated trial after the stages so far
  pad <- function(x, k, v) {
    if (ncol(x) < k) x <- cbind(x, matrix(v, nrow(x), k - ncol(x)))
    x
  }
  G_prev    <- sp$G
  cont      <- matrix(TRUE, nsim, G_prev)
  cur_alloc <- matrix(as.numeric(sp$n_grp), nsim, G_prev, byrow = TRUE)
  cur_cells <- matrix(TRUE, nsim, sp$n_cell)
  args_prev <- gen$args[names(formals(trial_model))]
  for (st in prev) {
    act <- !is.na(st$cutoff)
    cont <- pad(cont, st$n_groups, FALSE)
    cur_alloc <- pad(cur_alloc, st$n_groups, NA_real_)
    cont[act, ] <- st$arms[act, , drop = FALSE]
    cur_alloc[act, ] <- st$alloc[act, , drop = FALSE]
    cur_cells[act, ] <- st$cells[act, , drop = FALSE]
    G_prev <- st$n_groups
    args_prev <- st$args
  }

  st <- adapt_stage(sp, G_prev, cont, cur_alloc, cur_cells, cutoff, arms, n,
                    alloc, a.rate, cells, stop.followup)
  st$args <- adapt_spec_args(args_prev, extra, sp$model$idm, G_prev,
                             st$n_groups)
  m <- do.call(trial_model, st$args)
  if (!identical(m$has_dropout, sp$model$has_dropout)) {
    if (sp$model$has_dropout) {
      stop("The dropout ('d.hazard', 'd.median', or 'd.dist') of the call ",
           "of simdata_fast() cannot be removed by adapt_fast(); give a ",
           "hazard of 0 for no dropout after the cutoff")
    }
    stop("'d.hazard', 'd.median', and 'd.dist' can be given to adapt_fast() ",
         "only when the call of simdata_fast() had a dropout")
  }
  if (m$has_d1 && !sp$model$has_d1) {
    stop("'d1.hazard' and 'd1.median' can be given to adapt_fast() only when ",
         "the call of simdata_fast() had 'd1.*'")
  }
  stages <- c(prev, list(st))

  # The stages as simdata_core_trial() reads them
  as_int <- function(x) {
    x[is.na(x)] <- 0
    storage.mode(x) <- "integer"
    x
  }
  as_num <- function(x) {
    x[is.na(x)] <- 0
    storage.mode(x) <- "double"
    x
  }
  core_stages <- lapply(stages, function(s) {
    Gs <- s$n_groups
    ms <- do.call(trial_model, s$args)
    cells_s <- do.call(trial_cells, c(list(G = Gs, n_cell = sp$n_cell,
                                           idm = ms$idm, code = ms$code,
                                           has_dropout = ms$has_dropout),
                                      ms$cell_args))
    cum_prev  <- if (sp$gs_prev) sp$cum_prev else rep(sp$cum_prev[1L], Gs)
    cell_prob <- if (sp$gs_prev) sp$cell_prob else rep(sp$cell_prob[1L], Gs)
    list(n_groups = as.integer(Gs), target_mode = as.integer(s$target_mode),
         cutoff = as.numeric(s$cutoff), arms = as_int(s$arms),
         total = as_int(s$total), n_arm = as_int(s$n_arm),
         alloc = as_num(s$alloc), a_rate = as.numeric(s$a.rate),
         cells_ok = as_int(s$cells), stop = as_int(s$stop.followup),
         cum_prev = cum_prev, cell_prob = cell_prob, cells = cells_s)
  })

  out <- simdata_core_trial(
    as.integer(nsim), sp$n_grp, sp$a_time, sp$acc_cum, sp$alloc_method,
    sp$cum_alloc, sp$n_cell, sp$cum_prev, sp$cell_prob, sp$fixed_alloc,
    sp$level_table, sp$sub_names, if (sp$model$idm) 1L else 0L, sp$cells,
    sp$model$has_dropout, sp$model$has_d1, as.numeric(sp$model$switch.start),
    as.numeric(sp$seed), as.numeric(sp$stream), core_stages)
  gen$stages <- stages
  attr(out, "generator") <- gen
  out
}
