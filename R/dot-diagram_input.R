#' Specification of the model behind a state diagram
#'
#' Reads the arguments of the model of \code{simdata_fast()} from the input
#' of \code{statediagram_fast()}: a named list of the arguments of
#' \code{simdata_fast()}, a scenario of \code{gen_scenario_fast()}, or data
#' with the attribute \code{"generator"} (\code{simdata_fast(adaptable =
#' TRUE)} or \code{adapt_fast()}), whose stage \code{stage} is taken. The
#' numbers of groups and of subgroup cells and the checks of the arguments
#' are those of the generation in one enrollment stream
#' (\code{trial_spec()}), which is called with a placeholder accrual, one
#' simulated trial and a fixed seed for a list of arguments, so that no
#' random numbers are drawn.
#'
#' @param x The input of \code{statediagram_fast()}.
#' @param stage The stage of \code{adapt_fast()} (0 for the call of
#'   \code{simdata_fast()}).
#' @param scenario The number or the label of the scenario of
#'   \code{gen_scenario_fast()}.
#' @return A list with \code{args} (the arguments of \code{trial_model()}, as
#'   given, with medians not converted), \code{G} (the number of groups),
#'   \code{n_cell} (the number of subgroup cells), \code{idm} (\code{TRUE} for
#'   the illness-death model), \code{efun} (\code{TRUE} when the survival
#'   times come from \code{e.fun}) and \code{stage}.
#' @noRd
.diagram_input <- function(x, stage, scenario) {
  if (!is.numeric(stage) || length(stage) != 1L || is.na(stage) || stage < 0 ||
      stage != round(stage)) {
    stop("'stage' must be a whole number, 0 for the call of simdata_fast().",
         call. = FALSE)
  }
  model_names <- names(formals(trial_model))
  if (is.data.frame(x)) {
    gen <- attr(x, "generator")
    if (!is.list(gen) || is.null(gen$args)) {
      stop("'x' is a data frame without the attribute \"generator\": give the data ",
           "of simdata_fast() with 'adaptable = TRUE' or of adapt_fast(), a list of ",
           "the arguments of simdata_fast(), or the output of gen_scenario_fast().",
           call. = FALSE)
    }
    ns <- length(gen$stages)
    if (stage > ns) {
      stop(sprintf("'stage' must be from 0 to %d, the number of stages of adapt_fast() in 'x'.",
                   ns), call. = FALSE)
    }
    base <- gen$args
    base["seed"] <- list(gen$seed)
    base["stream"] <- list(gen$stream)
    sp <- trial_spec(base)
    if (stage == 0) {
      args <- gen$args[model_names]
      G <- sp$G
    } else {
      args <- gen$stages[[stage]]$args[model_names]
      G <- gen$stages[[stage]]$n_groups
    }
    return(list(args = args, G = G, n_cell = sp$n_cell, idm = sp$model$idm,
                efun = isTRUE(gen$e.fun), stage = stage))
  }
  if (inherits(x, "scenario_fast")) {
    sc <- x$scenarios
    k <- if (is.character(scenario)) match(scenario, names(sc)) else scenario
    if (length(scenario) != 1L || is.na(k) || !is.numeric(k) ||
        !(k %in% seq_along(sc))) {
      stop(sprintf("'scenario' must be the number (1 to %d) or the label of a scenario of 'x'.",
                   length(sc)), call. = FALSE)
    }
    x <- sc[[k]]$args
  } else if (!is.list(x)) {
    stop("'x' must be a named list of the arguments of simdata_fast(), the output of ",
         "gen_scenario_fast(), or data of simdata_fast() with 'adaptable = TRUE'.",
         call. = FALSE)
  }
  if (stage != 0) {
    stop("'stage' is used only with data of simdata_fast(adaptable = TRUE) or of ",
         "adapt_fast().", call. = FALSE)
  }
  fa <- formals(simdata_fast)
  nm <- names(x)
  if (length(x) > 0L && (is.null(nm) || any(!nzchar(nm)))) {
    stop("'x' must be a named list of the arguments of simdata_fast().", call. = FALSE)
  }
  unknown <- setdiff(nm, names(fa))
  if (length(unknown) > 0L) {
    stop(sprintf("'%s' in 'x' is not an argument of simdata_fast().", unknown[1L]),
         call. = FALSE)
  }
  n <- x[["n"]]
  if (!is.numeric(n) || length(n) < 1L || any(!is.finite(n)) || any(n < 1)) {
    stop("'x' must contain 'n', the sample sizes of simdata_fast().", call. = FALSE)
  }
  # The defaults of simdata_fast() and the arguments given
  full <- list()
  for (a in names(fa)) {
    if (!identical(deparse(fa[[a]]), "")) {
      full[a] <- list(eval(fa[[a]], baseenv()))
    }
  }
  full[nm] <- x
  if (!is.character(full$e.dist) || length(full$e.dist) != 1L ||
      !full$e.dist %in% c("exponential", "weibull", "lognormal", "loglogistic")) {
    stop("'e.dist' must be \"exponential\", \"weibull\", \"lognormal\", or \"loglogistic\".",
         call. = FALSE)
  }
  efun <- !is.null(full$e.fun)
  if (efun) {
    if (!is.function(full$e.fun)) {
      stop("'e.fun' must be a function.", call. = FALSE)
    }
    # As in simdata_fast(): the other columns are those of hazard 1
    full["e.hazard"] <- list(if (length(n) >= 2L) as.list(rep(1, length(n))) else 1)
  }
  # A placeholder accrual, one simulated trial and a fixed seed: the diagram
  # does not depend on them
  full["nsim"] <- list(1)
  full["a.time"] <- list(c(0, 1))
  full["a.rate"] <- list(NULL)
  full["a.prop"] <- list(1)
  full["seed"] <- list(1)
  full["stream"] <- list(NULL)
  full["alloc_given"] <- list("alloc" %in% nm)
  sp <- trial_spec(full)
  list(args = full[model_names], G = sp$G, n_cell = sp$n_cell, idm = sp$model$idm,
       efun = efun, stage = 0)
}
