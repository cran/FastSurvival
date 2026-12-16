#' Specifications of a stage of adapt_fast()
#'
#' Combines the specification arguments given in the \code{...} of
#' \code{adapt_fast()} with those of the stage before (the arguments of the
#' model in the call of \code{simdata_fast()} for the first stage). The
#' arguments form families, such as \code{e.hazard}, \code{e.median},
#' \code{e.time}, \code{e.dist}, \code{e.shape}, and \code{e.scale} for the
#' survival times of a single endpoint, \code{d.hazard}, \code{d.median},
#' \code{d.time}, \code{d.dist}, \code{d.shape}, and \code{d.scale} for the
#' dropout, or \code{h01.hazard},
#' \code{h01.median}, and \code{h01.time}: an argument given in \code{...}
#' replaces its whole family, whose other members take their defaults unless
#' they are given too, and the families not given are kept. The Gumbel
#' copula (\code{gumbel.theta}, added in 2.1.0) is a family of its own.
#'
#' @param prev A named list of the arguments of \code{trial_model()} of the
#'   stage before.
#' @param extra The list of the arguments in \code{...} of
#'   \code{adapt_fast()}.
#' @param idm \code{TRUE} for the illness-death model.
#' @param G_prev Number of groups before the stage.
#' @param Gs Number of groups of the stage.
#' @return A named list of the arguments of \code{trial_model()} of the
#'   stage.
#' @noRd
adapt_spec_args <- function(prev, extra, idm, G_prev, Gs) {
  nm <- names(extra)
  if (length(extra) > 0L && (is.null(nm) || any(nm == ""))) {
    stop("The arguments in '...' must be named (the specification ",
         "arguments of simdata_fast())")
  }
  dup <- nm[duplicated(nm)]
  if (length(dup) > 0L) {
    stop("'", dup[1L], "' is given more than once in '...'")
  }
  piece <- function(p) paste0(p, c(".hazard", ".median", ".time"))
  # The dropout family includes its distribution (d.dist, added in 2.1.0).
  fam_d <- c(piece("d"), "d.dist", "d.shape", "d.scale")
  fam_single <- list(c("e.hazard", "e.median", "e.time", "e.dist", "e.shape",
                       "e.scale"), fam_d)
  fam_idm <- c(lapply(c("h01", "h02", "h12", "h12.switch", "h1s", "h0s",
                        "h01.switch", "h02.switch"), piece),
               list(fam_d, piece("d1")),
               as.list(c("switch.prop", "switch.clock", "h12.switch.clock",
                         "switch.aft.factor", "e1.censor.switch",
                         "gumbel.theta")))
  fams <- if (idm) fam_idm else fam_single
  ok <- unlist(fams)
  other <- setdiff(unlist(c(fam_single, fam_idm)), ok)
  fixed <- c("nsim", "a.time", "a.prop", "seed", "stream", "prevalence",
             "fixed.alloc", "alloc.method", "adaptable", "switch.start",
             "e.fun")
  for (x in nm) {
    if (x %in% ok) next
    if (x %in% fixed) {
      stop("'", x, "' cannot be changed by adapt_fast(): the accrual up to ",
           "the cutoff, the seed, the subgroups, the allocation method, and ",
           "'switch.start' are those of the call of simdata_fast() (the ",
           "changes after the cutoff are given by 'arms', 'n', 'alloc', ",
           "'a.rate', 'cells', and the specification arguments)")
    }
    if (x %in% other) {
      if (idm) {
        stop("'", x, "' is not used with the illness-death model of the ",
             "data ('h01.*' / 'h02.*')")
      }
      stop("'", x, "' is used only with the illness-death model ",
           "('h01.*' / 'h02.*')")
    }
    stop("Unknown argument in '...': '", x, "'")
  }
  if ("e.dist" %in% nm) {
    e.dist <- extra[["e.dist"]]
    if (!is.character(e.dist) || length(e.dist) != 1L ||
        !e.dist %in% c("exponential", "weibull", "lognormal", "loglogistic")) {
      stop("'e.dist' must be \"exponential\", \"weibull\", \"lognormal\", ",
           "or \"loglogistic\"")
    }
  }

  # A family given in '...' replaces the family of the stage before.
  defaults <- list(e.dist = "exponential", d.dist = "exponential",
                   switch.clock = "reset",
                   h12.switch.clock = "switch", e1.censor.switch = FALSE)
  out <- prev
  touched <- character(0)
  for (f in fams) {
    if (!any(f %in% nm)) next
    for (x in f) out[x] <- list(defaults[[x]])
    for (x in intersect(f, nm)) out[x] <- list(extra[[x]])
    touched <- c(touched, f)
  }

  # With one group a list is per subgroup cell, and with more groups it is
  # per group: the lists of a one-group call are given again.
  if (G_prev == 1L && Gs >= 2L) {
    is_lst <- vapply(out, is.list, logical(1L))
    lst <- setdiff(names(out)[is_lst], touched)
    if (length(lst) > 0L) {
      stop("With one group in the data, '", lst[1L], "' is a list per ",
           "subgroup cell; give it again in '...' for the ", Gs,
           " groups after the change")
    }
  }
  out
}
