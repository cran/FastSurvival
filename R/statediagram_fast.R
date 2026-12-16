#' States and Transitions of the Data Generation
#'
#' @description
#' Describes the model by which \code{\link{simdata_fast}} generates the event
#' times of each group: the states (before and after the event of a single
#' endpoint, or the states of the illness-death model with its switching
#' rules), the transitions between them that can occur, and the arguments
#' and values that give each transition. The result has a \code{print()}
#' method (the tables) and a \code{plot()} method (one diagram per group).
#' Nothing is simulated, and the analyses and the tests are not included.
#'
#' @details
#' The states of the illness-death model are 0 (no event, for example alive
#' without progression), 1 (after the intermediate event, without a switch;
#' for example progressed), 2 (the terminal event, for example death), and,
#' when switching is specified, 0s (switched before the intermediate event;
#' when \code{h0s.*} is given) and 1s (switched, after the intermediate event;
#' when \code{switch.prop}, \code{h1s.*} or \code{h0s.*} is given). A single
#' endpoint has the states 0 (before the event) and 1 (after it). The
#' transitions and the arguments that give them are, in the order of the
#' generation (the section on switching rules of \code{\link{simdata_fast}}):
#' \tabular{lll}{
#'   Transition \tab Arguments \tab Clock of the pieces\cr
#'   0 to 1 \tab \code{h01.*} \tab time since randomization\cr
#'   0 to 2 \tab \code{h02.*} \tab time since randomization\cr
#'   1 to 2 \tab \code{h12.*} (default \code{h02.*}) \tab \code{switch.clock}\cr
#'   1 to 2 (Gumbel copula) \tab \code{gumbel.theta} \tab none\cr
#'   1 to 1s \tab \code{switch.prop} (at the intermediate event) and
#'     \code{h1s.*} (after it) \tab \code{switch.clock}\cr
#'   1s to 2 \tab \code{h12.switch.*} or \code{switch.aft.factor} \tab
#'     \code{h12.switch.clock} (\code{switch.clock} after state 0s)\cr
#'   0 to 0s \tab \code{h0s.*} \tab time since randomization\cr
#'   0s to 1s \tab \code{h01.switch.*} (default \code{h01.*}) \tab time since
#'     randomization\cr
#'   0s to 2 \tab \code{h02.switch.*} (default \code{h02.*}) \tab time since
#'     randomization\cr
#'   0 to 1 (single endpoint) \tab \code{e.*}, \code{e.dist}, \code{e.shape},
#'     \code{e.scale} or \code{e.fun} \tab time since randomization
#' }
#' A transition whose hazard is 0 in every piece is left out, and the
#' switching rules are included only in the groups and subgroup cells in
#' which a switch can occur. The values are shown as they were given (a
#' median or a hazard); a piecewise exponential hazard has one row per piece.
#' The dropout (\code{d.*}, which censors all the endpoints; with
#' \code{d.dist}, its distribution, shape, and scale), the censoring
#' of the first endpoint only (\code{d1.*}), \code{e1.censor.switch},
#' \code{switch.start}, and the clocks of piecewise hazards after the
#' intermediate event are given as notes. With the Gumbel copula of the
#' latent times (\code{gumbel.theta}), the arrow from state 1 to state 2
#' shows \code{gumbel.theta}, and a note tells that \code{h01.*} and
#' \code{h02.*} are the marginal hazards of the latent times.
#'
#' The input can be the arguments of \code{\link{simdata_fast}} (only the
#' arguments of the model are read; the accrual is not needed), a scenario of
#' \code{\link{gen_scenario_fast}}, or data of \code{\link{simdata_fast}}
#' with \code{adaptable = TRUE} or of \code{\link{adapt_fast}}, whose
#' attribute \code{"generator"} holds the arguments of the call and of each
#' stage of \code{\link{adapt_fast}} (with the groups added in that stage).
#' The numbers of groups and of subgroup cells, and the checks of the
#' arguments, are those of \code{\link{simdata_fast}}.
#'
#' @param x A named list of arguments of \code{\link{simdata_fast}} (with
#'   \code{n}), the output of \code{\link{gen_scenario_fast}}, or data of
#'   \code{\link{simdata_fast}} with \code{adaptable = TRUE} or of
#'   \code{\link{adapt_fast}}.
#' @param stage For data of \code{\link{adapt_fast}}: 0 (default) for the
#'   specification of the call of \code{\link{simdata_fast}}, or \code{k} for
#'   that of the \code{k}-th call of \code{\link{adapt_fast}}.
#' @param scenario For the output of \code{\link{gen_scenario_fast}}: the
#'   number or the label of the scenario.
#'
#' @return An object of class \code{"statediagram_fast"}: a list with
#' \describe{
#'   \item{\code{model}}{\code{"single"} or \code{"illness-death"}.}
#'   \item{\code{groups}, \code{cells}, \code{stage}}{The numbers of groups
#'     and of subgroup cells, and the stage.}
#'   \item{\code{states}}{A data frame with the columns \code{state} and
#'     \code{name}.}
#'   \item{\code{transitions}}{A data frame with one row per group, subgroup
#'     cell, transition, parameter and piece: \code{group}, \code{cell},
#'     \code{from}, \code{to}, \code{argument} (the argument that gives the
#'     value, for example \code{"h02.median"} for the transition from 1 to 2
#'     without \code{h12.*}), \code{given} (\code{"median"}, \code{"hazard"},
#'     \code{"probability"}, \code{"factor"}, \code{"shape"}, \code{"scale"},
#'     \code{"theta"} or \code{"function"}), \code{value}, \code{start} and
#'     \code{end} (the
#'     piece, on its clock; \code{NA} for values that are not hazards),
#'     \code{clock} (\code{"randomization"}, \code{"intermediate event"} or
#'     \code{"switch"}) and \code{label} (the text of the arrow in the group:
#'     the value, \code{"piecewise"} with the number of intervals, or
#'     \code{"by subgroup"} when the subgroup cells differ).}
#'   \item{\code{notes}}{A data frame with the columns \code{group} and
#'     \code{note}.}
#' }
#'
#' @seealso \code{\link{simdata_fast}}, \code{\link{plot.statediagram_fast}},
#'   \code{\link{print.statediagram_fast}}
#'
#' @examples
#' # PFS and OS of an illness-death model in two groups
#' sd <- statediagram_fast(list(n = c(150, 150), h01.median = list(6, 9),
#'                              h02.median = list(20, 24)))
#' sd
#' plot(sd, group = 1, labels = c("0" = "Progression-free",
#'                                "1" = "Progressed", "2" = "Death"))
#'
#' # Switching of the control group at and after progression, with dropout
#' sw <- statediagram_fast(list(n = c(150, 150), h01.median = list(6, 9),
#'                              h02.median = 24, switch.prop = list(0.3, 0),
#'                              h1s.hazard = list(0.1, 0),
#'                              h12.switch.median = 30, d.median = 60))
#' sw$transitions[sw$transitions$group == 1, ]
#' plot(sw, group = 1)
#'
#' # From the data of simdata_fast() with adaptable = TRUE, with the native
#' # pipe
#' simdata_fast(nsim = 10, n = c(100, 100), a.time = c(0, 12),
#'              a.rate = 200 / 12, e.median = list(12, 18), adaptable = TRUE,
#'              seed = 1) |>
#'   statediagram_fast()
#'
#' @export
statediagram_fast <- function(x, stage = 0, scenario = 1) {
  sp <- .diagram_input(x, stage, scenario)
  args <- sp$args
  G <- sp$G
  n_cell <- sp$n_cell
  rows <- .diagram_rows(args, G, n_cell, sp$idm, sp$efun)

  # ---- States -------------------------------------------------------------------
  if (sp$idm) {
    has0s <- !is.null(args$h0s.hazard) || !is.null(args$h0s.median)
    has1s <- has0s || !is.null(args$switch.prop) || !is.null(args$h1s.hazard) ||
      !is.null(args$h1s.median)
    nm <- c("0" = "Event-free", "1" = "Intermediate event", "2" = "Terminal event",
            "0s" = "Switched, event-free", "1s" = "Intermediate event, switched")
    st <- c("0", "1", "2", if (has0s) "0s", if (has1s) "1s")
  } else {
    nm <- c("0" = "Event-free", "1" = "Event")
    st <- c("0", "1")
  }
  states <- data.frame(state = st, name = unname(nm[st]), stringsAsFactors = FALSE)

  # ---- Labels of the arrows -------------------------------------------------------
  fmt <- function(v) format(signif(v, 3))
  dist_name <- c(weibull = "Weibull", lognormal = "Lognormal",
                 loglogistic = "Log-logistic")
  text_of <- function(r) {
    given <- r$given[1L]
    if (given == "function") {
      "function of the user"
    } else if (given == "probability") {
      paste0("p = ", fmt(r$value))
    } else if (given == "factor") {
      paste0("AFT factor ", fmt(r$value))
    } else if (given == "theta") {
      paste0("Gumbel copula\ntheta = ", fmt(r$value))
    } else if (given %in% c("shape", "scale")) {
      # The survival times (e.dist) or the dropout (d.dist)
      dn <- if (identical(r$part[1L], "d")) args$d.dist else args$e.dist
      sprintf("%s\n(shape %s, scale %s)", dist_name[[dn]],
              fmt(r$value[r$given == "shape"]), fmt(r$value[r$given == "scale"]))
    } else if (nrow(r) > 1L) {
      sprintf("piecewise,\n%d intervals", nrow(r))
    } else {
      paste(given, fmt(r$value))
    }
  }
  # The label of the rows of one family in one group: "by subgroup" when the
  # cells differ
  label_of <- function(r) {
    keys <- vapply(seq_len(n_cell), function(cc) {
      rc <- r[r$cell == cc, , drop = FALSE]
      paste(rc$argument, rc$value, rc$start, rc$end, collapse = ";")
    }, character(1))
    if (length(unique(keys)) > 1L) {
      return("by subgroup")
    }
    text_of(r[r$cell == r$cell[1L], , drop = FALSE])
  }
  tr <- rows[!is.na(rows$from), , drop = FALSE]
  tr$label <- rep(NA_character_, nrow(tr))
  for (g in seq_len(G)) {
    rg <- tr[tr$group == g, , drop = FALSE]
    for (key in unique(paste(rg$from, rg$to))) {
      ri <- rg[paste(rg$from, rg$to) == key, , drop = FALSE]
      lab <- vapply(unique(ri$part), function(p) label_of(ri[ri$part == p, , drop = FALSE]),
                    character(1))
      tr$label[tr$group == g & paste(tr$from, tr$to) == key] <- paste(lab, collapse = "\n")
    }
  }
  tr$part <- NULL
  rownames(tr) <- NULL

  # ---- Notes ------------------------------------------------------------------------
  since <- c(randomization = "randomization",
             "intermediate event" = "the intermediate event", switch = "the switch")
  notes <- list()
  for (g in seq_len(G)) {
    rg <- rows[rows$group == g, , drop = FALSE]
    nt <- character(0)
    dr <- rg[is.na(rg$from) & rg$part == "d", , drop = FALSE]
    if (nrow(dr) > 0L) {
      nt <- c(nt, paste0("Dropout (censors all the endpoints): ",
                         gsub("\n", " ", label_of(dr))))
    }
    gb <- rg[rg$part %in% "gumbel.theta", , drop = FALSE]
    if (nrow(gb) > 0L) {
      nt <- c(nt, paste0("h01.* and h02.* are the marginal hazards of the latent times of ",
                         "the intermediate and the terminal event, joined by a Gumbel ",
                         "copula (", sub("^Gumbel copula\n", "", label_of(gb)),
                         "); the terminal ",
                         "event is at its latent time also after the intermediate event."))
    }
    d1 <- rg[is.na(rg$from) & rg$part == "d1", , drop = FALSE]
    if (nrow(d1) > 0L) {
      nt <- c(nt, paste0("Censoring of the first endpoint only: ",
                         gsub("\n", " ", label_of(d1))))
    }
    pre <- any(rg$from %in% "0" & rg$to %in% "0s")
    if (pre && isTRUE(args$e1.censor.switch)) {
      nt <- c(nt, paste("The first endpoint is censored at a switch before the",
                        "intermediate event (e1.censor.switch = TRUE)."))
    }
    if (any(rg$from %in% "1" & rg$to %in% "1s") && args$switch.start > 0) {
      nt <- c(nt, sprintf(paste("Switching after the intermediate event is possible",
                                "from calendar time %s on (switch.start)."),
                          fmt(args$switch.start)))
    }
    # pieces of a hazard in one cell
    piecewise <- function(r) {
      any(table(paste(r$cell, r$part)) > 1L)
    }
    r1 <- rg[rg$from %in% "1" & !is.na(rg$start), , drop = FALSE]
    if (nrow(r1) > 0L && piecewise(r1)) {
      nt <- c(nt, sprintf(paste("The pieces of the hazards from state 1 are on the",
                                "time since %s (switch.clock = \"%s\")."),
                          since[[r1$clock[1L]]], args$switch.clock))
    }
    rs <- rg[rg$from %in% "1s" & !is.na(rg$start), , drop = FALSE]
    if (nrow(rs) > 0L && piecewise(rs)) {
      ck <- rs$clock[1L]
      ck_post <- if (identical(args$switch.clock, "forward")) "randomization" else
        "intermediate event"
      after0s <- if (pre && ck != ck_post) {
        sprintf("; after state 0s, on the time since %s", since[[ck_post]])
      } else {
        ""
      }
      nt <- c(nt, sprintf(paste("The pieces of the hazard from state 1s to state 2",
                                "are on the time since %s (h12.switch.clock = \"%s\")%s."),
                          since[[ck]], args$h12.switch.clock, after0s))
    }
    if (length(nt) > 0L) {
      notes[[length(notes) + 1L]] <- data.frame(group = g, note = nt,
                                                stringsAsFactors = FALSE)
    }
  }
  notes <- if (length(notes) > 0L) do.call(rbind, notes) else
    data.frame(group = integer(0), note = character(0), stringsAsFactors = FALSE)

  structure(list(model = if (sp$idm) "illness-death" else "single", groups = G,
                 cells = n_cell, stage = sp$stage, states = states,
                 transitions = tr, notes = notes),
            class = "statediagram_fast")
}
