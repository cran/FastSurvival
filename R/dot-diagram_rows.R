#' Transitions of a state diagram in every group and subgroup cell
#'
#' Gives, for every group and subgroup cell, the transitions between the
#' states of the model of \code{simdata_fast()} that can occur, with the
#' arguments that give them, in the order of \code{id_subject()} in
#' \code{src/idsubject_algo.h}, and the censoring (\code{d.*}, \code{d1.*}).
#' The values of a group and a cell are picked from the arguments with the
#' rules of \code{trial_cells()}, and the defaults are those of
#' \code{id_group_cells()}: \code{h12.*} is \code{h02.*} when it is not given,
#' \code{h01.switch.*} and \code{h02.switch.*} are \code{h01.*} and
#' \code{h02.*}, a transition whose hazard is 0 in every piece is left out,
#' and the switching rules are used only in the cells where they can occur.
#' A dropout of \code{d.dist} other than \code{"exponential"} gives two rows,
#' its shape and scale (part \code{"d"}). With the Gumbel copula
#' (\code{gumbel.theta}) the transition from state 1 to state 2 is given by
#' \code{gumbel.theta} (\code{given = "theta"}) instead of \code{h12.*}.
#'
#' @param args The arguments of \code{trial_model()} (\code{.diagram_input()}).
#' @param G Number of groups.
#' @param n_cell Number of subgroup cells.
#' @param idm \code{TRUE} for the illness-death model.
#' @param efun \code{TRUE} when the survival times come from \code{e.fun}.
#' @return A data frame with one row per group, cell, transition, parameter
#'   and piece: \code{group}, \code{cell}, \code{from} and \code{to} (the
#'   states, \code{NA} for the censoring), \code{part} (the family of the
#'   arguments), \code{argument}, \code{given} (\code{"median"},
#'   \code{"hazard"}, \code{"probability"}, \code{"factor"}, \code{"shape"},
#'   \code{"scale"}, \code{"theta"} or \code{"function"}), \code{value},
#'   \code{start} and \code{end} (the piece on its clock), and \code{clock}.
#' @noRd
.diagram_rows <- function(args, G, n_cell, idm, efun) {
  pick <- function(x, g, cc) {
    if (G >= 2L && is.list(x)) {
      x <- x[[g]]
    }
    if (is.list(x)) {
      x <- x[[cc]]
    }
    x
  }
  # A family of piecewise exponential arguments (p.hazard, p.median, p.time)
  fam <- function(p, g, cc) {
    hz <- pick(args[[paste0(p, ".hazard")]], g, cc)
    md <- pick(args[[paste0(p, ".median")]], g, cc)
    if (is.null(hz) && is.null(md)) {
      return(NULL)
    }
    given <- if (is.null(md)) "hazard" else "median"
    v <- as.numeric(if (is.null(md)) hz else md)
    k <- length(v)
    tm <- if (k == 1L) c(0, Inf) else as.numeric(pick(args[[paste0(p, ".time")]], g, cc))
    list(part = p, argument = paste0(p, ".", given), given = given, value = v,
         start = tm[seq_len(k)], end = tm[seq_len(k) + 1L],
         rate = if (given == "median") log(2) / v else v)
  }
  one <- function(part, given, value) {
    list(part = part, argument = part, given = given, value = value, start = NA_real_,
         end = NA_real_, rate = 1)
  }
  rows <- list()
  add <- function(g, cc, from, to, s, clock) {
    if (is.null(s) || !any(s$rate > 0)) {
      return(invisible(NULL))
    }
    k <- length(s$value)
    rows[[length(rows) + 1L]] <<- data.frame(
      group = g, cell = cc, from = from, to = to, part = s$part,
      argument = s$argument, given = s$given, value = s$value, start = s$start,
      end = s$end, clock = clock, stringsAsFactors = FALSE)
    invisible(NULL)
  }
  ck_post <- if (identical(args$switch.clock, "forward")) "randomization" else
    "intermediate event"
  ck_sw <- if (identical(args$h12.switch.clock, "same")) ck_post else "switch"

  for (g in seq_len(G)) {
    for (cc in seq_len(n_cell)) {
      if (idm) {
        h01 <- fam("h01", g, cc)
        h02 <- fam("h02", g, cc)
        h12 <- fam("h12", g, cc)
        if (is.null(h12)) {
          h12 <- h02
        }
        sw <- pick(args$switch.prop, g, cc)
        if (is.null(sw)) {
          sw <- 0
        }
        h1s <- fam("h1s", g, cc)
        h0s <- fam("h0s", g, cc)
        pre <- !is.null(h0s) && any(h0s$rate > 0)
        post <- !is.null(h1s) && any(h1s$rate > 0)
        aft <- pick(args$switch.aft.factor, g, cc)
        add(g, cc, "0", "1", h01, "randomization")
        add(g, cc, "0", "2", h02, "randomization")
        th <- pick(args$gumbel.theta, g, cc)
        if (is.null(th)) {
          add(g, cc, "1", "2", h12, ck_post)
        } else {
          # The Gumbel copula of the latent times (gumbel.theta): the terminal
          # event after the intermediate event is at the latent time of h02
          # (the switching rules are not allowed with it).
          add(g, cc, "1", "2", one("gumbel.theta", "theta", as.numeric(th)),
              NA_character_)
        }
        if (sw > 0) {
          add(g, cc, "1", "1s", one("switch.prop", "probability", sw), NA_character_)
        }
        if (post) {
          add(g, cc, "1", "1s", h1s, ck_post)
        }
        if (sw > 0 || post || pre) {
          if (!is.null(aft) && !pre) {
            add(g, cc, "1s", "2", one("switch.aft.factor", "factor", aft), NA_character_)
          } else {
            add(g, cc, "1s", "2", fam("h12.switch", g, cc),
                if (sw > 0 || post) ck_sw else ck_post)
          }
        }
        if (pre) {
          h01s <- fam("h01.switch", g, cc)
          h02s <- fam("h02.switch", g, cc)
          add(g, cc, "0", "0s", h0s, "randomization")
          add(g, cc, "0s", "1s", if (is.null(h01s)) h01 else h01s, "randomization")
          add(g, cc, "0s", "2", if (is.null(h02s)) h02 else h02s, "randomization")
        }
        add(g, cc, NA_character_, NA_character_, fam("d1", g, cc), "randomization")
      } else if (efun) {
        add(g, cc, "0", "1", one("e.fun", "function", NA_real_), "randomization")
      } else if (identical(args$e.dist, "exponential")) {
        add(g, cc, "0", "1", fam("e", g, cc), "randomization")
      } else {
        sh <- one("e.dist", "shape", as.numeric(pick(args$e.shape, g, cc)))
        sh$argument <- "e.shape"
        sc <- one("e.dist", "scale", as.numeric(pick(args$e.scale, g, cc)))
        sc$argument <- "e.scale"
        add(g, cc, "0", "1", sh, "randomization")
        add(g, cc, "0", "1", sc, "randomization")
      }
      if (is.null(args$d.dist) || identical(args$d.dist, "exponential")) {
        add(g, cc, NA_character_, NA_character_, fam("d", g, cc), "randomization")
      } else {
        # A dropout distribution other than the exponential (d.dist)
        dsh <- one("d", "shape", as.numeric(pick(args$d.shape, g, cc)))
        dsh$argument <- "d.shape"
        dsc <- one("d", "scale", as.numeric(pick(args$d.scale, g, cc)))
        dsc$argument <- "d.scale"
        add(g, cc, NA_character_, NA_character_, dsh, "randomization")
        add(g, cc, NA_character_, NA_character_, dsc, "randomization")
      }
    }
  }
  out <- if (length(rows) > 0L) do.call(rbind, rows) else
    data.frame(group = integer(0), cell = integer(0), from = character(0),
               to = character(0), part = character(0), argument = character(0),
               given = character(0), value = numeric(0), start = numeric(0),
               end = numeric(0), clock = character(0), stringsAsFactors = FALSE)
  rownames(out) <- NULL
  out
}
