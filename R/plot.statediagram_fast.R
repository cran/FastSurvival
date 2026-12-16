#' Plot the States and Transitions of the Data Generation
#'
#' @description
#' Draws, for each group of a \code{\link{statediagram_fast}} object, the
#' states as boxes and the transitions as arrows labeled with their values
#' (a median or a hazard, a probability, an acceleration factor, the
#' parameter of a Gumbel copula, the number
#' of intervals of a piecewise hazard, or \code{"by subgroup"}), with the
#' notes (dropout, censoring of the first endpoint only, start of switching,
#' clocks) under the diagram.
#'
#' @details
#' Each group is drawn on its own plot (use \code{par(mfrow = )} to put them
#' side by side). The states of a single endpoint are drawn side by side,
#' and those of the illness-death model as a triangle (0 upper left, 1 upper
#' right, 2 below). With switching, the states without a switch (0, 1) are at
#' the top, the switched states (0s, 1s) at the bottom and the terminal state
#' 2 in the middle, so that no arrows cross. The positions are the same in
#' every group; a state that cannot be reached in a group (for example the
#' switched states of a group without switching) is drawn with a dashed gray
#' border and without arrows.
#'
#' @param x An object of class \code{"statediagram_fast"}.
#' @param group The groups to draw (default all).
#' @param labels Optional named character vector of names of the states, for
#'   example \code{c("0" = "Progression-free", "1" = "Progressed",
#'   "2" = "Death")}, replacing the default names.
#' @param cex Size of the text.
#' @param ... Further arguments of \code{plot()}, such as \code{main}.
#'
#' @return A list, invisibly, with the data frames \code{boxes} (one row per
#'   group drawn and state: \code{group}, \code{state}, \code{name}, the
#'   center \code{x} and \code{y}, \code{width}, \code{height} and
#'   \code{reached}) and \code{arrows} (one row per group drawn and
#'   transition: \code{group}, \code{from}, \code{to}, \code{label}, the start
#'   \code{x0}, \code{y0} and the end \code{x1}, \code{y1} on the boxes, and
#'   the position \code{label.x}, \code{label.y} of the label).
#'
#' @seealso \code{\link{statediagram_fast}}
#'
#' @examples
#' sd <- statediagram_fast(list(n = c(150, 150), h01.median = list(6, 9),
#'                              h02.median = 24, switch.prop = list(0.3, 0),
#'                              h12.switch.median = 30))
#' op <- par(mfrow = c(1, 2))
#' plot(sd)
#' par(op)
#'
#' @export
plot.statediagram_fast <- function(x, group = NULL, labels = NULL, cex = 1, ...) {
  G <- x$groups
  if (is.null(group)) {
    group <- seq_len(G)
  }
  if (!is.numeric(group) || length(group) < 1L || anyNA(group) ||
      any(group != round(group)) || any(group < 1) || any(group > G) ||
      anyDuplicated(group) > 0L) {
    stop(sprintf("'group' must be distinct group numbers from 1 to %d.", G),
         call. = FALSE)
  }
  group <- as.integer(group)
  if (!is.numeric(cex) || length(cex) != 1L || !is.finite(cex) || cex <= 0) {
    stop("'cex' must be a positive number.", call. = FALSE)
  }
  st <- x$states$state
  nm <- stats::setNames(x$states$name, st)
  if (!is.null(labels)) {
    if (!is.character(labels) || is.null(names(labels)) || anyNA(labels) ||
        !all(names(labels) %in% st)) {
      stop(sprintf("'labels' must be a named character vector with names from the states: %s.",
                   paste(st, collapse = ", ")), call. = FALSE)
    }
    nm[names(labels)] <- labels
  }

  # ---- Positions of the states (the same in every group) ------------------------
  pos <- if (x$model == "single") {
    list("0" = c(0, 0), "1" = c(5, 0))
  } else if (!any(st %in% c("0s", "1s"))) {
    list("0" = c(0, 2), "1" = c(5, 2), "2" = c(2.5, 0))
  } else {
    list("0" = c(0, 3), "1" = c(5, 3), "2" = c(2.5, 1.5), "0s" = c(0, 0),
         "1s" = c(5, 0))
  }
  pos <- pos[st]
  xy <- matrix(unlist(pos), ncol = 2L, byrow = TRUE)
  bw <- 1.5
  bh <- 0.8
  inside <- function(s) {
    ctr <- pos[[s]]
    function(px, py) abs(px - ctr[1L]) < bw / 2 & abs(py - ctr[2L]) < bh / 2
  }
  obstacles <- cbind(xy[, 1L] - bw / 2, xy[, 2L] - bh / 2, xy[, 1L] + bw / 2,
                     xy[, 2L] + bh / 2)
  col <- .plot_colors()
  mar0 <- graphics::par("mar")
  on.exit(graphics::par(mar = mar0), add = TRUE)
  out_boxes <- list()
  out_arrows <- list()
  # notes under the diagrams, wrapped to the width of the figure; the bottom
  # margin is that of the group with the most lines, so that groups drawn
  # side by side line up
  cn_note <- 0.85 * cex
  width <- max(40L, floor(0.95 * graphics::par("fin")[1L] /
                            (0.55 * graphics::par("cin")[1L] * cn_note)))
  notes <- lapply(group, function(g) {
    unlist(lapply(x$notes$note[x$notes$group == g], strwrap, width = width))
  })
  n_lines <- max(0L, lengths(notes))

  for (gi in seq_along(group)) {
    g <- group[gi]
    tr <- x$transitions[x$transitions$group == g, , drop = FALSE]
    ar <- tr[!duplicated(paste(tr$from, tr$to)), c("from", "to", "label"), drop = FALSE]
    # the states that can be reached from state 0
    reached <- "0"
    repeat {
      nw <- setdiff(ar$to[ar$from %in% reached], reached)
      if (length(nw) == 0L) {
        break
      }
      reached <- c(reached, nw)
    }
    ar <- ar[ar$from %in% reached, , drop = FALSE]
    na <- nrow(ar)

    wrapped <- notes[[gi]]
    graphics::par(mar = c(n_lines + 1, 1, 3, 1))
    xlim <- range(xy[, 1L]) + c(-0.6, 0.6) * bw
    ylim <- range(xy[, 2L]) + c(-0.7, 0.7) * bh
    pa <- .plot_args(list(x = xlim, y = ylim, type = "n", axes = FALSE, xlab = "",
                          ylab = "", asp = 1, main = sprintf("Group %d", g)),
                     list(...))
    do.call(graphics::plot, pa)

    # text of the boxes, reduced to fit
    txt <- lapply(st, function(s) c(strwrap(nm[[s]], width = 20), sprintf("(%s)", s)))
    tw <- max(graphics::strwidth(unlist(txt), cex = cex))
    nl <- max(lengths(txt))
    lh <- 1.6 * graphics::strheight("M", cex = cex)
    cn <- cex * min(1, 0.9 * bw / tw, 0.85 * bh / (nl * lh))
    lh <- 1.6 * graphics::strheight("M", cex = cn)
    ce <- 0.9 * cn

    # arrows and their labels
    paths <- lapply(seq_len(na), function(i) {
      .arrow_path(pos[[ar$from[i]]], pos[[ar$to[i]]], inside(ar$from[i]),
                  inside(ar$to[i]))
    })
    lab <- .place_labels(paths, ar$label, ce, rects = obstacles)
    for (i in seq_len(na)) {
      p <- paths[[i]]
      k <- length(p$x)
      graphics::lines(p$x, p$y, col = "grey25")
      graphics::arrows(p$x[k - 1L], p$y[k - 1L], p$x[k], p$y[k], length = 0.09,
                       angle = 22, col = "grey25")
    }
    if (na > 0L) {
      graphics::rect(lab[, "x"] - lab[, "w"] / 2, lab[, "y"] - lab[, "h"] / 2,
                     lab[, "x"] + lab[, "w"] / 2, lab[, "y"] + lab[, "h"] / 2,
                     col = "white", border = NA)
      graphics::text(lab[, "x"], lab[, "y"], ar$label, cex = ce)
    }

    # boxes
    for (i in seq_along(st)) {
      r <- st[i] %in% reached
      graphics::rect(xy[i, 1L] - bw / 2, xy[i, 2L] - bh / 2, xy[i, 1L] + bw / 2,
                     xy[i, 2L] + bh / 2, col = "white",
                     border = if (r) col[["control"]] else "grey60",
                     lty = if (r) 1 else 2, lwd = 1.5)
      li <- txt[[i]]
      k <- length(li)
      graphics::text(xy[i, 1L], xy[i, 2L] + lh * ((k - 1) / 2 - (seq_len(k) - 1)), li,
                     cex = cn, col = if (r) c(rep(col[["control"]], k - 1L), "grey40") else
                       "grey60")
    }
    if (length(wrapped) > 0L) {
      graphics::mtext(wrapped, side = 1, line = seq_along(wrapped) - 0.5, adj = 0,
                      at = graphics::grconvertX(0.02, "nfc", "user"), cex = cn_note)
    }

    out_boxes[[length(out_boxes) + 1L]] <- data.frame(
      group = g, state = st, name = unname(nm[st]), x = xy[, 1L], y = xy[, 2L],
      width = bw, height = bh, reached = st %in% reached, stringsAsFactors = FALSE)
    end_of <- function(f) vapply(paths, f, numeric(1))
    out_arrows[[length(out_arrows) + 1L]] <- data.frame(
      group = rep(g, na), from = ar$from, to = ar$to, label = ar$label,
      x0 = end_of(function(p) p$x[1L]), y0 = end_of(function(p) p$y[1L]),
      x1 = end_of(function(p) p$x[length(p$x)]),
      y1 = end_of(function(p) p$y[length(p$y)]),
      label.x = unname(lab[, "x"]), label.y = unname(lab[, "y"]),
      stringsAsFactors = FALSE)
  }
  boxes <- do.call(rbind, out_boxes)
  arrows <- do.call(rbind, out_arrows)
  rownames(boxes) <- NULL
  rownames(arrows) <- NULL
  invisible(list(boxes = boxes, arrows = arrows))
}
