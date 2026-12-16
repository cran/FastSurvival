#' Draw the graph of a graphical multiple testing procedure
#'
#' Draws the hypotheses of a \code{graph_fast} object as circles with their
#' names and initial weights (or initial local levels), and the transitions
#' with a positive weight as arrows with their weights. The two arrows of a
#' pair of hypotheses that pass levels to each other are bent apart. Used by
#' \code{plot.graph_fast()} and \code{plot.graphtest_fast()}, which adds the
#' probability of rejecting each hypothesis.
#'
#' @param graph An object of class \code{"graph_fast"}.
#' @param alpha \code{NULL} for the weights, or the familywise error rate for
#'   the local levels.
#' @param prob \code{NULL}, or the probability of rejecting each hypothesis.
#' @param layout,radius,digits,cex See \code{plot.graph_fast()}.
#' @param dots Named list of further arguments of \code{plot()}.
#' @return A list with the data frames \code{nodes} and \code{edges}
#'   (\code{plot.graph_fast()}), invisibly.
#' @noRd
.draw_graph <- function(graph, alpha, prob, layout, radius, digits, cex, dots) {
  w <- graph$weights
  g <- graph$transition
  hyp <- names(w)
  m <- length(w)
  if (!is.numeric(digits) || length(digits) != 1L || is.na(digits) ||
      digits < 1 || digits != round(digits)) {
    stop("'digits' must be a positive whole number.", call. = FALSE)
  }
  if (!is.numeric(cex) || length(cex) != 1L || !is.finite(cex) || cex <= 0) {
    stop("'cex' must be a positive number.", call. = FALSE)
  }

  # ---- Positions of the hypotheses --------------------------------------------
  if (is.null(layout)) {
    if (m == 1L) {
      xy <- matrix(0, 1L, 2L)
    } else {
      # on the unit circle, clockwise from the upper left
      th <- pi / 2 + pi / m - 2 * pi * (seq_len(m) - 1L) / m
      xy <- cbind(cos(th), sin(th))
      xy[abs(xy) < 1e-12] <- 0
    }
  } else {
    if (is.data.frame(layout)) {
      layout <- as.matrix(layout)
    }
    if (!is.matrix(layout) || !is.numeric(layout) || nrow(layout) != m ||
        ncol(layout) != 2L || any(!is.finite(layout))) {
      stop(sprintf(paste("'layout' must be a numeric matrix with %d row%s (one per",
                         "hypothesis) and 2 columns (x and y)."),
                   m, if (m == 1L) "" else "s"), call. = FALSE)
    }
    rn <- rownames(layout)
    if (!is.null(rn) && setequal(rn, hyp) && !anyDuplicated(rn)) {
      layout <- layout[hyp, , drop = FALSE]
    }
    xy <- matrix(as.numeric(layout), m, 2L)
  }
  dmin <- Inf
  if (m > 1L) {
    d2 <- outer(xy[, 1L], xy[, 1L], "-")^2 + outer(xy[, 2L], xy[, 2L], "-")^2
    dmin <- sqrt(min(d2[upper.tri(d2)]))
    if (dmin <= 0) {
      stop("The positions in 'layout' must be distinct.", call. = FALSE)
    }
  }
  if (is.null(radius)) {
    r <- if (m == 1L) 0.4 else 0.22 * dmin
  } else {
    if (!is.numeric(radius) || length(radius) != 1L || !is.finite(radius) ||
        radius <= 0) {
      stop("'radius' must be a positive number.", call. = FALSE)
    }
    r <- radius
  }
  if (m > 1L && 2.2 * r >= dmin) {
    stop("The circles of the hypotheses overlap: place them further apart in ",
         "'layout' or give a smaller 'radius'.", call. = FALSE)
  }

  # ---- Arrows -------------------------------------------------------------
  idx <- which(g > 0, arr.ind = TRUE)
  idx <- unname(idx[order(idx[, 1L], idx[, 2L]), , drop = FALSE])
  ne <- nrow(idx)
  inside <- function(k) {
    force(k)
    function(x, y) (x - xy[k, 1L])^2 + (y - xy[k, 2L])^2 < r^2
  }
  bend <- numeric(ne)
  paths <- vector("list", ne)
  for (e in seq_len(ne)) {
    i <- idx[e, 1L]
    j <- idx[e, 2L]
    bend[e] <- if (g[j, i] > 0) 0.3 else 0
    paths[[e]] <- .arrow_path(xy[i, ], xy[j, ], inside(i), inside(j), bend[e])
  }

  # ---- Plot region -----------------------------------------------------------
  px <- c(xy[, 1L] - r, xy[, 1L] + r, unlist(lapply(paths, `[[`, "x")))
  py <- c(xy[, 2L] - r, xy[, 2L] + r, unlist(lapply(paths, `[[`, "y")))
  xlim <- range(px) + c(-0.3, 0.3) * r
  ylim <- range(py) + c(-0.3, 0.3) * r
  xlab <- if (!is.null(prob)) {
    "Hypotheses with their initial local levels and probabilities of rejection"
  } else if (!is.null(alpha)) {
    "Hypotheses with their initial local levels"
  } else {
    "Hypotheses with their initial weights"
  }
  args <- .plot_args(list(x = xlim, y = ylim, type = "n", axes = FALSE,
                          xlab = xlab, ylab = "", asp = 1), dots)
  do.call(graphics::plot, args)

  # ---- Text of the hypotheses, reduced to fit the circles ---------------------
  fmt <- function(v) vapply(v, function(z) format(signif(z, digits)), character(1))
  val <- if (is.null(alpha)) w else alpha * w
  txt <- cbind(hyp, fmt(val))
  if (!is.null(prob)) {
    txt <- cbind(txt, fmt(prob))
  }
  nl <- ncol(txt)
  tw <- max(graphics::strwidth(as.vector(txt), cex = cex, font = 2))
  lh <- 1.5 * graphics::strheight("M", cex = cex)
  cn <- cex * min(1, 1.3 * r / tw, 1.4 * r / (nl * lh))
  lh <- 1.5 * graphics::strheight("M", cex = cn)
  ce <- 0.9 * cn
  col <- .plot_colors()

  # ---- Arrows and their weights ------------------------------------------------
  elab <- fmt(g[idx])
  lab <- .place_labels(paths, elab, ce, circles = cbind(xy[, 1L], xy[, 2L], r))
  for (e in seq_len(ne)) {
    p <- paths[[e]]
    k <- length(p$x)
    graphics::lines(p$x, p$y, col = "grey25")
    graphics::arrows(p$x[k - 1L], p$y[k - 1L], p$x[k], p$y[k], length = 0.09,
                     angle = 22, col = "grey25")
  }
  if (ne > 0L) {
    graphics::rect(lab[, "x"] - lab[, "w"] / 2, lab[, "y"] - lab[, "h"] / 2,
                   lab[, "x"] + lab[, "w"] / 2, lab[, "y"] + lab[, "h"] / 2,
                   col = "white", border = NA)
    graphics::text(lab[, "x"], lab[, "y"], elab, cex = ce)
  }

  # ---- Hypotheses --------------------------------------------------------------
  th <- seq(0, 2 * pi, length.out = 181L)
  for (i in seq_len(m)) {
    graphics::polygon(xy[i, 1L] + r * cos(th), xy[i, 2L] + r * sin(th),
                      col = "white", border = col[["control"]], lwd = 1.5)
    for (k in seq_len(nl)) {
      graphics::text(xy[i, 1L], xy[i, 2L] + lh * ((nl - 1) / 2 - (k - 1)),
                     txt[i, k], cex = cn, font = if (k == 1L) 2 else 1,
                     col = if (k == 3L) col[["efficacy"]] else col[["control"]])
    }
  }

  nodes <- data.frame(hypothesis = hyp, x = xy[, 1L], y = xy[, 2L], radius = r,
                      weight = unname(w),
                      level = if (is.null(alpha)) NA_real_ else unname(alpha * w),
                      stringsAsFactors = FALSE)
  if (!is.null(prob)) {
    nodes$probability <- unname(prob)
  }
  first <- function(f) vapply(paths, function(p) f(p), numeric(1))
  edges <- data.frame(from = hyp[idx[, 1L]], to = hyp[idx[, 2L]],
                      weight = unname(g[idx]), curved = bend != 0,
                      x0 = first(function(p) p$x[1L]),
                      y0 = first(function(p) p$y[1L]),
                      x1 = first(function(p) p$x[length(p$x)]),
                      y1 = first(function(p) p$y[length(p$y)]),
                      label.x = unname(lab[, "x"]), label.y = unname(lab[, "y"]),
                      stringsAsFactors = FALSE)
  invisible(list(nodes = nodes, edges = edges))
}
