#' Graph of a Graphical Multiple Testing Procedure
#'
#' @description
#' Defines the initial weights and the transition matrix of a Bonferroni-based
#' graphical multiple testing procedure (Bretz et al. 2009), for
#' \code{\link{graphtest_fast}}. The hypotheses are, for example, the
#' comparisons of several endpoints (progression-free and overall survival),
#' of several experimental arms with a common control, or of several
#' populations.
#'
#' @details
#' Hypothesis \code{H_i} starts with the local level \code{alpha * w_i}. When
#' it is rejected, the fraction \code{g_ij} of its level is passed on to
#' \code{H_j}, and the transition matrix is updated (Bretz et al. 2009,
#' Algorithm 1). Many common procedures are special cases: Bonferroni
#' (\code{transition} zero), Holm (\code{g_ij = 1 / (m - 1)}), the fixed
#' sequence (weight 1 on the first hypothesis and \code{g_{i,i+1} = 1}),
#' fallback and gatekeeping procedures, and the Bonferroni procedure with
#' recycling of the level between two endpoints of
#' \code{ms_test(mtp = "bonferroni", transition = c(g12, g21))} in the
#' DesignComplexSurvival package (\code{transition = matrix(c(0, g21, g12, 0),
#' 2)}).
#'
#' @param weights Initial weights: nonnegative numbers that add up to at most
#'   1, one per hypothesis. A hypothesis with weight 0 is tested only after it
#'   has received a level from a rejected hypothesis.
#' @param transition Transition matrix: an \code{m} by \code{m} matrix with
#'   entries between 0 and 1, a zero diagonal and row sums of at most 1, where
#'   row \code{i} gives the fractions of the level of \code{H_i} passed on to
#'   the other hypotheses when \code{H_i} is rejected. It may be omitted for
#'   one hypothesis.
#' @param names Names of the hypotheses. Defaults to the names of
#'   \code{weights}, or to \code{H1}, \code{H2}, and so on.
#'
#' @return An object of class \code{"graph_fast"}: a list with the named
#'   vector \code{weights} and the matrix \code{transition} with the names of
#'   the hypotheses as row and column names.
#'
#' @references
#' Bretz F, Maurer W, Brannath W, Posch M (2009). A graphical approach to
#' sequentially rejective multiple test procedures. Statistics in Medicine
#' 28:586-604.
#'
#' @seealso \code{\link{graphtest_fast}}
#'
#' @examples
#' # PFS and OS with weights 0.8 and 0.2 and full recycling
#' graph_fast(c(PFS = 0.8, OS = 0.2), matrix(c(0, 1, 1, 0), 2))
#'
#' # Two experimental arms on PFS and OS: each OS hypothesis is tested after
#' # the PFS hypothesis of its arm, and the level of a rejected OS hypothesis
#' # goes to the PFS hypothesis of the other arm
#' graph_fast(c(0.5, 0.5, 0, 0),
#'            rbind(c(0, 0, 1, 0), c(0, 0, 0, 1), c(0, 1, 0, 0), c(1, 0, 0, 0)),
#'            names = c("PFS_A", "PFS_B", "OS_A", "OS_B"))
#'
#' @export
graph_fast <- function(weights, transition = NULL, names = NULL) {
  if (!is.numeric(weights) || length(weights) < 1L || anyNA(weights) ||
      any(!is.finite(weights)) || any(weights < 0) || sum(weights) > 1 + 1e-10) {
    stop("'weights' must be nonnegative numbers that add up to at most 1.",
         call. = FALSE)
  }
  m <- length(weights)
  if (m > 30L) {
    stop("At most 30 hypotheses are supported.", call. = FALSE)
  }
  if (is.null(transition)) {
    if (m > 1L) {
      stop("'transition' must be given for more than one hypothesis.", call. = FALSE)
    }
    transition <- matrix(0, 1L, 1L)
  }
  if (!is.matrix(transition) || !is.numeric(transition) || nrow(transition) != m ||
      ncol(transition) != m || anyNA(transition) || any(transition < 0) ||
      any(transition > 1) || any(diag(transition) != 0) ||
      any(rowSums(transition) > 1 + 1e-10)) {
    stop(sprintf(paste("'transition' must be a %d by %d matrix with entries between",
                       "0 and 1, a zero diagonal and row sums of at most 1."), m, m),
         call. = FALSE)
  }
  if (is.null(names)) {
    names <- if (!is.null(base::names(weights))) base::names(weights) else
      paste0("H", seq_len(m))
  }
  if (!is.character(names) || length(names) != m || anyNA(names) ||
      any(!nzchar(names)) || anyDuplicated(names) > 0L) {
    stop("'names' must be distinct names, one per hypothesis.", call. = FALSE)
  }
  w <- as.numeric(weights)
  base::names(w) <- names
  g <- matrix(as.numeric(transition), m, m, dimnames = list(names, names))
  structure(list(weights = w, transition = g), class = "graph_fast")
}
