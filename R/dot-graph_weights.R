#' Weights of a graph for a set of hypotheses
#'
#' Computes the local weights \code{w(J)} of the hypotheses in the set
#' \code{J} by removing the hypotheses outside \code{J} from the graph, one at
#' a time in increasing order, with the update of Bretz et al. (2009,
#' Algorithm 1):
#' \code{w_j <- w_j + w_r g_rj} and
#' \code{g_jk <- (g_jk + g_jr g_rk) / (1 - g_jr g_rj)} (0 when
#' \code{g_jr g_rj = 1}) for the remaining \code{j != k}. The weights do not
#' depend on the order in which the hypotheses are removed (Bretz et al.
#' 2009), so they depend only on \code{J}; tools/graphtest/ of the development
#' repository checks this against an implementation that updates the graph
#' along the path of the rejections.
#'
#' @param weights Initial weights.
#' @param transition Transition matrix.
#' @param set Logical vector: the hypotheses in \code{J}.
#' @return Weights of the hypotheses (0 outside \code{J}).
#' @noRd
.graph_weights <- function(weights, transition, set) {
  m <- length(weights)
  w <- as.numeric(weights)
  g <- matrix(as.numeric(transition), m, m)
  active <- rep(TRUE, m)
  for (r in which(!set)) {
    keep <- which(active & seq_len(m) != r)
    w[keep] <- w[keep] + w[r] * g[r, keep]
    g_new <- matrix(0, m, m)
    for (j in keep) {
      for (k in keep) {
        if (j == k) {
          next
        }
        den <- 1 - g[j, r] * g[r, j]
        g_new[j, k] <- if (den > 0) (g[j, k] + g[j, r] * g[r, k]) / den else 0
      }
    }
    g <- g_new
    w[r] <- 0
    active[r] <- FALSE
  }
  w
}
