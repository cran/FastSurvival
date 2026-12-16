#' Gauss-Legendre rule and its integration matrix
#'
#' Nodes and weights of the Gauss-Legendre rule of \code{n} points on
#' \code{[-1, 1]}, from the eigenvalues and eigenvectors of the Jacobi matrix
#' of the Legendre polynomials (the Golub-Welsch algorithm, with the
#' off-diagonal elements \code{k / sqrt(4 k^2 - 1)}): the nodes are the
#' eigenvalues and the weights twice the squared first components of the
#' normalized eigenvectors. The integration matrix \code{s} gives the
#' integrals from -1 to each node of the polynomial of degree below \code{n}
#' that interpolates values at the nodes: with the Legendre polynomials
#' \code{P_m} at the nodes (\code{V}), the coefficients of the interpolant are
#' \code{(2 m + 1) / 2 sum_i w_i P_m(x_i) f(x_i)} (the rule is exact for
#' polynomials of degree below \code{2 n}), and the integral of \code{P_m}
#' from -1 to \code{x} is \code{x + 1} for \code{m = 0} and
#' \code{(P_(m + 1)(x) - P_(m - 1)(x)) / (2 m + 1)} otherwise.
#'
#' @param n Number of points.
#' @return A list with the nodes \code{x} (increasing), the weights \code{w}
#'   and the integration matrix \code{s} (\code{n} by \code{n}).
#' @noRd
.gauss_legendre <- function(n) {
  k <- seq_len(n - 1L)
  b <- k / sqrt(4 * k^2 - 1)
  jac <- matrix(0, n, n)
  jac[cbind(k, k + 1L)] <- b
  jac[cbind(k + 1L, k)] <- b
  e <- eigen(jac, symmetric = TRUE)
  o <- order(e$values)
  x <- e$values[o]
  w <- 2 * e$vectors[1L, o]^2
  # Legendre polynomials P_0 to P_n at the nodes
  p <- matrix(0, n, n + 1L)
  p[, 1L] <- 1
  p[, 2L] <- x
  for (m in seq_len(n - 1L)) {
    p[, m + 2L] <- ((2 * m + 1) * x * p[, m + 1L] - m * p[, m]) / (m + 1)
  }
  ip <- matrix(0, n, n)
  ip[, 1L] <- x + 1
  for (m in seq_len(n - 1L)) {
    ip[, m + 1L] <- (p[, m + 2L] - p[, m]) / (2 * m + 1)
  }
  coef <- ((2 * (seq_len(n) - 1L) + 1) / 2) * t(p[, seq_len(n)] * w)
  list(x = x, w = w, s = ip %*% coef)
}
