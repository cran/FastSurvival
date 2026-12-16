#' Gauss-Hermite rule for the standard normal density
#'
#' Nodes and weights of the Gauss-Hermite rule of \code{q} points for
#' integrals against the standard normal density, from the eigenvalues and
#' eigenvectors of the Jacobi matrix of the probabilists' Hermite polynomials
#' (the Golub-Welsch algorithm): the nodes are the eigenvalues and the weights
#' the squared first components of the normalized eigenvectors, so that they
#' sum to 1.
#'
#' @param q Number of points.
#' @return A list with the nodes \code{x} and the weights \code{w}.
#' @noRd
.gauss_hermite <- function(q) {
  b <- sqrt(seq_len(q - 1L))
  jac <- matrix(0, q, q)
  jac[cbind(seq_len(q - 1L), seq_len(q - 1L) + 1L)] <- b
  jac[cbind(seq_len(q - 1L) + 1L, seq_len(q - 1L))] <- b
  e <- eigen(jac, symmetric = TRUE)
  list(x = e$values, w = e$vectors[1L, ]^2)
}
