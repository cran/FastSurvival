// [[Rcpp::plugins(cpp11)]]
#include <Rcpp.h>
#include "gsbound_algo.h"
using namespace Rcpp;

// Rcpp interface of gsbound_algo.h: the efficacy bounds (Z scale) of each
// row of 'info' (observed information at the looks, nondecreasing; 0 for a
// look without data) with the cumulative alpha of the same row of 'acum'.
// r is the grid parameter (18 as in gsDesign). Returns a matrix of the
// dimensions of 'info' (Inf where nothing is spent, NaN where no bound
// exists).
// [[Rcpp::export]]
NumericMatrix gsbound_core(const NumericMatrix& info, const NumericMatrix& acum,
                           const int r) {
  const int n = info.nrow();
  const int K = info.ncol();
  if (acum.nrow() != n || acum.ncol() != K) {
    stop("gsbound_core: 'info' and 'acum' must have the same dimensions.");
  }
  if (r < 1) {
    stop("gsbound_core: 'r' must be positive.");
  }
  NumericMatrix out(n, K);
  std::vector<double> iv(K), av(K);
  for (int s = 0; s < n; ++s) {
    for (int k = 0; k < K; ++k) {
      iv[k] = info(s, k);
      av[k] = acum(s, k);
    }
    std::vector<double> b = gsbound::bounds_observed(iv, av, r);
    for (int k = 0; k < K; ++k) out(s, k) = b[k];
  }
  return out;
}
