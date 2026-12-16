// [[Rcpp::plugins(cpp11)]]
#include <Rcpp.h>
#include "condpower_algo.h"
using namespace Rcpp;

// Rcpp interface of cond_power() of condpower_algo.h for several trials.
//
// z, info_j, theta  one value per trial: the statistic at the interim look
//                   (benefit-positive scale), its information and the drift
//                   per unit of information
// info              trials x later looks matrix of the information
// lower, upper      bounds (Z scale) of the later looks
// r                 parameter of the grid of Jennison and Turnbull
//
// Returns the conditional power of each trial.
// [[Rcpp::export]]
NumericVector condpower_core(const NumericVector& z, const NumericVector& info_j,
                             const NumericMatrix& info, const NumericVector& theta,
                             const NumericVector& lower, const NumericVector& upper,
                             const int r) {
  const int n = z.size();
  const int nk = info.ncol();
  std::vector<double> lo(lower.begin(), lower.end());
  std::vector<double> up(upper.begin(), upper.end());
  std::vector<double> inf(nk);
  NumericVector out(n);
  for (int i = 0; i < n; ++i) {
    if ((i & 255) == 0) {
      Rcpp::checkUserInterrupt();
    }
    for (int k = 0; k < nk; ++k) {
      inf[k] = info(i, k);
    }
    out[i] = condpower::cond_power(z[i], info_j[i], inf, theta[i], lo, up, r);
  }
  return out;
}
