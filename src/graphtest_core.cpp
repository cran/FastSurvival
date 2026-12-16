// [[Rcpp::plugins(cpp11)]]
#include <Rcpp.h>
#include "graphtest_algo.h"
using namespace Rcpp;

// Rcpp interface of the graphical procedure of graphtest_algo.h for the
// trials in 'rows' (0-based rows of z and time).
//
// z, time   nsim x ncol matrices (statistics on the benefit-positive scale,
//           NaN when missing; calendar time of the analysis, Inf when the
//           look was not reached)
// hyp, look hypothesis (0-based) and look (0-based) of each column
// nlook     number of looks of each hypothesis
// keys      computed sets J (bit masks, stored as doubles to hold up to 52
//           hypotheses exactly; graphtest_fast() allows at most 30)
// bounds    length(keys) x ncol matrix of the bounds of each set, or, for
//           bounds of each trial (observed information), a
//           (length(keys) nsim) x ncol matrix with the block of nsim rows
//           (one per row of z) of each set in the order of keys
// fut_hyp   hypothesis with the futility rule (0-based), -1 for none
// fut_bound nsim x nlook[fut_hyp] matrix of the futility bounds of each trial
//           at the looks of fut_hyp (-Inf for none; rows as in z); not used
//           when fut_hyp is -1 (then 0 x 0)
//
// Returns a list with, for each trial of 'rows': rej_col, rej_at (columns,
// 0-based, -1 for none) and rej_set (set J before the rejection) as
// length(rows) x m matrices, fut_col (column of the futility stop) and
// missing (a set J that is needed and not in 'keys', -1 for none; the other
// results of such a trial are incomplete).
// [[Rcpp::export]]
List graphtest_core(const NumericMatrix& z, const NumericMatrix& time,
                    const IntegerVector& hyp, const IntegerVector& look,
                    const IntegerVector& nlook, const NumericVector& keys,
                    const NumericMatrix& bounds, const bool look_back,
                    const int fut_hyp, const NumericMatrix& fut_bound,
                    const IntegerVector& rows) {
  graphtest::Design d;
  d.m = nlook.size();
  d.ncol = z.ncol();
  d.hyp.assign(hyp.begin(), hyp.end());
  d.look.assign(look.begin(), look.end());
  d.nlook.assign(nlook.begin(), nlook.end());
  d.look_back = look_back;
  d.fut_hyp = fut_hyp;
  if (fut_hyp >= 0 && (fut_bound.nrow() != z.nrow() || fut_bound.ncol() != d.nlook[fut_hyp])) {
    stop("graphtest_core: 'fut_bound' must have one row per trial and one column per look.");
  }
  const int nkeys = keys.size();
  const int nb = bounds.nrow();
  if (nb == nkeys) {
    d.ntrial = 0;
  } else if (z.nrow() > 0 && nb == nkeys * z.nrow()) {
    d.ntrial = z.nrow();
  } else {
    stop("graphtest_core: 'bounds' must have one row per set or one row per set and trial.");
  }
  if (bounds.ncol() != d.ncol) {
    stop("graphtest_core: 'bounds' must have one column per column of 'z'.");
  }
  for (int r = 0; r < nkeys; ++r) d.row_of[static_cast<long long>(keys[r])] = r;
  d.bounds.resize(static_cast<size_t>(nb) * d.ncol);
  for (int r = 0; r < nb; ++r) {
    for (int c = 0; c < d.ncol; ++c) d.bounds[static_cast<size_t>(r) * d.ncol + c] = bounds(r, c);
  }
  const int n = rows.size();
  IntegerMatrix rej_col(n, d.m), rej_at(n, d.m);
  NumericMatrix rej_set(n, d.m);
  IntegerVector fut_col(n);
  NumericVector missing(n);
  std::vector<double> zr(d.ncol), tr(d.ncol);
  const int nf = fut_hyp >= 0 ? d.nlook[fut_hyp] : 0;
  std::vector<double> fr(nf > 0 ? nf : 1);
  for (int q = 0; q < n; ++q) {
    const int s = rows[q];
    for (int c = 0; c < d.ncol; ++c) { zr[c] = z(s, c); tr[c] = time(s, c); }
    for (int k = 0; k < nf; ++k) fr[k] = fut_bound(s, k);
    graphtest::TrialResult res = graphtest::run_trial(d, zr.data(), tr.data(),
                                                      nf > 0 ? fr.data() : 0, s);
    for (int i = 0; i < d.m; ++i) {
      rej_col(q, i) = res.rej_col[i];
      rej_at(q, i) = res.rej_at[i];
      rej_set(q, i) = static_cast<double>(res.rej_set[i]);
    }
    fut_col[q] = res.fut_col;
    missing[q] = static_cast<double>(res.missing);
  }
  return List::create(_["rej_col"] = rej_col, _["rej_at"] = rej_at,
                      _["rej_set"] = rej_set, _["fut_col"] = fut_col,
                      _["missing"] = missing);
}
