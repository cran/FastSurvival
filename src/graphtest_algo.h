// Sequentially rejective graphical procedure for group sequential designs
// (Bretz et al. 2009; Maurer and Bretz 2013), applied to one simulated trial.
// Pure C++ (no R headers) so that it can be checked outside R; the Rcpp
// interface is in graphtest_core.cpp.
//
// The trial has m hypotheses. The statistics of all looks of all hypotheses
// are given as "columns" c = 0, ..., ncol - 1: hypothesis hyp[c], look
// look[c] (0-based within the hypothesis), statistic z[c] on the scale on
// which a large value favours the treatment (NaN when missing; a missing
// statistic never crosses a bound), and the calendar time time[c] of the
// analysis (Inf for a look that was not reached). Columns with the same time
// belong to the same analysis; analyses are taken in increasing time.
//
// The state of the procedure is the set J of the hypotheses not yet rejected,
// a bit mask. The bounds depend only on J: for every set J that has been
// computed, bounds(J) holds, for every column c, the efficacy bound of
// hypothesis hyp[c] at its look look[c] at the level alpha w_i(J) of the
// graph (Inf for a hypothesis outside J or with level 0). The weights w(J)
// of a consonant Bonferroni graph do not depend on the order in which the
// hypotheses were removed, so the caller computes them and the bounds once
// per set (in R) and the procedure only looks them up. With bounds at the
// observed information (graphtest_fast(info.type = "observed")) the bounds
// of a set also depend on the trial and are given for each trial
// (Design::ntrial). When a set J that is
// needed has not been computed, the run stops and reports J, so that the
// caller can compute it and run the trial again.
//
// At each analysis the hypotheses of J with a look at that analysis are
// tested with the bounds of J at their current look; a rejection removes the
// hypothesis from J and the remaining hypotheses are tested again at the same
// analysis with the bounds of the new set (retest), until no hypothesis is
// rejected. With look_back, the hypotheses of J are also tested with their
// statistics at their earlier looks (at analyses up to the current one) and
// the bounds of the current set at those looks. A futility rule on one
// hypothesis stops the trial at an interim look of that hypothesis at which
// it is in J and its statistic is below the futility bound. The futility
// bounds are given for each trial, so that they can depend on the data of the
// trial (for example a hazard ratio converted with the observed number of
// events).
#ifndef FASTSURVIVAL_GRAPHTEST_ALGO_H
#define FASTSURVIVAL_GRAPHTEST_ALGO_H

#include <vector>
#include <algorithm>
#include <cmath>
#include <unordered_map>

namespace graphtest {

struct Design {
  int m;                       // number of hypotheses
  int ncol;                    // number of columns (looks of all hypotheses)
  std::vector<int> hyp;        // hypothesis of each column (0-based)
  std::vector<int> look;       // look of each column within its hypothesis
  std::vector<int> nlook;      // number of looks of each hypothesis
  bool look_back;
  int fut_hyp;                 // hypothesis with the futility rule, -1 for none
  // computed sets: key J -> row of 'bounds' (ncol values per row)
  std::unordered_map<long long, int> row_of;
  std::vector<double> bounds;  // nkeys x ncol, row-major
  // bounds of each trial: 0 when the bounds of a set are the same for all
  // trials; otherwise the number of trials, and 'bounds' holds nkeys blocks
  // of ntrial rows (row r * ntrial + s for set row r and trial s)
  int ntrial = 0;
};

struct TrialResult {
  std::vector<int> rej_col;    // column whose statistic crossed (-1: not rejected)
  std::vector<int> rej_at;     // column of the analysis at which it was rejected
  std::vector<long long> rej_set;  // set J just before the rejection
  int fut_col;                 // column of the futility stop (-1: none)
  long long missing;           // set J that is needed and not computed (-1: none)
};

inline const double* lookup(const Design& d, long long J, int trial = 0) {
  std::unordered_map<long long, int>::const_iterator it = d.row_of.find(J);
  if (it == d.row_of.end()) return 0;
  size_t row = static_cast<size_t>(it->second);
  if (d.ntrial > 0) row = row * static_cast<size_t>(d.ntrial) + static_cast<size_t>(trial);
  return &d.bounds[row * d.ncol];
}

// z, time: the ncol values of one trial. fut: the futility bounds of the
// trial at the looks of fut_hyp (nlook[fut_hyp] values, -Inf for none; NaN
// never stops); not used when fut_hyp is -1, and may then be 0. trial: the
// row of the trial in the bounds of each trial (used when d.ntrial > 0).
inline TrialResult run_trial(const Design& d, const double* z, const double* time,
                             const double* fut, int trial = 0) {
  TrialResult r;
  r.rej_col.assign(d.m, -1);
  r.rej_at.assign(d.m, -1);
  r.rej_set.assign(d.m, -1);
  r.fut_col = -1;
  r.missing = -1;
  std::vector<int> ord(d.ncol);
  for (int c = 0; c < d.ncol; ++c) ord[c] = c;
  std::stable_sort(ord.begin(), ord.end(), [&](int a, int b) {
    return time[a] < time[b];
  });
  long long J = (d.m >= 63) ? -1 : ((1LL << d.m) - 1LL);
  int pos = 0;
  while (pos < d.ncol && J != 0) {
    const double t = time[ord[pos]];
    int end = pos;
    while (end < d.ncol && (time[ord[end]] == t ||
                            (std::isinf(t) && std::isinf(time[ord[end]])))) ++end;
    bool changed = true;
    while (changed && J != 0) {
      changed = false;
      const double* b = lookup(d, J, trial);
      if (b == 0) { r.missing = J; return r; }
      for (int q = pos; q < end; ++q) {
        const int c = ord[q];
        const int i = d.hyp[c];
        if (!((J >> i) & 1LL)) continue;
        if (std::isnan(z[c])) continue;
        if (z[c] >= b[c]) {
          r.rej_col[i] = c; r.rej_at[i] = ord[pos]; r.rej_set[i] = J;
          J &= ~(1LL << i);
          changed = true;
          break;
        }
      }
      if (!changed && d.look_back) {
        // earlier looks (time <= t) of the hypotheses still in J
        for (int c = 0; c < d.ncol && !changed; ++c) {
          const int i = d.hyp[c];
          if (!((J >> i) & 1LL)) continue;
          if (!(time[c] <= t || (std::isinf(t) && std::isinf(time[c])))) continue;
          if (std::isnan(z[c])) continue;
          if (z[c] >= b[c]) {
            r.rej_col[i] = c; r.rej_at[i] = ord[pos]; r.rej_set[i] = J;
            J &= ~(1LL << i);
            changed = true;
          }
        }
      }
    }
    if (d.fut_hyp >= 0 && fut != 0 && ((J >> d.fut_hyp) & 1LL)) {
      for (int q = pos; q < end; ++q) {
        const int c = ord[q];
        if (d.hyp[c] != d.fut_hyp) continue;
        const int k = d.look[c];
        if (k < d.nlook[d.fut_hyp] - 1 && !std::isnan(z[c]) && z[c] < fut[k]) {
          r.fut_col = c;
          return r;
        }
      }
    }
    pos = end;
  }
  return r;
}

}  // namespace graphtest

#endif
