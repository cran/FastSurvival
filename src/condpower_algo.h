// Conditional power of a group sequential test for statistics with
// independent increments, given the statistic at an interim look.
// Pure C++ (no R headers) so that it can be checked outside R; the Rcpp
// interface is in condpower_core.cpp.
//
// The statistics Z_k (on the scale on which a large value favours the
// treatment) have information I_k, and the scores S_k = Z_k sqrt(I_k) have
// independent increments S_k - S_{k-1} ~ N(theta (I_k - I_{k-1}),
// I_k - I_{k-1}), with the drift theta per unit of information. Given Z_j = z
// at the interim look j, the scores X_k = S_k - z sqrt(I_j) of the looks
// k = j+1, ..., K start from X_j = 0. The trial continues at look k while
// lower_k <= Z_k < upper_k; the conditional power is the sum over the later
// looks of the probabilities of continuing to the look and then crossing
// the efficacy bound (Z_k >= upper_k), as in gsCP() of gsDesign.
//
// The probabilities are computed by the recursion of Armitage, McPherson and
// Rowe (1969) on the grid of Jennison and Turnbull (2000, Section 19.2) with
// Simpson's rule: the density of X_k on the continuation region of look k is
// carried to the next look by numerical integration. For look k the grid
// points of a variable with mean mu and standard deviation sd are mu + sd v_i,
// i = 1, ..., 6r - 1, with v_i = -3 - 4 log(r / i) (i < r),
// -3 + 3 (i - r) / (2 r) (r <= i <= 5r) and 3 + 4 log(r / (6r - i)) (i > 5r);
// the points outside the continuation region are dropped, its finite ends
// are added, and the midpoints of the intervals are added for Simpson's rule.
// The error decreases as r^-4; against a fine uniform grid it was at most
// 5.4e-7 with r = 18 and 1.1e-8 with r = 48 in 600 random cases
// (tools/condpower in the development repository).
#ifndef FASTSURVIVAL_CONDPOWER_ALGO_H
#define FASTSURVIVAL_CONDPOWER_ALGO_H

#include <cmath>
#include <limits>
#include <vector>

namespace condpower {

const double INV_SQRT2 = 0.70710678118654752440;
const double INV_SQRT2PI = 0.39894228040143267794;

// Upper and lower tails and density of the standard normal distribution
inline double q_norm_upper(double x) { return 0.5 * std::erfc(x * INV_SQRT2); }
inline double q_norm_lower(double x) { return 0.5 * std::erfc(-x * INV_SQRT2); }
inline double d_norm(double x) { return INV_SQRT2PI * std::exp(-0.5 * x * x); }

// Grid points x and Simpson weights w for a variable with mean mu and
// standard deviation sd on the interval [a, b] (empty when the interval does
// not meet the range of the grid).
inline void jt_grid(double mu, double sd, double a, double b, int r,
                    std::vector<double>& x, std::vector<double>& w) {
  x.clear();
  w.clear();
  const int m = 6 * r - 1;
  std::vector<double> v(m);
  for (int i = 1; i <= m; ++i) {
    double u;
    if (i < r) {
      u = -3.0 - 4.0 * std::log(static_cast<double>(r) / i);
    } else if (i <= 5 * r) {
      u = -3.0 + 3.0 * (i - r) / (2.0 * r);
    } else {
      u = 3.0 + 4.0 * std::log(static_cast<double>(r) / (6 * r - i));
    }
    v[i - 1] = mu + sd * u;
  }
  const double lo = (a > v[0]) ? a : v[0];
  const double hi = (b < v[m - 1]) ? b : v[m - 1];
  if (!(lo < hi)) {
    return;
  }
  std::vector<double> p;
  p.push_back(lo);
  for (int i = 0; i < m; ++i) {
    if (v[i] > lo && v[i] < hi) {
      p.push_back(v[i]);
    }
  }
  p.push_back(hi);
  const int np = static_cast<int>(p.size());
  x.assign(2 * np - 1, 0.0);
  w.assign(2 * np - 1, 0.0);
  for (int i = 0; i < np; ++i) {
    x[2 * i] = p[i];
  }
  for (int i = 0; i + 1 < np; ++i) {
    const double h = p[i + 1] - p[i];
    x[2 * i + 1] = 0.5 * (p[i] + p[i + 1]);
    w[2 * i] += h / 6.0;
    w[2 * i + 1] += 4.0 * h / 6.0;
    w[2 * i + 2] += h / 6.0;
  }
}

// Conditional power given Z_j = z with information info_j at look j. info,
// lower and upper hold the information and the bounds (Z scale) of the
// later looks j+1, ..., K; info must be increasing and above info_j. The
// lower bound of the last look is not used.
inline double cond_power(double z, double info_j, const std::vector<double>& info,
                         double theta, const std::vector<double>& lower,
                         const std::vector<double>& upper, int r) {
  const int nk = static_cast<int>(info.size());
  const double s_j = z * std::sqrt(info_j);
  std::vector<double> a(nk), b(nk);
  for (int k = 0; k < nk; ++k) {
    const double si = std::sqrt(info[k]);
    a[k] = (lower[k] == -std::numeric_limits<double>::infinity()) ? lower[k] :
      lower[k] * si - s_j;
    b[k] = (upper[k] == std::numeric_limits<double>::infinity()) ? upper[k] :
      upper[k] * si - s_j;
  }
  // First later look: X has mean theta d1 and variance d1
  const double d1 = info[0] - info_j;
  const double m1 = theta * d1;
  const double s1 = std::sqrt(d1);
  double cp = q_norm_upper((b[0] - m1) / s1);
  if (nk == 1) {
    return cp;
  }
  std::vector<double> x, w, g, y, wy, gy;
  jt_grid(m1, s1, a[0], b[0], r, x, w);
  g.resize(x.size());
  for (size_t i = 0; i < x.size(); ++i) {
    g[i] = d_norm((x[i] - m1) / s1) / s1;
  }
  for (int k = 1; k < nk; ++k) {
    if (x.empty()) {
      break;
    }
    const double dk = info[k] - info[k - 1];
    const double mk = theta * dk;
    const double sk = std::sqrt(dk);
    double pu = 0.0;
    for (size_t i = 0; i < x.size(); ++i) {
      pu += w[i] * g[i] * q_norm_upper((b[k] - x[i] - mk) / sk);
    }
    cp += pu;
    if (k < nk - 1) {
      const double dc = info[k] - info_j;
      jt_grid(theta * dc, std::sqrt(dc), a[k], b[k], r, y, wy);
      gy.assign(y.size(), 0.0);
      for (size_t l = 0; l < y.size(); ++l) {
        double s = 0.0;
        for (size_t i = 0; i < x.size(); ++i) {
          s += w[i] * g[i] * d_norm((y[l] - x[i] - mk) / sk);
        }
        gy[l] = s / sk;
      }
      x.swap(y);
      w.swap(wy);
      g.swap(gy);
    }
  }
  return cp;
}

}  // namespace condpower

#endif
