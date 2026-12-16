// Efficacy bounds of a one-sided group sequential test at the observed
// information, under the null hypothesis, for statistics with independent
// increments. Pure C++ (no R headers) so that it can be checked outside R;
// the Rcpp interface is in gsbound_core.cpp.
//
// The statistics Z_k have information I_k, and the scores S_k = Z_k sqrt(I_k)
// have independent increments S_k - S_{k-1} ~ N(0, I_k - I_{k-1}) under the
// null hypothesis (S_0 = 0, I_0 = 0). Given the cumulative alpha a_k to be
// spent by look k, the bound c_k solves
//   P(Z_1 < c_1, ..., Z_{k-1} < c_{k-1}, Z_k >= c_k) = a_k - a_{k-1},
// look by look (the efficacy bounds only: futility bounds are non-binding).
// A look that spends nothing has the bound Inf.
//
// The probabilities are computed by the recursion of Armitage, McPherson and
// Rowe (1969) with the grid and Simpson's rule of jt_grid() in
// condpower_algo.h (r = 18 as in gsDesign, refined by grid_r() at a look
// before or after an increase of the information of less than 10 per cent,
// on which the error of the grid of gsDesign grows): the sub-density g of
// S_k on the continuation region (-Inf, U_k), U_k = c_k sqrt(I_k), is kept
// on a grid, as "masses" m_i = w_i g(x_i) at the points x_i, and carried to
// the next look. The
// probability of continuing to look k and then crossing c is
//   sum_i m_i Q((c sqrt(I_k) - x_i) / sqrt(I_k - I_{k-1})),
// Q the upper tail of the standard normal distribution, and c is found by
// Newton's method on its logarithm, kept within a bracket of the root and
// replaced by bisection when a step leaves it.
//
// The sub-density of the score S of a look is
//   g(y) = phi_I(y) P(S_j < U_j for the earlier looks j | S = y),
// phi_I the normal density with variance I, the information of the look;
// given S = y the earlier scores are normal with the means y I_j / I and
// the covariances I_i (I - I_j) / I (i <= j). While at most two earlier
// looks have a finite end U_j, g is computed in this closed form (with the
// bivariate normal probabilities of bvn_upper()), so that with up to four
// looks no sum over two grids is needed; otherwise it is computed from the
// grid of the look before,
//   g(y) = sum_i m_i phi((y - x_i) / sd) / sd,  sd = sqrt(I - I_prev).
//
// A look whose information equals that of the previous look (no new
// information, for example no new events between two analyses at calendar
// times) has the same score as the previous look (correlation 1). Its bound
// solves the equation with the probability that the previous score lies in
// [c sqrt(I_k), U), U the end of its continuation region: P(U / sqrt(I_k)) -
// P(c), P the standard normal distribution function, when no earlier look
// has a finite end, and otherwise, from the grid of the look before
// ("parent"),
//   sum_j mp_j [P((U - xp_j) / sd_p) - P((c sqrt(I_k) - xp_j) / sd_p)].
// Before the first look the grid is the point mass at S_0 = 0. A look with
// information 0 (no data) is skipped and has the bound Inf.
#ifndef FASTSURVIVAL_GSBOUND_ALGO_H
#define FASTSURVIVAL_GSBOUND_ALGO_H

#include <cmath>
#include <limits>
#include <vector>
#include "condpower_algo.h"

namespace gsbound {

// P(X > h, Y > k) for standard bivariate normal X, Y with correlation r,
// |r| <= 1: the algorithm of the function BVND of TVPACK by A. Genz (with
// Gauss-Legendre rules of 6, 12 or 20 points), which mvtnorm also uses for
// two dimensions. On 3000 random points it agreed with pmvnorm() of
// mvtnorm to 2.2e-16 and with integrate() of R to 3.3e-16 (2026-12-06).
inline double bvn_upper(double h, double k, double r) {
  static const double X[3][10] = {
    {-0.9324695142031522, -0.6612093864662647, -0.2386191860831970,
     0, 0, 0, 0, 0, 0, 0},
    {-0.9815606342467191, -0.9041172563704750, -0.7699026741943050,
     -0.5873179542866171, -0.3678314989981802, -0.1252334085114692, 0, 0, 0, 0},
    {-0.9931285991850949, -0.9639719272779138, -0.9122344282513259,
     -0.8391169718222188, -0.7463319064601508, -0.6360536807265150,
     -0.5108670019508271, -0.3737060887154196, -0.2277858511416451,
     -0.07652652113349733}};
  static const double W[3][10] = {
    {0.1713244923791705, 0.3607615730481384, 0.4679139345726904,
     0, 0, 0, 0, 0, 0, 0},
    {0.04717533638651177, 0.1069393259953183, 0.1600783285433464,
     0.2031674267230659, 0.2334925365383547, 0.2491470458134029, 0, 0, 0, 0},
    {0.01761400713915212, 0.04060142980038694, 0.06267204833410906,
     0.08327674157670475, 0.1019301198172404, 0.1181945319615184,
     0.1316886384491766, 0.1420961093183821, 0.1491729864726037,
     0.1527533871307259}};
  const double TWOPI = 6.283185307179586;
  int ng, lg;
  if (std::fabs(r) < 0.3) {
    ng = 0; lg = 3;
  } else if (std::fabs(r) < 0.75) {
    ng = 1; lg = 6;
  } else {
    ng = 2; lg = 10;
  }
  double hk = h * k;
  double bvn = 0.0;
  if (std::fabs(r) < 0.925) {
    const double hs = (h * h + k * k) / 2.0;
    const double asr = std::asin(r);
    for (int i = 0; i < lg; ++i) {
      double sn = std::sin(asr * (X[ng][i] + 1.0) / 2.0);
      bvn += W[ng][i] * std::exp((sn * hk - hs) / (1.0 - sn * sn));
      sn = std::sin(asr * (-X[ng][i] + 1.0) / 2.0);
      bvn += W[ng][i] * std::exp((sn * hk - hs) / (1.0 - sn * sn));
    }
    return bvn * asr / (2.0 * TWOPI) + condpower::q_norm_upper(h) * condpower::q_norm_upper(k);
  }
  if (r < 0.0) {
    k = -k;
    hk = -hk;
  }
  if (std::fabs(r) < 1.0) {
    const double as = (1.0 - r) * (1.0 + r);
    double a = std::sqrt(as);
    const double bs = (h - k) * (h - k);
    const double c = (4.0 - hk) / 8.0;
    const double d = (12.0 - hk) / 16.0;
    bvn = a * std::exp(-(bs / as + hk) / 2.0) *
      (1.0 - c * (bs - as) * (1.0 - d * bs / 5.0) / 3.0 + c * d * as * as / 5.0);
    if (hk > -160.0) {
      const double b = std::sqrt(bs);
      bvn -= std::exp(-hk / 2.0) * std::sqrt(TWOPI) * condpower::q_norm_upper(b / a) * b *
        (1.0 - c * bs * (1.0 - d * bs / 5.0) / 3.0);
    }
    a /= 2.0;
    for (int i = 0; i < lg; ++i) {
      double xs = (a * (X[ng][i] + 1.0)) * (a * (X[ng][i] + 1.0));
      double rs = std::sqrt(1.0 - xs);
      bvn += a * W[ng][i] *
        (std::exp(-bs / (2.0 * xs) - hk / (1.0 + rs)) / rs -
         std::exp(-(bs / xs + hk) / 2.0) * (1.0 + c * xs * (1.0 + d * xs)));
      xs = as * (-X[ng][i] + 1.0) * (-X[ng][i] + 1.0) / 4.0;
      rs = std::sqrt(1.0 - xs);
      bvn += a * W[ng][i] * std::exp(-(bs / xs + hk) / 2.0) *
        (std::exp(-hk * (1.0 - rs) / (2.0 * (1.0 + rs))) / rs - (1.0 + c * xs * (1.0 + d * xs)));
    }
    bvn = -bvn / TWOPI;
  }
  if (r > 0.0) {
    bvn += condpower::q_norm_upper(h > k ? h : k);
  } else {
    bvn = -bvn;
    if (k > h) {
      if (h < 0.0) {
        bvn += condpower::q_norm_lower(k) - condpower::q_norm_lower(h);
      } else {
        bvn += condpower::q_norm_upper(h) - condpower::q_norm_upper(k);
      }
    }
  }
  return bvn;
}

// P(S_j < U_j for the looks j in (ci, cu) | S = y), S the score with the
// information is, for at most two earlier looks with ci < is.
inline double cut_prob(const std::vector<double>& ci, const std::vector<double>& cu,
                       double is, double y) {
  if (ci.empty()) return 1.0;
  const double m1 = y * ci[0] / is;
  const double s1 = std::sqrt(ci[0] * (is - ci[0]) / is);
  const double h1 = (cu[0] - m1) / s1;
  if (ci.size() == 1) return condpower::q_norm_lower(h1);
  const double m2 = y * ci[1] / is;
  const double s2 = std::sqrt(ci[1] * (is - ci[1]) / is);
  const double h2 = (cu[1] - m2) / s2;
  const double rho = std::sqrt(ci[0] * (is - ci[1]) / (ci[1] * (is - ci[0])));
  return bvn_upper(-h1, -h2, rho);
}

// Starting value of the root: the upper p quantile of the standard normal
// distribution by formula 26.2.23 of Abramowitz and Stegun (error below
// 4.5e-4), 0 < p < 1.
inline double q_start(double p) {
  const bool upper = p <= 0.5;
  const double t = std::sqrt(-2.0 * std::log(upper ? p : 1.0 - p));
  const double x = t - (2.515517 + 0.802853 * t + 0.010328 * t * t) /
    (1.0 + 1.432788 * t + 0.189269 * t * t + 0.001308 * t * t * t);
  return upper ? x : -x;
}

// Root of a decreasing function p(c) = a (0 < a < p_sup = sup p): Newton's
// method on log p(c) - log a from the upper a / p_sup quantile of the
// standard normal distribution, with a bracket [lo, hi] of the root
// (p(lo) > a > p(hi)) and bisection when a step leaves it, to 1e-12 (a
// Newton step below 1e-13 ends it). f(c, dp) returns p(c) and sets dp to
// its derivative.
template <class F>
inline double solve_decreasing(F f, double a, double p_sup) {
  const double INF = std::numeric_limits<double>::infinity();
  double lo = -INF, hi = INF;
  double c = q_start(a / p_sup);
  for (int it = 0; it < 300; ++it) {
    double dp = 0.0;
    const double p = f(c, dp);
    if (p == a) return c;
    if (p > a) lo = c; else hi = c;
    if (hi - lo <= 1e-12) break;
    double cn = std::numeric_limits<double>::quiet_NaN();
    if (p > 0.0 && dp < 0.0) {
      cn = c - (std::log(p) - std::log(a)) * p / dp;
      if (std::fabs(cn - c) <= 1e-13) return cn;
    }
    if (!(cn > lo && cn < hi)) {
      if (lo == -INF) {
        cn = hi - 2.0;
      } else if (hi == INF) {
        cn = lo + 2.0;
      } else {
        cn = 0.5 * (lo + hi);
      }
    }
    c = cn;
  }
  return (lo == -INF || hi == INF) ? c : 0.5 * (lo + hi);
}

// Grid parameter for the score of look k: r, multiplied by sqrt(0.1 / q)
// (at most 4) when the relative increase q of the information is below 10
// per cent, so that the spacing of the grid stays small against the scale
// on which the integrands vary: q = (I_j - I_k) / I_k for the next look j
// with more information (the integrands of the next look vary on the scale
// of sqrt(I_j - I_k)) and q = (I_k - I_p) / I_p for the largest
// information I_p < I_k of an earlier look (the sub-density of the score of
// look k, cut at the earlier bounds, varies on the scale of
// sqrt(I_k (I_k - I_p) / I_p)); the smaller of the two.
inline int grid_r(const std::vector<double>& info, int k, int r) {
  const int K = static_cast<int>(info.size());
  double ratio = std::numeric_limits<double>::infinity();
  for (int j = k + 1; j < K; ++j) {
    if (info[j] > info[k]) {
      ratio = (info[j] - info[k]) / info[k];
      break;
    }
  }
  double ip = 0.0;
  for (int j = 0; j < k; ++j) {
    if (info[j] > ip && info[j] < info[k]) ip = info[j];
  }
  if (ip > 0.0 && (info[k] - ip) / ip < ratio) ratio = (info[k] - ip) / ip;
  if (ratio >= 0.1) return r;
  const double f = std::sqrt(0.1 / ratio);
  return f >= 4.0 ? 4 * r : static_cast<int>(std::ceil(r * f));
}

// Bounds (Z scale) for the information info[0..K-1] (nondecreasing, >= 0)
// and the cumulative alpha acum[0..K-1] (nondecreasing). r is the grid
// parameter of jt_grid() (18 as in gsDesign; refined by grid_r() next to
// small increments of the information). A bound that cannot be found
// because the alpha to spend is not below the probability of continuing is
// returned as NaN.
inline std::vector<double> bounds_observed(const std::vector<double>& info,
                                           const std::vector<double>& acum, int r) {
  const double INF = std::numeric_limits<double>::infinity();
  const int K = static_cast<int>(info.size());
  std::vector<double> upper(K, INF);
  // current grid: points x and masses m of the score of the last look with
  // information (the sub-density on its continuation region)
  std::vector<double> x(1, 0.0), m(1, 1.0);
  // parent grid (the look before the current one) and the variance of the
  // increment from the parent to the current score
  std::vector<double> xp, mp;
  double dp = 0.0;
  double i_prev = 0.0;   // information of the current score
  double u_cur = INF;    // end of the continuation region of the current score
  // information and finite ends of the continuation regions of the earlier
  // scores (before the current one)
  std::vector<double> ci, cu;
  double a_prev = 0.0;
  std::vector<double> y, wy;
  for (int k = 0; k < K; ++k) {
    const double ik = info[k];
    double a_inc = acum[k] - a_prev;
    a_prev = acum[k] > a_prev ? acum[k] : a_prev;
    if (!(ik > 0.0) || !(ik >= i_prev)) {
      continue;  // no data at this look: bound Inf, nothing spent
    }
    const double sik = std::sqrt(ik);
    const double dk = ik - i_prev;
    const bool same = !(dk > 0.0);
    const double sdk = std::sqrt(dk);
    const double sdp = std::sqrt(dp);
    // probability of continuing to look k and then crossing c (Z scale),
    // and its derivative in c
    auto cross = [&](double c, double& deriv) {
      double p = 0.0, d = 0.0;
      if (!same) {
        for (size_t i = 0; i < x.size(); ++i) {
          const double t = (c * sik - x[i]) / sdk;
          p += m[i] * condpower::q_norm_upper(t);
          d += m[i] * condpower::d_norm(t);
        }
        deriv = -d * sik / sdk;
        return p;
      }
      const double s = c * sik;
      deriv = 0.0;
      if (!(s < u_cur)) return 0.0;
      if (ci.empty()) {
        const double hi = (u_cur == INF) ? 1.0 : condpower::q_norm_lower(u_cur / sik);
        deriv = -condpower::d_norm(c);
        return hi - condpower::q_norm_lower(c);
      }
      for (size_t j = 0; j < xp.size(); ++j) {
        const double hi = (u_cur == INF) ? 1.0 :
          condpower::q_norm_lower((u_cur - xp[j]) / sdp);
        const double t = (s - xp[j]) / sdp;
        p += mp[j] * (hi - condpower::q_norm_lower(t));
        d += mp[j] * condpower::d_norm(t);
      }
      deriv = -d * sik / sdp;
      return p;
    };
    double ck = INF;
    if (a_inc > 0.0) {
      // probability of continuing to look k (the supremum of cross())
      double d0 = 0.0;
      const double pc = cross(-INF, d0);
      ck = (pc > a_inc) ? solve_decreasing(cross, a_inc, pc) :
        std::numeric_limits<double>::quiet_NaN();
    }
    upper[k] = ck;
    if (std::isnan(ck)) {
      // nothing is left to continue: the later bounds are NaN as well
      for (int j = k + 1; j < K; ++j) upper[j] = ck;
      return upper;
    }
    // the sub-density of S_k on (-Inf, c_k sqrt(I_k)), for the later looks
    bool later = false;
    for (int j = k + 1; j < K; ++j) {
      if (info[j] > 0.0) { later = true; break; }
    }
    if (!later) break;
    const double bk = (ck == INF) ? INF : ck * sik;
    if (!same) {
      // the current score becomes an earlier score
      if (i_prev > 0.0 && u_cur < INF) {
        ci.push_back(i_prev);
        cu.push_back(u_cur);
      }
      condpower::jt_grid(0.0, sik, -INF, bk, grid_r(info, k, r), y, wy);
      std::vector<double> my(y.size(), 0.0);
      if (ci.size() <= 2) {
        for (size_t l = 0; l < y.size(); ++l) {
          my[l] = wy[l] * condpower::d_norm(y[l] / sik) / sik * cut_prob(ci, cu, ik, y[l]);
        }
      } else {
        for (size_t l = 0; l < y.size(); ++l) {
          double s = 0.0;
          for (size_t i = 0; i < x.size(); ++i) {
            s += m[i] * condpower::d_norm((y[l] - x[i]) / sdk);
          }
          my[l] = wy[l] * s / sdk;
        }
      }
      xp.swap(x);
      mp.swap(m);
      dp = dk;
      x.swap(y);
      m.swap(my);
      u_cur = bk;
      i_prev = ik;
    } else {
      const double un = (bk < u_cur) ? bk : u_cur;
      condpower::jt_grid(0.0, sik, -INF, un, grid_r(info, k, r), y, wy);
      std::vector<double> my(y.size(), 0.0);
      if (ci.size() <= 2) {
        for (size_t l = 0; l < y.size(); ++l) {
          my[l] = wy[l] * condpower::d_norm(y[l] / sik) / sik * cut_prob(ci, cu, ik, y[l]);
        }
      } else {
        for (size_t l = 0; l < y.size(); ++l) {
          double s = 0.0;
          for (size_t j = 0; j < xp.size(); ++j) {
            s += mp[j] * condpower::d_norm((y[l] - xp[j]) / sdp);
          }
          my[l] = wy[l] * s / sdp;
        }
      }
      x.swap(y);
      m.swap(my);
      u_cur = un;
    }
  }
  return upper;
}

}  // namespace gsbound

#endif
