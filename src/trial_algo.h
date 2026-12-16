// Generation of one simulated trial in one enrollment stream (FastSurvival
// 2.1.0; simdata_fast() with adaptable = TRUE, more than two groups with the
// illness-death model or subgroups, and adapt_fast()). Pure C++ (no R
// headers): a file that includes it defines fs_qnorm_upper_log(lp), the
// standard normal quantile z with log P(Z > z) = lp, before including it
// (R::qnorm in simdata_core_trial.cpp).
//
// The patients of a trial are taken in the order of enrollment, k = 0, 1, ...
// Patient k receives FS_TRIAL_DRAWS uniform numbers from the generator of the
// trial (trial_rng.h), always the same number and in the same order, whatever
// the rules that use them, so that the patient in a given place of the
// enrollment order receives the same numbers when the sample size, the
// allocation, or the rules change:
//    0  position in the accrual
//    1  group (the key of the permuted allocation, or the uniform of simple
//       randomization)
//    2  subgroup cell (the key of the fixed counts, or the uniform of the
//       cells drawn from the prevalence)
//    3  unit exponential of the single endpoint, or of T01
//    4  T02
//    5  uniform of the switch at the intermediate event
//    6  post-event survival
//    7  dropout
//    8  - 11  switch before the intermediate event (h0s, h01s, h02s, h12s)
//   12  - 13  switch after the intermediate event (h1s, h12s)
//   14  censoring of the first endpoint only (d1)
//   15  not used
// A unit exponential is -log(1 - u) of the uniform u; the exponentials of the
// switching rules are computed only in the cells that use the rules.
//
// Accrual: patient k is enrolled at A^{-1}(k + u_k0), where A is the expected
// cumulative number enrolled (piecewise linear between the accrual
// breakpoints a_time with the values acc_cum). With accrual rates A does not
// depend on N, so that adding patients leaves the earlier entry times
// unchanged.
//
// Groups: with the permuted allocation (alloc_method 0), the fixed group sizes
// n_g are given in the order of the keys u_k1: the n_0 patients with the
// smallest keys are in group 0, the next n_1 in group 1, and so on (ties by
// the order of enrollment). The ranks of independent uniform keys are a
// random permutation, and the group of a patient depends only on the rank of
// its key, so that a change of a group size by one moves one patient. With
// simple randomization (1), patient k is in the first group g with u_k1 <
// cum_alloc[g].
//
// Subgroup cells: drawn from the cumulative prevalence of the group of the
// patient (the first cell c with u_k2 <= cum_prev[c]), or, with fixed_alloc,
// the fixed counts of the group (fixed_cell_counts() of R: floor(m p + 1e-8)
// per cell and the remainder added one at a time from the first cell, for the
// m patients of the group) given in the order of the keys u_k2 of the
// patients of the group.
//
// Event times: the single endpoint (model 0) by the inverse of the
// cumulative hazard or of the distribution with dist > 0 (Weibull 1,
// lognormal 2, log-logistic 3; as draw_exp() of simdata_core_full.cpp), and
// the illness-death model (model 1) by id_subject() of idsubject_algo.h,
// with dropout and the censoring of the first endpoint only. The dropout
// time is made from draw 7 in the same way: by the inverse of the cumulative
// hazard, or of the distribution with d_dist > 0 (d.dist, added in 2.1.0).
// With the Gumbel copula (gumbel.theta, added in 2.1.0), id_subject() makes
// the positive stable variable of the copula from draws 5 and 6 (the switch
// at the intermediate event and the time after it, which the copula does not
// use otherwise).
//
// Stages (adapt_fast()). Stage s (1, 2, ...) changes a trial whose cutoff c_s
// is not missing; the cutoffs of a trial must increase over its stages. The
// k_c patients enrolled by c_s (entry time <= c_s) keep their data. The
// patients after them are generated again with the same uniform numbers:
//  - accrual: with a rate a_rate, A(t) for t > c_s is A(c_s) + a_rate (t -
//    c_s); without it, A goes on as before, and after its last patient it goes
//    on with the slope of its last interval. When all the patients of the
//    stage before were enrolled by c_s, the accrual starts again at c_s.
//  - group sizes: e_g patients of group g were enrolled by c_s. With the
//    permuted allocation the target of a continuing group is its planned size
//    (target_mode 0), its share of a total (1: the remaining total split over
//    the continuing groups in the ratios alloc by the largest remainders, as
//    accrual_cell_counts() of R), or a given number (2); a group that does not
//    continue ends at e_g. The remaining patients of the groups, given to the
//    patients after k_c in the order of their keys u_k1, must not be negative.
//    With simple randomization the total is k_c plus the patients after k_c
//    times the share of the continuing groups, rounded (0), or given (1), and
//    the patients after k_c are randomized in the ratios alloc of the
//    continuing groups.
//  - subgroup cells: from the prevalence of the stage within the allowed
//    cells, or, with fixed_alloc, the fixed counts of the final size of the
//    group (less its patients in the cells not allowed) over the allowed
//    cells, less the patients already in them, in the order of the keys u_k2
//    of the patients of the group after k_c.
//  - event times: from the specifications of the stage.
//  - stopped follow-up: in the groups with stop, the patients enrolled by c_s
//    are censored at c_s (the observed times and indicators; the latent times
//    are kept).
// A stage that changes nothing gives the data of the trial without it (only
// the column of the stage differs).
//
// The rows of a trial are in the order of the groups and, within a group, of
// enrollment.
#ifndef FASTSURVIVAL_TRIAL_ALGO_H
#define FASTSURVIVAL_TRIAL_ALGO_H

#include <vector>
#include <cmath>
#include <cstdint>
#include <algorithm>
#include <utility>
#include "idsubject_algo.h"
#include "trial_rng.h"
#include "disttime_algo.h"

#define FS_TRIAL_DRAWS 16

// Single endpoint: survival and dropout of one cell of one group.
struct TrialSingleCell {
  std::vector<double> e_haz, e_fin, e_cum;
  int dist;              // 0 piecewise exponential, 1 Weibull, 2 lognormal,
                         // 3 log-logistic
  double shape, scale;
  std::vector<double> d_haz, d_fin, d_cum;
  int d_dist;            // distribution of the dropout, coded as dist
  double d_shape, d_scale;
};

// A stage of adapt_fast(); the vectors per trial are in the order of the
// simulated trials, and those per trial and group (or cell) row by row.
struct TrialStage {
  int n_groups;                                 // groups of the stage
  int target_mode;                              // 0 planned, 1 total, 2 given
  std::vector<double> cutoff;                   // NaN: trial not changed
  std::vector<int> arms;                        // trial x group: continues
  std::vector<int> total;                       // trial (target_mode 1)
  std::vector<int> n_arm;                       // trial x group (mode 2)
  std::vector<double> alloc;                    // trial x group: ratios
  std::vector<double> a_rate;                   // trial; NaN: accrual goes on
  std::vector<int> cells_ok;                    // trial x cell: allowed
  std::vector<int> stop;                        // trial x group
  std::vector<std::vector<double>> cum_prev;    // per group
  std::vector<std::vector<double>> cell_prob;   // per group
  std::vector<std::vector<TrialSingleCell>> single;  // [group][cell]
  std::vector<std::vector<IdCellSpec>> id;           // [group][cell]
};

struct TrialSpec {
  int n_groups;
  std::vector<int> n_grp;                       // group sizes
  int n_total;
  std::vector<double> a_time, acc_cum;          // accrual
  int alloc_method;                             // 0 permuted, 1 simple
  std::vector<double> cum_alloc;                // simple randomization
  int n_cell;
  std::vector<std::vector<double>> cum_prev;    // per group
  std::vector<std::vector<double>> cell_prob;   // per group
  bool fixed_alloc;
  int model;                                    // 0 single, 1 illness-death
  std::vector<std::vector<TrialSingleCell>> single;  // [group][cell]
  std::vector<std::vector<IdCellSpec>> id;           // [group][cell]
  bool has_dropout;
  double switch_start;
  std::vector<TrialStage> stages;               // adapt_fast()
};

// One simulated trial, rows in the output order.
struct TrialOut {
  std::vector<int> group, cell, stage;          // 0-based group and cell
  std::vector<double> acc;
  std::vector<double> surv, dro, tte, cal;      // single endpoint
  std::vector<int> evt;
  std::vector<double> e1s, e2s, d1, e1t, e2t, e1c, e2c, st;  // illness-death
  std::vector<int> e1e, e2e, inter, sw;
  int err_stage;                                // stage of an error
};

// Dropout time from the unit exponential e: the inverse of the cumulative
// hazard (d_dist 0) or the time of the distribution d_dist with survival
// function exp(-e) (fs_dist_time() of disttime_algo.h).
static inline double fs_dropout_time(double e, int d_dist, double d_shape,
                                     double d_scale,
                                     const std::vector<double>& d_haz,
                                     const std::vector<double>& d_fin,
                                     const std::vector<double>& d_cum) {
  return (d_dist == 0) ? inv_cum_hazard(e, d_haz, d_fin, d_cum) :
    fs_dist_time(e, d_dist, d_shape, d_scale);
}

// fixed_cell_counts() of R.
static inline std::vector<int> fs_fixed_counts(int n,
                                               const std::vector<double>& p) {
  const int nc = (int) p.size();
  std::vector<int> base(nc);
  long long tot = 0;
  for (int c = 0; c < nc; ++c) {
    base[c] = (int) std::floor((double) n * p[c] + 1e-8);
    tot += base[c];
  }
  long long rem = (long long) n - tot;
  for (int c = 0; c < nc && rem > 0; ++c, --rem) base[c] += 1;
  return base;
}

// The largest remainders: floor(n w / sum(w)), and the rest one each to the
// largest fractional parts (ties: the lower index first).
static inline std::vector<int> fs_largest_remainder(int n,
                                                    const std::vector<double>& w) {
  const int m = (int) w.size();
  double tot = 0.0;
  for (int i = 0; i < m; ++i) tot += w[i];
  std::vector<double> frac(m);
  std::vector<int> base(m);
  long long sum = 0;
  for (int i = 0; i < m; ++i) {
    const double t = (double) n * w[i] / tot;
    base[i] = (int) std::floor(t);
    frac[i] = t - base[i];
    sum += base[i];
  }
  std::vector<int> ord(m);
  for (int i = 0; i < m; ++i) ord[i] = i;
  std::sort(ord.begin(), ord.end(), [&](int a, int b) {
    return frac[a] > frac[b] || (frac[a] == frac[b] && a < b);
  });
  for (long long r = 0; r < (long long) n - sum; ++r) base[ord[r]] += 1;
  return base;
}

// Labels in the order of the keys: the cnt[0] patients with the smallest keys
// get label 0, the next cnt[1] label 1, and so on (ties by position). Only the
// sets matter, so that the pairs (key, position) are split at the boundaries
// with nth_element instead of being sorted.
static inline void fs_rank_split(const std::vector<double>& key,
                                 const std::vector<int>& cnt,
                                 std::vector<int>& lab) {
  const int n = (int) key.size();
  std::vector<std::pair<double, int>> kp(n);
  for (int i = 0; i < n; ++i) kp[i] = std::make_pair(key[i], i);
  lab.assign(n, 0);
  int pos = 0;
  for (int j = 0; j < (int) cnt.size() && pos < n; ++j) {
    const int end = std::min(n, pos + cnt[j]);
    if (end < n && end > pos) std::nth_element(kp.begin() + pos, kp.begin() + end,
                                                kp.end());
    for (int r = pos; r < end; ++r) lab[kp[r].second] = j;
    pos = end;
  }
}

// Cumulative probabilities of the weights w, 1 from the last positive weight
// on (no weight 0 at the end can be drawn).
static inline std::vector<double> fs_cum_of(const std::vector<double>& w) {
  const int m = (int) w.size();
  double tot = 0.0;
  for (int i = 0; i < m; ++i) tot += w[i];
  std::vector<double> out(m);
  double acc = 0.0;
  int last = 0;
  for (int i = 0; i < m; ++i) {
    acc += w[i];
    out[i] = acc / tot;
    if (w[i] > 0.0) last = i;
  }
  for (int i = last; i < m; ++i) out[i] = 1.0;
  return out;
}

// Entry time of the k-th patient (0-based) with the uniform u.
static inline double fs_entry_time(int k, double u,
                                   const std::vector<double>& a_time,
                                   const std::vector<double>& acc_cum) {
  const double x = (double) k + u;
  const int n_int = (int) a_time.size() - 1;
  int i = 0;
  while (i < n_int - 1 && x >= acc_cum[i + 1]) ++i;
  const double w = acc_cum[i + 1] - acc_cum[i];
  double t = a_time[i] + (x - acc_cum[i]) / w * (a_time[i + 1] - a_time[i]);
  if (t > a_time[n_int]) t = a_time[n_int];
  return t;
}

// The expected cumulative number enrolled as a piecewise linear function
// through the points (t, x), with the slope 'slope' after the last point, for
// the n patients of a stage.
struct FsAccrual {
  std::vector<double> t, x;
  double slope;
  double n;
};

static inline double fs_acc_fwd(const FsAccrual& a, double t) {
  const int m = (int) a.t.size() - 1;
  if (t >= a.t[m]) return a.x[m] + a.slope * (t - a.t[m]);
  int i = 0;
  while (i < m - 1 && t >= a.t[i + 1]) ++i;
  return a.x[i] + (t - a.t[i]) * (a.x[i + 1] - a.x[i]) / (a.t[i + 1] - a.t[i]);
}

static inline double fs_acc_inv(const FsAccrual& a, double x) {
  const int m = (int) a.t.size() - 1;
  if (x >= a.x[m]) return a.t[m] + (x - a.x[m]) / a.slope;
  int i = 0;
  while (i < m - 1 && x >= a.x[i + 1]) ++i;
  return a.t[i] + (x - a.x[i]) / (a.x[i + 1] - a.x[i]) * (a.t[i + 1] - a.t[i]);
}

// The accrual of a stage with cutoff c (see the comments at the top).
static inline FsAccrual fs_acc_stage(const FsAccrual& p, double c,
                                     double a_rate, double n_new) {
  const double t_n = fs_acc_inv(p, p.n);
  const bool restart = c >= t_n;
  const bool rate = !std::isnan(a_rate);
  FsAccrual a;
  if (!rate && !restart) {
    a = p;
    a.n = n_new;
    return a;
  }
  const double lim = restart ? t_n : c;
  for (std::size_t i = 0; i < p.t.size(); ++i) {
    if (p.t[i] < lim) {
      a.t.push_back(p.t[i]);
      a.x.push_back(p.x[i]);
    }
  }
  if (restart) {
    a.t.push_back(t_n);
    a.x.push_back(p.n);
    if (c > t_n) {
      a.t.push_back(c);
      a.x.push_back(p.n);
    }
  } else {
    a.t.push_back(c);
    a.x.push_back(fs_acc_fwd(p, c));
  }
  a.slope = rate ? a_rate : p.slope;
  a.n = n_new;
  return a;
}

// Returns 0, or the code of an error in stage out.err_stage: 1 a group whose
// target is below its patients enrolled by the cutoff, 2 a total below the
// patients enrolled by the cutoff, 3 a cutoff not after the cutoff of the
// stage before, 4 a subgroup cell whose fixed count is below its patients
// enrolled by the cutoff.
static int trial_generate(const TrialSpec& sp, std::uint64_t seed,
                          std::uint64_t stream, int sim, TrialOut& out) {
  int N = sp.n_total;
  int G = sp.n_groups;
  const int nc = sp.n_cell;
  FsRng gp = fs_trial_rng(seed, stream, (std::uint64_t) sim, 0);
  out.err_stage = 0;

  std::vector<double> u;
  auto draws = [&](int n) {
    const std::size_t need = (std::size_t) n * FS_TRIAL_DRAWS;
    if (u.capacity() < need) u.reserve(need);
    while (u.size() < need) u.push_back(gp.unif());
  };
  auto U = [&](int k, int j) { return u[(std::size_t) k * FS_TRIAL_DRAWS + j]; };
  draws(N);

  // Stage 0: the entry times, the groups, and the cells of the call.
  std::vector<double> acc(N);
  for (int k = 0; k < N; ++k) acc[k] = fs_entry_time(k, U(k, 0), sp.a_time,
                                                       sp.acc_cum);
  std::vector<int> grp(N);
  if (sp.alloc_method == 0) {
    std::vector<double> key(N);
    for (int k = 0; k < N; ++k) key[k] = U(k, 1);
    fs_rank_split(key, sp.n_grp, grp);
  } else {
    for (int k = 0; k < N; ++k) {
      int g = 0;
      while (g < G - 1 && !(U(k, 1) < sp.cum_alloc[g])) ++g;
      grp[k] = g;
    }
  }
  std::vector<int> cell(N, 0);
  if (nc > 1) {
    if (sp.fixed_alloc) {
      for (int g = 0; g < G; ++g) {
        std::vector<int> mem;
        std::vector<double> key;
        for (int k = 0; k < N; ++k) {
          if (grp[k] == g) {
            mem.push_back(k);
            key.push_back(U(k, 2));
          }
        }
        std::vector<int> lab;
        fs_rank_split(key, fs_fixed_counts((int) mem.size(), sp.cell_prob[g]),
                      lab);
        for (std::size_t r = 0; r < mem.size(); ++r) cell[mem[r]] = lab[r];
      }
    } else {
      for (int k = 0; k < N; ++k) {
        const std::vector<double>& cp = sp.cum_prev[grp[k]];
        int c = 0;
        while (c < nc - 1 && cp[c] < U(k, 2)) ++c;
        cell[k] = c;
      }
    }
  }
  std::vector<int> stg(N, 0);                   // stage of enrollment
  std::vector<double> stop_at(N, FS_POS_INF);   // end of the follow-up

  // Stages.
  if (!sp.stages.empty()) {
    std::vector<int> plan(sp.n_grp);
    std::vector<double> p_old(G);
    p_old[0] = sp.cum_alloc[0];
    for (int g = 1; g < G; ++g) p_old[g] = sp.cum_alloc[g] - sp.cum_alloc[g - 1];
    FsAccrual ac;
    ac.t = sp.a_time;
    ac.x = sp.acc_cum;
    const int m = (int) ac.t.size() - 1;
    ac.slope = (ac.x[m] - ac.x[m - 1]) / (ac.t[m] - ac.t[m - 1]);
    ac.n = (double) N;
    double last_c = -FS_POS_INF;
    for (std::size_t si = 0; si < sp.stages.size(); ++si) {
      const TrialStage& st = sp.stages[si];
      const int s = (int) si + 1;
      const double c = st.cutoff[sim];
      if (std::isnan(c)) continue;
      if (!(c > last_c)) {
        out.err_stage = s;
        return 3;
      }
      const int Gs = st.n_groups;
      int kc = 0;
      for (int k = 0; k < N; ++k) if (acc[k] <= c) ++kc;
      const int* cont = &st.arms[(std::size_t) sim * Gs];
      const double* alloc = &st.alloc[(std::size_t) sim * Gs];
      std::vector<int> e(Gs, 0);
      for (int k = 0; k < kc; ++k) e[grp[k]] += 1;
      plan.resize(Gs, 0);
      p_old.resize(Gs, 0.0);
      std::vector<double> w(Gs);
      for (int g = 0; g < Gs; ++g) w[g] = cont[g] ? alloc[g] : 0.0;
      std::vector<int> rem(Gs, 0);
      int n_new;
      if (sp.alloc_method == 0) {
        std::vector<int> tgt(Gs);
        if (st.target_mode == 0) {
          for (int g = 0; g < Gs; ++g) tgt[g] = cont[g] ? plan[g] : e[g];
        } else if (st.target_mode == 1) {
          const int r_tot = st.total[sim] - kc;
          if (r_tot < 0) {
            out.err_stage = s;
            return 2;
          }
          const std::vector<int> lr = fs_largest_remainder(r_tot, w);
          for (int g = 0; g < Gs; ++g) tgt[g] = e[g] + lr[g];
        } else {
          for (int g = 0; g < Gs; ++g)
            tgt[g] = cont[g] ? st.n_arm[(std::size_t) sim * Gs + g] : e[g];
        }
        n_new = kc;
        for (int g = 0; g < Gs; ++g) {
          rem[g] = tgt[g] - e[g];
          if (rem[g] < 0) {
            out.err_stage = s;
            return 1;
          }
          n_new += rem[g];
        }
        plan = tgt;
      } else {
        if (st.target_mode == 0) {
          double share = 0.0;
          for (int g = 0; g < Gs; ++g) if (cont[g]) share += p_old[g];
          n_new = kc + (int) std::floor((double) (N - kc) * share + 0.5);
        } else {
          n_new = st.total[sim];
          if (n_new < kc) {
            out.err_stage = s;
            return 2;
          }
        }
        double tot = 0.0;
        for (int g = 0; g < Gs; ++g) tot += w[g];
        for (int g = 0; g < Gs; ++g) p_old[g] = w[g] / tot;
      }
      ac = fs_acc_stage(ac, c, st.a_rate[sim], (double) n_new);
      draws(n_new);
      // The patients after the cutoff.
      acc.resize(n_new);
      grp.resize(n_new);
      cell.resize(n_new);
      stg.resize(n_new);
      stop_at.resize(n_new);
      for (int k = kc; k < n_new; ++k) {
        acc[k] = fs_acc_inv(ac, (double) k + U(k, 0));
        stg[k] = s;
        stop_at[k] = FS_POS_INF;
        cell[k] = 0;
      }
      if (sp.alloc_method == 0) {
        std::vector<double> key(n_new - kc);
        for (int k = kc; k < n_new; ++k) key[k - kc] = U(k, 1);
        std::vector<int> lab;
        fs_rank_split(key, rem, lab);
        for (int k = kc; k < n_new; ++k) grp[k] = lab[k - kc];
      } else {
        const std::vector<double> cw = fs_cum_of(w);
        int last = 0;
        for (int g = 0; g < Gs; ++g) if (cont[g]) last = g;
        for (int k = kc; k < n_new; ++k) {
          int g = 0;
          while (g < Gs && !(U(k, 1) < cw[g])) ++g;
          grp[k] = (g < Gs) ? g : last;
        }
      }
      if (nc > 1) {
        const int* ok = &st.cells_ok[(std::size_t) sim * nc];
        std::vector<int> allowed;
        for (int cc = 0; cc < nc; ++cc) if (ok[cc]) allowed.push_back(cc);
        const bool all_ok = (int) allowed.size() == nc;
        for (int g = 0; g < Gs; ++g) {
          const std::vector<double>& pr = st.cell_prob[g];
          if (sp.fixed_alloc) {
            std::vector<int> mem;
            std::vector<double> key;
            for (int k = kc; k < n_new; ++k) {
              if (grp[k] == g) {
                mem.push_back(k);
                key.push_back(U(k, 2));
              }
            }
            // A group without patients after the cutoff (a group that does
            // not continue) keeps the cells of its patients enrolled by the
            // cutoff.
            if (mem.empty()) continue;
            int n_pre = 0, e_dis = 0;
            std::vector<int> have(nc, 0);
            for (int k = 0; k < kc; ++k) {
              if (grp[k] != g) continue;
              ++n_pre;
              have[cell[k]] += 1;
              if (!ok[cell[k]]) ++e_dis;
            }
            std::vector<double> q(allowed.size());
            double qt = 0.0;
            for (std::size_t j = 0; j < allowed.size(); ++j) {
              q[j] = pr[allowed[j]];
              qt += q[j];
            }
            if (!all_ok) for (std::size_t j = 0; j < q.size(); ++j) q[j] /= qt;
            const std::vector<int> fin =
              fs_fixed_counts(n_pre + (int) mem.size() - e_dis, q);
            std::vector<int> need(allowed.size());
            for (std::size_t j = 0; j < allowed.size(); ++j) {
              need[j] = fin[j] - have[allowed[j]];
              if (need[j] < 0) {
                out.err_stage = s;
                return 4;
              }
            }
            std::vector<int> lab;
            fs_rank_split(key, need, lab);
            for (std::size_t r = 0; r < mem.size(); ++r)
              cell[mem[r]] = allowed[lab[r]];
          } else {
            std::vector<double> cp;
            if (all_ok) {
              cp = st.cum_prev[g];
            } else {
              std::vector<double> wc(nc);
              for (int cc = 0; cc < nc; ++cc) wc[cc] = ok[cc] ? pr[cc] : 0.0;
              cp = fs_cum_of(wc);
            }
            for (int k = kc; k < n_new; ++k) {
              if (grp[k] != g) continue;
              int cc = 0;
              while (cc < nc - 1 && cp[cc] < U(k, 2)) ++cc;
              cell[k] = cc;
            }
          }
        }
      }
      const int* stp = &st.stop[(std::size_t) sim * Gs];
      for (int k = 0; k < kc; ++k)
        if (stp[grp[k]] && c < stop_at[k]) stop_at[k] = c;
      N = n_new;
      last_c = c;
      if (Gs > G) G = Gs;
    }
  }

  // Patients of each group in the order of enrollment.
  std::vector<std::vector<int>> members(G);
  for (int k = 0; k < N; ++k) members[grp[k]].push_back(k);

  out.group.assign(N, 0); out.cell.assign(N, 0); out.stage.assign(N, 0);
  out.acc.assign(N, 0.0);
  if (sp.model == 0) {
    out.surv.assign(N, 0.0); out.dro.assign(N, 0.0); out.tte.assign(N, 0.0);
    out.cal.assign(N, 0.0); out.evt.assign(N, 0);
  } else {
    out.e1s.assign(N, 0.0); out.e2s.assign(N, 0.0); out.dro.assign(N, 0.0);
    out.d1.assign(N, 0.0); out.e1t.assign(N, 0.0); out.e2t.assign(N, 0.0);
    out.e1c.assign(N, 0.0); out.e2c.assign(N, 0.0); out.st.assign(N, 0.0);
    out.e1e.assign(N, 0); out.e2e.assign(N, 0); out.inter.assign(N, 0);
    out.sw.assign(N, 0);
  }

  int row = 0;
  for (int g = 0; g < G; ++g) {
    for (std::size_t r = 0; r < members[g].size(); ++r, ++row) {
      const int k = members[g][r];
      const int c = cell[k];
      const int s = stg[k];
      const double a_stop = stop_at[k] - acc[k];
      out.group[row] = g;
      out.cell[row]  = c;
      out.stage[row] = s;
      out.acc[row]   = acc[k];
      if (sp.model == 0) {
        const TrialSingleCell& cs = (s == 0) ? sp.single[g][c] :
          sp.stages[s - 1].single[g][c];
        const double e  = fs_exp_of(U(k, 3));
        const double sv = (cs.dist == 0) ?
          inv_cum_hazard(e, cs.e_haz, cs.e_fin, cs.e_cum) :
          fs_dist_time(e, cs.dist, cs.shape, cs.scale);
        const double dr = sp.has_dropout ?
          fs_dropout_time(fs_exp_of(U(k, 7)), cs.d_dist, cs.d_shape,
                          cs.d_scale, cs.d_haz, cs.d_fin, cs.d_cum) :
          FS_POS_INF;
        double tt = (sv <= dr) ? sv : dr;
        int ev = event_first(sv, dr);
        if (tt > a_stop) {
          tt = a_stop;
          ev = 0;
        }
        out.surv[row] = sv;
        out.dro[row]  = dr;
        out.tte[row]  = tt;
        out.evt[row]  = ev;
        out.cal[row]  = acc[k] + tt;
      } else {
        const IdCellSpec& cs = (s == 0) ? sp.id[g][c] :
          sp.stages[s - 1].id[g][c];
        IdDraws x;
        x.e01   = fs_exp_of(U(k, 3));
        x.e02   = fs_exp_of(U(k, 4));
        x.u_sw  = U(k, 5);
        x.e_osp = fs_exp_of(U(k, 6));
        x.dr    = sp.has_dropout ?
          fs_dropout_time(fs_exp_of(U(k, 7)), cs.d_dist, cs.d_shape,
                          cs.d_scale, cs.d_haz, cs.d_fin, cs.d_cum) :
          FS_POS_INF;
        // The draws of the switching rules are read by id_subject() only in
        // the cells that use the rules (cs.pre, cs.post), so that their
        // logarithms are computed only there; the uniform numbers of the
        // patient are the same either way.
        if (cs.pre) {
          x.e_a = fs_exp_of(U(k, 8));
          x.e_b = fs_exp_of(U(k, 9));
          x.e_c = fs_exp_of(U(k, 10));
          x.e_d = fs_exp_of(U(k, 11));
        } else {
          x.e_a = x.e_b = x.e_c = x.e_d = FS_NA_REAL;
        }
        if (cs.post) {
          x.e_e = fs_exp_of(U(k, 12));
          x.e_f = fs_exp_of(U(k, 13));
        } else {
          x.e_e = x.e_f = FS_NA_REAL;
        }
        x.o   = (sp.switch_start > 0.0) ?
          std::max(sp.switch_start - acc[k], 0.0) : 0.0;
        const double dr1 = cs.has_d1 ?
          inv_cum_hazard(fs_exp_of(U(k, 14)), cs.d1_haz, cs.d1_fin, cs.d1_cum) :
          FS_POS_INF;
        const IdOut so  = id_subject(cs, x);
        IdObs ob = id_observe(so, x.dr, dr1);
        if (ob.e1_tt > a_stop) {
          ob.e1_tt = a_stop;
          ob.e1_evt = 0;
        }
        if (ob.e2_tt > a_stop) {
          ob.e2_tt = a_stop;
          ob.e2_evt = 0;
        }
        out.e1s[row]   = so.e1_t;
        out.e2s[row]   = so.e2_t;
        out.dro[row]   = x.dr;
        out.d1[row]    = dr1;
        out.e1t[row]   = ob.e1_tt;
        out.e1e[row]   = ob.e1_evt;
        out.e2t[row]   = ob.e2_tt;
        out.e2e[row]   = ob.e2_evt;
        out.e1c[row]   = acc[k] + ob.e1_tt;
        out.e2c[row]   = acc[k] + ob.e2_tt;
        out.inter[row] = so.intermediate;
        out.sw[row]    = so.switched;
        out.st[row]    = so.sw_time;
      }
    }
  }
  return 0;
}

#endif
