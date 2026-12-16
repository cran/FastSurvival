// Illness-death model with treatment switching for one subject. Pure C++ (no
// R headers) so that it can be compiled and checked on its own; it is used by
// simdata_core_id.cpp and simdata_core_trial.cpp. A file that includes it
// after Rcpp.h defines FS_POS_INF as R_PosInf and FS_NA_REAL as NA_REAL first,
// so that the values are those of R.
//
// States: 0 (event-free), 1 (after the non-terminal, intermediate event) and
// 2 (terminal event). Two latent times are drawn per subject: T01 from h_01
// and T02 from h_02. The first endpoint is the state-0 exit time
// min(T01, T02); an intermediate event occurs when T01 < T02. After an
// intermediate event the terminal event follows h_12 (or, after a switch,
// h_12s) on the post-event clock. The switching rules (before, at, and after
// the intermediate event, the clocks, an accelerated failure time effect of a
// switch, and switching from a calendar time) are described in
// ?simdata_fast.
//
// With the Gumbel copula (gumbel.theta, added in 2.1.0) the latent times
// T01 and T02 are dependent, the terminal event is at T02 also after an
// intermediate event, and there is no switching (gumbel_subject()).
#ifndef FASTSURVIVAL_IDSUBJECT_ALGO_H
#define FASTSURVIVAL_IDSUBJECT_ALGO_H

#include <vector>
#include <cmath>
#include <algorithm>
#include <limits>

#ifndef FS_POS_INF
#define FS_POS_INF (std::numeric_limits<double>::infinity())
#endif
#ifndef FS_NA_REAL
#define FS_NA_REAL (std::numeric_limits<double>::quiet_NaN())
#endif

// Invert a unit-exponential target through a piecewise-exponential cumulative
// hazard. For a single hazard this is target / hazard. Mirrors the inversion
// used by draw_exp in simdata_core_full.
static inline double inv_cum_hazard(double tgt,
                                    const std::vector<double>& hazard,
                                    const std::vector<double>& fin_time,
                                    const std::vector<double>& cum_haz) {
  const int n_int = (int) hazard.size();
  if (n_int == 1) return (hazard[0] > 0.0) ? tgt / hazard[0] : FS_POS_INF;
  int lo = 0, hi = n_int - 1;
  while (lo < hi) {
    int mid = lo + (hi - lo) / 2;
    if (cum_haz[mid] <= tgt) lo = mid + 1; else hi = mid;
  }
  int k = lo;
  if (cum_haz[k] > tgt && k > 0) --k;
  // A zero hazard in the last piece gives an infinite time.
  return (hazard[k] > 0.0) ? fin_time[k] + (tgt - cum_haz[k]) / hazard[k]
                           : FS_POS_INF;
}

// Event indicator of min(t, dr): ties count as events, and a subject with
// neither a finite event time nor a finite dropout time is censored.
static inline int event_first(double t, double dr) {
  return (t < dr || (t == dr && std::isfinite(t))) ? 1 : 0;
}

// Transition, switching, and dropout specification of one subgroup cell.
struct IdCellSpec {
  std::vector<double> h01_haz, h01_fin, h01_cum;
  std::vector<double> h02_haz, h02_fin, h02_cum;
  std::vector<double> h12_haz, h12_fin, h12_cum;
  std::vector<double> h12s_haz, h12s_fin, h12s_cum;
  std::vector<double> d_haz, d_fin, d_cum;
  double sw;
  // Switching rules added in 2.0.0 (see id_subject()).
  std::vector<double> h0s_haz, h0s_fin, h0s_cum;     // switch before the event
  std::vector<double> h01s_haz, h01s_fin, h01s_cum;  // event after that switch
  std::vector<double> h02s_haz, h02s_fin, h02s_cum;  // death after that switch
  std::vector<double> h1s_haz, h1s_fin, h1s_cum;     // switch after the event
  double aft;      // acceleration factor of the time after a switch; 0 if none
  bool pre;        // h0s is positive in some piece
  bool post;       // h1s is positive in some piece
  bool forward;    // post-event hazards in the time since randomization
  bool h12s_same;  // h12s on the clock of the post-event hazards
  bool censor_e1;  // first endpoint censored at a switch before the event
  // Added in 2.1.0: censoring of the first endpoint only (d1.*).
  std::vector<double> d1_haz, d1_fin, d1_cum;
  bool has_d1;     // d1 is positive in some piece
  // Added in 2.1.0: distribution of the dropout (d.dist; 0 piecewise
  // exponential with d_haz, 1 Weibull, 2 lognormal, 3 log-logistic). The
  // dropout time is computed by the caller and passed in IdDraws::dr.
  int d_dist;
  double d_shape, d_scale;
  // Added in 2.1.0: the Gumbel copula of the latent times (gumbel.theta; 0
  // without it, the default for the readers that do not set it). See
  // gumbel_subject().
  double gumbel_theta = 0.0;
};

// ---- Switching rules of one subject ---------------------------------- //

// Cumulative hazard at x of a piecewise-exponential specification (in the
// representation used by inv_cum_hazard()).
static inline double cum_hazard_at(double x,
                                   const std::vector<double>& hazard,
                                   const std::vector<double>& fin_time,
                                   const std::vector<double>& cum_haz) {
  if (!(x > 0.0)) return 0.0;
  if (std::isinf(x)) return FS_POS_INF;
  const int n_int = (int) hazard.size();
  if (n_int == 1) return hazard[0] * x;
  int k = (int) (std::upper_bound(fin_time.begin(), fin_time.end(), x) -
                 fin_time.begin()) - 1;
  if (k < 0) k = 0;
  return cum_haz[k] + hazard[k] * (x - fin_time[k]);
}

// Event time on a clock, given survival to the clock value 'start', from the
// unit exponential draw 'e' (the inverse of the cumulative hazard).
static inline double draw_after(double start, double e,
                                const std::vector<double>& hazard,
                                const std::vector<double>& fin_time,
                                const std::vector<double>& cum_haz) {
  return inv_cum_hazard(cum_hazard_at(start, hazard, fin_time, cum_haz) + e,
                        hazard, fin_time, cum_haz);
}

// Random numbers of one subject: those of FastSurvival 1.2.0 and those of the
// switching rules (drawn only when the rule is used in the cell), and the
// follow-up time o from which switching after the intermediate event is
// possible (switch.start; 0 when switching is possible from randomization).
struct IdDraws {
  double e01, e02, u_sw, e_osp, dr;  // dr is the dropout time
  double e_a, e_b, e_c, e_d;         // switch before the intermediate event
  double e_e, e_f;                   // switch after the intermediate event
  double o;                          // switching possible from this time on
};

// Latent times of one subject.
struct IdOut {
  double e1_t, e2_t, sw_time;
  int intermediate, switched;
  bool e1_censored;                  // first endpoint censored at the switch
};

// ---- Gumbel copula of the latent times ------------------------------- //

// Positive stable variable V with the Laplace transform exp(-s^alpha), 0 <
// alpha < 1, from a uniform number u01 in [0, 1) and a unit exponential
// number es, by the representation of Kanter:
//   V = sin(alpha u) / sin(u)^(1 / alpha)
//       * (sin((1 - alpha) u) / es)^((1 - alpha) / alpha),  u = pi u01,
// computed on the log scale. At u01 = 0 the value is the limit as u -> 0,
// alpha (1 - alpha)^((1 - alpha) / alpha) / es^((1 - alpha) / alpha).
// Returns log V, since V itself can overflow or underflow for a large theta
// = 1 / alpha.
static inline double gumbel_stable(double alpha, double u01, double es) {
  const double b = (1.0 - alpha) / alpha;
  double lv;
  if (u01 > 0.0) {
    const double u = 3.141592653589793238462643383280 * u01;
    lv = std::log(std::sin(alpha * u)) - std::log(std::sin(u)) / alpha +
      b * (std::log(std::sin((1.0 - alpha) * u)) - std::log(es));
  } else {
    lv = std::log(alpha) + b * (std::log(1.0 - alpha) - std::log(es));
  }
  return lv;
}

// Latent times of one subject with the Gumbel survival copula
//   P(T01 > s, T02 > t) = exp(-{H01(s)^theta + H02(t)^theta}^(1 / theta)),
// H01 and H02 the cumulative hazards of h01 and h02 (the marginal hazards of
// the latent times) and theta >= 1, by the construction of Marshall and
// Olkin: H01(T01) = (e01 / V)^(1 / theta) and H02(T02) = (e02 / V)^(1 /
// theta), V of gumbel_stable() with alpha = 1 / theta from the uniform number
// u_sw and the unit exponential number e_osp of the subject (drawn for every
// subject of the illness-death model). With theta = 1, V = 1 and the times
// are those of independent latent times. The first endpoint is min(T01,
// T02), the terminal event is at T02, and the intermediate event occurs when
// T01 < T02; there is no switching.
static IdOut gumbel_subject(const IdCellSpec& sp, const IdDraws& x) {
  IdOut o;
  o.switched    = 0;
  o.sw_time     = FS_NA_REAL;
  o.e1_censored = false;
  double g01 = x.e01, g02 = x.e02;
  if (sp.gumbel_theta > 1.0) {
    const double alpha = 1.0 / sp.gumbel_theta;
    // (e / V)^alpha on the log scale (log V from gumbel_stable())
    const double lv = gumbel_stable(alpha, x.u_sw, x.e_osp);
    g01 = std::exp(alpha * (std::log(x.e01) - lv));
    g02 = std::exp(alpha * (std::log(x.e02) - lv));
  }
  const double t01 = inv_cum_hazard(g01, sp.h01_haz, sp.h01_fin, sp.h01_cum);
  const double t02 = inv_cum_hazard(g02, sp.h02_haz, sp.h02_fin, sp.h02_cum);
  if (t02 <= t01) {
    o.intermediate = 0;
    o.e1_t = t02;
  } else {
    o.intermediate = 1;
    o.e1_t = t01;
  }
  o.e2_t = t02;
  return o;
}
// ---- End of the Gumbel copula ---------------------------------------- //

// Times of one subject of the illness-death model with the switching rules.
// The post-event clock has the value u0 at the intermediate event t01: 0 on
// the reset clock and t01 on the forward clock (the time since
// randomization), and a clock value u is the time since randomization
// t01 + (u - u0). Competing events are independent latent times.
//
// With switching from a calendar time (x.o > 0), a subject whose
// intermediate event is before the follow-up time o does not switch at it,
// and the switching hazard after it (h1s) starts at o, given no switch
// before (the rule of .os_avail() of DesignComplexSurvival). The switch
// before the intermediate event (pre) is not combined with it.
static IdOut id_subject(const IdCellSpec& sp, const IdDraws& x) {
  // The Gumbel copula of the latent times (gumbel.theta, added in 2.1.0)
  // replaces the transitions after the intermediate event and the switching
  // rules, which R does not allow with it.
  if (sp.gumbel_theta > 0.0) return gumbel_subject(sp, x);
  IdOut o;
  o.intermediate = 0;
  o.switched     = 0;
  o.sw_time      = FS_NA_REAL;
  o.e1_censored  = false;
  const double t01 = inv_cum_hazard(x.e01, sp.h01_haz, sp.h01_fin, sp.h01_cum);
  const double t02 = inv_cum_hazard(x.e02, sp.h02_haz, sp.h02_fin, sp.h02_cum);
  const double dr  = x.dr;

  // Switch before the intermediate event, when it comes before the
  // intermediate event, the terminal event, and dropout. The intermediate and
  // terminal events after it follow h01s and h02s (time since randomization,
  // given survival to the switch), and the terminal event after a later
  // intermediate event follows h12s on the post-event clock.
  if (sp.pre) {
    const double s0 = inv_cum_hazard(x.e_a, sp.h0s_haz, sp.h0s_fin, sp.h0s_cum);
    if (s0 < t01 && s0 < t02 && s0 < dr) {
      o.switched    = 1;
      o.sw_time     = s0;
      o.e1_censored = sp.censor_e1;
      const double p = draw_after(s0, x.e_b, sp.h01s_haz, sp.h01s_fin,
                                  sp.h01s_cum);
      const double d = draw_after(s0, x.e_c, sp.h02s_haz, sp.h02s_fin,
                                  sp.h02s_cum);
      if (p < d) {
        o.intermediate = 1;
        o.e1_t = p;
        const double u0 = sp.forward ? p : 0.0;
        const double u  = draw_after(u0, x.e_d, sp.h12s_haz, sp.h12s_fin,
                                     sp.h12s_cum);
        o.e2_t = sp.forward ? u : p + u;
      } else {
        o.e1_t = d;
        o.e2_t = d;
      }
      return o;
    }
  }

  if (t02 <= t01) {
    // Direct terminal event before any intermediate event.
    o.e1_t = t02;
    o.e2_t = t02;
    return o;
  }

  // Intermediate event first. A switch at it requires the intermediate event
  // to be observed, that is, on or before dropout, and not before the
  // follow-up time o from which switching is possible.
  o.intermediate = 1;
  o.e1_t = t01;
  const bool avail = !(t01 < x.o);
  const bool sw_at = avail && (x.u_sw < sp.sw) && (t01 <= dr);
  const bool aft   = sp.aft > 0.0;
  if (!sp.forward && !sp.post && !aft) {
    // Switching at the intermediate event only, on the reset clock: the
    // computation of simdata_core_id().
    double osp;
    if (sw_at) {
      o.switched = 1;
      o.sw_time  = t01;
      osp = inv_cum_hazard(x.e_osp, sp.h12s_haz, sp.h12s_fin, sp.h12s_cum);
    } else {
      osp = inv_cum_hazard(x.e_osp, sp.h12_haz, sp.h12_fin, sp.h12_cum);
    }
    o.e2_t = t01 + osp;
    return o;
  }

  const double u0 = sp.forward ? t01 : 0.0;
  // Clock value of the terminal event without switching.
  const double u = sp.forward ?
    draw_after(u0, x.e_osp, sp.h12_haz, sp.h12_fin, sp.h12_cum) :
    inv_cum_hazard(x.e_osp, sp.h12_haz, sp.h12_fin, sp.h12_cum);
  double u_end = u;
  if (sw_at) {
    o.switched = 1;
    o.sw_time  = t01;
    if (aft) {
      u_end = u0 + sp.aft * (u - u0);
    } else if (sp.forward && sp.h12s_same) {
      u_end = draw_after(u0, x.e_osp, sp.h12s_haz, sp.h12s_fin, sp.h12s_cum);
    } else {
      u_end = u0 + inv_cum_hazard(x.e_osp, sp.h12s_haz, sp.h12s_fin,
                                  sp.h12s_cum);
    }
  } else if (sp.post) {
    // Switch after the intermediate event, when it comes before the terminal
    // event without switching and before dropout. When the intermediate
    // event is before o, the switching hazard starts at o: the clock value o
    // on the forward clock and o - t01 on the reset clock.
    double w;
    if (avail) {
      w = sp.forward ?
        draw_after(u0, x.e_e, sp.h1s_haz, sp.h1s_fin, sp.h1s_cum) :
        inv_cum_hazard(x.e_e, sp.h1s_haz, sp.h1s_fin, sp.h1s_cum);
    } else {
      w = draw_after(sp.forward ? x.o : x.o - t01, x.e_e, sp.h1s_haz,
                     sp.h1s_fin, sp.h1s_cum);
    }
    const double w_time = sp.forward ? w : t01 + w;
    if (w < u && w_time < dr) {
      o.switched = 1;
      o.sw_time  = w_time;
      if (aft) {
        u_end = w + sp.aft * (u - w);
      } else if (sp.h12s_same) {
        u_end = draw_after(w, x.e_f, sp.h12s_haz, sp.h12s_fin, sp.h12s_cum);
      } else {
        u_end = w + inv_cum_hazard(x.e_f, sp.h12s_haz, sp.h12s_fin,
                                   sp.h12s_cum);
      }
    }
  }
  o.e2_t = sp.forward ? u_end : t01 + u_end;
  return o;
}
// ---- End of the switching rules -------------------------------------- //

// Observed times and event indicators of one subject. The first endpoint is
// censored by dropout dr, by the censoring of the first endpoint only dr1
// (FS_POS_INF without it), and, with e1_censored, at a switch before the
// intermediate event, which is before dropout. The terminal endpoint is
// censored by dropout only.
struct IdObs {
  double e1_tt, e2_tt;
  int e1_evt, e2_evt;
};

static inline IdObs id_observe(const IdOut& s, double dr, double dr1) {
  IdObs r;
  const double c1 = (dr1 < dr) ? dr1 : dr;
  if (s.e1_censored) {
    r.e1_tt  = (dr1 < s.sw_time) ? dr1 : s.sw_time;
    r.e1_evt = 0;
  } else {
    r.e1_tt  = (s.e1_t <= c1) ? s.e1_t : c1;
    r.e1_evt = event_first(s.e1_t, c1);
  }
  r.e2_tt  = (s.e2_t <= dr) ? s.e2_t : dr;
  r.e2_evt = event_first(s.e2_t, dr);
  return r;
}

#endif
