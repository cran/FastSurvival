// Time of the Weibull, lognormal, or log-logistic distribution from a unit
// exponential draw (FastSurvival 2.1.0). Pure C++ (no R headers): a file that
// includes it defines fs_qnorm_upper_log(lp), the standard normal quantile z
// with log P(Z > z) = lp, before including it (R::qnorm in
// simdata_core_id.cpp and simdata_core_trial.cpp). Used for the survival
// times of e.dist in the generation in one enrollment stream (trial_algo.h)
// and for the dropout times of d.dist (trial_algo.h and
// simdata_core_id.cpp). It is the computation of dist_time() of
// simdata_core_full.cpp.
#ifndef FASTSURVIVAL_DISTTIME_ALGO_H
#define FASTSURVIVAL_DISTTIME_ALGO_H

#include <cmath>

// Time T with survival function exp(-e) for the distribution dist (Weibull 1,
// lognormal 2, log-logistic 3) with the given shape and scale.
static inline double fs_dist_time(double e, int dist, double shape,
                                  double scale) {
  if (dist == 1) return scale * std::pow(e, 1.0 / shape);
  if (dist == 2) return scale * std::exp(shape * fs_qnorm_upper_log(-e));
  return scale * std::pow(std::expm1(e), 1.0 / shape);
}

#endif
