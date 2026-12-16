// [[Rcpp::plugins(cpp11)]]
#include <Rcpp.h>
#include <vector>
#include <cmath>
#include <cstdint>
#include <string>
using namespace Rcpp;

// ------------------------------------------------------------------ //
//  Generation in one enrollment stream per simulated trial (2.1.0)
// ------------------------------------------------------------------ //
// Used by simdata_fast() with adaptable = TRUE and for more than two groups
// with the illness-death model or subgroups, and by adapt_fast() with the
// stages of the changes after interim analyses. The generation of one
// simulated trial is trial_generate() of trial_algo.h, a header without R
// (see its comments for the order of the random numbers, the accrual, the
// allocation, the subgroup cells, and the stages), with the generator of
// trial_rng.h; the random numbers do not come from the dqrng stream of the R
// session. This file reads the specification built in R and writes the data
// frame, with the column stage (the stage of enrollment of each patient) when
// there are stages.
#define FS_POS_INF R_PosInf
#define FS_NA_REAL NA_REAL
// Standard normal quantile z with log P(Z > z) = lp, for the lognormal
// distribution of disttime_algo.h (included by trial_algo.h).
static inline double fs_qnorm_upper_log(double lp) {
  return R::qnorm(lp, 0.0, 1.0, 0, 1);
}
#include "trial_algo.h"
#include "idcell_rcpp.h"

static std::vector<double> num_vec(const NumericVector& x) {
  return std::vector<double>(x.begin(), x.end());
}

// The cell specifications of the groups (a list per group, as built by
// simdata_fast_trial() in R).
static void read_cells(const List& cells, int model, int n_cell,
                       std::vector<std::vector<TrialSingleCell>>& single,
                       std::vector<std::vector<IdCellSpec>>& id) {
  const int G = cells.size();
  single.assign(G, std::vector<TrialSingleCell>());
  id.assign(G, std::vector<IdCellSpec>());
  for (int g = 0; g < G; ++g) {
    List cg = cells[g];
    if (model == 0) {
      for (int c = 0; c < n_cell; ++c) {
        List x = cg[c];
        TrialSingleCell cs;
        cs.e_haz = list_vec(x, "e_haz");
        cs.e_fin = list_vec(x, "e_fin");
        cs.e_cum = list_vec(x, "e_cum");
        cs.dist  = as<int>(x["dist"]);
        cs.shape = as<double>(x["shape"]);
        cs.scale = as<double>(x["scale"]);
        cs.d_haz = list_vec(x, "d_haz");
        cs.d_fin = list_vec(x, "d_fin");
        cs.d_cum = list_vec(x, "d_cum");
        cs.d_dist  = x.containsElementNamed("d_dist") ?
          as<int>(x["d_dist"]) : 0;
        cs.d_shape = x.containsElementNamed("d_shape") ?
          as<double>(x["d_shape"]) : 1.0;
        cs.d_scale = x.containsElementNamed("d_scale") ?
          as<double>(x["d_scale"]) : 1.0;
        single[g].push_back(cs);
      }
    } else {
      id[g] = unpack_cells(cg);
    }
  }
}

// A matrix (trials x columns) of R, column by column, as a vector row by row.
template <typename V, typename T>
static std::vector<T> by_row(const V& m, int nrow, int ncol) {
  std::vector<T> out((std::size_t) nrow * ncol);
  for (int i = 0; i < nrow; ++i)
    for (int j = 0; j < ncol; ++j)
      out[(std::size_t) i * ncol + j] = (T) m[(std::size_t) j * nrow + i];
  return out;
}

// The stages built by adapt_fast() in R: a list with one element per stage,
// each a list with n_groups, target_mode, cutoff, arms, total, n_arm, alloc,
// a_rate, cells_ok, stop (vectors per trial and matrices trials x groups or
// cells), cum_prev, cell_prob, and cells (lists per group).
static void read_stages(const List& stages, int nsim, int model, int n_cell,
                        std::vector<TrialStage>& out) {
  for (int si = 0; si < stages.size(); ++si) {
    List x = stages[si];
    TrialStage st;
    st.n_groups = as<int>(x["n_groups"]);
    st.target_mode = as<int>(x["target_mode"]);
    const int Gs = st.n_groups;
    st.cutoff = num_vec(as<NumericVector>(x["cutoff"]));
    st.arms = by_row<IntegerVector, int>(as<IntegerVector>(x["arms"]), nsim, Gs);
    IntegerVector tot = x["total"];
    st.total.assign(tot.begin(), tot.end());
    st.n_arm = by_row<IntegerVector, int>(as<IntegerVector>(x["n_arm"]), nsim, Gs);
    st.alloc = by_row<NumericVector, double>(as<NumericVector>(x["alloc"]), nsim,
                                             Gs);
    st.a_rate = num_vec(as<NumericVector>(x["a_rate"]));
    st.cells_ok = by_row<IntegerVector, int>(as<IntegerVector>(x["cells_ok"]),
                                             nsim, n_cell);
    st.stop = by_row<IntegerVector, int>(as<IntegerVector>(x["stop"]), nsim, Gs);
    List cp = x["cum_prev"], pr = x["cell_prob"];
    st.cum_prev.resize(Gs);
    st.cell_prob.resize(Gs);
    for (int g = 0; g < Gs; ++g) {
      st.cum_prev[g] = num_vec(as<NumericVector>(cp[g]));
      st.cell_prob[g] = num_vec(as<NumericVector>(pr[g]));
    }
    read_cells(as<List>(x["cells"]), model, n_cell, st.single, st.id);
    out.push_back(st);
  }
}

static const char* stage_error(int code) {
  if (code == 1) return "gives a group a target below its patients enrolled "
                        "by the cutoff";
  if (code == 2) return "gives a total below the patients enrolled by the "
                        "cutoff";
  if (code == 3) return "has a cutoff that is not after the cutoff of the "
                        "stage before";
  return "gives a subgroup cell a fixed count below its patients enrolled by "
         "the cutoff";
}

// [[Rcpp::export]]
DataFrame simdata_core_trial(
    int nsim,
    const IntegerVector& n_grp,       // group sizes
    const NumericVector& a_time,      // accrual breakpoints (complete)
    const NumericVector& acc_cum,     // expected cumulative number enrolled
    int alloc_method,                 // 0 permuted, 1 simple
    const NumericVector& cum_alloc,   // cumulative allocation probabilities
    int n_cell,
    const List& cum_prev,             // per group: cumulative prevalence
    const List& cell_prob,            // per group: cell probabilities
    bool fixed_alloc,
    const IntegerMatrix& level_table, // n_cell x n_fac (0 cols: no subgroups)
    const CharacterVector& sub_names,
    int model,                        // 0 single endpoint, 1 illness-death
    const List& cells,                // per group: list of cell specifications
    bool has_dropout,
    bool has_d1,
    double switch_start,
    double seed,
    double stream,
    const List& stages
) {
  TrialSpec sp;
  sp.n_groups = n_grp.size();
  sp.n_total  = 0;
  for (int g = 0; g < sp.n_groups; ++g) {
    sp.n_grp.push_back(n_grp[g]);
    sp.n_total += n_grp[g];
  }
  sp.a_time       = num_vec(a_time);
  sp.acc_cum      = num_vec(acc_cum);
  sp.alloc_method = alloc_method;
  sp.cum_alloc    = num_vec(cum_alloc);
  sp.n_cell       = n_cell;
  sp.fixed_alloc  = fixed_alloc;
  sp.model        = model;
  sp.has_dropout  = has_dropout;
  sp.switch_start = switch_start;
  sp.cum_prev.resize(sp.n_groups);
  sp.cell_prob.resize(sp.n_groups);
  for (int g = 0; g < sp.n_groups; ++g) {
    NumericVector cp = cum_prev[g];
    NumericVector pr = cell_prob[g];
    sp.cum_prev[g]  = num_vec(cp);
    sp.cell_prob[g] = num_vec(pr);
  }
  read_cells(cells, model, n_cell, sp.single, sp.id);
  read_stages(stages, nsim, model, n_cell, sp.stages);
  const bool staged = !sp.stages.empty();

  // The seed is a whole number within 2^53 (checked in R); a negative seed
  // is taken in two's complement.
  const std::uint64_t seed64 = (std::uint64_t) (std::int64_t) seed;
  const std::uint64_t stream64 = (std::uint64_t) stream;

  // Without stages every trial has N rows, and nsim * N fits in an int
  // (check_output_size() in R); with stages the trials are generated first
  // and the rows counted.
  const int N = sp.n_total;
  const int n_fac = level_table.ncol();
  std::vector<TrialOut> kept;
  long long rows = (long long) nsim * N;
  if (staged) {
    kept.resize(nsim);
    rows = 0;
    for (int s = 0; s < nsim; ++s) {
      if ((s & 255) == 0) Rcpp::checkUserInterrupt();
      const int code = trial_generate(sp, seed64, stream64, s, kept[s]);
      if (code != 0) {
        Rcpp::stop("In simulated trial " + std::to_string(s + 1) +
                   ", stage " + std::to_string(kept[s].err_stage) + " " +
                   stage_error(code));
      }
      rows += (long long) kept[s].group.size();
    }
    if (rows > 2147483647LL) {
      Rcpp::stop("The data would have more than 2147483647 rows; reduce "
                 "'nsim' and simulate in batches");
    }
  }
  const int total = (int) rows;

  IntegerVector sim_col(total), grp_col(total), stg_col(staged ? total : 0);
  NumericVector acc_col(total);
  std::vector<IntegerVector> sub_store(n_fac);
  for (int f = 0; f < n_fac; ++f) sub_store[f] = IntegerVector(total);
  // single endpoint
  NumericVector surv_col(model == 0 ? total : 0), tte_col(model == 0 ? total : 0),
                cal_col(model == 0 ? total : 0);
  IntegerVector evt_col(model == 0 ? total : 0);
  // both
  NumericVector dro_col(total);
  // illness-death
  const int tid = (model == 1) ? total : 0;
  NumericVector e1s(tid), e2s(tid), e1d(model == 1 && has_d1 ? total : 0),
                e1t(tid), e2t(tid), e1c(tid), e2c(tid), st(tid);
  IntegerVector e1e(tid), e2e(tid), inter(tid), sw(tid);

  TrialOut work;
  int base = 0;
  for (int s = 0; s < nsim; ++s) {
    if (!staged) {
      if ((s & 255) == 0) Rcpp::checkUserInterrupt();
      trial_generate(sp, seed64, stream64, s, work);
    }
    const TrialOut& o = staged ? kept[s] : work;
    const int n_rows = (int) o.group.size();
    for (int r = 0; r < n_rows; ++r) {
      const int i = base + r;
      sim_col[i] = s + 1;
      grp_col[i] = o.group[r] + 1;
      if (staged) stg_col[i] = o.stage[r];
      acc_col[i] = o.acc[r];
      for (int f = 0; f < n_fac; ++f)
        sub_store[f][i] = level_table(o.cell[r], f);
      dro_col[i] = o.dro[r];
      if (model == 0) {
        surv_col[i] = o.surv[r];
        tte_col[i]  = o.tte[r];
        evt_col[i]  = o.evt[r];
        cal_col[i]  = o.cal[r];
      } else {
        e1s[i] = o.e1s[r];
        e2s[i] = o.e2s[r];
        if (has_d1) e1d[i] = o.d1[r];
        e1t[i] = o.e1t[r];
        e1e[i] = o.e1e[r];
        e2t[i] = o.e2t[r];
        e2e[i] = o.e2e[r];
        e1c[i] = o.e1c[r];
        e2c[i] = o.e2c[r];
        inter[i] = o.inter[r];
        sw[i]    = o.sw[r];
        st[i]    = o.st[r];
      }
    }
    base += n_rows;
    if (staged) kept[s] = TrialOut();   // the copy is in the columns
  }

  List cols;
  cols["sim"]   = sim_col;
  cols["group"] = grp_col;
  for (int f = 0; f < n_fac; ++f)
    cols[std::string(sub_names[f])] = sub_store[f];
  cols["accrual_time"] = acc_col;
  if (model == 0) {
    cols["surv_time"]     = surv_col;
    cols["dropout_time"]  = dro_col;
    cols["tte"]           = tte_col;
    cols["event"]         = evt_col;
    cols["calendar_time"] = cal_col;
  } else {
    cols["e1_surv_time"]     = e1s;
    cols["e2_surv_time"]     = e2s;
    cols["dropout_time"]     = dro_col;
    if (has_d1) cols["e1_dropout_time"] = e1d;
    cols["e1_tte"]           = e1t;
    cols["e1_event"]         = e1e;
    cols["e2_tte"]           = e2t;
    cols["e2_event"]         = e2e;
    cols["e1_calendar_time"] = e1c;
    cols["e2_calendar_time"] = e2c;
    cols["intermediate"]     = inter;
    cols["switched"]         = sw;
    cols["switch_time"]      = st;
  }
  if (staged) cols["stage"] = stg_col;
  return DataFrame(cols);
}
