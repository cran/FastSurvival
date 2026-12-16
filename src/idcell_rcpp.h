// Reading the cell specifications of the illness-death model built in R
// (simdata_fast_id_sub(), simdata_fast_trial()) into IdCellSpec of
// idsubject_algo.h. Included after Rcpp.h and idsubject_algo.h by
// simdata_core_id.cpp and simdata_core_trial.cpp.
#ifndef FASTSURVIVAL_IDCELL_RCPP_H
#define FASTSURVIVAL_IDCELL_RCPP_H

static std::vector<double> list_vec(const List& x, const char* name) {
  NumericVector v = x[name];
  return std::vector<double>(v.begin(), v.end());
}

// Optional elements of a cell specification (the switching rules); a missing
// element means that the rule is not used.
static std::vector<double> list_vec_opt(const List& x, const char* name) {
  if (!x.containsElementNamed(name)) return std::vector<double>();
  return list_vec(x, name);
}

static double list_num_opt(const List& x, const char* name) {
  return x.containsElementNamed(name) ? as<double>(x[name]) : 0.0;
}

static bool list_flag(const List& x, const char* name) {
  return x.containsElementNamed(name) && as<bool>(x[name]);
}

// Unpack the per-cell specifications built by simdata_fast_id_sub() in R.
static std::vector<IdCellSpec> unpack_cells(const List& spec) {
  const int n_cell = spec.size();
  std::vector<IdCellSpec> out(n_cell);
  for (int c = 0; c < n_cell; ++c) {
    List x = spec[c];
    out[c].h01_haz  = list_vec(x, "h01_haz");
    out[c].h01_fin  = list_vec(x, "h01_fin");
    out[c].h01_cum  = list_vec(x, "h01_cum");
    out[c].h02_haz  = list_vec(x, "h02_haz");
    out[c].h02_fin  = list_vec(x, "h02_fin");
    out[c].h02_cum  = list_vec(x, "h02_cum");
    out[c].h12_haz  = list_vec(x, "h12_haz");
    out[c].h12_fin  = list_vec(x, "h12_fin");
    out[c].h12_cum  = list_vec(x, "h12_cum");
    out[c].h12s_haz = list_vec(x, "h12s_haz");
    out[c].h12s_fin = list_vec(x, "h12s_fin");
    out[c].h12s_cum = list_vec(x, "h12s_cum");
    out[c].d_haz    = list_vec(x, "d_haz");
    out[c].d_fin    = list_vec(x, "d_fin");
    out[c].d_cum    = list_vec(x, "d_cum");
    out[c].sw       = as<double>(x["sw"]);
    out[c].h0s_haz   = list_vec_opt(x, "h0s_haz");
    out[c].h0s_fin   = list_vec_opt(x, "h0s_fin");
    out[c].h0s_cum   = list_vec_opt(x, "h0s_cum");
    out[c].h01s_haz  = list_vec_opt(x, "h01s_haz");
    out[c].h01s_fin  = list_vec_opt(x, "h01s_fin");
    out[c].h01s_cum  = list_vec_opt(x, "h01s_cum");
    out[c].h02s_haz  = list_vec_opt(x, "h02s_haz");
    out[c].h02s_fin  = list_vec_opt(x, "h02s_fin");
    out[c].h02s_cum  = list_vec_opt(x, "h02s_cum");
    out[c].h1s_haz   = list_vec_opt(x, "h1s_haz");
    out[c].h1s_fin   = list_vec_opt(x, "h1s_fin");
    out[c].h1s_cum   = list_vec_opt(x, "h1s_cum");
    out[c].aft       = list_num_opt(x, "aft");
    out[c].pre       = list_flag(x, "pre");
    out[c].post      = list_flag(x, "post");
    out[c].forward   = list_flag(x, "forward");
    out[c].h12s_same = list_flag(x, "h12s_same");
    out[c].censor_e1 = list_flag(x, "censor_e1");
    out[c].d1_haz    = list_vec_opt(x, "d1_haz");
    out[c].d1_fin    = list_vec_opt(x, "d1_fin");
    out[c].d1_cum    = list_vec_opt(x, "d1_cum");
    out[c].has_d1    = list_flag(x, "has_d1");
    // Distribution of the dropout (d.dist); without it the piecewise
    // exponential dropout of d_haz.
    out[c].d_dist    = x.containsElementNamed("d_dist") ?
      as<int>(x["d_dist"]) : 0;
    out[c].d_shape   = x.containsElementNamed("d_shape") ?
      as<double>(x["d_shape"]) : 1.0;
    out[c].d_scale   = x.containsElementNamed("d_scale") ?
      as<double>(x["d_scale"]) : 1.0;
    // Gumbel copula of the latent times (gumbel.theta); 0 without it.
    out[c].gumbel_theta = list_num_opt(x, "gumbel_theta");
  }
  return out;
}

#endif
