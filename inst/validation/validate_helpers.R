# Validation of the helper functions pfsos_fast(), pwexp_fast(),
# mixexp_fast() and dropout_fast() (FastSurvival 2.1.0) against
# DesignComplexSurvival, TrialSimulator, and data simulated by simdata_fast().
#
# Run from the package root with the version to be validated installed (for
# example after devtools::install()) or loaded with devtools::load_all():
#   source("inst/validation/validate_helpers.R")
# The run takes about a minute. It writes to inst/validation/results/:
#   validate_helpers_results.csv  one row per compared value
#   validate_helpers_summary.md   summary, generated from the results
#
# 1. DesignComplexSurvival (source "DCS"):
#    a. pfsos_fast(model = "fleischer") against ms_fleischer(): the hazards
#       of progression and death (PASS within 1e-14).
#    b. The survival functions of ms_surv() of the model ms_model(prog =
#       h01, death = h02, death_prog = h12) with the hazards of
#       pfsos_fast(model = "markov") (from h12 and from the correlation) at
#       the medians (the column surv of its value): S_PFS(median.pfs) and
#       S_OS(median.os) must be 1/2
#       (PASS within 1e-10). ms_surv() computes the survival of OS
#       analytically, independently of the formula of pfsos_fast().
# 2. TrialSimulator (source "TrialSimulator"):
#    a. pwexp_fast() against solvePiecewiseConstantExponentialDistribution()
#       (the hazards; PASS within 1e-12).
#    b. mixexp_fast() against solveMixtureExponentialDistribution(): the
#       median of the second component (closed form in both; PASS within
#       1e-10) and the median of the mixture (uniroot() with tol = 1e-5 in
#       TrialSimulator; PASS within 1e-4).
#    c. pfsos_fast(model = "markov", corr = ) against solveThreeStateModel(),
#       which takes the grid point of h12 whose Monte Carlo correlation is
#       closest (INFO: the differences of h01, h02 and h12).
#    d. dropout_fast(dist = "weibull") against weibullDropout(): the shape
#       and scale (PASS within 1e-12 relative to the value).
# 3. Simulation (source "simulation"): 200 trials of 2000 patients of one
#    group without dropout from simdata_fast() with the hazards of
#    pfsos_fast(), for (4, 12) with model "fleischer", (4.6, 9.6) with
#    correlation 0.65 and (6, 15) with h12 = 0.05: the proportion of
#    patients with PFS (e1_surv_time) above median.pfs and with OS
#    (e2_surv_time) above median.os (binomial standard error), and the mean
#    over the trials of the Pearson correlation of PFS and OS (standard
#    error from the trials). PASS when |z| <= qnorm(1 - 0.01 / (2 K)), K the
#    number of these comparisons.
#    Dropout of dropout_fast(): 50 trials of 2000 patients of one group
#    with the dropout arguments of dropout_fast() (Weibull through two times
#    with shapes above and below 1, exponential, and piecewise exponential
#    through three times): the proportion of the dropout times
#    (dropout_time) at or before each time of dropout_fast() against the
#    given proportion (binomial standard error), with the same critical
#    value (K includes these comparisons).
#    Gumbel copula of pfsos_fast(model = "gumbel") for (6, 16) with tau =
#    0.6 and (4, 12) with tau = 0.45: 200 trials of 500 patients of one
#    group with its arguments: the proportions above the medians, the mean
#    over the trials of Kendall's tau of PFS and OS against tau, and the
#    proportion of progression first (intermediate) against
#    prob.progression; and (source "TrialSimulator simulation", if
#    installed) the mean Kendall's tau and the proportion of progression
#    first against those of the same number of patients of
#    CorrelatedPfsAndOs2() of TrialSimulator with the same medians and tau
#    (z with the standard errors of both), with the same critical value.
# A package that is not installed is reported as INFO.
#
# Self-check: (1) at least one comparison is PASS; (2) with the values of
# FastSurvival moved by twice the tolerance (deterministic comparisons) or by
# twice the critical value times the standard error (simulation), every
# comparison that was PASS is FAIL.

if (!"FastSurvival" %in% loadedNamespaces()) library(FastSurvival)
stopifnot(exists("pfsos_fast", envir = asNamespace("FastSurvival")))

res_dir <- file.path("inst", "validation", "results")
dir.create(res_dir, showWarnings = FALSE, recursive = TRUE)
has <- function(pkg) requireNamespace(pkg, quietly = TRUE)

rows <- list()
add <- function(source, case, quantity, fs, ref, se = NA_real_, tol = NA_real_) {
  rows[[length(rows) + 1L]] <<- data.frame(
    source = source, case = case, quantity = quantity, fastsurvival = fs,
    reference_value = if (is.null(ref)) NA_real_ else ref, se = se, tol = tol,
    stringsAsFactors = FALSE)
}

# 1. DesignComplexSurvival
fle <- list(c(4, 12), c(6, 16), c(3, 20), c(5, 5))
mk <- list(list(4.6, 9.6, corr = 0.65), list(6, 15, corr = 0.4),
           list(6, 15, h12 = 0.05), list(4.62, 9.6, h12 = 0.12))
mk_lab <- vapply(mk, function(a) sprintf("(%g, %g, %s = %g)", a[[1]], a[[2]], names(a)[3],
                                          a[[3]]), character(1))
mk_x <- lapply(mk, function(a) {
  if (names(a)[3] == "corr") {
    pfsos_fast(a[[1]], a[[2]], model = "markov", corr = a[[3]])
  } else {
    pfsos_fast(a[[1]], a[[2]], model = "markov", h12 = a[[3]])
  }
})
for (m in fle) {
  x <- pfsos_fast(m[1], m[2])
  lab <- sprintf("(%g, %g)", m[1], m[2])
  if (has("DesignComplexSurvival")) {
    d <- DesignComplexSurvival::ms_fleischer(median_pfs = m[1], median_os = m[2])
    add("DCS", lab, "fleischer h01", x$h01.hazard, as.numeric(d$prog), tol = 1e-14)
    add("DCS", lab, "fleischer h02", x$h02.hazard, as.numeric(d$death), tol = 1e-14)
  } else {
    add("DCS", lab, "fleischer h01", x$h01.hazard, NULL)
  }
}
for (i in seq_along(mk)) {
  x <- mk_x[[i]]
  if (has("DesignComplexSurvival")) {
    mod <- DesignComplexSurvival::ms_model(prog = x$h01.hazard, death = x$h02.hazard,
                                           death_prog = x$h12.hazard)
    add("DCS", mk_lab[i], "markov S_PFS(median.pfs)", 0.5,
        DesignComplexSurvival::ms_surv(mod, mk[[i]][[1]], endpoint = "pfs")$surv,
        tol = 1e-10)
    add("DCS", mk_lab[i], "markov S_OS(median.os)", 0.5,
        DesignComplexSurvival::ms_surv(mod, mk[[i]][[2]], endpoint = "os")$surv,
        tol = 1e-10)
  } else {
    add("DCS", mk_lab[i], "markov S_OS(median.os)", 0.5, NULL)
  }
}

# 2. TrialSimulator
pw_cases <- list(list(time = c(0.4, 1.2, 4, 5.5, 9), surv = c(0.9, 0.75, 0.64, 0.42, 0.28)),
                 list(time = c(6, 12, 24), surv = c(0.8, 0.55, 0.3)),
                 list(time = c(3, 6, 9), surv = c(0.95, 0.85, 0.7)))
for (k in seq_along(pw_cases)) {
  pc <- pw_cases[[k]]
  hz <- pwexp_fast(pc$time, pc$surv)$e.hazard
  lab <- sprintf("pwexp case %d", k)
  if (has("TrialSimulator")) {
    ts <- TrialSimulator::solvePiecewiseConstantExponentialDistribution(
      surv_prob = pc$surv, times = pc$time)
    for (j in seq_along(hz)) {
      add("TrialSimulator", lab, sprintf("hazard %d", j), hz[j], ts$piecewise_risk[j],
          tol = 1e-12)
    }
  } else {
    add("TrialSimulator", lab, "hazard 1", hz[1], NULL)
  }
}
mix_cases <- list(c(w = 0.3, m1 = 10, overall = 8), c(w = 0.5, m1 = 12, overall = 9),
                  c(w = 0.2, m1 = 4, overall = 7))
for (k in seq_along(mix_cases)) {
  mc <- mix_cases[[k]]
  m2 <- mixexp_fast(c(mc[["w"]], 1 - mc[["w"]]), c(mc[["m1"]], NA),
                    overall = mc[["overall"]])[2]
  lab <- sprintf("mixexp (%g, %g, %g)", mc[["w"]], mc[["m1"]], mc[["overall"]])
  ov <- mixexp_fast(c(mc[["w"]], 1 - mc[["w"]]), c(mc[["m1"]], m2))
  if (has("TrialSimulator")) {
    t2 <- TrialSimulator::solveMixtureExponentialDistribution(
      weight1 = mc[["w"]], median1 = mc[["m1"]], overall_median = mc[["overall"]])
    add("TrialSimulator", lab, "median of component 2", m2, unname(t2), tol = 1e-10)
    t1 <- TrialSimulator::solveMixtureExponentialDistribution(
      weight1 = mc[["w"]], median1 = mc[["m1"]], median2 = m2)
    add("TrialSimulator", lab, "median of the mixture", ov, unname(t1), tol = 1e-4)
  } else {
    add("TrialSimulator", lab, "median of component 2", m2, NULL)
  }
}
for (i in which(vapply(mk, function(a) names(a)[3] == "corr", logical(1)))) {
  x <- mk_x[[i]]
  if (has("TrialSimulator")) {
    set.seed(20261205 + i)
    ts <- TrialSimulator::solveThreeStateModel(median_pfs = mk[[i]][[1]],
                                               median_os = mk[[i]][[2]],
                                               corr = mk[[i]][[3]])
    add("TrialSimulator", mk_lab[i], "markov h01 (grid and Monte Carlo)", x$h01.hazard,
        ts$h01[1])
    add("TrialSimulator", mk_lab[i], "markov h02 (grid and Monte Carlo)", x$h02.hazard,
        ts$h02[1])
    add("TrialSimulator", mk_lab[i], "markov h12 (grid and Monte Carlo)", x$h12.hazard,
        ts$h12[1])
  } else {
    add("TrialSimulator", mk_lab[i], "markov h12 (grid and Monte Carlo)", x$h12.hazard, NULL)
  }
}
wd_cases <- list(list(time = c(12, 24), prob = c(0.05, 0.15)),
                 list(time = c(6, 24), prob = c(0.08, 0.15)),
                 list(time = c(3, 36), prob = c(0.01, 0.3)))
for (k in seq_along(wd_cases)) {
  wc <- wd_cases[[k]]
  x <- dropout_fast(wc$time, wc$prob)
  lab <- sprintf("dropout weibull (%g, %g; %g, %g)", wc$time[1], wc$time[2],
                 wc$prob[1], wc$prob[2])
  if (has("TrialSimulator")) {
    ts <- TrialSimulator::weibullDropout(time = wc$time, dropout_rate = wc$prob)
    add("TrialSimulator", lab, "shape", x$d.shape, unname(ts[["shape"]]),
        tol = 1e-12 * x$d.shape)
    add("TrialSimulator", lab, "scale", x$d.scale, unname(ts[["scale"]]),
        tol = 1e-12 * x$d.scale)
  } else {
    add("TrialSimulator", lab, "shape", x$d.shape, NULL)
  }
}

# 3. Simulation
sim_cases <- list(list(lab = "fleischer (4, 12)", x = pfsos_fast(4, 12), mp = 4, mo = 12),
                  list(lab = mk_lab[1], x = mk_x[[1]], mp = 4.6, mo = 9.6),
                  list(lab = mk_lab[3], x = mk_x[[3]], mp = 6, mo = 15))
nsim <- 200
n <- 2000
sim_rows <- list()
for (k in seq_along(sim_cases)) {
  sc <- sim_cases[[k]]
  d <- do.call(simdata_fast, c(list(nsim = nsim, n = n, a.time = c(0, 10), a.rate = n / 10,
                                    seed = 7000 + k), sc$x))
  pfs <- d$e1_surv_time
  os <- d$e2_surv_time
  p1 <- mean(pfs > sc$mp)
  p2 <- mean(os > sc$mo)
  r <- vapply(split(seq_len(nrow(d)), d$sim), function(ii) stats::cor(pfs[ii], os[ii]),
              numeric(1))
  sim_rows[[k]] <- list(sc = sc, p1 = p1, p2 = p2, r = r)
}
# Dropout of dropout_fast(): the proportion of the dropout times at or before
# the times (the column dropout_time does not depend on the events)
dr_cases <- list(
  list(lab = "dropout weibull (12, 24; 0.05, 0.15)", time = c(12, 24),
       prob = c(0.05, 0.15), dist = "weibull"),
  list(lab = "dropout weibull (6, 24; 0.08, 0.15)", time = c(6, 24),
       prob = c(0.08, 0.15), dist = "weibull"),
  list(lab = "dropout exponential (12; 0.1)", time = 12, prob = 0.1,
       dist = "exponential"),
  list(lab = "dropout piecewise (6, 12, 24; 0.02, 0.05, 0.15)",
       time = c(6, 12, 24), prob = c(0.02, 0.05, 0.15), dist = "piecewise"))
nsim_d <- 50
dr_rows <- list()
for (k in seq_along(dr_cases)) {
  dc <- dr_cases[[k]]
  x <- dropout_fast(dc$time, dc$prob, dist = dc$dist)
  d <- do.call(simdata_fast, c(list(nsim = nsim_d, n = n, a.time = c(0, 10),
                                    a.rate = n / 10, e.hazard = 0.01,
                                    seed = 7100 + k), x))
  dr_rows[[k]] <- list(dc = dc, p = vapply(dc$time, function(tt) mean(d$dropout_time <= tt),
                                           numeric(1)))
}
# Gumbel copula of pfsos_fast(model = "gumbel"): simdata_fast() with its
# arguments, and CorrelatedPfsAndOs2() of TrialSimulator (if installed) with
# the same medians and Kendall's tau
gb_cases <- list(c(mp = 6, mo = 16, tau = 0.6), c(mp = 4, mo = 12, tau = 0.45))
nsim_g <- 200
n_g <- 500
gb_stats <- function(pfs, os, prog, sim) {
  tau <- vapply(split(seq_along(pfs), sim), function(ii) {
    stats::cor(pfs[ii], os[ii], method = "kendall")
  }, numeric(1))
  list(tau = mean(tau), tau_se = stats::sd(tau) / sqrt(length(tau)), prog = mean(prog))
}
gb_rows <- list()
for (k in seq_along(gb_cases)) {
  gc <- gb_cases[[k]]
  x <- pfsos_fast(gc[["mp"]], gc[["mo"]], model = "gumbel", tau = gc[["tau"]])
  d <- do.call(simdata_fast, c(list(nsim = nsim_g, n = n_g, a.time = c(0, 10),
                                    a.rate = n_g / 10, seed = 7200 + k), x))
  fs <- gb_stats(d$e1_surv_time, d$e2_surv_time, d$intermediate == 1L, d$sim)
  fs$p1 <- mean(d$e1_surv_time > gc[["mp"]])
  fs$p2 <- mean(d$e2_surv_time > gc[["mo"]])
  ts <- NULL
  if (has("TrialSimulator")) {
    set.seed(7300 + k)
    td <- TrialSimulator::CorrelatedPfsAndOs2(nsim_g * n_g, median_pfs = gc[["mp"]],
                                              median_os = gc[["mo"]], kendall = gc[["tau"]])
    ts <- gb_stats(td$pfs, td$os, td$pfs < td$os, rep(seq_len(nsim_g), each = n_g))
  }
  gb_rows[[k]] <- list(gc = gc, x = x, fs = fs, ts = ts,
                       lab = sprintf("gumbel (%g, %g, tau = %g)", gc[["mp"]], gc[["mo"]],
                                     gc[["tau"]]))
}
n_sim_cmp <- 3L * length(sim_cases) + sum(lengths(lapply(dr_cases, `[[`, "time"))) +
  6L * length(gb_cases)
z_crit <- stats::qnorm(1 - 0.01 / (2 * n_sim_cmp))
for (k in seq_along(sim_rows)) {
  s <- sim_rows[[k]]
  add("simulation", s$sc$lab, "P(PFS > median.pfs)", s$p1, 0.5,
      se = sqrt(0.25 / (nsim * n)), tol = z_crit)
  add("simulation", s$sc$lab, "P(OS > median.os)", s$p2, 0.5,
      se = sqrt(0.25 / (nsim * n)), tol = z_crit)
  add("simulation", s$sc$lab, "mean Pearson correlation", mean(s$r),
      attr(s$sc$x, "details")$corr, se = stats::sd(s$r) / sqrt(nsim), tol = z_crit)
}
for (k in seq_along(dr_rows)) {
  s <- dr_rows[[k]]
  for (j in seq_along(s$dc$time)) {
    pj <- s$dc$prob[j]
    add("simulation", s$dc$lab, sprintf("P(dropout time <= %g)", s$dc$time[j]), s$p[j], pj,
        se = sqrt(pj * (1 - pj) / (nsim_d * n)), tol = z_crit)
  }
}
for (k in seq_along(gb_rows)) {
  s <- gb_rows[[k]]
  N <- nsim_g * n_g
  p0 <- attr(s$x, "details")$prob.progression
  add("simulation", s$lab, "P(PFS > median.pfs)", s$fs$p1, 0.5, se = sqrt(0.25 / N),
      tol = z_crit)
  add("simulation", s$lab, "P(OS > median.os)", s$fs$p2, 0.5, se = sqrt(0.25 / N),
      tol = z_crit)
  add("simulation", s$lab, "mean Kendall's tau", s$fs$tau, s$gc[["tau"]],
      se = s$fs$tau_se, tol = z_crit)
  add("simulation", s$lab, "P(progression first)", s$fs$prog, p0,
      se = sqrt(p0 * (1 - p0) / N), tol = z_crit)
  if (!is.null(s$ts)) {
    add("TrialSimulator simulation", s$lab, "mean Kendall's tau (CorrelatedPfsAndOs2)",
        s$fs$tau, s$ts$tau, se = sqrt(s$fs$tau_se^2 + s$ts$tau_se^2), tol = z_crit)
    add("TrialSimulator simulation", s$lab, "P(progression first) (CorrelatedPfsAndOs2)",
        s$fs$prog, s$ts$prog, se = sqrt(2 * p0 * (1 - p0) / N), tol = z_crit)
  } else {
    add("TrialSimulator simulation", s$lab, "mean Kendall's tau (CorrelatedPfsAndOs2)",
        s$fs$tau, NULL)
  }
}

res <- do.call(rbind, rows)
verdict <- function(d, move = FALSE) {
  det <- is.na(d$se)
  fs <- d$fastsurvival
  if (move) {
    fs <- fs + ifelse(det, 2 * d$tol, 2 * d$tol * d$se)
  }
  stat <- ifelse(det, abs(fs - d$reference_value), abs(fs - d$reference_value) / d$se)
  ifelse(is.na(d$reference_value) | is.na(d$tol), "INFO",
         ifelse(stat <= d$tol, "PASS", "FAIL"))
}
res$abs_diff <- abs(res$fastsurvival - res$reference_value)
res$z <- ifelse(is.na(res$se), NA_real_, (res$fastsurvival - res$reference_value) / res$se)
res$verdict <- verdict(res)
moved <- verdict(res, move = TRUE)
self_check <- c(some_pass = any(res$verdict == "PASS"),
                moved_fail = all(moved[res$verdict == "PASS"] == "FAIL"))
self_check_ok <- all(self_check)

utils::write.csv(res, file.path(res_dir, "validate_helpers_results.csv"), row.names = FALSE)
ver <- function(p) {
  if (has(p)) as.character(utils::packageVersion(p)) else "not installed"
}
tab <- table(res$source, res$verdict)
md <- c(
  "# Validation of pfsos_fast(), pwexp_fast(), mixexp_fast() and dropout_fast()",
  "",
  sprintf("Generated by inst/validation/validate_helpers.R on %s with %s.",
          format(Sys.time(), "%Y-%m-%d %H:%M %Z"), R.version.string),
  "",
  sprintf("Versions: FastSurvival %s, DesignComplexSurvival %s, TrialSimulator %s.",
          ver("FastSurvival"), ver("DesignComplexSurvival"), ver("TrialSimulator")),
  "",
  "| Reference | PASS | FAIL | INFO |",
  "|---|---|---|---|",
  vapply(rownames(tab), function(r) {
    g <- function(v) if (v %in% colnames(tab)) tab[r, v] else 0L
    sprintf("| %s | %d | %d | %d |", r, g("PASS"), g("FAIL"), g("INFO"))
  }, character(1)),
  "",
  sprintf("Largest absolute difference of the deterministic comparisons: %.2e.",
          suppressWarnings(max(res$abs_diff[is.na(res$se) & res$verdict != "INFO"],
                               na.rm = TRUE))),
  sprintf("Largest |z| of the simulation (critical value %.3f): %.2f.", z_crit,
          max(abs(res$z), na.rm = TRUE)),
  "",
  sprintf(paste("Self-check: at least one comparison PASS: %s; with the values moved by twice",
                "the tolerance, every comparison PASS is FAIL: %s. Overall: %s."),
          self_check[["some_pass"]], self_check[["moved_fail"]],
          if (self_check_ok) "OK" else "FAILED")
)
writeLines(md, file.path(res_dir, "validate_helpers_summary.md"))
message(paste(md, collapse = "\n"))
if (!self_check_ok) stop("The self-check of validate_helpers.R failed.", call. = FALSE)
if (any(res$verdict == "FAIL")) {
  stop(sum(res$verdict == "FAIL"), " comparisons failed; see ",
       file.path(res_dir, "validate_helpers_results.csv"), call. = FALSE)
}
