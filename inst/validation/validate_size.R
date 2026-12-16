# Validation of size_fast() (FastSurvival 2.1.0) against
# DesignComplexSurvival::ms_size() and against direct evaluations of the
# candidate designs.
#
# Run from the package root with the version to be validated loaded with
# devtools::load_all() (or installed), with DesignComplexSurvival installed:
#   source("inst/validation/validate_size.R")
# A full run takes several minutes; the time is reported. A quick run with
# fewer simulated trials, to check that the script runs (its verdicts are not
# meaningful, and the summary says so):
#   options(validate_size.quick = TRUE)
#   source("inst/validation/validate_size.R")
#   options(validate_size.quick = FALSE)
# It writes to inst/validation/results/:
#   validate_size_results.csv  one row per comparison
#   validate_size_summary.md   summary, generated from the results
#
# Designs (exponential survival with median 12 months in the control group
# and hazard ratio 0.7 unless stated; O'Brien-Fleming type bounds of
# Lan-DeMets, one-sided alpha 0.025; accrual 20 patients per month):
#   S1  final number of events for power 0.9, 500 patients, looks at 50 and
#       100 per cent of the events
#   S2  as S1, follow-up after the end of accrual
#   S3  sample size for power 0.9, looks at 50 and 100 per cent of the events
#       of the final analysis 12 months after the end of accrual
#   S4  accrual duration for power 0.85 of an accrual given by proportions
#       (30 per cent in the first third of the period), 500 patients, looks
#       as S3
#   S5  sample size for power 0.8 for each of PFS and OS (the example of
#       ?ms_size: Fleischer model with medians 4 and 12 months in the control
#       group and 6 and 16 in the treatment group, accrual 25 per month), one
#       look at the OS events 12 months after the end of accrual, fixed
#       sequence PFS then OS
#   S6  sample size for power 0.9 with calendar looks at months 24 and 36
#   S7  as S1 with non-binding futility bounds by beta spending (O'Brien-
#       Fleming type, beta = 1 - power)
#   S8  as S1 with three looks at 30, 60 and 100 per cent of the events and
#       binding futility bounds by beta spending of Hwang-Shih-DeCani type
#       (gamma -2)
#   S9  sample size for power 0.9 of PFS with the PFS and OS of S5, looks at
#       50 and 100 per cent of the OS events of the final analysis 12 months
#       after the end of accrual, Bonferroni weights 0.8 and 0.2 with full
#       recycling, and binding futility bounds of PFS by beta spending
#       (O'Brien-Fleming type)
# With futility bounds by beta spending, the bounds of each design are
# computed as in ?size_fast (gsbound_fast() with the mean statistic of the
# trials and beta = 1 - power), in the direct evaluations below
# independently of size_fast().
#
# Comparisons:
#   (a) definition (PASS/FAIL): the design at the solution of size_fast() is
#       evaluated again directly (simdata_fast(), cutoff_fast(),
#       analysis_fast(), graphtest_fast() with information fractions from
#       the mean numbers of events, as in ?size_fast), independently of the
#       search. Its power equals the power reported by size_fast() (within
#       1e-12) and reaches the target, and the evaluated candidate just below
#       the solution (one step below for whole numbers) does not reach it.
#   (b) DesignComplexSurvival (PASS/FAIL): the design of the solution of
#       ms_size() (rounded up for the events and the sample size, the sample
#       size then up to a multiple of the step of size_fast()) is evaluated by
#       simulation as in (a); PASS when |power - target| / se <= z_crit, with
#       z_crit = qnorm(1 - 0.01 / (2 K)) for the K comparisons (b).
#   (c) INFO: the solutions of both packages, their relative difference, and
#       whether the solution of ms_size() is in the interval of size_fast();
#       for S7 to S9 also the futility bound of the first look of the
#       solution of each package.
# Self-checks: with the design of ms_size() solved for a power 0.05 below the
# target (rows "s", INFO) in place of the design of (b), every comparison (b)
# that PASSes becomes FAIL (a design scaled by a fixed factor changes the
# power by very different amounts: the accrual duration of S4 changes it
# little); and the comparisons (a) FAIL with the reported powers and futility
# bounds shifted by 1e-3 or with the candidate below the solution taken as
# the solution.

if (!"FastSurvival" %in% loadedNamespaces()) library(FastSurvival)
stopifnot(exists("size_fast", envir = asNamespace("FastSurvival")))
if (!requireNamespace("DesignComplexSurvival", quietly = TRUE)) {
  stop("validate_size.R needs DesignComplexSurvival.", call. = FALSE)
}
DCS <- asNamespace("DesignComplexSurvival")
FS <- asNamespace("FastSurvival")
quick <- isTRUE(getOption("validate_size.quick", FALSE))
t_start <- Sys.time()
res_dir <- file.path("inst", "validation", "results")
dir.create(res_dir, showWarnings = FALSE, recursive = TRUE)
explained <- utils::read.csv(file.path("inst", "validation", "explained.csv"),
                             stringsAsFactors = FALSE)
stopifnot(!any(explained$script == "validate_size.R"))
n_big <- if (quick) 500L else 10000L
n_mid <- if (quick) 500L else 4000L
l2 <- log(2)

# Designs: arguments of size_fast() and of ms_size()
exp_gen <- function(nsim, n, seed, a.time = c(0, n / 20), a.rate = 20, a.prop = NULL) {
  g <- list(nsim = nsim, n = c(n / 2, n / 2), a.time = a.time,
            e.hazard = list(l2 / 12, 0.7 * l2 / 12), seed = seed)
  if (is.null(a.prop)) g$a.rate <- a.rate else g$a.prop <- a.prop
  g
}
exp_scn <- function(accrual) {
  DCS$ms_scenario(DCS$ms_model(death = l2 / 12), DCS$ms_model(death = 0.7 * l2 / 12),
                  accrual = accrual)
}
fl_gen <- function(nsim, n, seed) {
  list(nsim = nsim, n = c(n / 2, n / 2), a.time = c(0, n / 25), a.rate = 25,
       h01.hazard = list(l2 / 4 - l2 / 12, l2 / 6 - l2 / 16),
       h02.hazard = list(l2 / 12, l2 / 16), h12.hazard = list(l2 / 12, l2 / 16), seed = seed)
}
an_two <- function(d, cut) {
  list(PFS = analysis_fast(d, control = 1, cutoff.looks = cut, tte.col = "e1_tte",
                           event.col = "e1_event"),
       OS = analysis_fast(d, control = 1, cutoff.looks = cut, tte.col = "e2_tte",
                          event.col = "e2_event"))
}
g_one <- graph_fast(c(H1 = 1))
g_seq <- graph_fast(c(PFS = 1, OS = 0), matrix(c(0, 1, 0, 0), 2, byrow = TRUE))
g_bon <- graph_fast(c(PFS = 0.8, OS = 0.2), matrix(c(0, 1, 1, 0), 2))
designs <- list(
  S1 = list(solve_for = "events", gen = exp_gen(n_big, 500, 101), fraction = c(0.5, 1),
            power = 0.9, followup = NULL, target = "H1", graph = g_one,
            scn = exp_scn(DCS$ms_accrual(rate = 20)), n = 500,
            looks = DCS$ms_looks("os", fraction = c(0.5, 1)), test = DCS$ms_test()),
  S2 = list(solve_for = "followup", gen = exp_gen(n_big, 500, 102), fraction = c(0.5, 1),
            power = 0.9, followup = NULL, target = "H1", graph = g_one,
            scn = exp_scn(DCS$ms_accrual(rate = 20)), n = 500,
            looks = DCS$ms_looks("os", fraction = c(0.5, 1)), test = DCS$ms_test()),
  S3 = list(solve_for = "n", gen = exp_gen(n_mid, 500, 103), fraction = c(0.5, 1),
            power = 0.9, followup = 12, target = "H1", graph = g_one,
            scn = exp_scn(DCS$ms_accrual(rate = 20)), n = NULL,
            looks = DCS$ms_looks("os", fraction = c(0.5, 1)), test = DCS$ms_test()),
  S4 = list(solve_for = "a.duration",
            gen = exp_gen(n_mid, 500, 104, a.time = c(0, 6, 18), a.prop = c(0.3, 0.7)),
            fraction = c(0.5, 1), power = 0.85, followup = 12, target = "H1", graph = g_one,
            scn = exp_scn(DCS$ms_accrual(time = c(0, 6), prop = c(0.3, 0.7), duration = 18)),
            n = 500, looks = DCS$ms_looks("os", fraction = c(0.5, 1)), test = DCS$ms_test()),
  S5 = list(solve_for = "n", gen = fl_gen(n_mid, 500, 105), fraction = 1, power = 0.8,
            followup = 12, target = "each", graph = g_seq, analyze = an_two,
            tte.col = "e2_tte", event.col = "e2_event",
            scn = DCS$ms_scenario(DCS$ms_fleischer(4, 12), DCS$ms_fleischer(6, 16),
                                  accrual = DCS$ms_accrual(rate = 25)),
            n = NULL, looks = DCS$ms_looks("os"),
            test = DCS$ms_test(endpoints = c("pfs", "os"), mtp = "fixed_sequence")),
  S6 = list(solve_for = "n", gen = exp_gen(n_mid, 500, 106), time = c(24, 36), power = 0.9,
            followup = NULL, target = "H1", graph = g_one,
            scn = exp_scn(DCS$ms_accrual(rate = 20)), n = NULL,
            looks = DCS$ms_looks("calendar", time = c(24, 36)), test = DCS$ms_test()),
  S7 = list(solve_for = "events", gen = exp_gen(n_mid, 500, 107), fraction = c(0.5, 1),
            power = 0.9, followup = NULL, target = "H1", graph = g_one,
            futility = list(hypothesis = "H1", sf.fut = "OF", binding = FALSE),
            scn = exp_scn(DCS$ms_accrual(rate = 20)), n = 500,
            looks = DCS$ms_looks("os", fraction = c(0.5, 1)),
            test = DCS$ms_test(futility = "beta", sf_fut = "OF", binding = FALSE)),
  S8 = list(solve_for = "events", gen = exp_gen(n_mid, 500, 108), fraction = c(0.3, 0.6, 1),
            power = 0.9, followup = NULL, target = "H1", graph = g_one,
            futility = list(hypothesis = "H1", sf.fut = "HSD", param.fut = -2, binding = TRUE),
            scn = exp_scn(DCS$ms_accrual(rate = 20)), n = 500,
            looks = DCS$ms_looks("os", fraction = c(0.3, 0.6, 1)),
            test = DCS$ms_test(futility = "beta", sf_fut = "HSD", param_fut = -2,
                               binding = TRUE)),
  S9 = list(solve_for = "n", gen = fl_gen(n_mid, 500, 109), fraction = c(0.5, 1), power = 0.9,
            followup = 12, target = "PFS", graph = g_bon, analyze = an_two,
            tte.col = "e2_tte", event.col = "e2_event",
            futility = list(hypothesis = "PFS", sf.fut = "OF", binding = TRUE),
            scn = DCS$ms_scenario(DCS$ms_fleischer(4, 12), DCS$ms_fleischer(6, 16),
                                  accrual = DCS$ms_accrual(rate = 25)),
            n = NULL, looks = DCS$ms_looks("os", fraction = c(0.5, 1)),
            test = DCS$ms_test(endpoints = c("pfs", "os"), mtp = "bonferroni",
                               weights = c(0.8, 0.2), transition = c(1, 1), futility = "beta",
                               sf_fut = "OF", binding = TRUE))
)

# Direct evaluation of a design (independent of the search of size_fast()):
# generated trials, final number of events D (given, or the rounded-up mean
# number of events at the end of accrual plus the follow-up), looks, analysis,
# graphical test with information fractions from the mean numbers of events
eval_design <- function(ds, gen, D = NULL, accrual_end = NULL) {
  tte <- if (is.null(ds$tte.col)) "tte" else ds$tte.col
  evc <- if (is.null(ds$event.col)) "event" else ds$event.col
  an <- if (is.null(ds$analyze)) {
    function(d, cut) {
      list(H1 = analysis_fast(d, control = 1, cutoff.looks = cut, tte.col = tte,
                              event.col = evc))
    }
  } else {
    ds$analyze
  }
  d <- do.call(simdata_fast, c(gen, list(adaptable = TRUE)))
  if (!is.null(ds$fraction)) {
    if (is.null(D)) {
      e <- d[[evc]] == 1
      cal <- d$accrual_time[e] + d[[tte]][e]
      D <- ceiling(sum(cal <= accrual_end + ds$followup) / gen$nsim)
    }
    cut <- cutoff_fast(d, event.looks = ceiling(round(ds$fraction * D, 8)), tte.col = tte,
                       event.col = evc)
  } else {
    cut <- cutoff_fast(d, time.looks = ds$time)
  }
  r <- an(d, cut)[names(ds$graph$weights)]
  ifr <- lapply(r, function(a) {
    ok <- !is.na(a$cutoff) & !is.na(a$n.event)
    m <- as.numeric(tapply(a$n.event[ok], a$look[ok], mean))
    m / m[length(m)]
  })
  # Futility bounds by beta spending: gsbound_fast() at the information
  # fractions of the design and the initial level of the hypothesis, with its
  # mean statistic (benefit-positive) as the mean and beta = 1 - power
  fut <- NULL
  fut_lower <- NA_real_
  if (!is.null(ds$futility)) {
    h <- ds$futility$hypothesis
    a <- r[[h]]
    ok <- !is.na(a$cutoff) & !is.na(a$logrank.z)
    zm <- -as.numeric(tapply(a$logrank.z[ok], a$look[ok], mean))
    b <- gsbound_fast(ifr[[h]], alpha = 0.025 * ds$graph$weights[[h]], futility = "beta",
                      sf.fut = ds$futility$sf.fut, param.fut = ds$futility$param.fut,
                      beta = 1 - ds$power, mean = zm, binding = ds$futility$binding)
    fut <- list(hypothesis = h, bound = b$lower[seq_len(length(zm) - 1L)],
                binding = ds$futility$binding)
    fut_lower <- b$lower[1L]
  }
  s <- graphtest_fast(r, ds$graph, info.frac = ifr, futility = fut)$summary
  pw <- if (ds$target == "each") {
    min(s$probability[s$quantity %in% names(ds$graph$weights)])
  } else {
    s$probability[s$quantity == ds$target]
  }
  list(power = pw, se = sqrt(pw * (1 - pw) / gen$nsim), D = D, d = d, fut_lower = fut_lower)
}
# Arguments of simdata_fast() for a value of the unknown, as size_fast()
# builds them (the same accrual and the same arithmetic)
gen_at <- function(ds, x) {
  g <- ds$gen
  if (ds$solve_for == "n") {
    rate <- g$a.rate
    g$a.time <- c(0, 0.5 / rate)
    g$a.rate <- c(rate, rate)
    g$n <- c(x / 2, x / 2)
  } else if (ds$solve_for == "a.duration") {
    at <- g$a.time
    g$a.time <- at[1L] + (at - at[1L]) * x / (at[length(at)] - at[1L])
  }
  g
}
end_at <- function(ds, x) {
  g <- if (ds$solve_for %in% c("n", "a.duration")) gen_at(ds, x) else ds$gen
  acc <- FS$resolve_karm_accrual(sum(g$n), as.numeric(g$a.time), g$a.rate, g$a.prop)
  acc$a.time_full[length(acc$a.time_full)]
}

rows <- list()
add <- function(design, comparison, quantity, fastsurvival, reference, criterion, value,
                verdict, note = "") {
  rows[[length(rows) + 1L]] <<- data.frame(
    design = design, comparison = comparison, quantity = quantity,
    fastsurvival = fastsurvival, reference = reference, criterion = criterion,
    value = value, verdict = verdict, note = note, stringsAsFactors = FALSE)
}
z_rows <- list()
times <- c()
for (nm in names(designs)) {
  ds <- designs[[nm]]
  t0 <- Sys.time()
  args <- list(gen = ds$gen, looks = if (is.null(ds$fraction)) list(time = ds$time) else
                 list(fraction = ds$fraction),
               test = c(list(graph = ds$graph),
                        if (!is.null(ds$futility)) list(futility = ds$futility)),
               power = ds$power, solve.for = ds$solve_for,
               followup = ds$followup, target = ds$target)
  if (!is.null(ds$analyze)) args$analyze <- ds$analyze
  if (!is.null(ds$tte.col)) {
    args$tte.col <- ds$tte.col
    args$event.col <- ds$event.col
  }
  fs <- do.call(size_fast, args)

  # (a) definition
  x <- fs$solution
  step <- if (ds$solve_for == "n") 2 else 1
  cur <- fs$curve
  if (ds$solve_for == "followup") {
    e_sol <- eval_design(ds, ds$gen, D = fs$events)
    below <- cur[cur$events < fs$events & cur$power < ds$power, , drop = FALSE]
    x_below <- max(below$events)
    e_below <- eval_design(ds, ds$gen, D = x_below)
    gap_ok <- x_below == fs$events - 1
  } else if (ds$solve_for == "events") {
    e_sol <- eval_design(ds, ds$gen, D = x)
    below <- cur[cur$value < x & cur$power < ds$power, , drop = FALSE]
    x_below <- max(below$value)
    e_below <- eval_design(ds, ds$gen, D = x_below)
    gap_ok <- x_below == x - 1
  } else {
    e_sol <- eval_design(ds, gen_at(ds, x), accrual_end = fs$accrual.end)
    below <- cur[cur$value < x & cur$power < ds$power, , drop = FALSE]
    x_below <- max(below$value)
    e_below <- eval_design(ds, gen_at(ds, x_below), accrual_end = end_at(ds, x_below))
    gap_ok <- if (ds$solve_for == "n") x_below == x - step else (x - x_below) < 0.01 * x
  }
  add(nm, "a", "power at the solution, direct evaluation minus size_fast()", e_sol$power,
      fs$power, "abs:1e-12", e_sol$power - fs$power,
      if (abs(e_sol$power - fs$power) <= 1e-12) "PASS" else "FAIL")
  add(nm, "a", "power at the solution reaches the target", e_sol$power, ds$power, ">=",
      e_sol$power - ds$power, if (e_sol$power >= ds$power) "PASS" else "FAIL")
  add(nm, "a", "power of the candidate below the solution misses the target", e_below$power,
      ds$power, "<", e_below$power - ds$power,
      if (e_below$power < ds$power && gap_ok) "PASS" else "FAIL",
      sprintf("candidate %s (solution %s)", format(x_below), format(signif(x, 8))))

  # (b) DesignComplexSurvival: the solution of ms_size() for a power, and the
  # design that is evaluated (rounded up for the events and the sample size)
  dcs_solve <- function(pw) {
    r <- DCS$ms_size(ds$scn, looks = ds$looks, test = ds$test, power = pw,
                     solve_for = if (ds$solve_for == "a.duration") "accrual_duration" else
                       ds$solve_for,
                     n = ds$n, followup = ds$followup,
                     target = if (ds$target == "each") "each" else "first")
    s0 <- as.numeric(r$solution)
    list(s = s0, x = switch(ds$solve_for, events = ceiling(s0 - 1e-8),
                            n = step * ceiling(ceiling(s0 - 1e-8) / step), s0),
         z_lower = r$looks$z_lower[1L])
  }
  sv <- dcs_solve(ds$power)
  s_dcs <- sv$s
  x_dcs <- sv$x
  eval_dcs <- function(xx) {
    if (ds$solve_for == "events") {
      eval_design(ds, ds$gen, D = xx)
    } else if (ds$solve_for == "followup") {
      dsf <- ds
      dsf$followup <- xx
      eval_design(dsf, ds$gen, accrual_end = end_at(ds, NA))
    } else {
      eval_design(ds, gen_at(ds, xx), accrual_end = end_at(ds, xx))
    }
  }
  e_dcs <- eval_dcs(x_dcs)
  x_low <- dcs_solve(ds$power - 0.05)$x
  e_shift <- eval_dcs(x_low)
  z_rows[[nm]] <- data.frame(design = nm, power = e_dcs$power, se = e_dcs$se,
                             power_shift = e_shift$power, se_shift = e_shift$se,
                             x_dcs = x_dcs, x_low = x_low, target = ds$power)

  # (c) solutions
  lo <- fs$interval[["lower"]]
  hi <- fs$interval[["upper"]]
  add(nm, "c", sprintf("solution (%s)", ds$solve_for), x, s_dcs, "info", (x - s_dcs) / s_dcs,
      "INFO", sprintf("size_fast() interval %s to %s; ms_size() solution %s the interval",
                      format(signif(lo, 6)), format(signif(hi, 6)),
                      if (!is.na(hi) && s_dcs >= lo && s_dcs <= hi) "in" else "not in"))
  if (!is.null(ds$futility)) {
    # the first row of the looks of ms_size() is the first look of the first
    # endpoint (the endpoint with the futility bounds)
    add(nm, "c", "futility bound at look 1 of each solution", fs$futility$lower[1L],
        sv$z_lower, "info", fs$futility$lower[1L] - sv$z_lower, "INFO",
        sprintf("direct evaluation at the solution of size_fast(): %s",
                format(signif(e_sol$fut_lower, 8))))
    add(nm, "a", "futility bound at the solution, direct evaluation minus size_fast()",
        e_sol$fut_lower, fs$futility$lower[1L], "abs:1e-12",
        e_sol$fut_lower - fs$futility$lower[1L],
        if (abs(e_sol$fut_lower - fs$futility$lower[1L]) <= 1e-12) "PASS" else "FAIL")
  }
  times[nm] <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
}

# Verdicts of (b)
zb <- do.call(rbind, z_rows)
k_b <- nrow(zb)
z_crit <- stats::qnorm(1 - 0.01 / (2 * k_b))
verdict_b <- function(p, se, target) {
  ifelse(abs(p - target) / se <= z_crit, "PASS", "FAIL")
}
for (i in seq_len(k_b)) {
  add(zb$design[i], "b", "power at the design of ms_size()", zb$power[i], zb$target[i],
      sprintf("z <= %.3f", z_crit), (zb$power[i] - zb$target[i]) / zb$se[i],
      verdict_b(zb$power[i], zb$se[i], zb$target[i]),
      sprintf("design %s, standard error %.4f", format(signif(zb$x_dcs[i], 8)), zb$se[i]))
  add(zb$design[i], "s", "self-check: power at the design of ms_size() for the target minus 0.05",
      zb$power_shift[i], zb$target[i], sprintf("z > %.3f", z_crit),
      (zb$power_shift[i] - zb$target[i]) / zb$se_shift[i], "INFO",
      sprintf("design %s, standard error %.4f", format(signif(zb$x_low[i], 8)), zb$se_shift[i]))
}
res <- do.call(rbind, rows)
res <- res[order(res$design, res$comparison), ]
rownames(res) <- NULL

# Self-checks
shift_b <- verdict_b(zb$power_shift, zb$se_shift, zb$target)
pass_b <- res$verdict[res$comparison == "b"] == "PASS"
a1 <- res[res$comparison == "a" & grepl("minus size_fast", res$quantity), ]
a3 <- res[res$comparison == "a" & grepl("candidate below", res$quantity), ]
self_check <- c(
  some_pass = any(res$verdict == "PASS"),
  shifted_designs_fail = all(shift_b[pass_b] == "FAIL"),
  shifted_powers_fail = all(abs(a1$fastsurvival + 1e-3 - a1$reference) > 1e-12),
  below_is_not_solution = all(a3$fastsurvival < a3$reference)
)
self_check_ok <- all(self_check)

utils::write.csv(res, file.path(res_dir, "validate_size_results.csv"), row.names = FALSE)
ver <- function(p) {
  if (requireNamespace(p, quietly = TRUE)) as.character(utils::packageVersion(p)) else
    "not installed"
}
tab <- table(factor(res$comparison, levels = c("a", "b", "c", "s")),
             factor(res$verdict, levels = c("PASS", "FAIL", "INFO")))
fmt_row <- function(r) {
  sprintf("| %s | %s | %s | %s | %s | %s | %s |", r$design, r$comparison, r$quantity,
          format(signif(r$fastsurvival, 6)), format(signif(r$reference, 6)),
          format(signif(r$value, 4)), r$verdict)
}
md <- c(
  "# Validation of size_fast()",
  "",
  if (quick) {
    c(paste("**QUICK RUN with few simulated trials: the verdicts and the self-checks are",
            "not meaningful.**"), "")
  } else {
    NULL
  },
  sprintf("Generated by inst/validation/validate_size.R on %s with %s.",
          format(Sys.time(), "%Y-%m-%d %H:%M %Z"), R.version.string),
  "",
  sprintf("Versions: FastSurvival %s, DesignComplexSurvival %s.", ver("FastSurvival"),
          ver("DesignComplexSurvival")),
  "",
  sprintf("Simulated trials: %d (S1, S2) and %d (S3 to S9) per design.", n_big, n_mid),
  "",
  "| Comparison | PASS | FAIL | INFO |",
  "|---|---|---|---|",
  vapply(rownames(tab), function(r) {
    sprintf("| %s | %d | %d | %d |", r, tab[r, "PASS"], tab[r, "FAIL"], tab[r, "INFO"])
  }, character(1)),
  "",
  "| Design | Comparison | Quantity | FastSurvival | Reference | Difference or z | Verdict |",
  "|---|---|---|---|---|---|---|",
  vapply(seq_len(nrow(res)), function(i) fmt_row(res[i, ]), character(1)),
  "",
  sprintf(paste("Self-check: at least one PASS: %s; with the designs of ms_size() for a",
                "power 0.05 below the target (rows s), every comparison (b) that PASSes is",
                "FAIL: %s; with the powers and futility bounds of",
                "size_fast() shifted by 1e-3, the comparisons (a) with the direct",
                "evaluation FAIL: %s;",
                "the candidates below the solutions miss the target: %s. Overall: %s."),
          self_check[["some_pass"]], self_check[["shifted_designs_fail"]],
          self_check[["shifted_powers_fail"]], self_check[["below_is_not_solution"]],
          if (self_check_ok) "OK" else "FAILED"),
  "",
  sprintf("Times (min): %s; total %.1f.",
          paste(sprintf("%s %.1f", names(times), times), collapse = ", "),
          as.numeric(difftime(Sys.time(), t_start, units = "mins")))
)
writeLines(md, file.path(res_dir, "validate_size_summary.md"))
message(paste(md, collapse = "\n"))
if (!quick) {
  if (!self_check_ok) stop("The self-check of validate_size.R failed.", call. = FALSE)
  if (any(res$verdict == "FAIL")) {
    stop(sum(res$verdict == "FAIL"), " comparisons failed; see ",
         file.path(res_dir, "validate_size_results.csv"), call. = FALSE)
  }
}
