# Validation of the group sequential bounds of gsbound_fast() (FastSurvival
# 2.1.0) against DesignComplexSurvival, gsDesign, rpact, lrstat, gsDesign2
# and TrialSimulator.
#
# Run from the package root with the version to be validated installed (for
# example after devtools::install()) or loaded with devtools::load_all():
#   source("inst/validation/validate_bounds.R")
# The run takes less than a minute. It writes to inst/validation/results/:
#   validate_bounds_results.csv  one row per compared bound
#   validate_bounds_summary.md   summary, generated from the results
#
# Each bound of gsbound_fast() is compared with the bound of the same design
# computed by another package:
#   DesignComplexSurvival::gs_bounds() (the code of gsbound_fast() is taken
#     from it; tools/dcs_port/check_port.py checks the code): PASS when the
#     two are identical;
#   gsDesign::gsDesign(), rpact::getDesignGroupSequential(),
#     lrstat::getBound() and gsDesign2::gs_power_npe(): PASS when the
#     absolute difference is at most 1e-5.
# A difference from gsDesign or gsDesign2 above 1e-5 and at most 1e-4 is
# EXPLAINED (E5 of inst/validation/explained.csv) when the same bound of
# gsbound_fast() agrees with rpact within 1e-5; any other difference is FAIL.
# A package that is not installed is reported as INFO. The bounds of
# Haybittle-Peto type (sf.eff = "HP") are compared with typeOfDesign = "HP" of
# rpact. The designs cover two to five looks, the levels of a graphical
# procedure (0.00625 to 0.05) and all spending functions, and futility bounds
# by beta spending (binding and non-binding) for gsDesign and gsDesign2. The
# efficacy bounds with binding futility bounds are also compared with rpact,
# given the futility bounds of gsbound_fast() (bindingFutility = TRUE).
# Fixed futility bounds given as hazard ratios (fut.scale = "hr") are
# compared with ms_power() of DesignComplexSurvival with
# ms_test(futility = "fixed", fut_scale = "hr"), with the expected numbers of
# events of ms_power(): the bounds on the Z scale and as hazard ratios, PASS
# when the absolute difference is at most 1e-10 (the two packages compute
# the allocation proportions in a different order).
# The bounds at the observed information (gsbound_fast(info = ) and the C++
# code of graphtest_fast(info.type = "observed"), designs OBS_) are compared
# with rpact, gsDesign::gsBound(), lrstat and TrialSimulator given the same
# cumulative alpha or spending times (see the section below), PASS when the
# absolute difference is at most 1e-5.
#
# The column bound_id names the bound of gsbound_fast() that a row compares:
# a non-binding efficacy bound is the bound of the efficacy-only design, and
# the futility bound at the last look is the efficacy bound there. The script
# stops when the rows of one bound_id do not hold the same value.
#
# Self-check: (1) at least one comparison is PASS; (2) with the bounds of
# gsbound_fast() increased by 1e-4, every comparison that was PASS or
# EXPLAINED is FAIL; (3) without the comparisons with rpact, every comparison
# that was EXPLAINED is FAIL.

if (!"FastSurvival" %in% loadedNamespaces()) library(FastSurvival)
stopifnot(exists("gsbound_fast", envir = asNamespace("FastSurvival")))

res_dir <- file.path("inst", "validation", "results")
dir.create(res_dir, showWarnings = FALSE, recursive = TRUE)
tol <- 1e-5
tol_explained <- 1e-4
has <- function(pkg) requireNamespace(pkg, quietly = TRUE)
explained <- utils::read.csv(file.path("inst", "validation", "explained.csv"),
                             stringsAsFactors = FALSE)
explained <- explained[explained$script == "validate_bounds.R", ]
stopifnot(identical(explained$id, "E5"))

info_sets <- list(c(0.5, 1), c(0.3, 0.65, 1), c(0.2, 0.4, 0.6, 0.8, 1))
alphas <- c(0.00625, 0.0125, 0.025, 0.05)
sfs <- list(list(sf = "OF", par = NULL), list(sf = "Pocock", par = NULL),
            list(sf = "HSD", par = -4), list(sf = "HSD", par = 1),
            list(sf = "power", par = 3))

# Bounds of another package for an efficacy-only design, or NULL when the
# package is not installed or has no counterpart.
ref_bounds <- function(pkg, tt, alpha, sf, par) {
  k <- length(tt)
  if (!has(pkg)) {
    return(NULL)
  }
  switch(pkg,
    DesignComplexSurvival = DesignComplexSurvival::gs_bounds(
      tt, alpha = alpha, sf_eff = sf, param_eff = par)$upper,
    gsDesign = {
      fun <- switch(sf, OF = gsDesign::sfLDOF, Pocock = gsDesign::sfLDPocock,
                    HSD = gsDesign::sfHSD, power = gsDesign::sfPower)
      gsDesign::gsDesign(k = k, test.type = 1, alpha = alpha, timing = tt,
                         sfu = fun, sfupar = if (is.null(par)) 0 else par)$upper$bound
    },
    rpact = {
      type <- c(OF = "asOF", Pocock = "asP", HSD = "asHSD", power = "asKD")[[sf]]
      args <- list(kMax = k, alpha = alpha, sided = 1, typeOfDesign = type,
                   informationRates = tt)
      if (!is.null(par)) args$gammaA <- par
      do.call(rpact::getDesignGroupSequential, args)$criticalValues
    },
    lrstat = {
      type <- c(OF = "sfOF", Pocock = "sfP", HSD = "sfHSD", power = "sfKD")[[sf]]
      lrstat::getBound(k = k, informationRates = tt, alpha = alpha,
                       typeAlphaSpending = type,
                       parameterAlphaSpending = if (is.null(par)) NA_real_ else par)
    },
    NULL)
}

rows <- list()
add <- function(design, reference, look, fs, ref, criterion, bound = design) {
  rows[[length(rows) + 1L]] <<- data.frame(
    design = design, reference = reference, look = as.integer(look),
    bound_id = paste0(bound, "|", look), fastsurvival = fs,
    reference_value = if (is.null(ref)) NA_real_ else ref, criterion = criterion,
    stringsAsFactors = FALSE)
}

# Efficacy-only designs
for (tt in info_sets) {
  for (alpha in alphas) {
    for (s in sfs) {
      design <- sprintf("K%d_alpha%s_%s%s", length(tt), format(alpha), s$sf,
                        if (is.null(s$par)) "" else format(s$par))
      fs <- gsbound_fast(tt, alpha = alpha, sf.eff = s$sf, param.eff = s$par)$upper
      for (pkg in c("DesignComplexSurvival", "gsDesign", "rpact", "lrstat")) {
        ref <- ref_bounds(pkg, tt, alpha, s$sf, s$par)
        crit <- if (pkg == "DesignComplexSurvival") "identical" else "abs:1e-5"
        for (k in seq_along(tt)) {
          add(design, pkg, k, fs[k], if (is.null(ref)) NULL else ref[k], crit)
        }
      }
    }
  }
}

# Haybittle-Peto type against rpact (constant interim bound 3)
for (tt in info_sets[2:3]) {
  for (alpha in c(0.0125, 0.025)) {
    design <- sprintf("K%d_alpha%s_HP3", length(tt), format(alpha))
    fs <- gsbound_fast(tt, alpha = alpha, sf.eff = "HP",
                       param.eff = stats::pnorm(3, lower.tail = FALSE))$upper
    ref <- if (has("rpact")) {
      rpact::getDesignGroupSequential(kMax = length(tt), alpha = alpha, sided = 1,
                                      typeOfDesign = "HP", constantBoundsHP = 3,
                                      informationRates = tt)$criticalValues
    } else NULL
    for (k in seq_along(tt)) {
      add(design, "rpact", k, fs[k], if (is.null(ref)) NULL else ref[k], "abs:1e-5")
    }
  }
}

# Futility bounds by beta spending against gsDesign (test.type 4: non-binding,
# 3: binding) and gsDesign2 (non-binding)
for (tt in info_sets) {
  for (tt_type in c(4, 3)) {
    design <- sprintf("K%d_beta_HSD-2_%s", length(tt),
                      if (tt_type == 3) "binding" else "nonbinding")
    if (!has("gsDesign")) {
      next
    }
    x <- gsDesign::gsDesign(k = length(tt), test.type = tt_type, alpha = 0.025,
                            beta = 0.1, sfu = gsDesign::sfLDOF,
                            sfl = gsDesign::sfHSD, sflpar = -2, timing = tt)
    mu <- x$delta * sqrt(x$n.I)
    b <- gsbound_fast(x$timing, futility = "beta", sf.fut = "HSD", param.fut = -2,
                      beta = 0.1, mean = mu, binding = (tt_type == 3))
    # The non-binding efficacy bounds are those of the efficacy-only design,
    # and the futility bound at the last look is the efficacy bound there.
    ub <- if (tt_type == 4) {
      sprintf("K%d_alpha%s_OF", length(tt), format(0.025))
    } else {
      paste0(design, "_upper")
    }
    lb <- function(k) if (k == length(tt)) ub else paste0(design, "_lower")
    for (k in seq_along(tt)) {
      add(paste0(design, "_upper"), "gsDesign", k, b$upper[k], x$upper$bound[k],
          "abs:1e-5", bound = ub)
      add(paste0(design, "_lower"), "gsDesign", k, b$lower[k], x$lower$bound[k],
          "abs:1e-5", bound = lb(k))
    }
    if (tt_type == 3 && has("rpact")) {
      rp <- rpact::getDesignGroupSequential(
        kMax = length(tt), alpha = 0.025, sided = 1, typeOfDesign = "asOF",
        informationRates = tt, futilityBounds = b$lower[-length(tt)],
        bindingFutility = TRUE)$criticalValues
      for (k in seq_along(tt)) {
        add(paste0(design, "_upper"), "rpact", k, b$upper[k], rp[k], "abs:1e-5",
            bound = ub)
      }
    }
    if (tt_type == 4 && has("gsDesign2")) {
      info <- x$n.I
      g2 <- as.data.frame(gsDesign2::gs_power_npe(
        theta = mu / sqrt(info), info = info,
        upper = gsDesign2::gs_spending_bound,
        upar = list(sf = gsDesign::sfLDOF, total_spend = 0.025, param = NULL,
                    timing = NULL),
        lower = gsDesign2::gs_spending_bound,
        lpar = list(sf = gsDesign::sfHSD, total_spend = 0.1, param = -2,
                    timing = NULL),
        binding = FALSE))
      up2 <- g2$z[g2$bound == "upper"][order(g2$analysis[g2$bound == "upper"])]
      lo2 <- g2$z[g2$bound == "lower"][order(g2$analysis[g2$bound == "lower"])]
      for (k in seq_along(tt)) {
        add(paste0(design, "_upper"), "gsDesign2", k, b$upper[k], up2[k], "abs:1e-5",
            bound = ub)
        if (k < length(tt)) {
          add(paste0(design, "_lower"), "gsDesign2", k, b$lower[k], lo2[k], "abs:1e-5",
              bound = lb(k))
        }
      }
    }
  }
}

# Fixed futility bounds on the hazard ratio scale against ms_power() of
# DesignComplexSurvival (three looks at 50, 75 and 100 percent of 300 OS
# events, allocation 1:1 or 2:1 of treatment to control, non-binding or
# binding). Without DesignComplexSurvival the rows are INFO.
hr_designs <- list(
  list(name = "HR_1to1_nonbinding", allocation = 1, fut = c(1, 0.9), binding = FALSE),
  list(name = "HR_2to1_binding", allocation = 2, fut = c(1.1, 0.95), binding = TRUE))
for (h in hr_designs) {
  design <- paste0("K3_alpha0.025_OF_", h$name)
  ev <- c(150, 225, 300)
  dcs <- NULL
  if (has("DesignComplexSurvival")) {
    ctl <- DesignComplexSurvival::ms_model(death = log(2) / 12)
    trt <- DesignComplexSurvival::ms_model(death = 0.7 * log(2) / 12)
    scn <- DesignComplexSurvival::ms_scenario(
      ctl, trt, allocation = h$allocation,
      accrual = DesignComplexSurvival::ms_accrual(rate = 20))
    dcs <- DesignComplexSurvival::ms_power(
      scn, n = 450, looks = DesignComplexSurvival::ms_looks("os", fraction = c(0.5, 0.75, 1)),
      test = DesignComplexSurvival::ms_test(futility = "fixed", fut_bound = h$fut,
                                            fut_scale = "hr", binding = h$binding),
      events = 300)$looks
    ev <- dcs$events
  }
  b <- gsbound_fast(ev / ev[3L], futility = "fixed", fut.bound = h$fut, fut.scale = "hr",
                    binding = h$binding, events = ev, alloc = c(1, h$allocation),
                    corr = sqrt(outer(ev, ev, pmin) / outer(ev, ev, pmax)))
  for (k in 1:3) {
    add(paste0(design, "_upper"), "DesignComplexSurvival", k, b$upper[k],
        dcs$z_upper[k], "abs:1e-10")
    add(paste0(design, "_hr_upper"), "DesignComplexSurvival", k, b$hr.upper[k],
        dcs$hr_upper[k], "abs:1e-10")
    add(paste0(design, "_hr_lower"), "DesignComplexSurvival", k, b$hr.lower[k],
        dcs$hr_lower[k], "abs:1e-10")
    if (k < 3L) {
      add(paste0(design, "_lower"), "DesignComplexSurvival", k, b$lower[k],
          dcs$z_lower[k], "abs:1e-10")
    }
  }
}

# Bounds at the observed information (gsbound_fast(info = ) in R, and the
# C++ code that graphtest_fast(info.type = "observed") uses for each trial,
# designs OBS_*_cpp). The cumulative alpha is computed again here with the
# spending functions of gsDesign at min(info / info.max, 1) (all of alpha
# at 1 and at the final look). The looks after the last one that spends
# alpha (after an interim look that reaches info.max) must have the bound
# Inf; the others are compared with rpact (typeOfDesign = "asUser" with
# this cumulative alpha), gsDesign::gsBound() (its increments), lrstat
# (getBound() with spendingTime, the final look at spending time 1; not for
# interim looks only) and TrialSimulator (GroupSequentialTest, which spends
# the rest of alpha at the final look as asUser; O'Brien-Fleming and Pocock
# types without an interim look at or above info.max, which it does not
# allow).
FS <- asNamespace("FastSurvival")
sf_gsd <- list(OF = "sfLDOF", Pocock = "sfLDPocock", HSD = "sfHSD", power = "sfPower")
obs_designs <- list(
  list(name = "rpact_update_example", info = c(205, 285, 393), imax = 387, sf = "OF",
       par = NULL, alpha = 0.025, final = TRUE),
  list(name = "under_OF", info = c(100, 200, 300), imax = 400, sf = "OF", par = NULL,
       alpha = 0.025, final = TRUE),
  list(name = "under_Pocock", info = c(100, 200, 300), imax = 400, sf = "Pocock",
       par = NULL, alpha = 0.025, final = TRUE),
  list(name = "over_at_interim", info = c(200, 400, 450), imax = 387, sf = "OF",
       par = NULL, alpha = 0.025, final = TRUE),
  list(name = "K4_Pocock", info = c(80, 170, 260, 330), imax = 300, sf = "Pocock",
       par = NULL, alpha = 0.025, final = TRUE),
  list(name = "K4_HSD-2", info = c(80, 170, 260, 330), imax = 300, sf = "HSD", par = -2,
       alpha = 0.025, final = TRUE),
  list(name = "K4_power3", info = c(80, 170, 260, 330), imax = 300, sf = "power",
       par = 3, alpha = 0.025, final = TRUE),
  list(name = "K5_alpha0.0125", info = c(52, 98, 151, 203, 260), imax = 250, sf = "OF",
       par = NULL, alpha = 0.0125, final = TRUE),
  list(name = "interim_only", info = c(100, 200), imax = 400, sf = "OF", par = NULL,
       alpha = 0.025, final = FALSE))
n_obs_inf <- 0L
for (o in obs_designs) {
  design <- paste0("OBS_", o$name)
  K <- length(o$info)
  fs <- gsbound_fast(info = o$info, info.max = o$imax, alpha = o$alpha, sf.eff = o$sf,
                     param.eff = o$par, final = o$final)$upper
  cpp <- FS$gsbound_core(rbind(o$info),
                         FS$.spend_observed(rbind(o$info), o$imax, o$alpha, o$sf, o$par,
                                            o$final), 18L)[1, ]
  st <- pmin(o$info / o$imax, 1)
  a <- if (has("gsDesign")) {
    getExportedValue("gsDesign", sf_gsd[[o$sf]])(o$alpha, st,
                                                if (is.null(o$par)) 0 else o$par)$spend
  } else {
    FastSurvival::gsspend_fast(st, o$alpha, o$sf, o$par)
  }
  a[st >= 1] <- o$alpha
  if (o$final) a[K] <- o$alpha
  inc <- diff(c(0, a))
  kl <- max(which(inc > 0))
  if (kl < K) {
    if (!all(is.infinite(fs[(kl + 1L):K])) || !all(is.infinite(cpp[(kl + 1L):K]))) {
      stop(design, ": the looks that spend nothing must have the bound Inf.", call. = FALSE)
    }
    n_obs_inf <- n_obs_inf + (K - kl)
  }
  ii <- o$info[seq_len(kl)]
  refs <- list(
    rpact = if (has("rpact")) {
      rpact::getDesignGroupSequential(kMax = kl, alpha = a[kl], sided = 1,
                                      typeOfDesign = "asUser",
                                      userAlphaSpending = a[seq_len(kl)],
                                      informationRates = ii / ii[kl])$criticalValues
    },
    gsDesign = if (has("gsDesign")) {
      gsDesign::gsBound(I = ii, trueneg = rep(0, kl), falsepos = inc[seq_len(kl)])$b
    },
    lrstat = if (has("lrstat") && (o$final || kl < K)) {
      stt <- st[seq_len(kl)]
      stt[kl] <- 1
      lrstat::getBound(k = kl, informationRates = ii / ii[kl], alpha = o$alpha,
                       typeAlphaSpending = c(OF = "sfOF", Pocock = "sfP", HSD = "sfHSD",
                                             power = "sfKD")[[o$sf]],
                       parameterAlphaSpending = if (is.null(o$par)) NA_real_ else o$par,
                       spendingTime = stt)
    },
    TrialSimulator = if (has("TrialSimulator") && o$sf %in% c("OF", "Pocock") &&
                         all(o$info[-K] < o$imax)) {
      g <- TrialSimulator::GroupSequentialTest$new(
        alpha = o$alpha, alpha_spending = c(OF = "asOF", Pocock = "asP")[[o$sf]],
        planned_max_info = o$imax)
      for (k in seq_len(K)) g$test(observed_info = o$info[k], is_final = o$final && k == K)
      g$get_trajectory()$criticalValues
    })
  for (pkg in c("rpact", "gsDesign", "lrstat", "TrialSimulator")) {
    if (pkg == "lrstat" && !(o$final || kl < K)) next
    if (pkg == "TrialSimulator" && !(o$sf %in% c("OF", "Pocock") && all(o$info[-K] < o$imax))) {
      next
    }
    ref <- refs[[pkg]]
    for (k in seq_len(kl)) {
      add(design, pkg, k, fs[k], if (is.null(ref)) NULL else ref[k], "abs:1e-5")
      add(paste0(design, "_cpp"), pkg, k, cpp[k], if (is.null(ref)) NULL else ref[k],
          "abs:1e-5")
    }
  }
}

res <- do.call(rbind, rows)

# The rows of one bound_id must hold the same bound of gsbound_fast()
spread <- tapply(res$fastsurvival, res$bound_id, function(v) diff(range(v)))
if (any(spread > 1e-12)) {
  stop("Rows of one bound_id hold different bounds: ",
       paste(names(spread)[spread > 1e-12], collapse = ", "), call. = FALSE)
}

# Verdicts of the rows of d, with the bounds of gsbound_fast() shifted by
# shift (for the self-check). E5: a difference from gsDesign or gsDesign2
# above tol and at most tol_explained, when the same bound agrees with rpact
# within tol.
verdict <- function(d, shift = 0) {
  fs <- d$fastsurvival + shift
  ad <- abs(fs - d$reference_value)
  tol_row <- suppressWarnings(as.numeric(sub("^abs:", "", d$criterion)))
  v <- ifelse(is.na(d$reference_value), "INFO",
              ifelse(d$criterion == "identical",
                     ifelse(fs == d$reference_value, "PASS", "FAIL"),
                     ifelse(ad <= tol_row, "PASS", "FAIL")))
  rpact_pass <- tapply(v == "PASS" & d$reference == "rpact", d$bound_id, any)
  ex <- v == "FAIL" & d$reference %in% c("gsDesign", "gsDesign2") &
    ad <= tol_explained & as.vector(rpact_pass[d$bound_id])
  v[ex] <- "EXPLAINED"
  v
}
res$abs_diff <- abs(res$fastsurvival - res$reference_value)
res$verdict <- verdict(res)
res$explained_id <- ifelse(res$verdict == "EXPLAINED", "E5", "")
rp_rows <- res[res$reference == "rpact", ]
res$abs_diff_rpact <- rp_rows$abs_diff[match(res$bound_id, rp_rows$bound_id)]

# Self-check
changed <- verdict(res, shift = 1e-4)
keep <- res$reference != "rpact"
without_rpact <- verdict(res[keep, ])
self_check <- c(
  some_pass = any(res$verdict == "PASS"),
  shifted_fail = all(changed[res$verdict %in% c("PASS", "EXPLAINED")] == "FAIL"),
  explained_needs_rpact = all(without_rpact[res$verdict[keep] == "EXPLAINED"] == "FAIL"))
self_check_ok <- all(self_check)

utils::write.csv(res, file.path(res_dir, "validate_bounds_results.csv"),
                 row.names = FALSE)
ver <- function(p) {
  if (has(p)) as.character(utils::packageVersion(p)) else "not installed"
}
tab <- table(res$reference, res$verdict)
md <- c(
  "# Validation of gsbound_fast()",
  "",
  sprintf("Generated by inst/validation/validate_bounds.R on %s with %s.",
          format(Sys.time(), "%Y-%m-%d %H:%M %Z"), R.version.string),
  "",
  sprintf(paste("Versions: FastSurvival %s, DesignComplexSurvival %s, gsDesign %s, rpact %s,",
                "lrstat %s, gsDesign2 %s, TrialSimulator %s."),
          ver("FastSurvival"), ver("DesignComplexSurvival"), ver("gsDesign"),
          ver("rpact"), ver("lrstat"), ver("gsDesign2"), ver("TrialSimulator")),
  "",
  "| Reference | PASS | EXPLAINED | FAIL | INFO |",
  "|---|---|---|---|---|",
  vapply(rownames(tab), function(r) {
    g <- function(v) if (v %in% colnames(tab)) tab[r, v] else 0L
    sprintf("| %s | %d | %d | %d | %d |", r, g("PASS"), g("EXPLAINED"), g("FAIL"),
            g("INFO"))
  }, character(1)),
  "",
  unname(vapply(c("rpact", "lrstat", "gsDesign", "gsDesign2"), function(p) {
    sprintf("Largest absolute difference against %s: %.2e.", p,
            suppressWarnings(max(res$abs_diff[res$reference == p], na.rm = TRUE)))
  }, character(1))),
  sprintf(paste("Largest absolute difference against ms_power() of DesignComplexSurvival",
                "(futility bounds on the hazard ratio scale): %.2e."),
          suppressWarnings(max(res$abs_diff[grepl("_HR_", res$design)], na.rm = TRUE))),
  sprintf(paste("Bounds at the observed information (designs OBS_): largest absolute",
                "difference %.2e for gsbound_fast() and %.2e for the C++ code of",
                "graphtest_fast(info.type = \"observed\") (designs OBS_*_cpp); against",
                "TrialSimulator %.2e; %d %s after all of alpha was spent %s the",
                "bound Inf in both. The cumulative alpha given to the references",
                "was computed %s."),
          suppressWarnings(max(res$abs_diff[grepl("^OBS_", res$design) &
                                              !grepl("_cpp$", res$design)], na.rm = TRUE)),
          suppressWarnings(max(res$abs_diff[grepl("^OBS_.*_cpp$", res$design)],
                               na.rm = TRUE)),
          suppressWarnings(max(res$abs_diff[res$reference == "TrialSimulator"],
                               na.rm = TRUE)),
          n_obs_inf, if (n_obs_inf == 1L) "look" else "looks",
          if (n_obs_inf == 1L) "has" else "have",
          if (has("gsDesign")) {
            "by the spending functions of gsDesign"
          } else {
            "by gsspend_fast() (gsDesign is not installed)"
          }),
  "",
  if (any(res$verdict == "EXPLAINED")) {
    ex <- res[res$verdict == "EXPLAINED", ]
    c(sprintf("Comparisons EXPLAINED (%s of inst/validation/explained.csv): %s",
              explained$id, explained$reason),
      "",
      "| Design | Reference | Look | Difference | Difference from rpact |",
      "|---|---|---|---|---|",
      sprintf("| %s | %s | %d | %.2e | %.2e |", ex$design, ex$reference, ex$look,
              ex$abs_diff, ex$abs_diff_rpact),
      "")
  },
  sprintf(paste("Self-check: at least one comparison PASS: %s; with the bounds",
                "increased by 1e-4, every comparison PASS or EXPLAINED is FAIL: %s;",
                "without rpact, every comparison EXPLAINED is FAIL: %s. Overall: %s."),
          self_check[["some_pass"]], self_check[["shifted_fail"]],
          self_check[["explained_needs_rpact"]], if (self_check_ok) "OK" else "FAILED")
)
writeLines(md, file.path(res_dir, "validate_bounds_summary.md"))
message(paste(md, collapse = "\n"))
if (!self_check_ok) stop("The self-check of validate_bounds.R failed.", call. = FALSE)
if (any(res$verdict == "FAIL")) {
  stop(sum(res$verdict == "FAIL"), " comparisons failed; see ",
       file.path(res_dir, "validate_bounds_results.csv"), call. = FALSE)
}
