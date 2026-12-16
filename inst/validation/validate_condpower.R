# Validation of the conditional power of condpower_fast() (FastSurvival
# 2.1.0) against gsDesign::gsCP() and DesignComplexSurvival::ms_cond_power().
#
# Run from the package root with the version to be validated installed (for
# example after devtools::install()) or loaded with devtools::load_all():
#   source("inst/validation/validate_condpower.R")
# The run takes less than a minute. It writes to inst/validation/results/:
#   validate_condpower_results.csv  one row per compared value
#   validate_condpower_summary.md   summary, generated from the results
#
# 1. gsCP() (source "gsCP"): three designs, every interim look, the
#    statistic z in -1, 0, 1 and 2 at the look (below its efficacy bound),
#    and under = "null", "trend" and "hr" (hazard ratio 0.7, allocation 1:1,
#    that is theta = 0, z / sqrt(d_j) and -log(0.7) / 2 per event). The
#    conditional power of condpower_fast() is compared with the sum of
#    gsCP()$upper$prob for the design of gsProbability() with the events and
#    bounds (futility bounds below -20 set to -20, as gsDesign needs finite
#    bounds); cond_power_nonbinding with the futility bounds of the interim
#    looks at -20. PASS when the absolute difference is at most 1e-5 (the
#    criterion of DesignComplexSurvival for the same comparison).
#      G1  looks at 100, 200 and 300 events, O'Brien-Fleming type efficacy
#          bounds, no futility bounds
#      G2  looks at 60, 90 and 120 events, Pocock type efficacy bounds,
#          fixed futility bounds 0 and 0.5
#      G3  looks at 80, 160, 240, 320 and 400 events, Hwang-Shih-DeCani
#          efficacy bounds (gamma -4) and futility bounds by beta spending
#          (Hwang-Shih-DeCani, gamma -2, beta 0.1, under the hazard ratio 0.7)
# 2. ms_cond_power() (source "ms_cond_power"): the design of the example of
#    ?ms_cond_power with three looks (exponential survival with median 12
#    months in the control group, hazard ratio 0.7, accrual of 20 patients
#    per month, 400 patients, looks at 100, 200 and 300 expected OS events),
#    with Hwang-Shih-DeCani efficacy bounds (gamma -4) and non-binding
#    futility bounds by beta spending, both interim looks and z in 0.5, 1.2
#    and 2. "trend" and "hr" (hazard ratio 0.7) against condpower_fast()
#    with the expected events, the allocation and the bounds of the design
#    (PASS within 1e-6: the grid with r = 18 against the Miwa integration);
#    "design" and "null" against condpower_fast(under = "mean") with the
#    mean and covariance of the design (x$mean, x$sigma) and with mean 0 and
#    x$sigma_null, which use the same code as ms_cond_power() (PASS within
#    1e-12).
# A package that is not installed is reported as INFO.
#
# Self-check: (1) at least one comparison is PASS; (2) with the conditional
# powers of condpower_fast() increased by 1e-4, every comparison that was
# PASS is FAIL.

if (!"FastSurvival" %in% loadedNamespaces()) library(FastSurvival)
stopifnot(exists("condpower_fast", envir = asNamespace("FastSurvival")))

res_dir <- file.path("inst", "validation", "results")
dir.create(res_dir, showWarnings = FALSE, recursive = TRUE)
has <- function(pkg) requireNamespace(pkg, quietly = TRUE)

rows <- list()
add <- function(source, design, look, z, under, quantity, fs, ref, criterion) {
  rows[[length(rows) + 1L]] <<- data.frame(
    source = source, design = design, look = as.integer(look), z = z, under = under,
    quantity = quantity, fastsurvival = fs,
    reference_value = if (is.null(ref)) NA_real_ else ref, criterion = criterion,
    stringsAsFactors = FALSE)
}

# One row per statistic z at the interim look 'look' (benefit-positive scale,
# direction = "upper"); the statistics of the other looks are missing.
cp_input <- function(events, look, z) {
  k <- length(events)
  data.frame(sim = rep(seq_along(z), each = k), look = rep(seq_len(k), length(z)),
             look.value = rep(events, length(z)), n.event = rep(events, length(z)),
             z = as.vector(vapply(z, function(v) {
               out <- rep(NA_real_, k)
               out[look] <- v
               out
             }, numeric(k))))
}

# 1. gsCP()
designs <- list(
  G1 = list(events = c(100, 200, 300),
            bounds = gsbound_fast(c(100, 200, 300) / 300)),
  G2 = list(events = c(60, 90, 120),
            bounds = gsbound_fast(c(60, 90, 120) / 120, sf.eff = "Pocock",
                                  futility = "fixed", fut.bound = c(0, 0.5))),
  G3 = list(events = c(80, 160, 240, 320, 400),
            bounds = gsbound_fast(c(80, 160, 240, 320, 400) / 400, sf.eff = "HSD",
                                  param.eff = -4, futility = "beta", sf.fut = "HSD",
                                  param.fut = -2, beta = 0.1,
                                  mean = -log(0.7) / 2 * sqrt(c(80, 160, 240, 320, 400)))))
zs <- c(-1, 0, 1, 2)
hr <- 0.7
for (nm in names(designs)) {
  ev <- designs[[nm]]$events
  b <- designs[[nm]]$bounds
  k_max <- length(ev)
  for (look in seq_len(k_max - 1L)) {
    stopifnot(all(zs < b$upper[look]))
    dat <- cp_input(ev, look, zs)
    for (u in c("null", "trend", "hr")) {
      fs <- condpower_fast(dat, look, b, under = u, hr = if (u == "hr") hr else NULL,
                           col = "z", direction = "upper")
      for (j in seq_along(zs)) {
        ref_b <- NULL
        ref_nb <- NULL
        if (has("gsDesign")) {
          theta <- switch(u, null = 0, trend = zs[j] / sqrt(ev[look]), hr = -log(hr) / 2)
          g_b <- gsDesign::gsProbability(k = k_max, theta = 0, n.I = ev,
                                         a = pmax(b$lower, -20), b = b$upper)
          g_nb <- gsDesign::gsProbability(k = k_max, theta = 0, n.I = ev,
                                          a = c(rep(-20, k_max - 1L), b$upper[k_max]),
                                          b = b$upper)
          ref_b <- sum(gsDesign::gsCP(g_b, theta = theta, i = look, zi = zs[j])$upper$prob)
          ref_nb <- sum(gsDesign::gsCP(g_nb, theta = theta, i = look, zi = zs[j])$upper$prob)
        }
        add("gsCP", nm, look, zs[j], u, "cond_power", fs$cond.power[j], ref_b, "abs:1e-5")
        add("gsCP", nm, look, zs[j], u, "cond_power_nonbinding",
            fs$cond.power.nonbinding[j], ref_nb, "abs:1e-5")
      }
    }
  }
}

# 2. ms_cond_power()
dcs <- has("DesignComplexSurvival")
if (dcs) {
  ctl <- DesignComplexSurvival::ms_model(death = log(2) / 12)
  trt <- DesignComplexSurvival::ms_model(death = 0.7 * log(2) / 12)
  scn <- DesignComplexSurvival::ms_scenario(ctl, trt,
                                            accrual = DesignComplexSurvival::ms_accrual(rate = 20))
  des <- DesignComplexSurvival::ms_power(
    scn, n = 400, looks = DesignComplexSurvival::ms_looks("os", fraction = c(1, 2, 3) / 3),
    test = DesignComplexSurvival::ms_test(sf_eff = "HSD", param_eff = -4, futility = "beta",
                                          sf_fut = "HSD", param_fut = -2, beta = 0.1,
                                          binding = FALSE),
    events = 300)
  lk <- des$looks
  bd <- data.frame(upper = lk$z_upper, lower = lk$z_lower)
  k_max <- nrow(lk)
}
for (look in 1:2) {
  for (zv in c(0.5, 1.2, 2)) {
    for (u in c("trend", "hr", "design", "null")) {
      fs <- NULL
      ref <- NULL
      if (dcs) {
        x <- DesignComplexSurvival::ms_cond_power(des, look, zv, under = u,
                                                  hr = if (u == "hr") hr else NULL)
        ref <- c(x$cond_power, x$cond_power_nonbinding)
        dat <- cp_input(lk$events, look, zv)
        fs <- switch(u,
          trend = condpower_fast(dat, look, bd, under = "trend", alloc = des$scenario$prob,
                                 col = "z", direction = "upper"),
          hr = condpower_fast(dat, look, bd, under = "hr", hr = hr,
                              alloc = des$scenario$prob, col = "z", direction = "upper"),
          design = condpower_fast(dat, look, bd, under = "mean", mean = des$mean,
                                  sigma = des$sigma, col = "z", direction = "upper"),
          null = condpower_fast(dat, look, bd, under = "mean", mean = rep(0, k_max),
                                sigma = des$sigma_null, col = "z", direction = "upper"))
        fs <- c(fs$cond.power, fs$cond.power.nonbinding)
      }
      crit <- if (u %in% c("trend", "hr")) "abs:1e-6" else "abs:1e-12"
      add("ms_cond_power", "M1", look, zv, u, "cond_power",
          if (is.null(fs)) NA_real_ else fs[1], if (is.null(ref)) NULL else ref[1], crit)
      add("ms_cond_power", "M1", look, zv, u, "cond_power_nonbinding",
          if (is.null(fs)) NA_real_ else fs[2], if (is.null(ref)) NULL else ref[2], crit)
    }
  }
}

res <- do.call(rbind, rows)
tol_of <- function(criterion) as.numeric(sub("^abs:", "", criterion))
verdict <- function(d, shift = 0) {
  ad <- abs(d$fastsurvival + shift - d$reference_value)
  ifelse(is.na(d$reference_value) | is.na(d$fastsurvival), "INFO",
         ifelse(ad <= tol_of(d$criterion), "PASS", "FAIL"))
}
res$abs_diff <- abs(res$fastsurvival - res$reference_value)
res$verdict <- verdict(res)
changed <- verdict(res, shift = 1e-4)
self_check <- c(some_pass = any(res$verdict == "PASS"),
                shifted_fail = all(changed[res$verdict == "PASS"] == "FAIL"))
self_check_ok <- all(self_check)

utils::write.csv(res, file.path(res_dir, "validate_condpower_results.csv"),
                 row.names = FALSE)
ver <- function(p) {
  if (has(p)) as.character(utils::packageVersion(p)) else "not installed"
}
tab <- table(paste(res$source, res$under), res$verdict)
md <- c(
  "# Validation of condpower_fast()",
  "",
  sprintf("Generated by inst/validation/validate_condpower.R on %s with %s.",
          format(Sys.time(), "%Y-%m-%d %H:%M %Z"), R.version.string),
  "",
  sprintf("Versions: FastSurvival %s, gsDesign %s, DesignComplexSurvival %s.",
          ver("FastSurvival"), ver("gsDesign"), ver("DesignComplexSurvival")),
  "",
  "| Reference and distribution | PASS | FAIL | INFO |",
  "|---|---|---|---|",
  vapply(rownames(tab), function(r) {
    g <- function(v) if (v %in% colnames(tab)) tab[r, v] else 0L
    sprintf("| %s | %d | %d | %d |", r, g("PASS"), g("FAIL"), g("INFO"))
  }, character(1)),
  "",
  unname(vapply(sort(unique(paste(res$source, res$under))), function(s) {
    sprintf("Largest absolute difference, %s: %.2e.", s,
            suppressWarnings(max(res$abs_diff[paste(res$source, res$under) == s],
                                 na.rm = TRUE)))
  }, character(1))),
  "",
  sprintf(paste("Self-check: at least one comparison PASS: %s; with the conditional powers",
                "increased by 1e-4, every comparison PASS is FAIL: %s. Overall: %s."),
          self_check[["some_pass"]], self_check[["shifted_fail"]],
          if (self_check_ok) "OK" else "FAILED")
)
writeLines(md, file.path(res_dir, "validate_condpower_summary.md"))
message(paste(md, collapse = "\n"))
if (!self_check_ok) stop("The self-check of validate_condpower.R failed.", call. = FALSE)
if (any(res$verdict == "FAIL")) {
  stop(sum(res$verdict == "FAIL"), " comparisons failed; see ",
       file.path(res_dir, "validate_condpower_results.csv"), call. = FALSE)
}
