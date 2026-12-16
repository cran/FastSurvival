## ----setup, include = FALSE---------------------------------------------------
knitr::opts_chunk$set(
  collapse = TRUE,
  comment = "#>",
  fig.width = 6,
  fig.height = 4,
  fig.align = "center"
)
has_dcs <- requireNamespace("DesignComplexSurvival", quietly = TRUE) &&
  utils::packageVersion("DesignComplexSurvival") >= "0.4.0"

## ----load---------------------------------------------------------------------
library(FastSurvival)

## ----graphs-------------------------------------------------------------------
alpha <- 0.025
holm <- graph_fast(rep(1 / 3, 3), matrix(0.5, 3, 3) - diag(0.5, 3))
fixed_sequence <- graph_fast(c(1, 0, 0),
                             rbind(c(0, 1, 0), c(0, 0, 1), c(0, 0, 0)))
fallback <- graph_fast(c(0.5, 0.3, 0.2),
                       rbind(c(0, 1, 0), c(0, 0, 1), c(0, 0, 0)))
holm

## ----graph-plot, fig.width = 5, fig.height = 4--------------------------------
holm |> plot(alpha = alpha)

## ----design-------------------------------------------------------------------
l2 <- log(2)
fleischer <- function(median_pfs, median_os) {
  c(h01 = l2 / median_pfs - l2 / median_os, h02 = l2 / median_os)
}
ctl <- fleischer(4, 12)
trt <- fleischer(6, 16)
n_group <- 225
rate <- 25
pfs_looks <- c(180, 300)
os_final <- 220

sim_trials <- function(nsim, ctl, trt, seed) {
  simdata_fast(nsim = nsim, n = c(n_group, n_group),
               a.time = c(0, 2 * n_group / rate), a.rate = rate,
               h01.hazard = list(ctl[["h01"]], trt[["h01"]]),
               h02.hazard = list(ctl[["h02"]], trt[["h02"]]), seed = seed)
}

## ----analyze------------------------------------------------------------------
analyze_both <- function(d) {
  cut_pfs <- d |>
    cutoff_fast(event.looks = pfs_looks, tte.col = "e1_tte", event.col = "e1_event")
  cut_os <- d |>
    cutoff_fast(event.looks = os_final, tte.col = "e2_tte", event.col = "e2_event")
  list(PFS = d |>
         analysis_fast(control = 1, cutoff.looks = cut_pfs,
                       tte.col = "e1_tte", event.col = "e1_event"),
       OS = d |>
         analysis_fast(control = 1, cutoff.looks = cbind(cut_pfs[, 2], cut_os[, 1]),
                       tte.col = "e2_tte", event.col = "e2_event"))
}

nsim <- 5000
res <- sim_trials(nsim, ctl, trt, seed = 1) |> analyze_both()

## ----graphtest----------------------------------------------------------------
g2 <- graph_fast(c(PFS = 0.8, OS = 0.2), matrix(c(0, 1, 1, 0), 2))
os_events_2 <- mean(res$OS$n.event[res$OS$look == 1], na.rm = TRUE)
info2 <- list(pfs_looks / pfs_looks[2], c(os_events_2 / os_final, 1))
futility <- list(hypothesis = "PFS", bound = 0)

gt2 <- res |>
  graphtest_fast(g2, alpha = alpha, sf.eff = c("OF", "Pocock"),
                 info.frac = info2, futility = futility)
gt2
fs_p <- stats::setNames(gt2$summary$probability, gt2$summary$quantity)
fs_se <- stats::setNames(gt2$summary$se, gt2$summary$quantity)

## ----dcs, eval = has_dcs------------------------------------------------------
fl <- DesignComplexSurvival::ms_scenario(
  DesignComplexSurvival::ms_fleischer(4, 12), DesignComplexSurvival::ms_fleischer(6, 16),
  accrual = DesignComplexSurvival::ms_accrual(rate = rate))
fl_os_null <- DesignComplexSurvival::ms_scenario(
  DesignComplexSurvival::ms_fleischer(4, 12), DesignComplexSurvival::ms_fleischer(6, 12),
  accrual = DesignComplexSurvival::ms_accrual(rate = rate))
lk <- DesignComplexSurvival::ms_looks(c("pfs", "pfs", "os"),
                                      fraction = c(pfs_looks / pfs_looks[2], 1),
                                      test = list("pfs", c("pfs", "os"), "os"))
ts <- DesignComplexSurvival::ms_test(endpoints = c("pfs", "os"), sf_eff = c("OF", "Pocock"),
                                     mtp = "bonferroni", weights = c(0.8, 0.2),
                                     transition = c(1, 1), futility = "fixed", fut_bound = 0)
pw <- DesignComplexSurvival::ms_power(fl, n = 2 * n_group, looks = lk, test = ts,
                                      events = c(pfs = pfs_looks[2], os = os_final),
                                      null_scenarios = list(os = fl_os_null))

keys <- c("PFS", "OS", "all", "any", "futility")
dcs_p <- c(pw$power[c("pfs", "os", "both", "any")],
           sum(pw$looks$prob_lower[pw$looks$endpoint == "pfs"]))
cmp2 <- data.frame(
  quantity = c("Reject PFS", "Reject OS", "Reject both", "Reject at least one",
               "Stop for futility"),
  FastSurvival = unname(fs_p[keys]),
  se = unname(fs_se[keys]),
  DesignComplexSurvival = unname(dcs_p),
  z = unname((fs_p[keys] - dcs_p) / fs_se[keys])
)
knitr::kable(cmp2, digits = c(0, 4, 4, 4, 1))

## ----dcs-text, eval = has_dcs, echo = FALSE, results = "asis"-----------------
cat("The differences are at most ", format(round(max(abs(cmp2$z)), 1), nsmall = 1),
    " Monte Carlo standard errors of the simulation (column `z`). Besides the",
    " Monte Carlo error, they include the error of the normal approximation and",
    " the difference between the analysis times at the expected numbers of",
    " events and at the numbers of events of each trial.\n", sep = "")

## ----look-back----------------------------------------------------------------
gt2_lb <- res |>
  graphtest_fast(g2, alpha = alpha, sf.eff = c("OF", "Pocock"),
                 info.frac = info2, futility = futility, look.back = TRUE)
lb <- rbind(default = gt2$summary$probability, look.back = gt2_lb$summary$probability)
colnames(lb) <- gt2$summary$quantity
round(lb, 4)

## ----observed-----------------------------------------------------------------
gt2_obs <- res |>
  graphtest_fast(g2, alpha = alpha, sf.eff = c("OF", "Pocock"),
                 futility = futility, info.type = "observed",
                 info.max = c(PFS = pfs_looks[2], OS = os_final))
obs <- rbind(mean_events = gt2$summary$probability,
             observed_events = gt2_obs$summary$probability)
colnames(obs) <- gt2$summary$quantity
round(obs, 4)

## ----fwer---------------------------------------------------------------------
nsim0 <- 10000
null_global <- sim_trials(nsim0, ctl, ctl, seed = 2) |> analyze_both()
null_os <- sim_trials(nsim0, ctl, fleischer(6, 12), seed = 3) |> analyze_both()

reject_rate <- function(r, what, fut) {
  s <- graphtest_fast(r, g2, alpha = alpha, sf.eff = c("OF", "Pocock"),
                      info.frac = info2, futility = fut)$summary
  s$probability[s$quantity == what]
}
fwer <- data.frame(
  null_hypothesis = c("PFS and OS", "OS"),
  binding = c(reject_rate(null_global, "any", futility),
              reject_rate(null_os, "OS", futility)),
  non_binding = c(reject_rate(null_global, "any", NULL),
                  reject_rate(null_os, "OS", NULL))
)
fwer

## ----fwer-dcs, eval = has_dcs-------------------------------------------------
pw$fwer

## ----fwer-observed------------------------------------------------------------
reject_rate_obs <- function(r, what) {
  s <- graphtest_fast(r, g2, alpha = alpha, sf.eff = c("OF", "Pocock"),
                      info.type = "observed",
                      info.max = c(PFS = pfs_looks[2], OS = os_final))$summary
  s$probability[s$quantity == what]
}
c(PFS_and_OS = reject_rate_obs(null_global, "any"), OS = reject_rate_obs(null_os, "OS"))

## ----binding------------------------------------------------------------------
fut_bind <- c(futility, binding = TRUE)
gt2_b <- res |>
  graphtest_fast(g2, alpha = alpha, sf.eff = c("OF", "Pocock"),
                 info.frac = info2, futility = fut_bind)
pfs_bounds <- function(gt) {
  gt$bounds[gt$bounds$hypothesis == "PFS", c("level", "look", "upper")]
}
merge(pfs_bounds(gt2), pfs_bounds(gt2_b), by = c("level", "look"),
      suffixes = c(".non_binding", ".binding"))

## ----binding-prob-------------------------------------------------------------
prob_b <- rbind(non_binding = gt2$summary$probability, binding = gt2_b$summary$probability)
colnames(prob_b) <- gt2$summary$quantity
round(prob_b, 4)
c(PFS_and_OS = reject_rate(null_global, "any", fut_bind),
  OS = reject_rate(null_os, "OS", fut_bind))

## ----binding-dcs, eval = has_dcs----------------------------------------------
ts_b <- DesignComplexSurvival::ms_test(endpoints = c("pfs", "os"), sf_eff = c("OF", "Pocock"),
                                       mtp = "bonferroni", weights = c(0.8, 0.2),
                                       transition = c(1, 1), futility = "fixed",
                                       fut_bound = 0, binding = TRUE)
pw_b <- DesignComplexSurvival::ms_power(fl, n = 2 * n_group, looks = lk, test = ts_b,
                                        events = c(pfs = pfs_looks[2], os = os_final))
fs_pb <- stats::setNames(gt2_b$summary$probability, gt2_b$summary$quantity)[keys]
fs_seb <- stats::setNames(gt2_b$summary$se, gt2_b$summary$quantity)[keys]
dcs_pb <- c(pw_b$power[c("pfs", "os", "both", "any")],
            sum(pw_b$looks$prob_lower[pw_b$looks$endpoint == "pfs"]))
knitr::kable(data.frame(quantity = cmp2$quantity, FastSurvival = unname(fs_pb),
                        se = unname(fs_seb), DesignComplexSurvival = unname(dcs_pb),
                        z = unname((fs_pb - dcs_pb) / fs_seb)),
             digits = c(0, 4, 4, 4, 1))

## ----four-graph, fig.width = 5.5, fig.height = 4.5----------------------------
g4 <- graph_fast(c(0.5, 0.5, 0, 0),
                 rbind(c(0, 0, 1, 0), c(0, 0, 0, 1), c(0, 1, 0, 0), c(1, 0, 0, 0)),
                 names = c("PFS.2", "PFS.3", "OS.2", "OS.3"))
pos <- rbind(PFS.2 = c(0, 1), PFS.3 = c(1, 1), OS.2 = c(0, 0), OS.3 = c(1, 0))
g4 |> plot(alpha = alpha, layout = pos)

## ----four-data----------------------------------------------------------------
nsim3 <- 3000
d3 <- simdata_fast(nsim = nsim3, n = c(150, 150, 150), a.time = c(0, 18), a.rate = rate,
                   h01.hazard = list(ctl[["h01"]], trt[["h01"]], fleischer(5, 14)[["h01"]]),
                   h02.hazard = list(ctl[["h02"]], trt[["h02"]], fleischer(5, 14)[["h02"]]),
                   seed = 4)
cut3 <- d3 |>
  cutoff_fast(event.looks = c(240, 360), tte.col = "e1_tte", event.col = "e1_event")
pfs3 <- d3 |>
  pairwise_fast(control = 1, cutoff.looks = cut3, tte.col = "e1_tte", event.col = "e1_event")
os3 <- d3 |>
  pairwise_fast(control = 1, cutoff.looks = cut3, tte.col = "e2_tte", event.col = "e2_event")

## ----holm-arms----------------------------------------------------------------
pfs3 |>
  graphtest_fast(graph_fast(c("2" = 0.5, "3" = 0.5), matrix(c(0, 1, 1, 0), 2)))

## ----four-test, fig.width = 5.5, fig.height = 4.5-----------------------------
os_ev <- tapply(os3$n.event, list(os3$arm, os3$look), mean, na.rm = TRUE)
info4 <- list(c(240, 360) / 360, c(240, 360) / 360,
              os_ev["2", ] / os_ev["2", 2], os_ev["3", ] / os_ev["3", 2])
gt4 <- list(PFS = pfs3, OS = os3) |>
  graphtest_fast(g4, alpha = alpha, sf.eff = c("OF", "OF", "Pocock", "Pocock"),
                 info.frac = info4)
gt4$summary
gt4 |> plot(layout = pos)

