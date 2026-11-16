## ----setup, include = FALSE---------------------------------------------------
knitr::opts_chunk$set(
  collapse = TRUE,
  comment  = "#>"
)

## ----load-pkg-----------------------------------------------------------------
library(FastSurvival)

## ----chain--------------------------------------------------------------------
oc <- simdata_fast(nsim = 1000, n = c(150, 150), a.time = c(0, 12),
                   a.rate = 300 / 12, e.median = list(12, 18),
                   d.hazard = 0.01, seed = 1) |>
  analysis_fast(control = 1, event.looks = c(120, 180), side = 1) |>
  simsummary_fast(p.col = "logrank.p", alpha = c(0.003, 0.024))
oc

## ----chain-plot, fig.width = 6, fig.height = 4.5------------------------------
oc |> plot(xaxis = "events")

## ----rule---------------------------------------------------------------------
sims <- simdata_fast(nsim = 1000, n = c(150, 150), a.time = c(0, 12),
                     a.rate = 300 / 12, e.median = list(12, 18),
                     d.hazard = 0.01, seed = 1)

oc_rule <- sims |>
  analysis_fast(control = 1, side = 1,
                cutoff.looks = \(x) cutoff_fast(x, event.looks = c(120, 180),
                                                max.time = c(18, 30))) |>
  simsummary_fast(p.col = "logrank.p", alpha = c(0.003, 0.024))
oc_rule

## ----two-stats----------------------------------------------------------------
res <- sims |>
  analysis_fast(control = 1, event.looks = c(120, 180), side = 1,
                stat = c("logrank", "rmst"), tau = 12)

oc_lr   <- res |> simsummary_fast(p.col = "logrank.p",
                                  alpha = c(0.003, 0.024))
oc_rmst <- res |> simsummary_fast(p.col = "rmst.p", alpha = c(0.003, 0.024))

c(log_rank = oc_lr$cum.reject[oc_lr$look == "overall"],
  RMST     = oc_rmst$cum.reject[oc_rmst$look == "overall"])

## ----same-as-chain------------------------------------------------------------
all.equal(oc_lr$cum.reject, oc$cum.reject)

## ----one-trial, fig.width = 7, fig.height = 5---------------------------------
one <- sims |> subset(sim == 1)

one |> coxph_fast(Surv(tte, event) ~ group, side = 1) |> as.data.frame()

one |> kmcurve_fast(Surv(tte, event) ~ group) |> plot(risk_table = TRUE)

## ----ids-data-----------------------------------------------------------------
pfs_cut <- \(x) cutoff_fast(x, event.looks = 380, tte.col = "e1_tte",
                            event.col = "e1_event")
os_cut  <- \(x) cutoff_fast(x, event.looks = 350, tte.col = "e2_tte",
                            event.col = "e2_event")

ids <- simdata_fast(nsim = 1000, n = c(300, 300), a.time = c(0, 18),
                    a.rate = 600 / 18, h01.median = list(8, 12),
                    h02.median = list(30, 36), h12.median = list(12, 12),
                    d.hazard = -log(1 - 0.05) / 12, seed = 20261007)

## ----ids-all------------------------------------------------------------------
ids |>
  switch_fast(group = 1, when = "later", cutoff = pfs_cut,
              aft.factor = 1.3) |>
  analysis_fast(control = 1, side = 1, cutoff.looks = os_cut,
                tte.col = "e2_tte", event.col = "e2_event") |>
  simsummary_fast(p.col = "logrank.p", alpha = 0.025)

## ----ids-gated----------------------------------------------------------------
pfs <- ids |>
  analysis_fast(control = 1, side = 1, cutoff.looks = pfs_cut,
                tte.col = "e1_tte", event.col = "e1_event")
pfs_pos <- (pfs$reached & pfs$logrank.p <= 0.025) %in% TRUE

ids |>
  switch_fast(group = 1, when = "later", cutoff = pfs_cut, sims = pfs_pos,
              aft.factor = 1.3) |>
  analysis_fast(control = 1, side = 1, cutoff.looks = os_cut,
                tte.col = "e2_tte", event.col = "e2_event") |>
  simsummary_fast(p.col = "logrank.p", alpha = 0.025)

## ----ids-rules----------------------------------------------------------------
simdata_fast(nsim = 1000, n = c(300, 300), a.time = c(0, 18),
             a.rate = 600 / 18, h01.median = list(8, 12),
             h02.median = list(30, 36), h12.median = list(12, 12),
             switch.prop = list(0.3, 0), h12.switch.median = 18,
             d.hazard = -log(1 - 0.05) / 12, seed = 20261007) |>
  analysis_fast(control = 1, side = 1, cutoff.looks = os_cut,
                tte.col = "e2_tte", event.col = "e2_event") |>
  simsummary_fast(p.col = "logrank.p", alpha = 0.025)

## ----multi-arm----------------------------------------------------------------
simdata_fast(nsim = 1000, n = c(150, 150, 150), a.time = c(0, 12),
             a.rate = 450 / 12, e.median = list(12, 16, 20), seed = 2) |>
  pairwise_fast(control = 1, event.looks = 200, primary = 3, side = 1,
                adjust = "bonferroni") |>
  simsummary_fast(p.col = "p.adj", alpha = 0.025)

## ----batches------------------------------------------------------------------
run_batch <- function(b, nsim = 250) {
  res_b <- simdata_fast(nsim = nsim, n = c(150, 150), a.time = c(0, 12),
                        a.rate = 300 / 12, e.median = list(12, 18),
                        d.hazard = 0.01, seed = 2026, stream = b) |>
    analysis_fast(control = 1, event.looks = c(120, 180), side = 1)
  res_b$sim <- res_b$sim + (b - 1) * nsim
  res_b
}

oc_batch <- do.call(rbind, lapply(1:4, run_batch)) |>
  simsummary_fast(p.col = "logrank.p", alpha = c(0.003, 0.024))
oc_batch

