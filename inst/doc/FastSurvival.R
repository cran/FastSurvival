## ----setup, include = FALSE---------------------------------------------------
knitr::opts_chunk$set(
  collapse = TRUE,
  comment  = "#>"
)

## ----load-pkg-----------------------------------------------------------------
library(FastSurvival)

## ----quick, eval = requireNamespace("survival", quietly = TRUE)---------------
library(survival)

# Single-time-point Kaplan-Meier estimate
ord <- order(ovarian$futime)
survfit_fast(ovarian$futime[ord], ovarian$fustat[ord],
             t_eval = 500, conf.type = "log")

# Log-rank test
survdiff_fast(ovarian$futime, ovarian$fustat, ovarian$rx,
              control = 1, side = 1)

# Hazard ratio from the Cox model
coxph_fast(ovarian$futime, ovarian$fustat, ovarian$rx,
           control = 1, side = 1)

## ----formula, eval = requireNamespace("survival", quietly = TRUE)-------------
fit <- coxph_fast(Surv(futime, fustat) ~ rx, data = ovarian, side = 1)
as.data.frame(fit)
exp(confint(fit))

rmst_fast(Surv(futime, fustat) ~ rx, data = ovarian, tau = 500) |>
  as.data.frame()

## ----km-plot, eval = requireNamespace("survival", quietly = TRUE), fig.width = 7, fig.height = 5----
kmcurve_fast(Surv(futime, fustat) ~ rx, data = ovarian) |>
  plot(risk_table = TRUE, conf.style = "band")

## ----pipe, eval = requireNamespace("survival", quietly = TRUE)----------------
ovarian |> coxph_fast(Surv(futime, fustat) ~ rx, side = 1) |> as.data.frame()

simdata_fast(nsim = 200, n = c(150, 150), a.time = c(0, 12),
             a.rate = 300 / 12, e.median = list(12, 18),
             d.hazard = 0.01, seed = 1) |>
  analysis_fast(control = 1, side = 1,
                cutoff.looks = function(x)
                  cutoff_fast(x, event.looks = c(120, 180),
                              max.time = c(NA, 36))) |>
  simsummary_fast(p.col = "logrank.p", alpha = c(0.003, 0.024))

