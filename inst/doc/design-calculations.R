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

## ----scenarios----------------------------------------------------------------
alpha <- 0.025
l2 <- log(2)
h0 <- l2 / 12

## ----spend--------------------------------------------------------------------
t3 <- c(0.5, 0.75, 1)
spend <- cbind(OF = gsspend_fast(t3, alpha, "OF"),
               Pocock = gsspend_fast(t3, alpha, "Pocock"),
               HSD_minus4 = gsspend_fast(t3, alpha, "HSD", -4),
               power_3 = gsspend_fast(t3, alpha, "power", 3))
round(spend, 5)

## ----bounds-------------------------------------------------------------------
d_final <- 330
mu_a <- -log(0.7) * sqrt(t3 * d_final) / 2
corr3 <- sqrt(outer(t3, t3, pmin) / outer(t3, t3, pmax))
bnd <- gsbound_fast(t3, alpha = alpha, futility = "beta", sf.fut = "HSD",
                    param.fut = -2, mean = mu_a)
bnd
prob_a <- gsprob_fast(bnd$lower, bnd$upper, mean = mu_a, sigma = corr3)
prob_0 <- gsprob_fast(bnd$lower, bnd$upper, mean = 0, sigma = corr3)

## ----bounds-plot--------------------------------------------------------------
bnd |> plot()

## ----hp-----------------------------------------------------------------------
gsbound_fast(t3, alpha = alpha, sf.eff = "HP", param.eff = stats::pnorm(-3))

## ----bounds-dcs, eval = has_dcs-----------------------------------------------
bnd_dcs <- DesignComplexSurvival::gs_bounds(t3, alpha = alpha, futility = "beta",
                                            sf_fut = "HSD", param_fut = -2, mean = mu_a)
max(abs(c(bnd$upper - bnd_dcs$upper, bnd$lower - bnd_dcs$lower)))

## ----hr-futility--------------------------------------------------------------
bnd_hr <- gsbound_fast(t3, alpha = alpha, futility = "fixed", fut.bound = c(1, 1),
                       fut.scale = "hr", events = t3 * d_final)
bnd_hr

## ----hr-futility-plot---------------------------------------------------------
bnd_hr |> plot(scale = "hr")

## ----observed-----------------------------------------------------------------
obs <- gsbound_fast(info = c(205, 285, 393), info.max = 387)
obs

## ----observed-runs------------------------------------------------------------
rbind(planned = gsbound_fast(c(205, 285, 387) / 387, alpha = alpha)$upper,
      under_running = gsbound_fast(info = c(205, 285, 350), info.max = 387)$upper,
      over_running = gsbound_fast(info = c(205, 400, 450), info.max = 387)$upper)

## ----observed-wb--------------------------------------------------------------
rbind(planned = gsbound_fast(info = c(30, 60, 100), info.max = 100)$upper,
      over_running = gsbound_fast(info = c(30, 60, 120), info.max = 100)$upper,
      under_running = gsbound_fast(info = c(30, 60, 80), info.max = 100)$upper) |>
  round(3)

## ----observed-interim---------------------------------------------------------
gsbound_fast(info = c(205, 285), info.max = 387, final = FALSE)$upper
obs$upper[1:2]

## ----maxcombo-null------------------------------------------------------------
gen_b <- function(nsim, hr_late, seed) {
  simdata_fast(nsim = nsim, n = c(240, 240), a.time = c(0, 24), a.rate = 20,
               e.hazard = list(c(h0, h0), c(h0, hr_late * h0)), e.time = c(0, 3, Inf),
               seed = seed)
}
analyze_b <- function(d) {
  d |> analysis_fast(control = 1, event.looks = c(160, 320),
                     stat = c("logrank", "maxcombo"), mc.rho = c(0, 0),
                     mc.gamma = c(0, 1), side = 1)
}
nsim0 <- 5000
r0 <- gen_b(nsim0, hr_late = 1, seed = 51) |> analyze_b()
sb_mc <- r0 |> simbound_fast(col = "maxcombo.p", scale = "p")
sb_mc
gs2 <- gsbound_fast(c(0.5, 1), alpha = alpha)

## ----logrank-null-------------------------------------------------------------
rbind(simulation = simbound_fast(r0, col = "logrank.z")$upper, normal = gs2$upper)

## ----maxcombo-plot------------------------------------------------------------
sb_mc |> plot(scale = "p", events = c(160, 320))

## ----maxcombo-power-----------------------------------------------------------
nsim1 <- 2000
r1 <- gen_b(nsim1, hr_late = 0.65, seed = 52) |> analyze_b()
oc_lr <- r1 |> simsummary_fast(eff.col = "logrank.z", efficacy = -gs2$upper,
                               direction = "lower")
oc_mc <- r1 |> simsummary_fast(p.col = "maxcombo.p", alpha = sb_mc$nominal.p)
c(log_rank = oc_lr[oc_lr$look == "overall", "cum.reject"],
  max_combo = oc_mc[oc_mc$look == "overall", "cum.reject"])

## ----zmoments-----------------------------------------------------------------
zm <- r1 |> zmoments_fast()
data.frame(look = 1:2, mean = zm$mean, se = zm$se.mean,
           ph_0.65 = -log(0.65) * sqrt(c(160, 320)) / 2, sd = zm$sd)
c(correlation = zm$cor[1, 2], se = zm$se.cor[1, 2], independent = sqrt(0.5))

## ----futility-moments---------------------------------------------------------
fut_sim <- gsbound_fast(c(0.5, 1), alpha = alpha, futility = "beta", sf.fut = "HSD",
                        param.fut = -2, mean = zm$mean, sigma.alt = zm$sigma)
fut_ph <- gsbound_fast(c(0.5, 1), alpha = alpha, futility = "beta", sf.fut = "HSD",
                       param.fut = -2, mean = -log(0.65) * sqrt(c(160, 320)) / 2)
c(simulated_moments = fut_sim$lower[1], hazard_ratio_0.65 = fut_ph$lower[1])

## ----condpower----------------------------------------------------------------
cp_trend <- r1 |> condpower_fast(look = 1, bounds = gs2)
cp_hr <- r1 |> condpower_fast(look = 1, bounds = gs2, under = "hr", hr = 0.65)
cp_mean <- r1 |> condpower_fast(look = 1, bounds = gs2, under = "mean",
                                mean = zm$mean, sigma = zm$sigma)
go_on <- cp_trend$crossed != "efficacy" & !is.na(cp_trend$z)
z2 <- -r1$logrank.z[r1$look == 2][order(r1$sim[r1$look == 2])]
c(trend = mean(cp_trend$cond.power[go_on]),
  hazard_ratio_0.65 = mean(cp_hr$cond.power[go_on]),
  moments = mean(cp_mean$cond.power[go_on]),
  observed = mean(z2[go_on] >= gs2$upper[2], na.rm = TRUE))

## ----eventtime----------------------------------------------------------------
d_a <- simdata_fast(nsim = 2000, n = c(250, 250), a.time = c(0, 25), a.rate = 20,
                    e.hazard = list(h0, 0.7 * h0), seed = 61)
et <- d_a |> eventtime_fast(events = c(165, 330))
et

## ----eventtime-dcs, eval = has_dcs--------------------------------------------
scn_a <- DesignComplexSurvival::ms_scenario(
  DesignComplexSurvival::ms_model(death = h0),
  DesignComplexSurvival::ms_model(death = 0.7 * h0),
  accrual = DesignComplexSurvival::ms_accrual(rate = 20))
cbind(FastSurvival = et$time,
      DesignComplexSurvival = DesignComplexSurvival::ms_event_time(scn_a, n = 500,
                                                                   events = c(165, 330)))

## ----size-events--------------------------------------------------------------
gen_a <- function(nsim, n, seed) {
  list(nsim = nsim, n = c(n / 2, n / 2), a.time = c(0, n / 20), a.rate = 20,
       e.hazard = list(h0, 0.7 * h0), seed = seed)
}
sz_ev <- size_fast(gen_a(2000, 500, 71), looks = list(fraction = c(0.5, 1)),
                   power = 0.9)
sz_ev

## ----size-n-------------------------------------------------------------------
sz_n <- size_fast(gen_a(1000, 500, 72), looks = list(fraction = c(0.5, 1)),
                  power = 0.9, solve.for = "n", followup = 12)
sz_n

## ----size-dcs, eval = has_dcs-------------------------------------------------
lk_a <- DesignComplexSurvival::ms_looks("os", fraction = c(0.5, 1))
ts_a <- DesignComplexSurvival::ms_test()
dcs_ev <- DesignComplexSurvival::ms_size(scn_a, looks = lk_a, test = ts_a, power = 0.9,
                                         solve_for = "events", n = 500)$solution
dcs_n <- DesignComplexSurvival::ms_size(scn_a, looks = lk_a, test = ts_a, power = 0.9,
                                        solve_for = "n", followup = 12)$solution
data.frame(unknown = c("events", "n"),
           FastSurvival = c(sz_ev$solution, sz_n$solution),
           lower = c(sz_ev$interval[["lower"]], sz_n$interval[["lower"]]),
           upper = c(sz_ev$interval[["upper"]], sz_n$interval[["upper"]]),
           DesignComplexSurvival = c(dcs_ev, dcs_n))

## ----size-dcs-text, eval = has_dcs, echo = FALSE, results = "asis"------------
inside <- c(dcs_ev, dcs_n) >= c(sz_ev$interval[["lower"]], sz_n$interval[["lower"]]) &
  c(dcs_ev, dcs_n) <= c(sz_ev$interval[["upper"]], sz_n$interval[["upper"]])
cat("The solutions of `ms_size()` are ",
    if (all(inside)) "inside" else if (any(inside)) "partly inside" else "outside",
    " the intervals of `size_fast()`.\n", sep = "")

## ----size-width---------------------------------------------------------------
half_width <- function(sz) {
  cv <- sz$curve
  w <- unname(diff(sz$interval))
  near <- cv$value >= sz$interval[["lower"]] - w & cv$value <= sz$interval[["upper"]] + w
  slope <- unname(stats::coef(stats::lm(power ~ value, data = cv[near, ]))[2])
  c(slope = slope, se = sz$se, predicted = stats::qnorm(0.975) * sz$se / slope,
    observed = unname(diff(sz$interval)) / 2)
}
rbind(events = half_width(sz_ev), n = half_width(sz_n))

## ----size-plot----------------------------------------------------------------
plot(sz_ev)

## ----size-beta----------------------------------------------------------------
fut_beta <- function(binding) {
  list(futility = list(hypothesis = "H1", sf.fut = "OF", binding = binding))
}
sz_nb <- size_fast(gen_a(2000, 500, 73), looks = list(fraction = c(0.5, 1)),
                   power = 0.9, test = fut_beta(FALSE))
sz_b <- size_fast(gen_a(2000, 500, 73), looks = list(fraction = c(0.5, 1)),
                  power = 0.9, test = fut_beta(TRUE))
sz_b

## ----size-beta-dcs, eval = has_dcs--------------------------------------------
dcs_beta <- lapply(c(FALSE, TRUE), function(binding) {
  DesignComplexSurvival::ms_size(scn_a, looks = lk_a,
                                 test = DesignComplexSurvival::ms_test(futility = "beta",
                                                                       binding = binding),
                                 power = 0.9, solve_for = "events", n = 500)
})
data.frame(binding = c(FALSE, TRUE),
           events = c(sz_nb$solution, sz_b$solution),
           lower = c(sz_nb$interval[["lower"]], sz_b$interval[["lower"]]),
           upper = c(sz_nb$interval[["upper"]], sz_b$interval[["upper"]]),
           final_bound = c(sz_nb$bounds$upper[2], sz_b$bounds$upper[2]),
           futility = c(sz_nb$futility$lower[1], sz_b$futility$lower[1]),
           events_dcs = vapply(dcs_beta, function(d) d$solution, numeric(1)),
           futility_dcs = vapply(dcs_beta, function(d) d$looks$z_lower[1], numeric(1)))

## ----pwexp--------------------------------------------------------------------
pw <- pwexp_fast(time = c(6, 12), surv = list(c(0.8, 0.5), c(0.85, 0.6)))
pw

## ----dropout------------------------------------------------------------------
dr <- dropout_fast(time = c(12, 24), prob = c(0.05, 0.15))
dr

## ----helpers-check------------------------------------------------------------
d_h <- do.call(simdata_fast, c(list(nsim = 1, n = c(20000, 20000), a.time = c(0, 1),
                                    a.rate = 40000, seed = 81), pw, dr))
rbind(surv_6 = tapply(d_h$surv_time > 6, d_h$group, mean),
      surv_12 = tapply(d_h$surv_time > 12, d_h$group, mean),
      dropout_12 = tapply(d_h$dropout_time <= 12, d_h$group, mean),
      dropout_24 = tapply(d_h$dropout_time <= 24, d_h$group, mean))

## ----mixexp-------------------------------------------------------------------
mixexp_fast(prop = c(0.3, 0.7), median = c(10, 6))
mixexp_fast(prop = c(0.3, 0.7), median = c(10, NA), overall = 8)

