## ----setup, include = FALSE---------------------------------------------------
knitr::opts_chunk$set(
  collapse = TRUE,
  comment = "#>",
  fig.width = 6,
  fig.height = 4,
  fig.align = "center"
)

## ----load---------------------------------------------------------------------
library(FastSurvival)

## ----bounds-------------------------------------------------------------------
alpha <- 0.025
b <- gsbound_fast(c(0.5, 1), alpha = alpha)
b

## ----ssr-functions------------------------------------------------------------
interim_events <- 100
planned_events <- 200

gen2 <- function(nsim, hr, seed) {
  simdata_fast(nsim = nsim, n = c(150, 150), a.time = c(0, 20), a.rate = 15,
               e.median = list(12, 12 / hr), seed = seed, adaptable = TRUE)
}

run_rules <- function(d) {
  cut1 <- d |> cutoff_fast(event.looks = interim_events)
  cp <- d |>
    analysis_fast(control = 1, cutoff.looks = cut1) |>
    condpower_fast(look = 1, bounds = b, events = planned_events)
  open <- cp$crossed != "efficacy" & !is.na(cp$z)
  promising <- open & cp$cond.power >= 0.36 & cp$cond.power < 0.8
  promising[is.na(promising)] <- FALSE
  early <- open & cp$z >= 1.5
  d_p <- d |> adapt_fast(cutoff = ifelse(promising, cut1[, 1], NA), n = 450)
  looks_p <- cbind(interim_events, ifelse(promising, 300, planned_events))
  looks_e <- cbind(interim_events, ifelse(early, 110, planned_events))
  list(promising = promising, early = early,
       planned = d |> analysis_fast(control = 1,
                                    event.looks = c(interim_events, planned_events)),
       zone = d_p |> analysis_fast(control = 1,
                                   cutoff.looks = cutoff_fast(d_p, event.looks = looks_p)),
       early_final = d |> analysis_fast(control = 1,
                                        cutoff.looks = cutoff_fast(d, event.looks = looks_e)))
}

reject_conventional <- function(r) {
  s <- r |> simsummary_fast(eff.col = "logrank.z", efficacy = -b$upper,
                            direction = "lower")
  s[s$look == "overall", "cum.reject"]
}
reject_combination <- function(r) {
  combtest_fast(r, bounds = b)$summary$probability[1]
}
rule_table <- function(x) {
  data.frame(
    design = c("As planned", "Promising zone", "Early final analysis"),
    changed = c(0, mean(x$promising), mean(x$early)),
    conventional = c(reject_conventional(x$planned), reject_conventional(x$zone),
                     reject_conventional(x$early_final)),
    combination = c(reject_combination(x$planned), reject_combination(x$zone),
                    reject_combination(x$early_final))
  )
}

## ----ssr-null-----------------------------------------------------------------
nsim0 <- 5000
ssr0 <- rule_table(run_rules(gen2(nsim0, hr = 1, seed = 11)))
ssr0

## ----ssr-alt------------------------------------------------------------------
nsim1 <- 2000
ssr1 <- run_rules(gen2(nsim1, hr = 0.75, seed = 12))
power1 <- rule_table(ssr1)[1:2, ]
power1$mean_n <- c(300, 300 + 150 * mean(ssr1$promising))
power1

## ----select-functions---------------------------------------------------------
gen4 <- function(nsim, hr, seed) {
  simdata_fast(nsim = nsim, n = rep(120, 4), a.time = c(0, 24), a.rate = 20,
               e.median = as.list(12 / c(1, hr)), seed = seed, adaptable = TRUE)
}
interim_cut <- function(x) cutoff_fast(x, event.looks = 100)
select_best <- function(x, cut) {
  r1 <- pairwise_fast(x, control = 1, cutoff.looks = cut)
  z <- matrix(NA_real_, nrow(cut), 3)
  z[cbind(r1$sim, r1$arm - 1)] <- -r1$logrank.z
  best <- max.col(z, ties.method = "first")
  cbind(TRUE, outer(best, 1:3, "=="))
}
final_looks_for <- function(keep) {
  function(x) {
    cbind(interim_cut(x),
          cutoff_fast(x, event.looks = 200, event.subset = keep[cbind(x$sim, x$group)]))
  }
}

## ----select-alt---------------------------------------------------------------
nsim_sel <- 2000
d_sel <- gen4(nsim_sel, hr = c(0.85, 0.75, 0.65), seed = 21)
keep <- select_best(d_sel, interim_cut(d_sel))
res_sel <- d_sel |>
  adapt_fast(cutoff = interim_cut, arms = select_best, n = 480) |>
  pairwise_fast(control = 1, cutoff.looks = final_looks_for(keep))
colMeans(keep[, -1])

## ----select-closed------------------------------------------------------------
closed <- function(r, keep, test) {
  combtest_fast(r, bounds = b, selected = unname(keep[, -1]), intersection = test)$summary
}
tests <- c("bonferroni", "simes", "dunnett")
power_sel <- sapply(tests, function(tt) {
  s <- closed(res_sel, keep, tt)
  stats::setNames(s$probability, s$quantity)
})
round(power_sel, 4)

## ----select-holm--------------------------------------------------------------
holm3 <- graph_fast(c("2" = 1 / 3, "3" = 1 / 3, "4" = 1 / 3),
                    matrix(0.5, 3, 3) - diag(0.5, 3))
d_sel |>
  adapt_fast(cutoff = interim_cut, arms = select_best, n = 480) |>
  pairwise_fast(control = 1, cutoff.looks = final_looks_for(keep)) |>
  combtest_fast(weights = c(1, 1)) |>
  graphtest_fast(holm3)

## ----select-null--------------------------------------------------------------
nsim_sel0 <- 3000
d_sel0 <- gen4(nsim_sel0, hr = c(1, 1, 1), seed = 22)
keep0 <- select_best(d_sel0, interim_cut(d_sel0))
res_sel0 <- d_sel0 |>
  adapt_fast(cutoff = interim_cut(d_sel0), arms = keep0, n = 480) |>
  pairwise_fast(control = 1, cutoff.looks = final_looks_for(keep0))

sel_arm <- max.col(keep0[, -1]) + 1
s <- res_sel0[res_sel0$arm == sel_arm[res_sel0$sim], ]
crossed <- -s$logrank.z >= b$upper[s$look]
fwer_sel <- c(
  dunnett = with(closed(res_sel0, keep0, "dunnett"), probability[quantity == "any"]),
  selected_alone = mean(tapply(crossed, s$sim, any, na.rm = TRUE))
)
fwer_sel

## ----select-fisher------------------------------------------------------------
bf <- gsbound_fast(c(0.5, 1), alpha = alpha, sf.eff = "Pocock")
fisher_sel <- combtest_fast(res_sel, bounds = bf, selected = unname(keep[, -1]),
                            intersection = "dunnett", combination = "fisher")
fisher_sel
fisher0 <- combtest_fast(res_sel0, bounds = bf, selected = unname(keep0[, -1]),
                         intersection = "dunnett", combination = "fisher")
fisher0$summary

## ----enrich-------------------------------------------------------------------
nsim_e <- 2000
d_e <- simdata_fast(nsim = nsim_e, n = c(200, 200), a.time = c(0, 40), a.rate = 10,
                    e.median = list(12, list(12, 18)), prevalence = c(0.5, 0.5),
                    seed = 31, adaptable = TRUE)
cut_e <- d_e |> cutoff_fast(event.looks = 100)
r_e1 <- d_e |> analysis_fast(control = 1, cutoff.looks = cut_e, by.subgroup = TRUE)
neg <- r_e1[r_e1$population == "subgroup_1", ]
enrich <- (-neg$logrank.z[order(neg$sim)]) < 0
enrich[is.na(enrich)] <- FALSE
a_e <- d_e |>
  adapt_fast(cutoff = cut_e[, 1], cells = cbind(!enrich, TRUE),
             a.rate = ifelse(enrich, 5, NA))
counts <- table(enriched = factor(enrich[a_e$sim], c(FALSE, TRUE)),
                subgroup = a_e$subgroup, stage = a_e$stage)
n_trials <- as.vector(table(factor(enrich, c(FALSE, TRUE))))
ftable(round(sweep(counts, 1, n_trials, "/"), 1), row.vars = c("enriched", "subgroup"))

## ----enrich-test--------------------------------------------------------------
r_e <- a_e |>
  analysis_fast(control = 1, cutoff.looks = cbind(cut_e, cutoff_fast(a_e, event.looks = 200)),
                by.subgroup = TRUE)
combtest_fast(list(F = r_e[r_e$population == "overall", ],
                   S = r_e[r_e$population == "subgroup_2", ]),
              bounds = b, selected = cbind(F = !enrich, S = TRUE),
              intersection = "simes")

## ----later-patients, fig.width = 9, fig.height = 4.5--------------------------
l2 <- log(2)
d_x <- simdata_fast(nsim = 200, n = c(150, 150), a.time = c(0, 12), a.rate = 25,
                    h01.hazard = list(l2 / 4 - l2 / 12, l2 / 6 - l2 / 16),
                    h02.hazard = list(l2 / 12, l2 / 16), seed = 41, adaptable = TRUE)
a_x <- d_x |> adapt_fast(cutoff = 6, switch.prop = list(0.5, 0), h12.switch.median = 16)
states <- c("0" = "Progression-free", "1" = "Progressed",
            "1s" = "Progressed, switched", "2" = "Death")
op <- par(mfrow = c(1, 2))
statediagram_fast(a_x, stage = 0) |>
  plot(group = 1, labels = states[c("0", "1", "2")], main = "Enrolled by month 6")
statediagram_fast(a_x, stage = 1) |>
  plot(group = 1, labels = states, main = "Enrolled after month 6")
par(op)

