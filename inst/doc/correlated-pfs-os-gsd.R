## ----setup, include = FALSE---------------------------------------------------
knitr::opts_chunk$set(
  collapse = TRUE,
  comment = "#>",
  fig.width = 6.5,
  fig.height = 4.2,
  fig.align = "center"
)
library(FastSurvival)

## ----design-------------------------------------------------------------------
nsim <- 5000
seed <- 20260611

# Per-group sample sizes (group 1 = control, group 2 = treatment)
n_control <- 300
n_treat   <- 300
r_alloc   <- n_treat / n_control          # allocation ratio treatment:control

# Piecewise-uniform accrual: 20 per month, then 40 per month (600 enrolled by month 18)
a_time <- c(0, 6)
a_rate <- c(20, 40)

# Median PFS and OS by group, in months
mst_PFS_C <- 6
mst_PFS_T <- 9
mst_OS_C  <- 14
mst_OS_T  <- 18

# Exponential hazards implied by the medians
lam_PFS_C <- log(2) / mst_PFS_C
lam_PFS_T <- log(2) / mst_PFS_T
lam_OS_C  <- log(2) / mst_OS_C
lam_OS_T  <- log(2) / mst_OS_T

# Fleischer maximal-independence: PFS hazard = TTP hazard + OS hazard,
# so the latent TTP hazard is the PFS hazard minus the OS hazard.
lam_TTP_C <- lam_PFS_C - lam_OS_C
lam_TTP_T <- lam_PFS_T - lam_OS_T
stopifnot(lam_TTP_C > 0, lam_TTP_T > 0)

# Non-informative exponential dropout, 10 percent per year on the month scale
eta <- -log(1 - 0.10) / 12

# Event-driven looks (cumulative PFS event counts):
#   look 1 = futility, look 2 = efficacy interim, look 3 = efficacy final
d_PFS <- c(200, 300, 400)
L <- length(d_PFS)

# One-sided overall significance level
alpha_total <- 0.025

c(HR_PFS = lam_PFS_T / lam_PFS_C, HR_OS = lam_OS_T / lam_OS_C)

## ----generate-----------------------------------------------------------------
# A single call returns both correlated endpoints. e1 is PFS (the state-0 exit:
# progression or death), e2 is OS (the terminal event), and dropout_time is the
# shared non-informative dropout. The observed columns e1_tte / e1_event and
# e2_tte / e2_event are each already censored at the shared dropout time.
df <- simdata_fast(
  nsim       = nsim,
  n          = c(n_control, n_treat),
  a.time     = a_time,
  a.rate     = a_rate,
  h01.hazard = list(lam_TTP_C, lam_TTP_T),
  h02.hazard = list(lam_OS_C, lam_OS_T),
  d.hazard   = eta,
  seed       = seed
)

## ----diagram, fig.width = 9, fig.height = 4.5---------------------------------
op <- par(mfrow = c(1, 2))
statediagram_fast(list(n = c(n_control, n_treat),
                       h01.hazard = list(lam_TTP_C, lam_TTP_T),
                       h02.hazard = list(lam_OS_C, lam_OS_T),
                       d.hazard = eta)) |>
  plot(labels = c("0" = "Progression-free", "1" = "Progressed", "2" = "Death"))
par(op)

## ----pfs-analysis-------------------------------------------------------------
# Per-simulation calendar cutoffs A_l (rows = simulation, columns = look),
# triggered by the PFS events.
A_mat <- df |>
  cutoff_fast(event.looks = d_PFS, tte.col = "e1_tte", event.col = "e1_event")

pfs_res <- df |>
  analysis_fast(
    control      = 1,
    cutoff.looks = A_mat,
    stat         = "logrank",
    side         = 1,
    tte.col      = "e1_tte",
    event.col    = "e1_event"
  )

# With this sample size and these event targets the looks are reached in
# essentially every simulation; warn if any target is not reached.
if (!all(pfs_res$reached)) {
  warning("Some PFS event targets were not reached; increase n or lower d_PFS.")
}

# Standardized PFS log-rank statistics (natural sign: benefit is negative)
Z_PFS <- matrix(pfs_res$logrank.z, nrow = nsim, ncol = L, byrow = TRUE)

## ----os-analysis--------------------------------------------------------------
os_res <- df |>
  analysis_fast(
    control      = 1,
    cutoff.looks = A_mat,
    stat         = "logrank",
    side         = 1,
    tte.col      = "e2_tte",
    event.col    = "e2_event"
  )

# Standardized OS log-rank statistics
Z_OS <- matrix(os_res$logrank.z, nrow = nsim, ncol = L, byrow = TRUE)

## ----event-counts-------------------------------------------------------------
d_PFS_emp <- colMeans(matrix(pfs_res$n.event, nrow = nsim, ncol = L, byrow = TRUE))
d_OS_emp  <- colMeans(matrix(os_res$n.event,  nrow = nsim, ncol = L, byrow = TRUE))
A_mean    <- unname(colMeans(A_mat))

data.frame(
  look          = seq_len(L),
  d_PFS_target  = d_PFS,
  d_PFS_mean    = round(d_PFS_emp),
  d_OS_mean     = round(d_OS_emp),
  cutoff_months = round(A_mean, 1)
)

## ----boundaries---------------------------------------------------------------
t_PFS <- d_PFS / d_PFS[L]
t_OS  <- d_OS_emp / d_OS_emp[L]

# Cumulative proportions of alpha spent at the three looks: none at the
# futility-only look 1, then the spending function at the second look.
prop_PFS <- c(0, gsspend_fast(t_PFS[2], alpha = alpha_total, type = "OF"),
              alpha_total) / alpha_total
prop_OS  <- c(0, gsspend_fast(t_OS[2], alpha = alpha_total, type = "Pocock"),
              alpha_total) / alpha_total

bnd_PFS <- gsbound_fast(t_PFS, alpha = alpha_total, sf.eff = "user",
                        param.eff = prop_PFS)
bnd_OS  <- gsbound_fast(t_OS, alpha = alpha_total, sf.eff = "user",
                        param.eff = prop_OS)

# Efficacy boundaries on the natural-sign scale; NA at the futility-only look 1.
eff_PFS <- ifelse(is.finite(bnd_PFS$upper), -bnd_PFS$upper, NA)
eff_OS  <- ifelse(is.finite(bnd_OS$upper), -bnd_OS$upper, NA)

# Non-binding PFS futility at look 1: stop if the observed PFS hazard ratio is at
# or above futility_HR. On the natural-sign scale this is logrank.z at or above
# log(futility_HR) * sqrt(r * d) / (1 + r).
futility_HR <- 1.0
fut1 <- log(futility_HR) * sqrt(r_alloc * d_PFS[1]) / (1 + r_alloc)
fut_PFS <- c(fut1, NA, NA)

data.frame(
  look        = seq_len(L),
  PFS_efficacy = round(eff_PFS, 3),
  PFS_futility = round(fut_PFS, 3),
  OS_efficacy  = round(eff_OS, 3)
)

# The efficacy boundaries of looks 2 and 3 are those of two-look designs
c(PFS = max(abs(bnd_PFS$upper[2:3] -
                gsbound_fast(c(t_PFS[2], 1), alpha = alpha_total,
                             sf.eff = "OF")$upper)),
  OS  = max(abs(bnd_OS$upper[2:3] -
                gsbound_fast(c(t_OS[2], 1), alpha = alpha_total,
                             sf.eff = "Pocock")$upper)))

## ----oc-pfs-------------------------------------------------------------------
oc_PFS <- pfs_res |>
  simsummary_fast(
    eff.col  = "logrank.z", efficacy = eff_PFS,
    fut.col  = "logrank.z", futility = fut_PFS,
    direction = "lower"
  )
oc_PFS

## ----oc-os--------------------------------------------------------------------
oc_OS <- os_res |>
  simsummary_fast(
    eff.col = "logrank.z", efficacy = eff_OS,
    direction = "lower"
  )
oc_OS

## ----joint--------------------------------------------------------------------
# First efficacy-crossing look for a matrix of statistics, honouring an optional
# futility rule that stops the trial without a rejection.
reject_look <- function(Z, efficacy, futility = NULL) {
  nl   <- ncol(Z)
  ns   <- nrow(Z)
  stop_flag <- logical(ns)
  out  <- rep(NA_integer_, ns)
  for (l in seq_len(nl)) {
    active <- !stop_flag
    if (!is.na(efficacy[l])) {
      hit <- active & !is.na(Z[, l]) & Z[, l] <= efficacy[l]
      out[hit] <- l
      stop_flag[hit] <- TRUE
    }
    if (!is.null(futility) && !is.na(futility[l])) {
      fut_hit <- !stop_flag & active & !is.na(Z[, l]) & Z[, l] >= futility[l]
      stop_flag[fut_hit] <- TRUE
    }
  }
  out
}

pfs_look <- reject_look(Z_PFS, eff_PFS, fut_PFS)
os_look  <- reject_look(Z_OS,  eff_OS)

pfs_reject <- !is.na(pfs_look)
os_reject  <- !is.na(os_look)

# Hierarchical testing: OS is claimed at look l when PFS has been claimed at
# look l or earlier and the OS statistic crosses its look-l boundary.
os_cross <- Z_OS <= matrix(eff_OS, nrow = nsim, ncol = L, byrow = TRUE)
os_cross[is.na(os_cross)] <- FALSE
hier_reject <- Reduce(`|`, lapply(seq_len(L), function(l) {
  pfs_reject & pfs_look <= l & os_cross[, l]
}))

power_table <- data.frame(
  quantity = c("PFS power (marginal)",
               "OS power (marginal)",
               "OS power within the hierarchical procedure"),
  value = round(c(mean(pfs_reject), mean(os_reject), mean(hier_reject)), 3)
)
power_table

## ----graph, fig.width = 6, fig.height = 4-------------------------------------
g_seq <- graph_fast(c(PFS = 1, OS = 0), matrix(c(0, 0, 1, 0), 2))
g_seq |> plot(alpha = alpha_total)

## ----graphtest----------------------------------------------------------------
gt_seq <- graphtest_fast(
  list(PFS = pfs_res, OS = os_res), g_seq, alpha = alpha_total,
  sf.eff = "user", param.eff = list(prop_PFS, prop_OS),
  info.frac = list(t_PFS, t_OS),
  futility = list(hypothesis = "PFS", bound = c(-fut1, NA))
)
gt_seq$summary

# Trial-by-trial agreement with the hand-written rule above
dec <- gt_seq$decisions[order(gt_seq$decisions$sim), ]
gt_pfs <- dec$rejected[dec$hypothesis == "PFS"] %in% TRUE
gt_os  <- dec$rejected[dec$hypothesis == "OS"] %in% TRUE
gt_pfs_look <- dec$look[dec$hypothesis == "PFS"]
n_differ <- sum(gt_pfs != pfs_reject | gt_os != hier_reject)
n_look_differ <- sum(gt_pfs & pfs_reject & gt_pfs_look != pfs_look, na.rm = TRUE)
c(trials_differing = n_differ, PFS_looks_differing = n_look_differ)

## ----graphtest-plot, fig.width = 6, fig.height = 4----------------------------
plot(gt_seq)

## ----correlation--------------------------------------------------------------
Zc <- cbind(Z_PFS, Z_OS)
colnames(Zc) <- c(paste0("PFS_", seq_len(L)), paste0("OS_", seq_len(L)))
cor_mat <- cor(Zc, use = "pairwise.complete.obs")
round(cor_mat, 3)

## ----cross-endpoint-----------------------------------------------------------
cross_block <- cor_mat[paste0("PFS_", seq_len(L)), paste0("OS_", seq_len(L)),
                       drop = FALSE]
data.frame(
  look = seq_len(L),
  cor_PFS_OS = round(diag(cross_block), 3)
)

## ----within-endpoint----------------------------------------------------------
pairs_idx <- rbind(c(1, 2), c(1, 3), c(2, 3))

within_tab <- function(Zmat, d_counts, tag) {
  emp <- apply(pairs_idx, 1, function(p) {
    stats::cor(Zmat[, p[1]], Zmat[, p[2]], use = "complete.obs")
  })
  theo <- apply(pairs_idx, 1, function(p) {
    sqrt(min(d_counts[p]) / max(d_counts[p]))
  })
  data.frame(
    endpoint   = tag,
    look_pair  = paste0(pairs_idx[, 1], "-", pairs_idx[, 2]),
    empirical  = round(emp, 3),
    closed_form = round(theo, 3)
  )
}

rbind(
  within_tab(Z_PFS, d_PFS,    "PFS"),
  within_tab(Z_OS,  d_OS_emp, "OS")
)

## ----scatter, fig.cap = "Standardized log-rank statistics at the final look."----
plot(
  Z_PFS[, L], Z_OS[, L],
  pch = 16, col = grDevices::adjustcolor("steelblue", alpha.f = 0.25),
  xlab = expression(Z[PFS]), ylab = expression(Z[OS]),
  main = "Final-look log-rank statistics"
)
abline(h = 0, v = 0, col = "grey70", lty = 3)

## ----models-------------------------------------------------------------------
medians <- list(median.pfs = c(mst_PFS_C, mst_PFS_T), median.os = c(mst_OS_C, mst_OS_T))
models <- list(
  Fleischer = do.call(pfsos_fast, medians),
  Markov_corr_0.7 = do.call(pfsos_fast, c(medians, model = "markov", corr = 0.7)),
  Gumbel_tau_0.7 = do.call(pfsos_fast, c(medians, model = "gumbel", tau = 0.7))
)
models$Fleischer
max(abs(unlist(models$Fleischer[c("h01.hazard", "h02.hazard")]) -
          c(lam_TTP_C, lam_TTP_T, lam_OS_C, lam_OS_T)))
models$Gumbel_tau_0.7

## ----models-sim---------------------------------------------------------------
run_model <- function(args, seed, nsim_m = 2000) {
  d <- do.call(simdata_fast, c(list(nsim = nsim_m, n = c(n_control, n_treat),
                                    a.time = a_time, a.rate = a_rate,
                                    d.hazard = eta, seed = seed), args))
  cut <- d |> cutoff_fast(event.looks = d_PFS, tte.col = "e1_tte", event.col = "e1_event")
  an <- function(e) {
    d |> analysis_fast(control = 1, cutoff.looks = cut, side = 1,
                       tte.col = paste0(e, "_tte"), event.col = paste0(e, "_event"))
  }
  pfs <- an("e1")
  os <- an("e2")
  z_pfs <- pfs$logrank.z[pfs$look == L]
  z_os <- os$logrank.z[os$look == L]
  gt <- graphtest_fast(list(PFS = pfs, OS = os), g_seq, alpha = alpha_total,
                       sf.eff = "user", param.eff = list(prop_PFS, prop_OS),
                       info.frac = list(t_PFS, t_OS),
                       futility = list(hypothesis = "PFS", bound = c(-fut1, NA)))
  p <- stats::setNames(gt$summary$probability, gt$summary$quantity)
  c(cor_Z_final = stats::cor(z_pfs, z_os, use = "complete.obs"),
    PFS_power = p[["PFS"]], OS_power_hierarchical = p[["OS"]])
}
oc_models <- t(vapply(seq_along(models), function(i) run_model(models[[i]], seed + i),
                      numeric(3)))
rownames(oc_models) <- names(models)
round(oc_models, 3)

