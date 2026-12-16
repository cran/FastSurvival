# Tests for the illness-death (two correlated endpoints, optional switching)
# path of simdata_fast, dispatched to simdata_core_id. The single-endpoint path
# is covered by test-simdata_fast.R and is left unchanged by this feature.

id_cols <- c("sim", "group", "accrual_time", "e1_surv_time", "e2_surv_time",
             "dropout_time", "e1_tte", "e1_event", "e2_tte", "e2_event",
             "e1_calendar_time", "e2_calendar_time", "intermediate",
             "switched", "switch_time")

test_that("simdata_fast (illness-death): structure and schema, two groups", {
  dat <- simdata_fast(
    nsim = 50, n = c(100, 120), a.time = c(0, 12), a.prop = 1,
    h01.median = list(8, 12), h02.median = list(24, 30),
    d.median = list(36, 36), seed = 1
  )

  expect_s3_class(dat, "data.frame")
  expect_equal(nrow(dat), 50 * (100 + 120))
  expect_identical(names(dat), id_cols)
  expect_setequal(unique(dat$group), c(1, 2))

  # Endpoint definitions and the shared dropout time.
  expect_true(all(dat$e1_tte == pmin(dat$e1_surv_time, dat$dropout_time)))
  expect_true(all(dat$e2_tte == pmin(dat$e2_surv_time, dat$dropout_time)))
  expect_true(all(dat$e1_event == as.integer(dat$e1_surv_time <= dat$dropout_time)))
  expect_true(all(dat$e2_event == as.integer(dat$e2_surv_time <= dat$dropout_time)))
  expect_equal(dat$e1_calendar_time, dat$accrual_time + dat$e1_tte, tolerance = 1e-12)
  expect_equal(dat$e2_calendar_time, dat$accrual_time + dat$e2_tte, tolerance = 1e-12)

  # The terminal endpoint never precedes the first endpoint.
  expect_true(all(dat$e2_surv_time >= dat$e1_surv_time))

  # Indicator columns are 0/1; with no switching every switch field is empty.
  expect_true(all(dat$intermediate %in% c(0L, 1L)))
  expect_true(all(dat$e1_event %in% c(0L, 1L)))
  expect_true(all(dat$e2_event %in% c(0L, 1L)))
  expect_true(all(dat$switched == 0L))
  expect_true(all(is.na(dat$switch_time)))
})

test_that("simdata_fast (illness-death): rows are interleaved in (sim, group) order", {
  nc <- 30; nt <- 40
  dat <- simdata_fast(
    nsim = 10, n = c(nc, nt), a.time = c(0, 10), a.prop = 1,
    h01.median = list(8, 10), h02.median = list(20, 24), seed = 2
  )
  for (s in 1:10) {
    block <- dat[dat$sim == s, ]
    expect_equal(block$group, c(rep(1, nc), rep(2, nt)))
  }
})

test_that("simdata_fast (illness-death): reproducible from seed, sensitive to seed", {
  args <- list(nsim = 20, n = c(50, 50), a.time = c(0, 8), a.prop = 1,
               h01.median = list(8, 10), h02.median = list(24, 28),
               d.median = list(30, 30))
  a  <- do.call(simdata_fast, c(args, list(seed = 123)))
  b  <- do.call(simdata_fast, c(args, list(seed = 123)))
  c2 <- do.call(simdata_fast, c(args, list(seed = 124)))

  expect_equal(a$e1_surv_time, b$e1_surv_time, tolerance = 0)
  expect_equal(a$e2_surv_time, b$e2_surv_time, tolerance = 0)
  expect_equal(a$accrual_time, b$accrual_time, tolerance = 0)
  expect_false(isTRUE(all.equal(a$e2_surv_time, c2$e2_surv_time)))
})

test_that("simdata_fast (illness-death): single-group mode", {
  dat <- simdata_fast(
    nsim = 30, n = 80, a.time = c(0, 12), a.prop = 1,
    h01.hazard = 0.10, h02.hazard = 0.05, seed = 3
  )
  expect_equal(nrow(dat), 30 * 80)
  expect_setequal(unique(dat$group), 1)
  expect_true(all(is.infinite(dat$dropout_time)))   # no dropout supplied
  expect_true(all(dat$e1_event == 1L))
  expect_true(all(dat$e2_event == 1L))
})

test_that("simdata_fast (illness-death): reduces to Fleischer Theorem 1", {
  # Constant hazards, no switching, h12 defaults to h02. Then the first endpoint
  # is Exp(lam1 + lam2), the terminal endpoint is Exp(lam2), the intermediate
  # fraction is lam1 / (lam1 + lam2), and Corr(e1, e2) = median(e1) / median(e2)
  # = lam2 / (lam1 + lam2) (Fleischer 2009, Theorem 1).
  lam1 <- 0.10; lam2 <- 0.05
  dat <- simdata_fast(
    nsim = 1, n = 100000, a.time = c(0, 1), a.prop = 1,
    h01.hazard = lam1, h02.hazard = lam2, seed = 4
  )

  expect_equal(1 / mean(dat$e1_surv_time), lam1 + lam2, tolerance = 0.02)
  expect_equal(1 / mean(dat$e2_surv_time), lam2, tolerance = 0.02)
  expect_equal(mean(dat$intermediate), lam1 / (lam1 + lam2), tolerance = 0.02)
  # The sample correlation of two right-skewed (exponential) endpoints has a
  # larger sampling error than the marginal means, so it uses a looser MC
  # tolerance; the theoretical value lam2 / (lam1 + lam2) is exact.
  expect_equal(cor(dat$e1_surv_time, dat$e2_surv_time),
               lam2 / (lam1 + lam2), tolerance = 0.05)
})

test_that("simdata_fast (illness-death): post-event hazard h12 is recovered (clock-reset)", {
  # Among subjects with an intermediate event and no switching, the post-event
  # survival e2 - e1 is Exp(h12) measured from the intermediate event.
  lam12 <- 0.02
  dat <- simdata_fast(
    nsim = 1, n = 100000, a.time = c(0, 1), a.prop = 1,
    h01.hazard = 0.10, h02.hazard = 0.05, h12.hazard = lam12, seed = 5
  )
  prog <- dat$intermediate == 1L
  post <- dat$e2_surv_time[prog] - dat$e1_surv_time[prog]
  expect_gt(sum(prog), 1000)
  expect_true(all(post > 0))
  expect_equal(1 / mean(post), lam12, tolerance = 0.03)
})

test_that("simdata_fast (illness-death): treatment switching works", {
  # Control switches with probability 0.4 at the intermediate event; treatment
  # does not switch. Switchers follow a separate, more favourable post-event
  # hazard h12.switch.
  lam12_sw <- 0.015
  dat <- simdata_fast(
    nsim = 1, n = c(60000, 60000), a.time = c(0, 1), a.prop = 1,
    h01.hazard = list(0.10, 0.07), h02.hazard = list(0.05, 0.04),
    switch.prop = list(0.4, 0),
    h12.switch.hazard = list(lam12_sw, lam12_sw),
    seed = 6
  )

  # Only progressors can switch; switching implies an intermediate event.
  expect_true(all(dat$switched[dat$intermediate == 0L] == 0L))
  # No switching in the treatment group.
  expect_true(all(dat$switched[dat$group == 2L] == 0L))

  # Among control progressors, the switched fraction is about 0.4.
  ctrl_prog <- dat$group == 1L & dat$intermediate == 1L
  expect_equal(mean(dat$switched[ctrl_prog]), 0.4, tolerance = 0.02)

  # The switch time equals the intermediate-event time for switchers, NA else.
  sw <- dat$switched == 1L
  expect_equal(dat$switch_time[sw], dat$e1_surv_time[sw], tolerance = 0)
  expect_true(all(is.na(dat$switch_time[!sw])))

  # Switchers' post-event survival recovers the switch hazard (clock-reset).
  post_sw <- dat$e2_surv_time[sw] - dat$e1_surv_time[sw]
  expect_gt(sum(sw), 5000)
  expect_equal(1 / mean(post_sw), lam12_sw, tolerance = 0.03)
})

test_that("simdata_fast (illness-death): two-group marginal hazards are recovered", {
  dat <- simdata_fast(
    nsim = 1, n = c(60000, 60000), a.time = c(0, 1), a.prop = 1,
    h01.hazard = list(0.10, 0.07), h02.hazard = list(0.05, 0.04),
    seed = 7
  )
  # First endpoint is Exp(h01 + h02); terminal endpoint is Exp(h02) per group.
  e1c <- 1 / mean(dat$e1_surv_time[dat$group == 1])
  e1t <- 1 / mean(dat$e1_surv_time[dat$group == 2])
  e2c <- 1 / mean(dat$e2_surv_time[dat$group == 1])
  e2t <- 1 / mean(dat$e2_surv_time[dat$group == 2])
  expect_equal(e1c, 0.15, tolerance = 0.02)
  expect_equal(e1t, 0.11, tolerance = 0.02)
  expect_equal(e2c, 0.05, tolerance = 0.02)
  expect_equal(e2t, 0.04, tolerance = 0.02)
})

test_that("simdata_fast (illness-death): dropout censors both endpoints together", {
  dat <- simdata_fast(
    nsim = 1, n = 40000, a.time = c(0, 1), a.prop = 1,
    h01.hazard = 0.10, h02.hazard = 0.05, h12.hazard = 0.03,
    d.median = 12, seed = 8
  )
  # Some terminal events are censored by dropout.
  expect_lt(mean(dat$e2_event), 1)
  expect_gt(mean(dat$e2_event), 0.3)
  # A censored terminal endpoint is capped at the shared dropout time.
  cens <- dat$e2_surv_time > dat$dropout_time
  expect_true(all(dat$e2_event[cens] == 0L))
  expect_equal(dat$e2_tte[cens], dat$dropout_time[cens], tolerance = 0)
  # A first-endpoint event always implies the terminal endpoint is observed no
  # earlier, so e1 censoring implies e2 censoring at the same dropout time.
  expect_true(all(dat$e1_tte <= dat$e2_tte))
})

test_that("simdata_fast (illness-death): input validation", {
  # h01 supplied without h02
  expect_error(
    simdata_fast(nsim = 5, n = 50, a.time = c(0, 1), a.prop = 1,
                 h01.hazard = 0.1),
    "h02")
  # switch.prop positive without a switch hazard
  expect_error(
    simdata_fast(nsim = 5, n = c(50, 50), a.time = c(0, 1), a.prop = 1,
                 h01.hazard = list(0.1, 0.08), h02.hazard = list(0.05, 0.04),
                 switch.prop = list(0.3, 0)),
    "h12.switch.hazard")
  # a per-cell list must have one element per subgroup cell
  expect_error(
    simdata_fast(nsim = 5, n = 50, a.time = c(0, 1), a.prop = 1,
                 h01.hazard = list(0.1, 0.2, 0.3), h02.hazard = 0.05,
                 prevalence = c(0.5, 0.5)),
    "per-cell list")
  # switching probabilities are checked with subgroups
  expect_error(
    simdata_fast(nsim = 5, n = 50, a.time = c(0, 1), a.prop = 1,
                 h01.hazard = 0.1, h02.hazard = 0.05, switch.prop = 1.5,
                 h12.switch.hazard = 0.02, prevalence = c(0.5, 0.5)),
    "probability")
  # the clock of the post-event hazards is "reset" or "forward"
  expect_error(
    simdata_fast(nsim = 5, n = 50, a.time = c(0, 1), a.prop = 1,
                 h01.hazard = 0.1, h02.hazard = 0.05,
                 switch.clock = "calendar"),
    "forward")
  # the illness-death model and the single-endpoint argument are exclusive
  expect_error(
    simdata_fast(nsim = 5, n = 50, a.time = c(0, 1), a.prop = 1,
                 h01.hazard = 0.1, h02.hazard = 0.05, e.hazard = 0.1),
    "h01")
})

test_that("simdata_fast: single-endpoint path is not diverted by the new feature", {
  # Without any h01 / h02 argument the original single-endpoint schema is used.
  dat <- simdata_fast(
    nsim = 5, n = c(40, 40), a.time = c(0, 12), a.prop = 1,
    e.hazard = list(log(2) / 12, log(2) / 18), seed = 9
  )
  expect_true("surv_time" %in% names(dat))
  expect_false("e1_surv_time" %in% names(dat))
  expect_false("intermediate" %in% names(dat))
})

test_that("simdata_fast (illness-death): a per-group dropout list gives two groups", {
  dat <- simdata_fast(nsim = 2, n = 100, a.time = c(0, 10), a.rate = 10,
                      h01.hazard = 0.1, h02.hazard = 0.05,
                      d.hazard = list(0.01, 0.03), seed = 1)
  expect_equal(sort(unique(dat$group)), c(1, 2))
  expect_equal(nrow(dat), 200)
})

test_that("simdata_fast (illness-death): scalar n with alloc gives two groups", {
  dat <- simdata_fast(nsim = 2, n = 100, alloc = c(1, 1), a.time = c(0, 10),
                      a.rate = 10, h01.hazard = 0.1, h02.hazard = 0.05,
                      seed = 1)
  expect_equal(sort(unique(dat$group)), c(1, 2))
  expect_equal(sum(dat$group == 1 & dat$sim == 1), 50)
})

test_that("simdata_fast (illness-death): a switch requires an observed intermediate event", {
  dat <- simdata_fast(
    nsim = 1, n = c(20000, 20000), a.time = c(0, 1), a.prop = 1,
    h01.hazard = list(0.10, 0.07), h02.hazard = list(0.05, 0.04),
    d.hazard = 0.08, switch.prop = list(0.5, 0),
    h12.switch.hazard = list(0.015, 0.015), seed = 9
  )
  sw <- dat$switched == 1L
  expect_true(any(sw))
  expect_true(all(dat$intermediate[sw] == 1L & dat$e1_event[sw] == 1L))
  # A latent intermediate event after dropout does not lead to a switch.
  late <- dat$intermediate == 1L & dat$e1_event == 0L
  expect_true(any(late))
  expect_true(all(dat$switched[late] == 0L))
  expect_true(all(is.na(dat$switch_time[late])))
  obs <- dat$group == 1L & dat$intermediate == 1L & dat$e1_event == 1L
  expect_lt(abs(mean(dat$switched[obs]) - 0.5), 0.02)
})

test_that("simdata_fast (illness-death): infinite latent times are censored", {
  dat <- simdata_fast(
    nsim = 1, n = c(3000, 3000), a.time = c(0, 1), a.prop = 1,
    h01.hazard = c(0.05, 0), h01.time = c(0, 12, Inf),
    h02.hazard = c(0.02, 0), h02.time = c(0, 12, Inf), seed = 4
  )
  never <- !is.finite(dat$e1_surv_time)
  expect_true(any(never))
  expect_equal(dat$e1_event, as.integer(is.finite(dat$e1_surv_time)))
  expect_equal(dat$e2_event, as.integer(is.finite(dat$e2_surv_time)))
  expect_true(all(dat$intermediate[never] == 0L))
})

test_that("simdata_fast (illness-death): a single cell reproduces the data without subgroups", {
  args <- list(nsim = 5, n = c(60, 60), a.time = c(0, 6), a.rate = 20,
               h01.hazard = list(0.10, 0.07), h02.hazard = list(0.03, 0.02),
               h12.hazard = list(0.08, 0.08), switch.prop = list(0.4, 0),
               h12.switch.hazard = list(0.04, 0.04), d.hazard = 0.01,
               seed = 12)
  a <- do.call(simdata_fast, c(args, list(prevalence = 1)))
  b <- do.call(simdata_fast, args)
  expect_true(all(a$subgroup == 1L))
  expect_identical(a[names(b)], b)
  a1 <- simdata_fast(nsim = 3, n = 50, a.time = c(0, 5), a.rate = 10,
                     h01.hazard = 0.1, h02.hazard = 0.05, prevalence = 1,
                     seed = 3)
  b1 <- simdata_fast(nsim = 3, n = 50, a.time = c(0, 5), a.rate = 10,
                     h01.hazard = 0.1, h02.hazard = 0.05, seed = 3)
  expect_identical(a1[names(b1)], b1)
})

test_that("simdata_fast (illness-death): subgroups follow their own transition hazards", {
  h01 <- list(list(0.10, 0.05), list(0.07, 0.04))
  h02 <- c(0.03, 0.02)
  h12 <- list(c(0.08, 0.20), c(0.06, 0.06))
  dat <- simdata_fast(nsim = 1, n = c(40000, 40000), a.time = c(0, 1),
                      a.prop = 1, h01.hazard = h01,
                      h02.hazard = list(h02[1], h02[2]),
                      h12.hazard = list(list(0.08, 0.20), 0.06),
                      prevalence = c(0.3, 0.7), seed = 21)
  expect_lt(abs(mean(dat$subgroup == 1) - 0.3), 0.01)
  for (g in 1:2) {
    for (s in 1:2) {
      sel <- dat$group == g & dat$subgroup == s
      l01 <- h01[[g]][[s]]
      l02 <- h02[g]
      # Fleischer model: PFS is exponential with rate h01 + h02, the
      # intermediate event occurs with probability h01 / (h01 + h02), and the
      # post-event survival is exponential with rate h12 (clock-reset).
      expect_equal(1 / mean(dat$e1_surv_time[sel]), l01 + l02,
                   tolerance = 0.03)
      expect_lt(abs(mean(dat$intermediate[sel]) - l01 / (l01 + l02)), 0.02)
      prog <- sel & dat$intermediate == 1L
      post <- dat$e2_surv_time[prog] - dat$e1_surv_time[prog]
      expect_equal(1 / mean(post), h12[[g]][s], tolerance = 0.04)
    }
  }
})

test_that("simdata_fast (illness-death): a subgroup matches its separate simulation with scaled accrual", {
  # One group of 60,000 with 25 percent in subgroup 1, against 15,000
  # subjects of subgroup 1 simulated alone with the accrual rate scaled by the
  # prevalence. The distributions of accrual and of both endpoints agree.
  mix <- simdata_fast(nsim = 1, n = 60000, a.time = c(0, 12), a.rate = 5000,
                      h01.hazard = list(0.10, 0.04), h02.hazard = 0.03,
                      prevalence = c(0.25, 0.75), fixed.alloc = TRUE,
                      seed = 31)
  sep <- simdata_fast(nsim = 1, n = 15000, a.time = c(0, 12), a.rate = 1250,
                      h01.hazard = 0.10, h02.hazard = 0.03, seed = 32)
  s1 <- mix[mix$subgroup == 1L, ]
  expect_equal(nrow(s1), 15000L)
  expect_lt(abs(mean(s1$accrual_time) - mean(sep$accrual_time)), 0.15)
  for (t in c(3, 6, 9)) {
    expect_lt(abs(mean(s1$accrual_time <= t) - mean(sep$accrual_time <= t)),
              0.02)
  }
  for (t in c(6, 12, 24)) {
    expect_lt(abs(mean(s1$e1_surv_time > t) - mean(sep$e1_surv_time > t)),
              0.02)
    expect_lt(abs(mean(s1$e2_surv_time > t) - mean(sep$e2_surv_time > t)),
              0.02)
    expect_lt(abs(mean(s1$e2_calendar_time <= t + 6) -
                    mean(sep$e2_calendar_time <= t + 6)), 0.02)
  }
})

test_that("simdata_fast (illness-death): subgroup data work with the analysis functions", {
  dat <- simdata_fast(
    nsim = 20, n = c(150, 150), a.time = c(0, 12), a.rate = 25,
    h01.hazard = list(list(0.10, 0.08), list(0.07, 0.04)),
    h02.hazard = list(0.03, 0.02), d.hazard = 0.01,
    prevalence = list(control = c(0.5, 0.5), treatment = c(0.4, 0.6)),
    seed = 41
  )
  expect_identical(names(dat)[1:4], c("sim", "group", "subgroup",
                                      "accrual_time"))
  expect_lt(abs(mean(dat$subgroup[dat$group == 2] == 1) - 0.4), 0.05)
  pfs <- data.frame(sim = dat$sim, group = dat$group,
                    subgroup = dat$subgroup, accrual_time = dat$accrual_time,
                    tte = dat$e1_tte, event = dat$e1_event)
  res <- analysis_fast(pfs, control = 1, event.looks = 120, by.subgroup = TRUE)
  expect_setequal(unique(res$population),
                  c("overall", "subgroup_1", "subgroup_2"))
  cut <- cutoff_fast(dat, event.looks = 40, event.subset = dat$subgroup == 2,
                     tte.col = "e1_tte", event.col = "e1_event")
  expect_true(all(is.finite(cut[, 1])))
  sw <- switch_fast(dat, group = 1, prob = 0.5, when = "intermediate",
                    aft.factor = 1.3, seed = 1)
  expect_identical(sw$subgroup, dat$subgroup)
  expect_true(any(sw$switched == 1))
})

test_that("simdata_fast (illness-death): switching and dropout can differ by subgroup", {
  dat <- simdata_fast(
    nsim = 1, n = c(30000, 30000), a.time = c(0, 1), a.prop = 1,
    h01.hazard = list(0.10, 0.07), h02.hazard = list(0.03, 0.02),
    switch.prop = list(list(0.6, 0.2), 0),
    h12.switch.hazard = list(list(0.02, 0.05), 0.05),
    d.hazard = list(list(0.01, 0.05), 0.01),
    prevalence = c(0.5, 0.5), seed = 51
  )
  for (s in 1:2) {
    ctl <- dat$group == 1L & dat$subgroup == s
    obs <- ctl & dat$intermediate == 1L & dat$e1_event == 1L
    expect_lt(abs(mean(dat$switched[obs]) - c(0.6, 0.2)[s]), 0.02)
    sw <- ctl & dat$switched == 1L
    post <- dat$e2_surv_time[sw] - dat$e1_surv_time[sw]
    expect_equal(1 / mean(post), c(0.02, 0.05)[s], tolerance = 0.05)
    expect_equal(1 / mean(dat$dropout_time[ctl]), c(0.01, 0.05)[s],
                 tolerance = 0.03)
  }
  expect_true(all(dat$switched[dat$group == 2L] == 0L))
})

test_that("simdata_fast (illness-death): switch.prop and per-group lists are checked without subgroups", {
  # A percentage instead of a probability.
  expect_error(
    simdata_fast(nsim = 1, n = c(200, 200), a.time = c(0, 6), a.prop = 1,
                 h01.hazard = list(0.10, 0.07), h02.hazard = list(0.03, 0.02),
                 switch.prop = list(40, 0), h12.switch.hazard = 0.05, seed = 1),
    "single probability in \\[0, 1\\]")
  expect_error(
    simdata_fast(nsim = 1, n = c(200, 200), a.time = c(0, 6), a.prop = 1,
                 h01.hazard = list(0.10, 0.07), h02.hazard = list(0.03, 0.02),
                 switch.prop = list(-0.2, 0), h12.switch.hazard = 0.05,
                 seed = 1),
    "single probability in \\[0, 1\\]")
  # A per-group list with a third element.
  expect_error(
    simdata_fast(nsim = 1, n = c(50, 50), a.time = c(0, 6), a.prop = 1,
                 h01.hazard = list(0.10, 0.07, 0.05),
                 h02.hazard = list(0.03, 0.02), seed = 1),
    "list of length 2")
  # Valid probabilities are accepted.
  d <- simdata_fast(nsim = 1, n = c(50, 50), a.time = c(0, 6), a.prop = 1,
                    h01.hazard = list(0.10, 0.07), h02.hazard = list(0.03, 0.02),
                    switch.prop = list(0.4, 0), h12.switch.hazard = 0.05,
                    seed = 1)
  expect_equal(nrow(d), 100L)
})

test_that("simdata_fast (illness-death): n and nsim within rounding error are rounded", {
  ns <- 100 * 0.29
  n <- 90 * c(0.3, 0.7)  # 63 is 62.99999999999999
  d1 <- simdata_fast(nsim = ns, n = n, a.time = c(0, 12), a.prop = 1,
                     h01.hazard = list(0.10, 0.07),
                     h02.hazard = list(0.03, 0.02), seed = 1)
  tab1 <- table(d1$sim, d1$group)
  expect_equal(nrow(tab1), 29L)
  expect_true(all(tab1[, "1"] == 27L) && all(tab1[, "2"] == 63L))
  # With subgroups and fixed cell counts (9 and 18, 21 and 42 per trial).
  d2 <- simdata_fast(nsim = ns, n = n, a.time = c(0, 12), a.prop = 1,
                     h01.hazard = list(0.10, 0.07),
                     h02.hazard = list(0.03, 0.02),
                     prevalence = c(1, 2) / 3, fixed.alloc = TRUE, seed = 1)
  tab2 <- table(d2$group, d2$subgroup, d2$sim)
  expect_equal(dim(tab2)[3L], 29L)
  expect_equal(as.vector(tab2), rep(c(9, 21, 18, 42), 29L))
})

test_that("simdata_fast (illness-death): the list checks name the median arguments", {
  expect_error(
    simdata_fast(nsim = 1, n = c(50, 50), a.time = c(0, 6), a.prop = 1,
                 h01.median = list(7, 10, 14), h02.median = list(20, 30),
                 seed = 1),
    "'h01.hazard' (or 'h01.median')", fixed = TRUE)
  expect_error(
    simdata_fast(nsim = 1, n = c(50, 50), a.time = c(0, 6), a.prop = 1,
                 h01.hazard = list(0.10, 0.07), h02.hazard = list(0.03, 0.02),
                 d.median = list(60, 60, 60), seed = 1),
    "'d.hazard' (or 'd.median')", fixed = TRUE)
  # With subgroups: the per-group and the per-cell checks.
  expect_error(
    simdata_fast(nsim = 1, n = c(50, 50), a.time = c(0, 6), a.prop = 1,
                 h01.median = list(7, 10, 14), h02.median = list(20, 30),
                 prevalence = c(0.5, 0.5), seed = 1),
    "'h01.hazard' (or 'h01.median')", fixed = TRUE)
  expect_error(
    simdata_fast(nsim = 1, n = c(50, 50), a.time = c(0, 6), a.prop = 1,
                 h01.median = list(list(7, 10, 14), list(8, 12, 16)),
                 h02.median = list(20, 30), prevalence = c(0.5, 0.5),
                 seed = 1),
    "A per-cell list for 'h01.hazard' (or 'h01.median')", fixed = TRUE)
})

# Switching rules (FastSurvival 2.0.0) ----------------------------------------

# State occupation at time t: A event-free without switch, B event-free after a
# switch before the intermediate event, C after the intermediate event without
# switch, D switched after the intermediate event (or after an intermediate
# event that followed a switch), E after the terminal event.
switch_states <- function(d, t) {
  sw_t <- d$switched == 1L & d$switch_time <= t
  sw_t[is.na(sw_t)] <- FALSE
  free <- d$e1_surv_time > t
  dead <- d$e2_surv_time <= t
  c(A = mean(free & !sw_t), B = mean(free & sw_t),
    C = mean(!free & !dead & !sw_t), D = mean(!free & !dead & sw_t),
    E = mean(dead))
}

test_that("simdata_fast (illness-death): switching rules at zero give the data without them", {
  base <- list(nsim = 5, n = c(60, 60), a.time = c(0, 6), a.rate = 20,
               h01.hazard = list(0.10, 0.07), h02.hazard = list(0.03, 0.02),
               h12.hazard = list(0.08, 0.08), switch.prop = list(0.4, 0),
               h12.switch.hazard = list(0.04, 0.04), d.hazard = 0.01,
               seed = 12)
  b <- do.call(simdata_fast, base)
  extras <- list(list(h1s.hazard = 0), list(h0s.hazard = list(0, 0)),
                 list(h12.switch.clock = "same"),
                 list(h1s.hazard = 0, prevalence = 1))
  for (extra in extras) {
    a <- do.call(simdata_fast, c(base, extra))
    expect_identical(a[names(b)], b)
  }
})

test_that("simdata_fast (illness-death): the forward and reset clocks agree for constant hazards", {
  args <- list(nsim = 10, n = c(100, 100), a.time = c(0, 6), a.prop = 1,
               h01.hazard = list(0.10, 0.07), h02.hazard = 0.02,
               h12.hazard = list(0.06, 0.05), switch.prop = list(0.3, 0),
               h1s.hazard = list(0.04, 0), h12.switch.hazard = 0.03,
               h0s.hazard = list(0.02, 0), h12.switch.clock = "same",
               d.hazard = 0.01, seed = 31)
  r <- do.call(simdata_fast, c(args, list(switch.clock = "reset")))
  f <- do.call(simdata_fast, c(args, list(switch.clock = "forward")))
  num <- c("e1_surv_time", "e2_surv_time", "e1_tte", "e2_tte",
           "e1_calendar_time", "e2_calendar_time", "switch_time")
  for (v in num) expect_equal(f[[v]], r[[v]], tolerance = 1e-12)
  expect_identical(f[setdiff(names(f), num)], r[setdiff(names(r), num)])
})

test_that("simdata_fast (illness-death): the switching rules give the state probabilities of a Markov model", {
  # Model M1 (state probabilities computed independently in Python with a
  # matrix exponential): constant hazards, switching before, at, and after
  # the intermediate event.
  d <- simdata_fast(nsim = 1, n = 100000, a.time = c(0, 1), a.prop = 1,
                    h01.hazard = 0.10, h02.hazard = 0.02, h12.hazard = 0.06,
                    switch.prop = 0.3, h1s.hazard = 0.04,
                    h12.switch.hazard = 0.03, h0s.hazard = 0.02,
                    h01.switch.hazard = 0.07, h02.switch.hazard = 0.01,
                    seed = 32)
  ex <- rbind(
    c(0.7557837414557255, 0.032120015836828615, 0.11015727033894866,
      0.05777694464795878, 0.044162027720538434),
    c(0.4965853037914095, 0.0579115807480766, 0.19240437286214185,
      0.13337863028690097, 0.11972011231147106),
    c(0.24659696394160635, 0.06757733339187169, 0.21224433515221267,
      0.22441546657182482, 0.24916590094248423),
    c(0.06081006262522004, 0.0470288184564785, 0.13041913606993796,
      0.2943994717308373, 0.4673425111175263))
  tt <- c(2, 5, 10, 20)
  for (k in seq_along(tt)) {
    p <- switch_states(d, tt[k])
    se <- sqrt(ex[k, ] * (1 - ex[k, ]) / nrow(d))
    expect_true(all(abs(p - ex[k, ]) < 4 * se))
  }
})

test_that("simdata_fast (illness-death): the forward clock gives the state probabilities of a piecewise Markov model", {
  # Model M2 (computed independently in Python as products of matrix
  # exponentials over the pieces of the time since randomization).
  d <- simdata_fast(nsim = 1, n = 100000, a.time = c(0, 1), a.prop = 1,
                    h01.hazard = c(0.12, 0.06), h01.time = c(0, 4, Inf),
                    h02.hazard = 0.01, h12.hazard = c(0.05, 0.15),
                    h12.time = c(0, 6, Inf), switch.prop = 0.25,
                    h1s.hazard = c(0.08, 0.02), h1s.time = c(0, 6, Inf),
                    h12.switch.hazard = c(0.02, 0.06),
                    h12.switch.time = c(0, 6, Inf),
                    h12.switch.clock = "same", switch.clock = "forward",
                    seed = 33)
  ex <- rbind(
    c(0.6770568744981648, 0.18280535611450444, 0.09675564352035064,
      0.04338212586698019),
    c(0.554327284734507, 0.212147610614084, 0.15233879688287347,
      0.08118630776853547),
    c(0.44932896411722156, 0.18531274630119698, 0.1753119531057533,
      0.19004633647582805),
    c(0.2752707830897523, 0.11873498886732542, 0.16200748956332148,
      0.4439867384796008))
  tt <- c(3, 5, 8, 15)
  for (k in seq_along(tt)) {
    p <- switch_states(d, tt[k])
    expect_equal(unname(p["B"]), 0)
    se <- sqrt(ex[k, ] * (1 - ex[k, ]) / nrow(d))
    expect_true(all(abs(p[c("A", "C", "D", "E")] - ex[k, ]) < 4 * se))
  }
})

test_that("simdata_fast (illness-death): h12.switch.clock sets the clock after a switch after the intermediate event", {
  # Models M3 and M3b (expected values computed independently in Python): the
  # post-switch hazard is 0.5 in the first unit of its clock and 0.01 after.
  args <- list(nsim = 1, n = 100000, a.time = c(0, 1), a.prop = 1,
               h01.hazard = 0.2, h02.hazard = 0.01, h12.hazard = 0.05,
               h1s.hazard = 0.2, h12.switch.hazard = c(0.5, 0.01),
               h12.switch.time = c(0, 1, Inf), seed = 34)
  ex <- c(switch = 0.6065306597126334, same = 0.9424275504816213)
  for (clk in names(ex)) {
    d <- do.call(simdata_fast, c(args, list(h12.switch.clock = clk)))
    late <- d$switched == 1L & d$switch_time > d$e1_surv_time
    expect_gt(sum(late), 50000)
    expect_true(all(d$switch_time[late] < d$e2_surv_time[late]))
    p <- mean(d$e2_surv_time[late] - d$switch_time[late] > 1)
    se <- sqrt(ex[[clk]] * (1 - ex[[clk]]) / sum(late))
    expect_lt(abs(p - ex[[clk]]), 4 * se)
  }
})

test_that("simdata_fast (illness-death): switch.aft.factor multiplies the remaining time", {
  # Model M4 (computed independently in Python): with a constant
  # h12 of 0.05 and the factor 1.5, the time from a switch at or after the
  # intermediate event to the terminal event is exponential with rate
  # 0.05 / 1.5.
  for (clk in c("reset", "forward")) {
    d <- simdata_fast(nsim = 1, n = 100000, a.time = c(0, 1), a.prop = 1,
                      h01.hazard = 0.2, h02.hazard = 0.01, h12.hazard = 0.05,
                      switch.prop = 0.3, h1s.hazard = 0.1,
                      switch.aft.factor = 1.5, switch.clock = clk,
                      seed = 35)
    sw <- d$switched == 1L
    at <- sw & d$switch_time == d$e1_surv_time
    late <- sw & d$switch_time > d$e1_surv_time
    ex <- 0.513417119032592
    for (k in list(at, late)) {
      expect_gt(sum(k), 15000)
      p <- mean(d$e2_surv_time[k] - d$switch_time[k] > 20)
      expect_lt(abs(p - ex), 4 * sqrt(ex * (1 - ex) / sum(k)))
    }
  }
})

test_that("simdata_fast (illness-death): e1.censor.switch censors the first endpoint at a switch before the intermediate event", {
  args <- list(nsim = 1, n = 100000, a.time = c(0, 1), a.prop = 1,
               h01.hazard = 0.10, h02.hazard = 0.02, h0s.hazard = 0.02,
               h12.switch.hazard = 0.03, seed = 36)
  d <- do.call(simdata_fast, c(args, list(e1.censor.switch = TRUE)))
  pre <- d$switched == 1L
  expect_gt(sum(pre), 10000)
  expect_true(all(d$switch_time[pre] < d$e1_surv_time[pre]))
  expect_identical(d$e1_tte[pre], d$switch_time[pre])
  expect_true(all(d$e1_event[pre] == 0L))
  expect_identical(d$e1_calendar_time[pre],
                   d$accrual_time[pre] + d$switch_time[pre])
  expect_true(all(d$e1_event[!pre] == 1L))
  # Expected proportion of events (h01 + h02) / (h01 + h02 + h0s), also
  # computed independently in Python
  ex <- 0.8571428571428571
  expect_lt(abs(mean(d$e1_event) - ex), 4 * sqrt(ex * (1 - ex) / nrow(d)))
  # Without the censoring the first endpoint is followed up to its event, and
  # the latent times are the same.
  d0 <- do.call(simdata_fast, args)
  expect_true(all(d0$e1_event == 1L))
  expect_identical(d0$e1_surv_time, d$e1_surv_time)
  expect_identical(d0$e2_surv_time, d$e2_surv_time)
})

test_that("simdata_fast (illness-death): switches follow the rules with dropout and two groups", {
  d <- simdata_fast(nsim = 20, n = c(200, 200), a.time = c(0, 6), a.prop = 1,
                    h01.hazard = list(0.10, 0.07), h02.hazard = 0.02,
                    h12.hazard = 0.06, switch.prop = list(0.3, 0),
                    h1s.hazard = list(0.04, 0), h0s.hazard = list(0.02, 0),
                    h12.switch.hazard = 0.03, d.hazard = 0.02, seed = 37)
  sw <- d$switched == 1L
  expect_true(all(d$group[sw] == 1L))
  expect_true(all(d$switch_time[sw] <= d$dropout_time[sw]))
  expect_true(all(d$switch_time[sw] < d$e2_surv_time[sw]))
  late <- sw & d$switch_time > d$e1_surv_time
  pre <- sw & d$switch_time < d$e1_surv_time
  expect_gt(sum(late), 0)
  expect_gt(sum(pre), 0)
  expect_true(all(d$intermediate[late] == 1L))
  expect_true(all(d$switch_time[late] < d$dropout_time[late]))
  expect_true(all(is.na(d$switch_time[!sw])))
})

test_that("simdata_fast (illness-death): switching rules work with subgroups", {
  d <- simdata_fast(nsim = 1, n = c(20000, 20000), a.time = c(0, 1),
                    a.prop = 1, h01.hazard = 0.1, h02.hazard = 0.02,
                    h1s.hazard = list(list(0.2, 0), 0),
                    h12.switch.hazard = 0.03, prevalence = c(0.5, 0.5),
                    seed = 38)
  late <- d$switched == 1L & d$switch_time > d$e1_surv_time
  expect_gt(sum(late & d$group == 1L & d$subgroup == 1L), 1000)
  expect_equal(sum(late & d$subgroup == 2L), 0)
  expect_equal(sum(late & d$group == 2L), 0)
  # One cell gives the data without subgroups
  args <- list(nsim = 3, n = c(60, 60), a.time = c(0, 6), a.rate = 20,
               h01.hazard = list(0.10, 0.07), h02.hazard = 0.03,
               h1s.hazard = list(0.05, 0), h12.switch.hazard = 0.03,
               h0s.hazard = list(0.02, 0), switch.clock = "forward",
               d.hazard = 0.01, seed = 39)
  a <- do.call(simdata_fast, c(args, list(prevalence = 1)))
  b <- do.call(simdata_fast, args)
  expect_true(all(a$subgroup == 1L))
  expect_identical(a[names(b)], b)
})

test_that("simdata_fast (illness-death): the switching rules are checked", {
  base <- list(nsim = 2, n = c(50, 50), a.time = c(0, 1), a.prop = 1,
               h01.hazard = list(0.1, 0.08), h02.hazard = 0.05)
  err <- function(extra, pattern, fixed = FALSE) {
    expect_error(do.call(simdata_fast, c(base, extra)), pattern,
                 fixed = fixed)
  }
  err(list(h1s.hazard = 0.02), "'switch.aft.factor' must be supplied",
      fixed = TRUE)
  err(list(h0s.hazard = 0.02), "when any 'h0s.*' is positive", fixed = TRUE)
  err(list(h0s.hazard = 0.02, switch.aft.factor = 1.5),
      "cannot be combined")
  err(list(h1s.hazard = 0.02, switch.aft.factor = 1.5,
           h12.switch.hazard = 0.02), "at most one")
  err(list(h01.switch.hazard = 0.05), "used only with 'h0s.*'", fixed = TRUE)
  err(list(e1.censor.switch = TRUE), "needs 'h0s.*'", fixed = TRUE)
  err(list(e1.censor.switch = NA), "TRUE or FALSE")
  err(list(h12.switch.clock = "event"), "'h12.switch.clock' must be",
      fixed = TRUE)
  err(list(h1s.hazard = 0.02, h1s.median = 10, h12.switch.hazard = 0.02),
      "exactly one of 'h1s.hazard' and 'h1s.median'", fixed = TRUE)
  err(list(h1s.hazard = 0.02, switch.aft.factor = -1),
      "single positive number")
  err(list(h1s.hazard = list(0.02, 0.01, 0), h12.switch.hazard = 0.02),
      "'h1s.hazard' (or 'h1s.median') must be a single", fixed = TRUE)
  err(list(h1s.hazard = c(0.02, 0.01), h12.switch.hazard = 0.02),
      "h1s.time")
  expect_error(
    simdata_fast(nsim = 2, n = 50, a.time = c(0, 1), a.prop = 1,
                 e.hazard = 0.1, h1s.hazard = 0.02),
    "used only with the illness-death model")
})

test_that("simdata_fast (illness-death): d.dist gives the distribution functions of R", {
  base <- list(nsim = 10, n = c(100, 100), a.time = c(0, 6), a.rate = 200 / 6,
               h01.hazard = list(0.10, 0.07), h02.hazard = list(0.03, 0.02),
               h12.hazard = list(0.08, 0.06), seed = 81)
  # The unit exponential draws E of the dropout (the path without the rules
  # of 2.1.0): the dropout times with hazard 1
  d_e <- do.call(simdata_fast, c(base, list(d.hazard = 1)))
  a <- ifelse(d_e$group == 1, 0.8, 1.5)
  b <- ifelse(d_e$group == 1, 30, 50)
  keep <- c("sim", "group", "accrual_time", "e1_surv_time", "e2_surv_time")
  for (dist in c("weibull", "lognormal", "loglogistic")) {
    d <- do.call(simdata_fast, c(base, list(d.dist = dist,
                                            d.shape = list(0.8, 1.5),
                                            d.scale = list(30, 50))))
    expect_identical(names(d), id_cols)
    s <- switch(dist,
      weibull = stats::pweibull(d$dropout_time, a, b, lower.tail = FALSE),
      lognormal = stats::plnorm(d$dropout_time, log(b), a, lower.tail = FALSE),
      loglogistic = 1 / (1 + (d$dropout_time / b)^a))
    expect_equal(s, exp(-d_e$dropout_time), tolerance = 1e-10)
    expect_identical(d[keep], d_e[keep])
    expect_true(all(d$e1_tte == pmin(d$e1_surv_time, d$dropout_time)))
    expect_true(all(d$e2_tte == pmin(d$e2_surv_time, d$dropout_time)))
  }
  # Shape 1 and scale b give the exponential dropout with hazard 1 / b
  d_w <- do.call(simdata_fast, c(base, list(d.dist = "weibull", d.shape = 1,
                                            d.scale = list(16, 32))))
  d_x <- do.call(simdata_fast, c(base, list(d.hazard = list(1 / 16, 1 / 32))))
  expect_identical(d_w[keep], d_x[keep])
  expect_equal(d_w, d_x, tolerance = 1e-14)
})

test_that("simdata_fast (illness-death): d.dist with subgroups, switching and d1.*", {
  base <- list(nsim = 10, n = c(100, 100), a.time = c(0, 6), a.rate = 200 / 6,
               h01.hazard = list(list(0.10, 0.05), 0.07), h02.hazard = 0.03,
               switch.prop = list(0.4, 0), h12.switch.hazard = 0.04,
               d1.hazard = 0.02, prevalence = c(0.4, 0.6), seed = 82)
  d_e <- do.call(simdata_fast, c(base, list(d.hazard = 1)))
  d <- do.call(simdata_fast, c(base, list(d.dist = "loglogistic",
                                          d.shape = list(list(1.2, 2), 1.5),
                                          d.scale = 40)))
  a <- ifelse(d$group == 1, c(1.2, 2)[d$subgroup], 1.5)
  expect_equal(1 / (1 + (d$dropout_time / 40)^a), exp(-d_e$dropout_time),
               tolerance = 1e-10)
  # The draws before and after the dropout are those of the call with the
  # exponential dropout
  keep <- c("sim", "group", "subgroup", "accrual_time", "e1_dropout_time")
  expect_identical(d[keep], d_e[keep])
  expect_true(all(d$e2_tte == pmin(d$e2_surv_time, d$dropout_time)))
})

test_that("simdata_fast (illness-death): gumbel.theta gives the Gumbel copula of the latent times", {
  base <- list(nsim = 20, n = c(100, 100), a.time = c(0, 6), a.rate = 200 / 6,
               d.hazard = 0.02, d1.hazard = 0.01, seed = 83)
  run <- function(...) do.call(simdata_fast, c(base, list(...)))
  # The unit exponential draws E1 and E2 of the latent times (theta = 1): E1
  # with a negligible hazard of the terminal event, and E2, the latent time
  # of the terminal event with hazard 1
  e01 <- run(h01.hazard = 1, h02.hazard = 1e-300, gumbel.theta = 1)$e1_surv_time
  e02 <- run(h01.hazard = 1, h02.hazard = 1, gumbel.theta = 1)$e2_surv_time
  hz <- list(h01.hazard = list(0.10, 0.07), h02.hazard = list(0.03, 0.04))
  d0 <- do.call(run, hz)
  d <- do.call(run, c(hz, list(gumbel.theta = list(1.5, 3))))
  expect_identical(names(d), names(d0))
  keep <- c("sim", "group", "accrual_time", "dropout_time", "e1_dropout_time")
  expect_identical(d[keep], d0[keep])
  expect_true(all(d$switched == 0L) && all(is.na(d$switch_time)))
  a <- ifelse(d$group == 1, 0.10, 0.07)
  b <- ifelse(d$group == 1, 0.03, 0.04)
  th <- ifelse(d$group == 1, 1.5, 3)
  # H01(T01) = (E1 / V)^(1 / theta) and H02(T02) = (E2 / V)^(1 / theta): the
  # order of the latent times does not depend on V, and V cancels in the
  # ratio of the cumulative hazards of a subject with the intermediate event
  expect_equal(as.integer(d$intermediate),
               as.integer(e01^(1 / th) / a < e02^(1 / th) / b))
  p <- d$intermediate == 1L
  expect_true(any(p) && any(!p))
  expect_equal(th[p] * (log(a[p] * d$e1_surv_time[p]) - log(b[p] * d$e2_surv_time[p])),
               log(e01[p]) - log(e02[p]), tolerance = 1e-10)
  expect_identical(d$e1_surv_time[!p], d$e2_surv_time[!p])
  v <- e02 / (b * d$e2_surv_time)^th
  expect_true(all(is.finite(v) & v > 0))
  expect_true(all(d$e1_tte == pmin(d$e1_surv_time, d$dropout_time,
                                    d$e1_dropout_time)))
  expect_true(all(d$e2_tte == pmin(d$e2_surv_time, d$dropout_time)))
  # theta = 1: the latent times of the model without the copula and without
  # h12.* (h12 = h02)
  d1 <- do.call(run, c(hz, list(gumbel.theta = 1)))
  k1 <- c(keep, "e1_surv_time", "e1_tte", "e1_event", "intermediate")
  expect_identical(d1[k1], d0[k1])
  p1 <- d0$intermediate == 0L
  expect_identical(d1$e2_surv_time[p1], d0$e2_surv_time[p1])
  # With theta = 1, T02 = E2 / h02
  expect_equal((b * d1$e2_surv_time) / e02, rep(1, length(e02)), tolerance = 1e-12)
})

test_that("simdata_fast (illness-death): gumbel.theta with piecewise hazards and subgroups", {
  base <- list(nsim = 20, n = 200, a.time = c(0, 6), a.rate = 200 / 6,
               prevalence = c(0.4, 0.6), seed = 84)
  run <- function(...) do.call(simdata_fast, c(base, list(...)))
  e01 <- run(h01.hazard = 1, h02.hazard = 1e-300, gumbel.theta = 1)$e1_surv_time
  e02 <- run(h01.hazard = 1, h02.hazard = 1, gumbel.theta = 1)$e2_surv_time
  # One group: a list is per subgroup cell
  d <- run(h01.hazard = c(0.10, 0.05), h01.time = c(0, 6, Inf),
           h02.hazard = 0.03, gumbel.theta = list(2, 1.2))
  expect_true("subgroup" %in% names(d))
  th <- c(2, 1.2)[d$subgroup]
  H01 <- function(t) 0.10 * pmin(t, 6) + 0.05 * pmax(t - 6, 0)
  v <- e02 / (0.03 * d$e2_surv_time)^th
  expect_true(all(is.finite(v) & v > 0))
  p <- d$intermediate == 1L
  expect_true(any(p) && any(!p))
  expect_equal(H01(d$e1_surv_time[p])^th[p] * v[p], e01[p], tolerance = 1e-10)
  # Without the intermediate event, T01 is not before T02
  expect_true(all(H01(d$e2_surv_time[!p])^th[!p] * v[!p] <= e01[!p] * (1 + 1e-10)))
  expect_identical(d$e1_surv_time[!p], d$e2_surv_time[!p])
})

test_that("simdata_fast (illness-death): gumbel.theta input validation", {
  ib <- list(nsim = 2, n = c(20, 20), a.time = c(0, 1), a.prop = 1,
             h01.hazard = 0.1, h02.hazard = 0.05)
  err <- function(extra, msg, ...) {
    expect_error(do.call(simdata_fast, c(ib, extra)), msg, ...)
  }
  cb <- "'gumbel.theta' cannot be combined with 'h12.*'"
  err(list(gumbel.theta = 2, h12.hazard = 0.1), cb, fixed = TRUE)
  err(list(gumbel.theta = 2, h12.median = 5), cb, fixed = TRUE)
  err(list(gumbel.theta = 2, h12.time = c(0, Inf)), cb, fixed = TRUE)
  err(list(gumbel.theta = 2, switch.prop = 0.3, h12.switch.hazard = 0.1), cb,
      fixed = TRUE)
  err(list(gumbel.theta = 2, h1s.hazard = 0.1, h12.switch.hazard = 0.1), cb,
      fixed = TRUE)
  err(list(gumbel.theta = 2, h0s.hazard = 0.1, h12.switch.hazard = 0.1), cb,
      fixed = TRUE)
  err(list(gumbel.theta = 2, switch.clock = "forward"), cb, fixed = TRUE)
  err(list(gumbel.theta = 2, switch.start = 3), cb, fixed = TRUE)
  err(list(gumbel.theta = 0.5), "single number of at least 1")
  err(list(gumbel.theta = NA_real_), "single number of at least 1")
  err(list(gumbel.theta = c(2, 3)), "single number of at least 1")
  err(list(gumbel.theta = list(2, 0.9)), "single number of at least 1")
  err(list(gumbel.theta = list(2, NULL)), "single number of at least 1")
  err(list(gumbel.theta = list(2, 2, 2)), "list of length 2")
  expect_error(
    simdata_fast(nsim = 2, n = 50, a.time = c(0, 1), a.prop = 1,
                 e.hazard = 0.1, gumbel.theta = 2),
    "'gumbel.theta' is used only with the illness-death model", fixed = TRUE)
  expect_error(
    simdata_fast(nsim = 2, n = 50, a.time = c(0, 1), a.prop = 1,
                 e.hazard = 0.1, gumbel.theta = 2, adaptable = TRUE),
    "'gumbel.theta' is used only with the illness-death model", fixed = TRUE)
})
