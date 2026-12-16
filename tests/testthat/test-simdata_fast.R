test_that("simdata_fast: structure and schema, no subgroups, two groups", {
  set.seed(1)
  dat <- simdata_fast(
    nsim = 50, n = c(100, 120), a.time = c(0, 12), a.prop = 1,
    e.hazard = list(log(2) / 12, log(2) / 18),
    d.median = list(36, 36), seed = 1
  )

  expect_s3_class(dat, "data.frame")
  expect_equal(nrow(dat), 50 * (100 + 120))
  expect_identical(names(dat),
                   c("sim", "group", "accrual_time", "surv_time",
                     "dropout_time", "tte", "event", "calendar_time"))
  expect_setequal(unique(dat$group), c(1, 2))
  expect_true(all(dat$tte == pmin(dat$surv_time, dat$dropout_time)))
  expect_true(all(dat$event == as.integer(dat$surv_time <= dat$dropout_time)))
  expect_equal(dat$calendar_time, dat$accrual_time + dat$tte, tolerance = 1e-12)
})

test_that("simdata_fast: rows are interleaved in (sim, group) order", {
  set.seed(2)
  nc <- 30; nt <- 40
  dat <- simdata_fast(
    nsim = 10, n = c(nc, nt), a.time = c(0, 10), a.prop = 1,
    e.hazard = list(log(2) / 10, log(2) / 14), seed = 2
  )
  # Within each simulation the first nc rows are control, the next nt treatment.
  for (s in 1:10) {
    block <- dat[dat$sim == s, ]
    expect_equal(block$group, c(rep(1, nc), rep(2, nt)))
  }
})

test_that("simdata_fast: reproducible from seed, sensitive to seed", {
  args <- list(nsim = 20, n = c(50, 50), a.time = c(0, 8), a.prop = 1,
               e.hazard = list(log(2) / 10, log(2) / 12), d.median = list(30, 30))
  a <- do.call(simdata_fast, c(args, list(seed = 123)))
  b <- do.call(simdata_fast, c(args, list(seed = 123)))
  c2 <- do.call(simdata_fast, c(args, list(seed = 124)))

  expect_equal(a$surv_time, b$surv_time, tolerance = 0)
  expect_equal(a$accrual_time, b$accrual_time, tolerance = 0)
  expect_false(isTRUE(all.equal(a$surv_time, c2$surv_time)))
})

test_that("simdata_fast: single-group mode", {
  set.seed(3)
  dat <- simdata_fast(
    nsim = 30, n = 80, a.time = c(0, 12), a.prop = 1,
    e.hazard = log(2) / 12, seed = 3
  )
  expect_equal(nrow(dat), 30 * 80)
  expect_setequal(unique(dat$group), 1)
  expect_true(all(is.infinite(dat$dropout_time)))  # no dropout supplied
  expect_true(all(dat$event == 1L))
})

test_that("simdata_fast: exponential survival recovers the hazard", {
  set.seed(4)
  haz <- log(2) / 15
  dat <- simdata_fast(
    nsim = 1, n = 50000, a.time = c(0, 1), a.prop = 1,
    e.hazard = haz, seed = 4
  )
  # MLE of an exponential rate with full follow-up is 1 / mean(time).
  expect_equal(1 / mean(dat$surv_time), haz, tolerance = 0.03)
})

test_that("simdata_fast: piecewise survival changes hazard at breakpoints", {
  set.seed(5)
  dat <- simdata_fast(
    nsim = 1, n = 80000, a.time = c(0, 1), a.prop = 1,
    e.hazard = c(0.05, 0.30), e.time = c(0, 6, Inf), seed = 5
  )
  # Early hazard low, late hazard high: empirical hazard over [0,6) should be
  # well below that over [6, Inf).
  early <- mean(dat$surv_time < 6)
  expect_gt(mean(dat$surv_time >= 6), 0.2)
  # Crude check: fraction failing before 6 is approximately 1 - exp(-0.05 * 6).
  expect_equal(early, 1 - exp(-0.05 * 6), tolerance = 0.03)
})

test_that("simdata_fast: prevalence is recovered (single factor)", {
  set.seed(6)
  prev <- c(0.6, 0.4)
  dat <- simdata_fast(
    nsim = 1, n = 60000, a.time = c(0, 1), a.prop = 1,
    e.hazard = log(2) / 12, prevalence = prev, seed = 6
  )
  expect_true("subgroup" %in% names(dat))
  tab <- prop.table(table(dat$subgroup))
  expect_equal(as.numeric(tab), prev, tolerance = 0.02)
})

test_that("simdata_fast: independent multi-factor prevalence", {
  set.seed(7)
  prev <- list(c(0.5, 0.5), c(0.7, 0.3))
  dat <- simdata_fast(
    nsim = 1, n = 60000, a.time = c(0, 1), a.prop = 1,
    e.hazard = log(2) / 12, prevalence = prev, seed = 7
  )
  expect_true(all(c("subgroup1", "subgroup2") %in% names(dat)))
  expect_equal(as.numeric(prop.table(table(dat$subgroup1))),
               c(0.5, 0.5), tolerance = 0.02)
  expect_equal(as.numeric(prop.table(table(dat$subgroup2))),
               c(0.7, 0.3), tolerance = 0.02)
})

test_that("simdata_fast: per-cell subgroup hazards are recovered", {
  set.seed(8)
  # One factor, two cells, with cell-specific survival hazards.
  dat <- simdata_fast(
    nsim = 1, n = 80000, a.time = c(0, 1), a.prop = 1,
    e.hazard = list(0.05, 0.20),       # per-cell hazards
    prevalence = c(0.5, 0.5), seed = 8
  )
  h1 <- 1 / mean(dat$surv_time[dat$subgroup == 1])
  h2 <- 1 / mean(dat$surv_time[dat$subgroup == 2])
  expect_equal(h1, 0.05, tolerance = 0.01)
  expect_equal(h2, 0.20, tolerance = 0.02)
})

test_that("simdata_fast: two-group subgroup simultaneous recovery", {
  set.seed(9)
  dat <- simdata_fast(
    nsim = 1, n = c(40000, 40000), a.time = c(0, 1), a.prop = 1,
    e.hazard = list(log(2) / 12, log(2) / 20),
    prevalence = c(0.6, 0.4), seed = 9
  )
  expect_setequal(unique(dat$group), c(1, 2))
  expect_true("subgroup" %in% names(dat))
  # Group hazards recovered marginally over subgroups.
  hc <- 1 / mean(dat$surv_time[dat$group == 1])
  ht <- 1 / mean(dat$surv_time[dat$group == 2])
  expect_equal(hc, log(2) / 12, tolerance = 0.02)
  expect_equal(ht, log(2) / 20, tolerance = 0.02)
  # Prevalence recovered within each group.
  expect_equal(as.numeric(prop.table(table(dat$subgroup[dat$group == 1]))),
               c(0.6, 0.4), tolerance = 0.02)
})

test_that("simdata_fast: dropout produces censoring", {
  set.seed(10)
  no_drop <- simdata_fast(nsim = 1, n = 20000, a.time = c(0, 1), a.prop = 1,
                          e.hazard = log(2) / 12, seed = 10)
  with_drop <- simdata_fast(nsim = 1, n = 20000, a.time = c(0, 1), a.prop = 1,
                            e.hazard = log(2) / 12, d.median = 12, seed = 10)
  expect_true(all(no_drop$event == 1L))
  expect_lt(mean(with_drop$event), 1)
  expect_gt(mean(with_drop$event), 0.3)
})

test_that("simdata_fast: fixed.alloc gives deterministic subgroup counts", {
  set.seed(11)
  n_one <- 100
  dat <- simdata_fast(
    nsim = 5, n = n_one, a.time = c(0, 1), a.prop = 1,
    e.hazard = log(2) / 12, prevalence = c(0.6, 0.4),
    fixed.alloc = TRUE, seed = 11
  )
  # Each simulation has identical, deterministic cell counts.
  for (s in 1:5) {
    cnt <- as.numeric(table(dat$subgroup[dat$sim == s]))
    expect_equal(cnt, c(60, 40))
  }
})

test_that("simdata_fast: degenerate prevalence equals no-subgroup output", {
  a <- simdata_fast(nsim = 10, n = c(50, 50), a.time = c(0, 8), a.prop = 1,
                    e.hazard = list(log(2) / 10, log(2) / 12), seed = 77)
  b <- simdata_fast(nsim = 10, n = c(50, 50), a.time = c(0, 8), a.prop = 1,
                    e.hazard = list(log(2) / 10, log(2) / 12),
                    prevalence = c(1), seed = 77)
  expect_equal(a$surv_time, b$surv_time, tolerance = 0)
  expect_equal(a$tte, b$tte, tolerance = 0)
})

test_that("simdata_fast: two-group with per-cell control hazards (nested list)", {
  set.seed(12)
  # Control has cell-specific hazards (three cells), treatment shares one.
  dat <- simdata_fast(
    nsim = 1, n = c(60000, 60000), a.time = c(0, 1), a.prop = 1,
    e.hazard = list(list(0.10, 0.08, 0.06), 0.05),
    prevalence = c(0.4, 0.3, 0.3), seed = 12
  )
  expect_setequal(unique(dat$group), c(1, 2))
  # Control cell hazards recovered.
  for (cl in 1:3) {
    h <- 1 / mean(dat$surv_time[dat$group == 1 & dat$subgroup == cl])
    expect_equal(h, c(0.10, 0.08, 0.06)[cl], tolerance = 0.02,
                 info = paste("control cell", cl))
  }
  # Treatment hazard is common across cells.
  ht <- 1 / mean(dat$surv_time[dat$group == 2])
  expect_equal(ht, 0.05, tolerance = 0.01)
})

test_that("simdata_fast: input validation", {
  expect_error(
    simdata_fast(nsim = 5, n = c(1, 2, 3), a.time = c(0, 1), a.prop = 1,
                 e.hazard = log(2) / 12),
    "scalar .total N., a vector of length 2")
  expect_error(
    simdata_fast(nsim = 5, n = 50, a.time = c(0, 1), a.rate = 1),
    "One of 'e.hazard' or 'e.median'")
  expect_error(
    simdata_fast(nsim = 5, n = 50, a.time = c(0, 1), a.prop = 1,
                 e.hazard = log(2) / 12, e.median = 12),
    "exactly one of")
  expect_error(
    simdata_fast(nsim = 5, n = 50, a.time = c(0, 1), a.rate = 5,
                 e.hazard = log(2) / 12),
    "a.rate")
  expect_error(
    simdata_fast(nsim = 5, n = 50, a.time = c(0, 1), a.prop = 1,
                 e.hazard = c(0.05, 0.2)),
    "e.time")
})

# ------------------------------------------------------------------ #
#  Accrual specification: absolute rate, final-interval completion,
#  proportions, and deterministic per-interval counts
# ------------------------------------------------------------------ #

test_that("simdata_fast: a.rate places deterministic per-interval counts", {
  dat <- simdata_fast(
    nsim = 7, n = 360, a.time = c(0, 12, 24), a.rate = c(10, 20),
    e.median = 18, seed = 1)
  per_sim <- split(dat$accrual_time, dat$sim)
  cnt1 <- vapply(per_sim, function(a) sum(a < 12), integer(1))
  expect_true(all(cnt1 == 120))
  expect_true(all(vapply(per_sim, length, integer(1)) == 360))
  expect_true(all(dat$accrual_time >= 0 & dat$accrual_time < 24))
})

test_that("simdata_fast: a.rate completes the final interval from the total", {
  dat <- simdata_fast(
    nsim = 5, n = 500, a.time = c(0, 12), a.rate = c(20, 30),
    e.median = 18, seed = 1)
  per_sim <- split(dat$accrual_time, dat$sim)
  cnt1 <- vapply(per_sim, function(a) sum(a < 12), integer(1))
  expect_true(all(cnt1 == 240))
  end_time <- 12 + 260 / 30
  expect_lt(max(dat$accrual_time), end_time + 1e-8)
  expect_gt(max(dat$accrual_time), 12)
})

test_that("simdata_fast: a.prop distributes the total by proportion", {
  dat <- simdata_fast(
    nsim = 4, n = 100, a.time = c(0, 6, 12), a.prop = c(0.3, 0.7),
    e.median = 18, seed = 1)
  per_sim <- split(dat$accrual_time, dat$sim)
  cnt1 <- vapply(per_sim, function(a) sum(a < 6), integer(1))
  expect_true(all(cnt1 == 30))
  expect_true(all(dat$accrual_time <= 12))
})

test_that("simdata_fast: accrual counts split across two groups", {
  dat <- simdata_fast(
    nsim = 3, n = c(180, 180), a.time = c(0, 12, 24), a.rate = c(10, 20),
    e.median = list(18, 18), seed = 2)
  per_sim <- split(dat$accrual_time, dat$sim)
  cnt1 <- vapply(per_sim, function(a) sum(a < 12), integer(1))
  expect_true(all(cnt1 == 120))
})

test_that("simdata_fast: accrual specification validation", {
  # absolute rate inconsistent with the total
  expect_error(
    simdata_fast(nsim = 2, n = 500, a.time = c(0, 12, 24), a.rate = c(10, 20),
                 e.median = 18),
    "implies")
  # a.rate with an invalid length
  expect_error(
    simdata_fast(nsim = 2, n = 50, a.time = c(0, 1), a.rate = c(1, 2, 3),
                 e.median = 18),
    "a.rate")
  # exactly one of a.rate / a.prop must be supplied
  expect_error(
    simdata_fast(nsim = 2, n = 50, a.time = c(0, 12), a.rate = 50 / 12,
                 a.prop = 1, e.median = 18),
    "exactly one of 'a.rate'")
  expect_error(
    simdata_fast(nsim = 2, n = 50, a.time = c(0, 12), e.median = 18),
    "exactly one of 'a.rate'")
  # a.prop length must match the number of intervals
  expect_error(
    simdata_fast(nsim = 2, n = 50, a.time = c(0, 6, 12), a.prop = 1,
                 e.median = 18),
    "a.prop")
})

test_that("simdata_fast: a scalar n is split without losing subjects", {
  df <- simdata_fast(nsim = 2, n = 7, a.time = c(0, 7), a.rate = 1,
                     e.hazard = list(0.1, 0.08), seed = 1)
  expect_equal(nrow(df), 14)
  expect_equal(as.vector(table(df$group[df$sim == 1])), c(4, 3))
  df2 <- simdata_fast(nsim = 2, n = 301, a.time = c(0, 12), a.prop = 1,
                      e.hazard = list(0.1, 0.08), seed = 1)
  expect_equal(nrow(df2), 602)
  expect_error(simdata_fast(nsim = 2, n = 100, alloc = c(1, 1, 1),
                            a.time = c(0, 12), a.prop = 1,
                            e.hazard = list(0.1, 0.08)), "alloc")
  expect_error(simdata_fast(nsim = 2, n = 100, alloc = c(1, -1),
                            a.time = c(0, 12), a.prop = 1,
                            e.hazard = list(0.1, 0.08)), "alloc")
})

test_that("simdata_fast: hazards and piecewise breakpoints are validated", {
  expect_error(simdata_fast(nsim = 2, n = 50, a.time = c(0, 1), a.prop = 1,
                            e.hazard = c(0.05, 0.2), e.time = c(3, 6, Inf)),
               "start at 0")
  expect_error(simdata_fast(nsim = 2, n = 50, a.time = c(0, 1), a.prop = 1,
                            e.hazard = c(0.05, 0.2, 0.1),
                            e.time = c(0, 12, 6, Inf)),
               "strictly increasing")
  expect_error(simdata_fast(nsim = 2, n = 50, a.time = c(0, 1), a.prop = 1,
                            e.hazard = -0.1), "non-negative")
  expect_error(simdata_fast(nsim = 2, n = 50, a.time = c(0, 1), a.prop = 1,
                            e.median = -5), "non-negative")
})

test_that("simdata_fast: fixed.alloc subgroups are not tied to the accrual order", {
  df <- simdata_fast(nsim = 200, n = 150, a.time = c(0, 6, 12),
                     a.rate = c(5, 20), e.hazard = 0.05,
                     prevalence = c(0.2, 0.8), fixed.alloc = TRUE, seed = 11)
  # Fixed counts: 30 and 120 subjects in every simulation.
  cnt <- tapply(df$subgroup == 1L, df$sim, sum)
  expect_true(all(cnt == 30))
  # The 30 subjects enrolled in [0, 6] are a random draw from the 150, so on
  # average 20% of them are in subgroup 1 (it was 100% before the fix).
  early <- df$accrual_time < 6
  expect_lt(abs(mean(df$subgroup[early] == 1L) - 0.2), 0.03)
})

test_that("simdata_fast: fixed.alloc counts are robust to floating-point shares", {
  # Hand calculation: 100 * 0.29 is 28.999... in floating point but the
  # intended count is 29.
  df <- simdata_fast(nsim = 1, n = 100, a.time = c(0, 12), a.prop = 1,
                     e.hazard = 0.05, prevalence = c(0.71, 0.29),
                     fixed.alloc = TRUE, seed = 12)
  expect_equal(as.vector(table(df$subgroup)), c(71, 29))
})

test_that("simdata_fast: scalar n with alloc equals per-group n (issue #2)", {
  # A scalar total split by 'alloc' must reproduce the per-group
  # specification exactly, including subgroups with per-cell hazards.
  args <- list(nsim = 20, a.time = c(0, 12), a.rate = 300 / 12,
               e.hazard = list(list(0.10, 0.08, 0.06), 0.05),
               prevalence = c(0.5, 0.3, 0.2), seed = 3)
  ref <- do.call(simdata_fast, c(list(n = c(150, 150)), args))
  expect_identical(do.call(simdata_fast,
                           c(list(n = 300, alloc = c(1, 1)), args)), ref)
  # A nested (per-group, per-cell) list also signals two groups without alloc.
  expect_identical(do.call(simdata_fast, c(list(n = 300), args)), ref)
  # Unequal allocation.
  ref2 <- do.call(simdata_fast, c(list(n = c(100, 200)), args))
  expect_identical(do.call(simdata_fast,
                           c(list(n = 300, alloc = c(1, 2)), args)), ref2)
})

test_that("simdata_fast: with subgroups, alloc decides per-group versus per-cell lists", {
  base <- list(nsim = 5, a.time = c(0, 12), a.prop = 1,
               e.hazard = list(0.10, 0.05), prevalence = c(0.5, 0.5),
               seed = 21)
  # Scalar n without alloc: one group, per-cell hazards (unchanged behavior).
  one <- do.call(simdata_fast, c(list(n = 200), base))
  expect_equal(unique(one$group), 1L)
  # Scalar n with alloc: two groups, per-group hazards, as with n = c(100, 100).
  two <- do.call(simdata_fast, c(list(n = 200, alloc = c(1, 1)), base))
  ref <- do.call(simdata_fast, c(list(n = c(100, 100)), base))
  expect_identical(two, ref)
})

test_that("simdata_fast: a shared (non-list) dropout works with two groups and subgroups", {
  base <- list(nsim = 5, n = c(100, 100), a.time = c(0, 12), a.prop = 1,
               e.hazard = list(0.10, 0.05), prevalence = c(0.5, 0.5),
               seed = 22)
  shared <- do.call(simdata_fast, c(base, list(d.hazard = 0.01)))
  per_group <- do.call(simdata_fast, c(base, list(d.hazard = list(0.01, 0.01))))
  expect_identical(shared, per_group)
})

test_that("simdata_fast: list lengths are checked instead of silently truncated", {
  expect_error(
    simdata_fast(nsim = 2, n = c(50, 50), a.time = c(0, 12), a.prop = 1,
                 e.hazard = list(0.10, 0.08, 0.05)),
    "list of length 2")
  expect_error(
    simdata_fast(nsim = 2, n = 100, a.time = c(0, 12), a.prop = 1,
                 e.hazard = list(0.10, 0.08, 0.05), prevalence = c(0.5, 0.5)),
    "one element per subgroup cell")
  expect_error(
    simdata_fast(nsim = 2, n = c(50, 50), a.time = c(0, 12), a.prop = 1,
                 e.hazard = list(list(0.10, 0.08), 0.05),
                 prevalence = c(0.3, 0.3, 0.4)),
    "one element per subgroup cell")
})

test_that("simdata_fast: per-cell breakpoints are used in a one-group simulation", {
  # Cell 2 has hazard 0.2 on [0, 3) and 0.1 afterwards, so
  # P(T > 6) = exp(-0.2 * 3 - 0.1 * 3) = exp(-0.9), about 0.407 (hand
  # calculation). Using cell 1's breakpoint 6 instead would give exp(-1.2),
  # about 0.301.
  df <- simdata_fast(nsim = 1, n = 40000, a.time = c(0, 1), a.prop = 1,
                     e.hazard = list(c(0.1, 0.05), c(0.2, 0.1)),
                     e.time = list(c(0, 6, Inf), c(0, 3, Inf)),
                     prevalence = c(0.5, 0.5), seed = 23)
  expect_equal(unique(df$group), 1L)
  p2 <- mean(df$surv_time[df$subgroup == 2L] > 6)
  expect_lt(abs(p2 - exp(-0.9)), 0.02)
})

test_that("simdata_fast: group-specific prevalence must have matching factor levels", {
  expect_error(
    simdata_fast(nsim = 2, n = c(50, 50), a.time = c(0, 12), a.prop = 1,
                 e.hazard = 0.1,
                 prevalence = list(control   = list(c(0.5, 0.5), c(0.3, 0.3, 0.4)),
                                   treatment = list(c(0.3, 0.3, 0.4), c(0.5, 0.5)))),
    "levels per factor")
})

test_that("simdata_fast: stream gives reproducible and distinct batches", {
  args <- list(nsim = 5, n = c(50, 50), a.time = c(0, 6), a.rate = 100 / 6,
               e.median = list(10, 12), seed = 77)
  b1  <- do.call(simdata_fast, c(args, list(stream = 1)))
  b2  <- do.call(simdata_fast, c(args, list(stream = 2)))
  b1b <- do.call(simdata_fast, c(args, list(stream = 1)))
  # Same stream, same data, whatever was generated in between.
  expect_identical(b1b, b1)
  expect_false(isTRUE(all.equal(b1$surv_time, b2$surv_time)))
  # Without 'stream' the seeding of the versions before 'stream' existed is
  # unchanged: the accrual times of the first group are the first uniform
  # draws of dqrng after dqset.seed(seed), and its survival times are the
  # exponential draws that follow (the accrual times are drawn for all
  # simulated trials before the survival times). The values themselves are
  # compared with FastSurvival 1.0.0 in the next test.
  old <- simdata_fast(nsim = 10000, n = c(25, 25), a.time = c(3, 12.5),
                      a.prop = 1, e.median = list(4.3, 5.811), seed = 2)
  dqrng::dqset.seed(2)
  u <- dqrng::dqrunif(10000 * 25)
  e <- dqrng::dqrexp(6)
  expect_equal(head(old$accrual_time, 6), 3 + 9.5 * u[1:6], tolerance = 1e-12)
  expect_equal(head(old$surv_time, 6), e * 4.3 / log(2), tolerance = 1e-12)
  # The illness-death and multi-arm modes use the same stream mechanism.
  id_args <- list(nsim = 3, n = c(40, 40), a.time = c(0, 6), a.rate = 80 / 6,
                  h01.hazard = list(0.10, 0.07), h02.hazard = list(0.05, 0.04),
                  seed = 5)
  expect_identical(do.call(simdata_fast, c(id_args, list(stream = 3))),
                   do.call(simdata_fast, c(id_args, list(stream = 3))))
  k_args <- list(nsim = 3, n = c(40, 40, 40), a.time = c(0, 6),
                 a.rate = 120 / 6, e.median = list(10, 12, 14), seed = 6)
  k1 <- do.call(simdata_fast, c(k_args, list(stream = 1)))
  k2 <- do.call(simdata_fast, c(k_args, list(stream = 2)))
  expect_false(isTRUE(all.equal(k1$surv_time, k2$surv_time)))

  expect_error(simdata_fast(nsim = 2, n = 20, a.time = c(0, 6),
                            a.rate = 20 / 6, e.median = 10, stream = 1),
               "requires 'seed'")
  expect_error(do.call(simdata_fast, c(args, list(stream = -1))),
               "non-negative whole number")
  expect_error(do.call(simdata_fast, c(args, list(stream = 1.5))),
               "non-negative whole number")
})

test_that("simdata_fast without stream gives the data of FastSurvival 1.0.0", {
  # The first rows below were printed by the mrct-regional-consistency
  # vignette of FastSurvival 1.0.0 on CRAN (seed = 2; nsim must be 10000, see
  # the test above). The survival times depend on the exponential draws of
  # the installed build of dqrng, which differed on the R-devel Windows
  # machine of win-builder in December 2026, so they are compared off CRAN.
  skip_on_cran()
  old <- simdata_fast(nsim = 10000, n = c(25, 25), a.time = c(3, 12.5),
                      a.prop = 1, e.median = list(4.3, 5.811), seed = 2)
  expect_equal(head(old$accrual_time, 6),
               c(8.314255, 10.349985, 5.726526, 7.179403, 5.562820, 9.503599),
               tolerance = 1e-6)
  expect_equal(head(old$surv_time, 6),
               c(1.589398, 1.604216, 3.582047, 3.952740, 1.644677, 15.446380),
               tolerance = 1e-6)
})

test_that("simdata_fast: a subject without a finite event or dropout time is censored", {
  # Cure model: zero hazard after month 24 and no dropout.
  df <- simdata_fast(nsim = 20, n = c(100, 100), a.time = c(0, 12),
                     a.rate = 200 / 12, e.hazard = list(c(0.1, 0), c(0.1, 0)),
                     e.time = c(0, 24, Inf), seed = 5)
  never <- !is.finite(df$surv_time)
  expect_true(any(never))
  expect_true(all(df$surv_time[!never] <= 24))
  expect_lt(abs(mean(never) - exp(-0.1 * 24)), 0.02)
  expect_equal(df$event, as.integer(!never))
  expect_true(all(df$tte[never] == Inf))

  # Event-driven looks count only finite events, and an unreached look keeps
  # the never-event subjects in follow-up (not counted as dropouts).
  n_ev <- tapply(df$event, df$sim, sum)
  looks <- c(min(n_ev), max(n_ev) + 1)
  res <- analysis_fast(df, control = 1, event.looks = looks)
  l1 <- res$look == 1
  expect_true(all(res$reached[l1]) && all(is.finite(res$cutoff[l1])))
  expect_true(all(!res$reached[!l1]) && all(is.na(res$cutoff[!l1])))
  expect_true(all(res$n.dropout[!l1] == 0))
  cut <- cutoff_fast(df, event.looks = looks)
  expect_equal(unname(cut[, 1]), res$cutoff[l1])
  expect_true(all(is.na(cut[, 2])))
})

test_that("simdata_fast: a single-level prevalence gives its subgroup column", {
  args <- list(nsim = 3, n = c(20, 20), a.time = c(0, 6), a.rate = 40 / 6,
               e.median = list(12, 18), seed = 3)
  a <- do.call(simdata_fast, c(args, list(prevalence = 1)))
  b <- do.call(simdata_fast, args)
  expect_true("subgroup" %in% names(a))
  expect_true(all(a$subgroup == 1L))
  # A single cell consumes no random numbers.
  expect_identical(a[names(b)], b)
  res <- analysis_fast(a, control = 1, time.looks = 12, by.subgroup = TRUE)
  expect_setequal(unique(res$population), c("overall", "subgroup_1"))
})

test_that("simdata_fast: 'n' must contain positive whole numbers", {
  base <- list(nsim = 2, a.time = c(0, 6), a.rate = 40 / 6,
               e.median = list(12, 18))
  for (bad in list(c(20, 20.5), c(20, 0), c(-20, 60), c(20, NA), 0, 10.5,
                   "20")) {
    expect_error(do.call(simdata_fast, c(base, list(n = bad))),
                 "positive whole numbers")
  }
})

test_that("simdata_fast: stream = 0 gives the same data as no stream", {
  args <- list(nsim = 3, n = c(30, 30), a.time = c(0, 6), a.rate = 10,
               e.median = list(12, 18), seed = 11)
  expect_identical(do.call(simdata_fast, c(args, list(stream = 0))),
                   do.call(simdata_fast, args))
  expect_false(identical(do.call(simdata_fast, c(args, list(stream = 1))),
                         do.call(simdata_fast, args)))
})

test_that("simdata_fast: a whole number up to rounding error is not truncated", {
  # 90 * 0.7 is 62.99999999999999 in floating point.
  n <- 90 * c(0.3, 0.7)
  expect_false(n[2] == 63)
  d <- simdata_fast(nsim = 2, n = n, a.time = c(0, 12), a.prop = 1,
                    e.median = list(12, 18), seed = 1)
  tab <- table(d$sim, d$group)
  expect_equal(as.vector(tab[, "1"]), c(27L, 27L))
  expect_equal(as.vector(tab[, "2"]), c(63L, 63L))
  # With fixed subgroup sizes, every simulated trial has the fixed cell counts
  # of the whole number (9 and 18 of 27, 21 and 42 of 63).
  df <- simdata_fast(nsim = 3, n = n, a.time = c(0, 12), a.prop = 1,
                     e.median = list(12, 18), prevalence = c(1, 2) / 3,
                     fixed.alloc = TRUE, seed = 1)
  for (s in 1:3) {
    ds <- df[df$sim == s, ]
    expect_equal(as.vector(table(ds$subgroup[ds$group == 1L])), c(9L, 18L))
    expect_equal(as.vector(table(ds$subgroup[ds$group == 2L])), c(21L, 42L))
  }
})

test_that("simdata_fast: error messages name the piecewise argument", {
  expect_error(
    simdata_fast(nsim = 1, n = c(10, 10), a.time = c(0, 1), a.prop = 1,
                 e.median = list(10, 10), d.hazard = c(0.01, 0.02)),
    "'d.time' must be supplied")
  expect_error(
    simdata_fast(nsim = 1, n = c(10, 10), a.time = c(0, 1), a.prop = 1,
                 e.median = list(10, 10), d.hazard = c(0.01, 0.02),
                 d.time = c(0, 6)),
    "length\\(d.time\\)")
  expect_error(
    simdata_fast(nsim = 1, n = c(10, 10), a.time = c(0, 1), a.prop = 1,
                 h01.hazard = c(0.1, 0.2), h02.hazard = 0.05),
    "'h01.time' must be supplied")
})

test_that("simdata_fast: nsim must be a whole number", {
  expect_error(simdata_fast(nsim = 2.5, n = c(10, 10), a.time = c(0, 1),
                            a.prop = 1, e.median = list(10, 10)),
               "'nsim' must be a positive whole number")
})

test_that("simdata_fast rounds nsim and stream within rounding error of a whole number", {
  ns <- 100 * 0.29  # 28.999999999999996, truncated to 28 before 1.2.0
  d <- simdata_fast(nsim = ns, n = c(5, 5), a.time = c(0, 1), a.prop = 1,
                    e.median = list(10, 10), seed = 1)
  expect_equal(length(unique(d$sim)), 29L)
  args <- list(nsim = 2, n = c(5, 5), a.time = c(0, 1), a.prop = 1,
               e.median = list(10, 10), seed = 1)
  s_f  <- do.call(simdata_fast, c(args, list(stream = ns)))
  s_29 <- do.call(simdata_fast, c(args, list(stream = 29)))
  s_28 <- do.call(simdata_fast, c(args, list(stream = 28)))
  expect_identical(s_f, s_29)
  expect_false(identical(s_f, s_28))
})

# ---- Arguments added in 2.1.0 ------------------------------------------------

test_that("simdata_fast: d1.* censors the first endpoint only", {
  base <- list(nsim = 40, n = c(150, 150), a.time = c(0, 12),
               a.rate = 300 / 12, h01.median = list(8, 12),
               h02.median = list(24, 30), d.hazard = 0.01, seed = 31)
  d0 <- do.call(simdata_fast, base)
  d1 <- do.call(simdata_fast, c(base, list(d1.hazard = 0.05)))
  # The column follows dropout_time. The draws of d1.* come after the other
  # draws of a group, so the control group (drawn first) has the latent
  # process and the terminal endpoint of the call without d1.*.
  expect_identical(names(d1), append(names(d0), "e1_dropout_time",
                                     after = match("dropout_time", names(d0))))
  same <- c("sim", "group", "accrual_time", "e1_surv_time", "e2_surv_time",
            "dropout_time", "e2_tte", "e2_event", "e2_calendar_time",
            "intermediate", "switched", "switch_time")
  ctl <- d0$group == 1L
  expect_identical(d1[ctl, same], d0[ctl, same])
  cens <- pmin(d1$dropout_time, d1$e1_dropout_time)
  expect_equal(d1$e1_tte, pmin(d1$e1_surv_time, cens))
  expect_identical(d1$e1_event, as.integer(d1$e1_surv_time <= cens))
  expect_equal(d1$e1_calendar_time, d1$accrual_time + d1$e1_tte)
  expect_true(sum(d1$e1_event) < sum(d0$e1_event))
  # Exponential with hazard 0.05: mean 20 (standard error about 0.12 here).
  expect_equal(mean(d1$e1_dropout_time), 20, tolerance = 0.03)
  # Per group, by median, and piecewise
  d2 <- do.call(simdata_fast, c(base, list(d1.median = list(Inf, 10))))
  expect_true(all(is.infinite(d2$e1_dropout_time[d2$group == 1])))
  expect_equal(median(d2$e1_dropout_time[d2$group == 2]), 10,
               tolerance = 0.08)
  d3 <- do.call(simdata_fast, c(base, list(d1.hazard = c(0, 0.1),
                                           d1.time = c(0, 6, Inf))))
  expect_true(all(d3$e1_dropout_time >= 6))
})

test_that("simdata_fast: d1.* input validation", {
  expect_error(simdata_fast(nsim = 2, n = c(10, 10), a.time = c(0, 1),
                            a.prop = 1, e.median = list(12, 18),
                            d1.hazard = 0.01),
               "used only with the illness-death model")
  expect_error(simdata_fast(nsim = 2, n = c(10, 10), a.time = c(0, 1),
                            a.prop = 1, h01.median = 8, h02.median = 24,
                            d1.hazard = 0.01, d1.median = 12),
               "exactly one of 'd1.hazard' and 'd1.median'")
  expect_error(simdata_fast(nsim = 2, n = c(10, 10), a.time = c(0, 1),
                            a.prop = 1, h01.median = 8, h02.median = 24,
                            d1.time = c(0, 6, Inf)),
               "'d1.time' requires")
})

test_that("simdata_fast: switch.start delays switching after the intermediate event", {
  base <- list(nsim = 40, n = c(150, 150), a.time = c(0, 12),
               a.rate = 300 / 12, h01.median = list(8, 12),
               h02.median = list(24, 30), switch.prop = list(0.5, 0),
               h1s.hazard = list(0.05, 0), h12.switch.median = list(36, 36),
               seed = 32)
  d0 <- do.call(simdata_fast, base)
  ds <- do.call(simdata_fast, c(base, list(switch.start = 18)))
  sw <- ds$switched == 1
  # Nobody switches before the calendar time 18.
  expect_true(all(ds$accrual_time[sw] + ds$switch_time[sw] >= 18 - 1e-9))
  expect_true(any(d0$switched == 1 &
                    d0$accrual_time + d0$switch_time < 18))
  expect_true(sum(ds$switched) < sum(d0$switched))
  # The first endpoint is not affected, and no random numbers are added.
  pfs <- c("sim", "group", "accrual_time", "e1_surv_time", "dropout_time",
           "e1_tte", "e1_event", "intermediate")
  expect_identical(ds[pfs], d0[pfs])
  # Subjects whose intermediate event comes after the switching time of
  # their enrollment are unchanged.
  late <- ds$intermediate == 1 &
    ds$e1_surv_time >= pmax(18 - ds$accrual_time, 0)
  expect_identical(ds[late, ], d0[late, ])
  # switch.start = 0 is the default
  expect_identical(do.call(simdata_fast, c(base, list(switch.start = 0))), d0)
})

test_that("simdata_fast: switch.start input validation", {
  expect_error(simdata_fast(nsim = 2, n = c(10, 10), a.time = c(0, 1),
                            a.prop = 1, h01.median = 8, h02.median = 24,
                            switch.start = -1),
               "'switch.start' must be a single non-negative number")
  expect_error(simdata_fast(nsim = 2, n = c(10, 10), a.time = c(0, 1),
                            a.prop = 1, e.median = list(12, 18),
                            switch.start = 6),
               "used only with the illness-death model")
  expect_error(simdata_fast(nsim = 2, n = c(10, 10), a.time = c(0, 1),
                            a.prop = 1, h01.median = 8, h02.median = 24,
                            h0s.hazard = 0.01, h12.switch.median = 36,
                            switch.start = 6),
               "cannot be combined with switching before")
})

test_that("simdata_fast: e.dist gives the distribution functions of R", {
  base <- list(nsim = 20, n = c(100, 100), a.time = c(0, 12),
               a.rate = 200 / 12, d.hazard = 0.01, seed = 33)
  # The unit exponential draws E: the survival time with hazard 1
  d_e <- do.call(simdata_fast, c(base, list(e.hazard = list(1, 1))))
  e <- d_e$surv_time
  shp <- list(0.8, 1.5)
  scl <- list(12, 20)
  a <- ifelse(d_e$group == 1, 0.8, 1.5)
  b <- ifelse(d_e$group == 1, 12, 20)
  for (dist in c("weibull", "lognormal", "loglogistic")) {
    d <- do.call(simdata_fast, c(base, list(e.dist = dist, e.shape = shp,
                                            e.scale = scl)))
    s <- switch(dist,
      weibull = stats::pweibull(d$surv_time, a, b, lower.tail = FALSE),
      lognormal = stats::plnorm(d$surv_time, log(b), a, lower.tail = FALSE),
      loglogistic = 1 / (1 + (d$surv_time / b)^a))
    # S(T) = exp(-E), with the same random numbers as the exponential
    expect_equal(s, exp(-e), tolerance = 1e-10)
    keep <- c("sim", "group", "accrual_time", "dropout_time")
    expect_identical(d[keep], d_e[keep])
    expect_equal(d$tte, pmin(d$surv_time, d$dropout_time))
  }
  # A Weibull distribution with shape 1 is the exponential distribution.
  d_w <- do.call(simdata_fast, c(base, list(e.dist = "weibull", e.shape = 1,
                                            e.scale = list(10, 20))))
  d_x <- do.call(simdata_fast, c(base, list(e.hazard = list(0.1, 0.05))))
  expect_equal(d_w, d_x, tolerance = 1e-12)
})

test_that("simdata_fast: e.dist with subgroups and with more than two arms", {
  d <- simdata_fast(nsim = 20, n = 200, a.time = c(0, 12), a.rate = 200 / 12,
                    e.dist = "loglogistic", e.shape = 2,
                    e.scale = list(10, 30), prevalence = c(0.5, 0.5),
                    seed = 34)
  med <- tapply(d$surv_time, d$subgroup, stats::median)
  expect_equal(as.vector(med), c(10, 30), tolerance = 0.1)
  dk <- simdata_fast(nsim = 20, n = c(100, 100, 100), a.time = c(0, 12),
                     a.rate = 300 / 12, e.dist = "weibull", e.shape = 1.2,
                     e.scale = list(10, 15, 20), seed = 35)
  expect_equal(sort(unique(dk$group)), 1:3)
  med_k <- tapply(dk$surv_time, dk$group, stats::median)
  expect_equal(as.vector(med_k), c(10, 15, 20) * log(2)^(1 / 1.2),
               tolerance = 0.1)
})

test_that("simdata_fast: e.dist input validation", {
  base <- list(nsim = 2, n = c(10, 10), a.time = c(0, 1), a.prop = 1)
  expect_error(do.call(simdata_fast, c(base, list(e.dist = "gamma",
                                                  e.median = 12))),
               "'e.dist' must be")
  expect_error(do.call(simdata_fast, c(base, list(e.dist = "weibull",
                                                  e.median = list(12, 18)))),
               "give 'e.shape' and 'e.scale' instead")
  expect_error(do.call(simdata_fast, c(base, list(e.dist = "weibull",
                                                  e.shape = list(1, 1)))),
               "'e.shape' and 'e.scale' must be supplied")
  expect_error(do.call(simdata_fast, c(base, list(e.median = list(12, 18),
                                                  e.shape = 1))),
               "used with 'e.dist' other than")
  expect_error(do.call(simdata_fast, c(base, list(e.dist = "weibull",
                                                  e.shape = list(1, -1),
                                                  e.scale = 10))),
               "single positive number")
  # More than two arms need a list with one element per arm, as e.hazard
  expect_error(simdata_fast(nsim = 2, n = c(10, 10, 10), a.time = c(0, 1),
                            a.prop = 1, e.dist = "weibull", e.shape = 1.2,
                            e.scale = 10),
               "an 'e.shape' or 'e.scale' list")
})

test_that("simdata_fast: d.dist gives the distribution functions of R", {
  base <- list(nsim = 20, n = c(100, 100), a.time = c(0, 12),
               a.rate = 200 / 12, e.median = list(12, 18), seed = 71)
  # The unit exponential draws E of the dropout: the dropout times with
  # hazard 1
  d_e <- do.call(simdata_fast, c(base, list(d.hazard = 1)))
  e <- d_e$dropout_time
  a <- ifelse(d_e$group == 1, 0.8, 1.5)
  b <- ifelse(d_e$group == 1, 30, 50)
  keep <- c("sim", "group", "accrual_time", "surv_time")
  for (dist in c("weibull", "lognormal", "loglogistic")) {
    d <- do.call(simdata_fast, c(base, list(d.dist = dist,
                                            d.shape = list(0.8, 1.5),
                                            d.scale = list(30, 50))))
    s <- switch(dist,
      weibull = stats::pweibull(d$dropout_time, a, b, lower.tail = FALSE),
      lognormal = stats::plnorm(d$dropout_time, log(b), a, lower.tail = FALSE),
      loglogistic = 1 / (1 + (d$dropout_time / b)^a))
    # S(D) = exp(-E), with the same random numbers as the exponential dropout
    expect_equal(s, exp(-e), tolerance = 1e-10)
    expect_identical(d[keep], d_e[keep])
    expect_equal(d$tte, pmin(d$surv_time, d$dropout_time))
    expect_true(all(d$event == as.integer(d$surv_time <= d$dropout_time)))
  }
  # A Weibull dropout with shape 1 and scale b is the exponential dropout
  # with hazard 1 / b (b a power of 2, so that the two times are equal up to
  # the rounding of pow())
  d_w <- do.call(simdata_fast, c(base, list(d.dist = "weibull", d.shape = 1,
                                            d.scale = list(16, 32))))
  d_x <- do.call(simdata_fast, c(base, list(d.hazard = list(1 / 16, 1 / 32))))
  expect_identical(d_w[keep], d_x[keep])
  expect_equal(d_w, d_x, tolerance = 1e-14)
})

test_that("simdata_fast: d.dist with subgroups, more than two arms and e.fun", {
  # One group with two subgroup cells: a shape per cell
  sub <- list(nsim = 10, n = 300, a.time = c(0, 12), a.rate = 300 / 12,
              e.median = 12, prevalence = c(0.4, 0.6), seed = 72)
  ds_e <- do.call(simdata_fast, c(sub, list(d.hazard = 1)))
  ds <- do.call(simdata_fast, c(sub, list(d.dist = "loglogistic",
                                          d.shape = list(0.8, 1.5),
                                          d.scale = 30)))
  a <- c(0.8, 1.5)[ds$subgroup]
  expect_equal(1 / (1 + (ds$dropout_time / 30)^a), exp(-ds_e$dropout_time),
               tolerance = 1e-10)
  keep <- c("sim", "group", "subgroup", "accrual_time", "surv_time")
  expect_identical(ds[keep], ds_e[keep])
  # Two groups with subgroups: per group, and per cell in the first group
  sub2 <- list(nsim = 10, n = c(150, 150), a.time = c(0, 12),
               a.rate = 300 / 12, e.median = list(12, 18),
               prevalence = c(0.5, 0.5), seed = 73)
  d2_e <- do.call(simdata_fast, c(sub2, list(d.hazard = 1)))
  d2 <- do.call(simdata_fast, c(sub2, list(d.dist = "weibull",
                                           d.shape = list(list(0.8, 1.2), 1.5),
                                           d.scale = list(30, 50))))
  a2 <- ifelse(d2$group == 1, c(0.8, 1.2)[d2$subgroup], 1.5)
  b2 <- ifelse(d2$group == 1, 30, 50)
  expect_equal(stats::pweibull(d2$dropout_time, a2, b2, lower.tail = FALSE),
               exp(-d2_e$dropout_time), tolerance = 1e-10)
  expect_identical(d2[keep], d2_e[keep])
  # Three arms: a shape per arm, a shared scale
  karm <- list(nsim = 10, n = c(50, 50, 50), a.time = c(0, 12),
               a.rate = 150 / 12, e.median = list(10, 15, 20), seed = 74)
  dk_e <- do.call(simdata_fast, c(karm, list(d.hazard = 1)))
  dk <- do.call(simdata_fast, c(karm, list(d.dist = "lognormal",
                                           d.shape = list(0.6, 0.9, 1.2),
                                           d.scale = 40)))
  ak <- c(0.6, 0.9, 1.2)[dk$group]
  expect_equal(stats::plnorm(dk$dropout_time, log(40), ak, lower.tail = FALSE),
               exp(-dk_e$dropout_time), tolerance = 1e-10)
  expect_identical(dk[c("sim", "group", "accrual_time", "surv_time")],
                   dk_e[c("sim", "group", "accrual_time", "surv_time")])
  # e.fun: the dropout times are those of the call with hazards
  f <- function(group, subgroup, n) ifelse(group == 1, 10, 20)
  ef <- list(nsim = 5, n = c(20, 30), a.time = c(0, 12), a.rate = 50 / 12,
             d.dist = "weibull", d.shape = 1.5, d.scale = 40, seed = 75)
  d_f <- do.call(simdata_fast, c(ef, list(e.fun = f)))
  d_1 <- do.call(simdata_fast, c(ef, list(e.hazard = list(1, 1))))
  expect_identical(d_f$dropout_time, d_1$dropout_time)
  expect_identical(d_f$surv_time, ifelse(d_f$group == 1, 10, 20))
})

test_that("simdata_fast: d.dist input validation", {
  base <- list(nsim = 2, n = c(10, 10), a.time = c(0, 1), a.prop = 1,
               e.median = list(12, 18))
  err <- function(extra, msg, ...) {
    expect_error(do.call(simdata_fast, c(base, extra)), msg, ...)
  }
  err(list(d.dist = "gamma", d.shape = 1, d.scale = 10), "'d.dist' must be")
  err(list(d.dist = c("weibull", "lognormal"), d.shape = 1, d.scale = 10),
      "'d.dist' must be")
  err(list(d.dist = "weibull", d.shape = 1, d.scale = 10, d.hazard = 0.01),
      "give 'd.shape' and 'd.scale' instead")
  err(list(d.dist = "weibull", d.shape = 1, d.scale = 10, d.median = 60),
      "give 'd.shape' and 'd.scale' instead")
  err(list(d.dist = "weibull", d.shape = 1, d.scale = 10, d.time = c(0, 6, Inf)),
      "give 'd.shape' and 'd.scale' instead")
  err(list(d.dist = "lognormal", d.shape = 1),
      "'d.shape' and 'd.scale' must be supplied")
  err(list(d.hazard = 0.01, d.shape = 1.5),
      "'d.shape' and 'd.scale' are used with 'd.dist' other than")
  err(list(d.dist = "weibull", d.shape = list(1, -1), d.scale = 10),
      "Each 'd.shape' value must be a single positive number")
  err(list(d.dist = "weibull", d.shape = 1, d.scale = list(10, Inf)),
      "Each 'd.scale' value must be a single positive number")
  # A list is per group, or per subgroup cell of one group
  err(list(d.dist = "weibull", d.shape = list(1, 2, 3), d.scale = 10),
      "'d.shape' must be a single (shared) specification or a list of length 2",
      fixed = TRUE)
  expect_error(simdata_fast(nsim = 2, n = 20, a.time = c(0, 1), a.prop = 1,
                            e.median = 12, prevalence = c(0.5, 0.5),
                            d.dist = "weibull", d.shape = 1,
                            d.scale = list(10, 20, 30)),
               "A per-cell list for 'd.scale' must have one element per subgroup cell (2 here)",
               fixed = TRUE)
  # More than two arms need a list with one element per arm
  expect_error(simdata_fast(nsim = 2, n = c(10, 10, 10), a.time = c(0, 1),
                            a.prop = 1, e.median = list(12, 15, 18),
                            d.dist = "weibull", d.shape = list(1, 2),
                            d.scale = 10),
               "a list 'd.shape' must have one element per arm")
  # The illness-death model checks d.dist in the same way
  expect_error(simdata_fast(nsim = 2, n = c(10, 10), a.time = c(0, 1),
                            a.prop = 1, h01.median = 6, h02.median = 24,
                            d.dist = "weibull", d.shape = 1, d.median = 60),
               "give 'd.shape' and 'd.scale' instead")
})

test_that("simdata_fast: e.fun gives the survival times", {
  calls <- 0L
  f <- function(group, subgroup, n) {
    calls <<- calls + 1L
    expect_identical(n, length(group))
    expect_null(subgroup)
    ifelse(group == 1, 10, Inf)
  }
  base <- list(nsim = 5, n = c(20, 30), a.time = c(0, 12), a.rate = 50 / 12,
               d.hazard = 0.02, seed = 36)
  d <- do.call(simdata_fast, c(base, list(e.fun = f)))
  expect_identical(calls, 1L)
  d1 <- do.call(simdata_fast, c(base, list(e.hazard = list(1, 1))))
  keep <- c("sim", "group", "accrual_time", "dropout_time")
  expect_identical(d[keep], d1[keep])
  expect_identical(d$surv_time, ifelse(d$group == 1, 10, Inf))
  expect_equal(d$tte, pmin(d$surv_time, d$dropout_time))
  expect_identical(d$event, as.integer(d$surv_time <= d$dropout_time &
                                         is.finite(d$surv_time)))
  expect_equal(d$calendar_time, d$accrual_time + d$tte)
  # Subgroup cells numbered as the per-cell lists, the first factor fastest
  g <- function(group, subgroup, n) as.numeric(subgroup)
  ds <- simdata_fast(nsim = 5, n = 100, a.time = c(0, 12), a.rate = 100 / 12,
                     prevalence = list(c(0.5, 0.5), c(0.3, 0.7)),
                     e.fun = g, seed = 37)
  expect_identical(ds$surv_time,
                   as.numeric(ds$subgroup1 + 2L * (ds$subgroup2 - 1L)))
})

test_that("simdata_fast: e.fun input validation", {
  base <- list(nsim = 2, n = c(10, 10), a.time = c(0, 1), a.prop = 1)
  expect_error(do.call(simdata_fast, c(base, list(e.fun = 1))),
               "must be a function")
  expect_error(do.call(simdata_fast, c(base, list(
    e.fun = function(group, subgroup, n) rep(1, n), e.median = 12))),
    "replaces 'e.hazard'")
  expect_error(do.call(simdata_fast, c(base, list(
    e.fun = function(group, subgroup, n) rep(1, n), h01.median = 8,
    h02.median = 24))), "used with a single endpoint")
  expect_error(do.call(simdata_fast, c(base, list(
    e.fun = function(group, subgroup, n) rep(1, n - 1)))),
    "must return a numeric vector of 40")
  expect_error(do.call(simdata_fast, c(base, list(
    e.fun = function(group, subgroup, n) rep(-1, n)))),
    "non-negative")
})

test_that("simdata_fast: adaptable data equal the independent Python reference", {
  # Expected values: tools/generation/test_expected.py
  d <- simdata_fast(nsim = 2, n = c(3, 2), a.time = c(0, 10), a.rate = 0.5,
                    e.hazard = list(0.1, 0.05), d.hazard = 0.02, seed = 2026,
                    adaptable = TRUE)
  ref <- list(
    sim = c(1L, 1L, 1L, 1L, 1L, 2L, 2L, 2L, 2L, 2L),
    group = c(1L, 1L, 1L, 2L, 2L, 1L, 1L, 1L, 2L, 2L),
    accrual_time = c(2.55514267604227, 5.5135805106673015, 7.927122707197832,
      0.9331226162904767, 8.306837964551075, 4.14760413139688,
      7.107918779361759, 9.972629762524813, 0.6289563155275399,
      3.7067574828710343),
    surv_time = c(21.09801178312396, 5.937202458211615, 8.625174668614255,
      31.95572206774564, 25.724027156383286, 7.033489255172151,
      15.435660183216422, 11.994122851085713, 55.31508767741942,
      10.734656701060779),
    dropout_time = c(26.05132171690295, 27.849937360092003, 210.1668255014049,
      22.710424462803708, 48.16420192819301, 96.34617416080478,
      105.07976418174385, 2.6864555572875544, 11.059552680951017,
      4.080515950652124))
  for (nm in names(ref)) expect_equal(d[[nm]], ref[[nm]], tolerance = 1e-12)
  expect_equal(d$tte, pmin(d$surv_time, d$dropout_time))
  expect_identical(names(d), c("sim", "group", "accrual_time", "surv_time",
                               "dropout_time", "tte", "event",
                               "calendar_time"))
  g <- attr(d, "generator")
  expect_identical(g$seed, 2026)
  expect_identical(g$n, c(3L, 2L))

  # Three groups, the illness-death model with switching, switching from a
  # calendar time, the censoring of the first endpoint only, fixed subgroup
  # counts, a negative seed and a stream
  d2 <- simdata_fast(nsim = 2, n = c(4, 3, 3), a.time = c(0, 5), a.rate = 2,
                     h01.hazard = list(0.1, 0.08, list(0.07, 0.05)),
                     h02.hazard = 0.02, switch.prop = list(0.5, 0, 0),
                     h12.switch.hazard = 0.03, h1s.hazard = list(0.05, 0, 0),
                     d.hazard = 0.01, d1.hazard = 0.04, switch.start = 6,
                     prevalence = c(0.4, 0.6), fixed.alloc = TRUE,
                     seed = -7, stream = 3)
  ref2 <- list(
    sim = c(1L, 1L, 1L, 1L, 1L, 1L, 1L, 1L, 1L, 1L, 2L, 2L, 2L, 2L, 2L, 2L, 2L,
      2L, 2L, 2L),
    group = c(1L, 1L, 1L, 1L, 2L, 2L, 2L, 3L, 3L, 3L, 1L, 1L, 1L, 1L, 2L, 2L,
      2L, 3L, 3L, 3L),
    subgroup = c(2L, 2L, 1L, 1L, 2L, 1L, 1L, 1L, 2L, 1L, 1L, 2L, 2L, 1L, 1L, 1L,
      2L, 1L, 2L, 1L),
    accrual_time = c(0.5476130075835715, 3.36888147861428, 3.923033531156462,
      4.051787509452351, 0.3115132429267582, 2.2861490358045953,
      4.610211990815381, 1.0371367160636509, 1.5494772103282184,
      2.55611290950779, 1.5399664408055902, 2.9741359737350304,
      3.1839828822895235, 4.56809218622078, 0.6348504493186173,
      2.4531873770238413, 4.179281881758788, 0.40865112129227876,
      1.2310133889880068, 3.6865090006051404),
    e1_surv_time = c(7.3444480572845094, 24.49496959227217, 0.1596375691270963,
      2.8755172114027903, 15.665668062226583, 2.897247875094081,
      9.251218743243031, 6.783706746654551, 9.00093997263062,
      17.652792291211778, 11.909673239972912, 6.229372192226508,
      1.7862240844849675, 12.807799467555094, 10.66803485711966,
      4.912797453281255, 9.976914952606325, 14.111773555113427,
      17.592085525421677, 10.80462001256824),
    e2_surv_time = c(7.9094256776569045, 73.35692930752293, 0.1596375691270963,
      82.95206679985465, 244.63996410676378, 46.52353895979151,
      9.251218743243031, 20.57250112454206, 87.8618308685491,
      17.652792291211778, 14.478702169140329, 6.229372192226508,
      65.27335785948272, 12.807799467555094, 73.39790190868186,
      19.103322442803996, 9.976914952606325, 14.111773555113427,
      53.10245690518816, 67.4691027965592),
    dropout_time = c(37.470097062993645, 10.236923085026833, 30.37307043176276,
      138.09857875997412, 60.22511865763478, 103.22166143439084,
      73.04732498103861, 10.31123185099988, 137.93010566776243,
      17.75353279397291, 123.44425617252305, 24.47808543317092,
      194.46270492566592, 283.6208300886048, 143.82297362319875,
      438.3372741284753, 325.79003906255696, 16.092045092278966,
      250.3811373592427, 38.38943469931853),
    e1_dropout_time = c(45.61657781890428, 31.796655850756927,
      9.649335275866715, 16.946291756665016, 79.60699961464653,
      1.3611444159763177, 38.11031739488212, 24.852769885517837,
      35.195189254921, 2.521596451655544, 12.43730145218563, 5.294930953924909,
      40.27879662390429, 3.9891228632417457, 1.823980814821187,
      76.24137952075296, 132.7219316922748, 87.6237009199091, 42.1212652567578,
      6.277795075351686),
    switched = c(1L, 0L, 0L, 1L, 0L, 0L, 0L, 0L, 0L, 0L, 1L, 0L, 1L, 0L, 0L, 0L,
      0L, 0L, 0L, 0L),
    switch_time = c(7.3444480572845094, NA, NA, 29.640936900272973, NA, NA, NA,
      NA, NA, NA, 11.909673239972912, NA, 8.450568456324964, NA, NA, NA, NA, NA,
      NA, NA))
  for (nm in names(ref2)) {
    expect_equal(d2[[nm]], ref2[[nm]], tolerance = 1e-12)
  }
  expect_null(attr(d2, "generator"))
})

test_that("simdata_fast: adaptable data do not depend on nsim and use common random numbers", {
  # An open last accrual interval, so that the total can change.
  base <- list(n = c(30, 30), a.time = c(0, 6), a.rate = c(5, 5),
               e.median = list(12, 18), d.hazard = 0.01, seed = 38,
               adaptable = TRUE)
  d5 <- do.call(simdata_fast, c(base, list(nsim = 5)))
  d2 <- do.call(simdata_fast, c(base, list(nsim = 2)))
  # The attribute "generator" holds the arguments, which differ in nsim.
  attr(d5, "generator") <- NULL
  attr(d2, "generator") <- NULL
  expect_identical(as.list(d5[d5$sim <= 2, ]), as.list(d2))
  # Permuted allocation: fixed group sizes
  expect_true(all(table(d5$sim, d5$group) == 30L))
  # Simple randomization: with accrual rates, more patients leave the entry
  # times and the groups of the first patients unchanged.
  s60 <- do.call(simdata_fast, c(base, list(nsim = 3, alloc.method = "simple")))
  s90 <- do.call(simdata_fast, c(base[names(base) != "n"],
                                 list(nsim = 3, n = c(45, 45),
                                      alloc.method = "simple")))
  first <- function(x) {
    x <- x[order(x$sim, x$accrual_time), ]
    x[ave(x$accrual_time, x$sim, FUN = seq_along) <= 60, ]
  }
  a <- first(s60)
  b <- first(s90)
  expect_equal(a$accrual_time, b$accrual_time, tolerance = 1e-12)
  expect_identical(a$group, b$group)
  expect_identical(a$surv_time, b$surv_time)
  expect_false(all(table(s60$sim, s60$group) == 30L))
  # Permuted allocation: the patients are ranked by keys of their own, so that
  # one more patient in the second group changes the group of at most one of
  # the first 60 patients of each trial.
  p60 <- do.call(simdata_fast, c(base, list(nsim = 3)))
  p61 <- do.call(simdata_fast, c(base[names(base) != "n"],
                                 list(nsim = 3, n = c(30, 31))))
  a <- first(p60)
  b <- first(p61)
  expect_equal(a$accrual_time, b$accrual_time, tolerance = 1e-12)
  moved <- tapply(a$group != b$group, a$sim, sum)
  expect_true(all(moved <= 1L))
  expect_true(all(table(p61$sim, p61$group)[, 2] == 31L))
  # Another stream gives other data; no seed takes it from dqrng.
  d5s <- do.call(simdata_fast, c(base, list(nsim = 2, stream = 1)))
  expect_false(isTRUE(all.equal(d5s$surv_time, d2$surv_time)))
  dqrng::dqset.seed(39)
  u1 <- simdata_fast(nsim = 2, n = c(5, 5), a.time = c(0, 2), a.rate = 5,
                     e.median = list(12, 18), adaptable = TRUE)
  dqrng::dqset.seed(39)
  u2 <- simdata_fast(nsim = 2, n = c(5, 5), a.time = c(0, 2), a.rate = 5,
                     e.median = list(12, 18), adaptable = TRUE)
  expect_identical(u1, u2)
})

test_that("simdata_fast: adaptable data follow the model", {
  d <- simdata_fast(nsim = 200, n = c(150, 150), a.time = c(0, 6, 12),
                    a.rate = c(10, 40), e.median = list(12, 18),
                    seed = 40, adaptable = TRUE)
  # Expected numbers enrolled: 60 by month 6 and 300 by month 12
  expect_equal(mean(table(d$sim[d$accrual_time <= 6])), 60, tolerance = 1e-8)
  expect_true(all(d$accrual_time >= 0 & d$accrual_time <= 12))
  med <- tapply(d$surv_time, d$group, stats::median)
  expect_equal(as.vector(med), c(12, 18), tolerance = 0.04)
})

test_that("simdata_fast: adaptable and alloc.method input validation", {
  base <- list(nsim = 2, n = c(10, 10), a.time = c(0, 1), a.prop = 1,
               e.median = list(12, 18))
  expect_error(do.call(simdata_fast, c(base, list(adaptable = NA))),
               "'adaptable' must be TRUE or FALSE")
  expect_error(do.call(simdata_fast, c(base, list(alloc.method = "block"))),
               "'alloc.method' must be")
  expect_error(do.call(simdata_fast, c(base, list(alloc.method = "simple"))),
               "is used by the generation with 'adaptable = TRUE'")
})
