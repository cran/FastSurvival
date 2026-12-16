# The solutions of size_fast() are checked against direct evaluations of the
# candidate designs with simdata_fast(), cutoff_fast(), analysis_fast() and
# graphtest_fast() (the definitions in ?size_fast), independently of the
# search: the power reaches the target at the solution and not at the
# candidate just below it.

sz_gen <- function(seed = 11) {
  list(nsim = 300, n = c(80, 80), a.time = c(0, 8), a.rate = 20,
       e.median = list(10, 16), seed = seed)
}

# Power of the log-rank test with event-driven looks at the D-th event times
# the fractions, information fractions from the mean numbers of events
sz_power <- function(d, fraction, D) {
  cut <- cutoff_fast(d, event.looks = ceiling(fraction * D))
  a <- analysis_fast(d, control = 1, cutoff.looks = cut)
  ok <- !is.na(a$cutoff)
  m <- as.numeric(tapply(a$n.event[ok], a$look[ok], mean))
  g <- graphtest_fast(list(H1 = a), graph_fast(c(H1 = 1)), info.frac = list(m / m[length(m)]))
  g$summary$probability[1L]
}

test_that("size_fast solves for the number of events", {
  gen <- sz_gen()
  r <- size_fast(gen, looks = list(fraction = c(0.5, 1)), power = 0.7)
  expect_s3_class(r, "size_fast")
  d <- do.call(simdata_fast, c(gen, list(adaptable = TRUE)))
  D <- r$solution
  expect_identical(r$events, D)
  expect_gte(sz_power(d, c(0.5, 1), D), 0.7)
  expect_lt(sz_power(d, c(0.5, 1), D - 1), 0.7)
  expect_equal(r$power, sz_power(d, c(0.5, 1), D))
  expect_equal(r$se, sqrt(r$power * (1 - r$power) / 300))
  expect_equal(r$looks$events, ceiling(c(0.5, 1) * D))
  expect_equal(r$accrual.end, 8)
  expect_true(r$interval[["lower"]] <= D && D <= r$interval[["upper"]])
  # the interval: the power plus or minus 1.96 standard errors
  z <- stats::qnorm(0.975)
  lo <- r$interval[["lower"]]
  p_lo <- sz_power(d, c(0.5, 1), lo)
  expect_gte(p_lo + z * sqrt(p_lo * (1 - p_lo) / 300), 0.7)
  hi <- r$interval[["upper"]]
  p_hi <- sz_power(d, c(0.5, 1), hi)
  expect_gte(p_hi - z * sqrt(p_hi * (1 - p_hi) / 300), 0.7)
  # the evaluated candidates, in increasing order
  expect_false(is.unsorted(r$curve$value))
  expect_equal(r$curve$power[r$curve$value == D], r$power)
  expect_lt(r$curve$power[r$curve$value == D - 1], 0.7)
  # the same design with the follow-up as the unknown
  rf <- size_fast(gen, looks = list(fraction = c(0.5, 1)), power = 0.7, solve.for = "followup")
  et <- eventtime_fast(d, events = D - 1 + 1 / 300, probs = 0.5)
  expect_equal(rf$solution, et$time - 8)
  expect_identical(rf$events, D)
  expect_equal(rf$power, r$power)
  expect_equal(rf$followup, rf$solution)
})

test_that("size_fast solves for the sample size", {
  gen <- list(nsim = 200, n = c(60, 60), a.time = c(0, 6), a.rate = 20,
              e.median = list(10, 16), seed = 12)
  r <- size_fast(gen, looks = list(fraction = c(0.5, 1)), power = 0.7, solve.for = "n",
                 followup = 6)
  n_tot <- r$solution
  expect_equal(n_tot %% 2, 0)
  expect_equal(r$n, rep(n_tot / 2, 2))
  expect_equal(r$accrual.end, n_tot / 20)
  expect_gte(r$power, 0.7)
  expect_lt(r$curve$power[r$curve$value == n_tot - 2], 0.7)
  # direct evaluation: the final number of events is the mean number of
  # events 6 months after the end of accrual, rounded up
  d <- simdata_fast(nsim = 200, n = r$n, a.time = c(0, n_tot / 20), a.rate = 20,
                    e.median = list(10, 16), seed = 12, adaptable = TRUE)
  cal <- d$accrual_time[d$event == 1] + d$tte[d$event == 1]
  D <- ceiling(sum(cal <= n_tot / 20 + 6) / 200)
  expect_equal(r$events, D)
  expect_equal(r$power, sz_power(d, c(0.5, 1), D), tolerance = 1e-8)
  # groups of sizes 1:2 move in steps of 3
  gen3 <- list(nsim = 100, n = c(40, 80), a.time = c(0, 6), a.rate = 20,
               e.median = list(10, 16), seed = 13)
  r3 <- size_fast(gen3, looks = list(time = 18), power = 0.6, solve.for = "n")
  expect_equal(r3$solution %% 3, 0)
  expect_equal(r3$n, r3$solution * c(1, 2) / 3)
  expect_true(is.na(r3$events))
  expect_equal(r3$looks$time, 18)
})

test_that("size_fast solves for the accrual duration", {
  gen <- list(nsim = 200, n = c(80, 80), a.time = c(0, 4, 8), a.prop = c(0.3, 0.7),
              e.median = list(10, 16), seed = 14)
  r <- size_fast(gen, looks = list(fraction = 1), power = 0.6, solve.for = "a.duration",
                 followup = 2)
  expect_equal(r$accrual.end, r$solution)
  expect_gte(r$power, 0.6)
  # a candidate within 1 per cent below the solution misses the target
  below <- r$curve[r$curve$value < r$solution, , drop = FALSE]
  expect_true(any(below$power < 0.6 & r$solution - below$value < 0.01 * r$solution))
})

test_that("size_fast takes several hypotheses and targets", {
  gen <- list(nsim = 150, n = c(80, 80), a.time = c(0, 8), a.rate = 20,
              h01.median = list(5, 9), h02.median = list(20, 36), seed = 15)
  an <- function(d, cut) {
    list(PFS = analysis_fast(d, control = 1, cutoff.looks = cut, tte.col = "e1_tte",
                             event.col = "e1_event"),
         OS = analysis_fast(d, control = 1, cutoff.looks = cut, tte.col = "e2_tte",
                            event.col = "e2_event"))
  }
  gr <- graph_fast(c(PFS = 0.5, OS = 0.5), matrix(c(0, 1, 1, 0), 2))
  args <- list(gen = gen, looks = list(fraction = c(0.6, 1)), test = list(graph = gr),
               power = 0.5, analyze = an, tte.col = "e1_tte", event.col = "e1_event")
  re <- do.call(size_fast, c(args, list(target = "each")))
  s <- re$summary
  expect_equal(re$power, min(s$probability[s$quantity %in% c("PFS", "OS")]))
  expect_identical(names(re$looks), c("look", "events", "time", "cutoff.mean", "reached",
                                      "n.event.PFS", "n.event.OS"))
  ra <- do.call(size_fast, c(args, list(target = "any")))
  expect_equal(ra$power, ra$summary$probability[ra$summary$quantity == "any"])
  ro <- do.call(size_fast, c(args, list(target = "OS")))
  expect_equal(ro$power, ro$summary$probability[ro$summary$quantity == "OS"])
  expect_gte(ro$power, 0.5)
})

test_that("size_fast stops with clear errors", {
  gen <- sz_gen()
  lk <- list(fraction = c(0.5, 1))
  g0 <- gen
  g0$seed <- NULL
  expect_error(size_fast(g0, looks = lk), "'gen' must give 'seed'")
  expect_error(size_fast(c(gen, list(adaptable = FALSE)), looks = lk),
               "must not set 'adaptable' to FALSE")
  expect_error(size_fast(gen, looks = list(fraction = c(0.5, 0.9))),
               "strictly increasing, positive and end at 1")
  expect_error(size_fast(gen, looks = list(c(0.5, 1))), "'looks' must be list")
  expect_error(size_fast(gen, looks = list(time = 12)), "needs event-driven looks")
  expect_error(size_fast(gen, looks = lk, followup = 3), "'followup' must not be given")
  expect_error(size_fast(gen, looks = lk, solve.for = "n"), "'followup' must be given")
  expect_error(size_fast(gen, looks = list(time = 12), solve.for = "n", followup = 3),
               "'followup' is not used with calendar looks")
  expect_error(size_fast(gen, looks = lk, solve.for = "a.duration", followup = 3),
               "needs an accrual given by 'a.prop'")
  expect_error(size_fast(gen, looks = lk, power = 0.02), "'power' must be a number")
  expect_error(size_fast(gen, looks = lk, target = "OS"), "'target' must be one of")
  expect_error(size_fast(gen, looks = lk, target = "each"), "two or more hypotheses")
  expect_error(size_fast(gen, looks = lk, test = list(info.frac = 1)),
               "'test' must be a named list")
  expect_error(size_fast(gen, looks = lk, interval = c(10, 5)),
               "'interval' must be two increasing positive numbers")
  expect_error(size_fast(gen, looks = lk, power = 0.999),
               "not reached in the search range")
  g_fun <- gen
  g_fun$e.median <- NULL
  g_fun$e.fun <- function(group, subgroup, n) stats::rexp(n, 0.06)
  expect_error(size_fast(g_fun, looks = lk, solve.for = "n", followup = 3),
               "cannot be used with 'gen\\$e.fun'")
  expect_error(size_fast(gen, looks = lk, power = 0.7, interval = c(150, 160)),
               "already reached at the lower end")
})

test_that("size_fast passes futility hazard ratios to graphtest_fast", {
  gen <- sz_gen()
  fut <- list(hypothesis = "H1", bound = 0.95, scale = "hr")
  r <- size_fast(gen, looks = list(fraction = c(0.5, 1)), power = 0.7,
                 test = list(futility = fut))
  d <- do.call(simdata_fast, c(gen, list(adaptable = TRUE)))
  D <- r$solution
  cut <- cutoff_fast(d, event.looks = ceiling(c(0.5, 1) * D))
  a <- analysis_fast(d, control = 1, cutoff.looks = cut)
  ok <- !is.na(a$cutoff)
  m <- as.numeric(tapply(a$n.event[ok], a$look[ok], mean))
  g <- graphtest_fast(list(H1 = a), graph_fast(c(H1 = 1)), info.frac = list(m / m[2L]),
                      futility = fut)
  expect_equal(r$summary, g$summary)
  expect_gt(g$summary$probability[g$summary$quantity == "futility"], 0)
  # the trials that stop are those below the bound converted with their own
  # numbers of events at look 1 (z = -log(0.95) sqrt(n.event / 4))
  a1 <- a[a$look == 1L, ]
  z1 <- -a1$logrank.z
  zb <- -log(0.95) * sqrt(0.25 * a1$n.event)
  stop1 <- !is.na(z1) & !is.na(zb) & z1 < zb
  expect_identical(g$trials$stop.futility, stop1[match(g$trials$sim, a1$sim)])
})

test_that("size_fast computes the bounds at the observed numbers of events on request", {
  gen <- sz_gen()
  r <- size_fast(gen, looks = list(fraction = c(0.5, 1)), power = 0.7,
                 test = list(info.type = "observed"))
  expect_null(r$bounds)
  d <- do.call(simdata_fast, c(gen, list(adaptable = TRUE)))
  D <- r$solution
  cut <- cutoff_fast(d, event.looks = ceiling(c(0.5, 1) * D))
  a <- analysis_fast(d, control = 1, cutoff.looks = cut)
  ok <- !is.na(a$cutoff)
  m <- as.numeric(tapply(a$n.event[ok], a$look[ok], mean))
  # the maximum information: the mean number of events at the last look
  g <- graphtest_fast(list(H1 = a), graph_fast(c(H1 = 1)), info.type = "observed",
                      info.max = m[2L])
  expect_equal(r$summary, g$summary)
  expect_equal(r$power, g$summary$probability[1L])
  # every trial reaches its looks, so that its numbers of events are the
  # planned ones, and the solution is that of the planned bounds
  expect_equal(r$looks$reached, c(1, 1))
  r0 <- size_fast(gen, looks = list(fraction = c(0.5, 1)), power = 0.7)
  expect_identical(r$solution, r0$solution)
  expect_equal(r$curve, r0$curve)
})

test_that("size_fast solves again for futility bounds by beta spending", {
  # The definition in ?size_fast: for each candidate, the futility bound of
  # gsbound_fast(futility = "beta") with beta = 1 - power and the mean
  # statistic of the trials as the mean, then graphtest_fast() with it
  gen <- sz_gen()
  d <- do.call(simdata_fast, c(gen, list(adaptable = TRUE)))
  direct <- function(D, binding) {
    cut <- cutoff_fast(d, event.looks = ceiling(c(0.5, 1) * D))
    a <- analysis_fast(d, control = 1, cutoff.looks = cut)
    ok <- !is.na(a$cutoff)
    m <- as.numeric(tapply(a$n.event[ok], a$look[ok], mean))
    zm <- -as.numeric(tapply(a$logrank.z[ok], a$look[ok], mean))
    b <- gsbound_fast(m / m[2L], futility = "beta", sf.fut = "HSD", param.fut = -2,
                      beta = 0.3, mean = zm, binding = binding)
    g <- graphtest_fast(list(H1 = a), graph_fast(c(H1 = 1)), info.frac = list(m / m[2L]),
                        futility = list(hypothesis = "H1", bound = b$lower[1L],
                                        binding = binding))
    list(summary = g$summary, bounds = g$bounds, b = b, zm = zm)
  }
  for (binding in c(FALSE, TRUE)) {
    fut <- list(hypothesis = "H1", sf.fut = "HSD", param.fut = -2, binding = binding)
    r <- size_fast(gen, looks = list(fraction = c(0.5, 1)), power = 0.7,
                   test = list(futility = fut))
    D <- r$solution
    e <- direct(D, binding)
    expect_equal(r$summary, e$summary)
    expect_equal(r$bounds, e$bounds)
    expect_equal(r$futility$z.mean, e$zm)
    expect_equal(r$futility$lower, c(e$b$lower[1L], NA))
    expect_equal(r$futility$beta.spent, e$b$beta.spent)
    expect_gte(r$power, 0.7)
    expect_lt(direct(D - 1, binding)$summary$probability[1L], 0.7)
    expect_gt(r$summary$probability[r$summary$quantity == "futility"], 0)
    expect_output(print(r), "Futility bounds by beta spending")
    if (binding) {
      # binding bounds: a lower efficacy bound at the final look
      expect_lt(r$bounds$upper[2L], gsbound_fast(r$futility$info.frac)$upper[2L])
    }
  }
  expect_null(size_fast(gen, looks = list(fraction = c(0.5, 1)), power = 0.7)$futility)
})

test_that("size_fast checks the futility bounds by beta spending", {
  gen <- sz_gen()
  lk <- list(fraction = c(0.5, 1))
  expect_error(size_fast(gen, looks = lk, test = list(futility = list(hypothesis = "H1",
                                                                       sf.fut = "XX"))),
               "'test$futility$sf.fut' must be one of", fixed = TRUE)
  expect_error(size_fast(gen, looks = lk,
                         test = list(futility = list(hypothesis = "H1", sf.fut = "OF",
                                                     bound = 0))),
               "takes the elements hypothesis, sf.fut, param.fut and binding (not bound)",
               fixed = TRUE)
  expect_error(size_fast(gen, looks = lk, test = list(futility = list(hypothesis = "H2",
                                                                       sf.fut = "OF"))),
               "'test$futility$hypothesis' must be a hypothesis of the graph.", fixed = TRUE)
  expect_error(size_fast(gen, looks = lk,
                         test = list(futility = list(hypothesis = "H1", sf.fut = "OF",
                                                     binding = NA))),
               "'test$futility$binding' must be TRUE or FALSE.", fixed = TRUE)
  expect_error(size_fast(gen, looks = lk,
                         test = list(info.type = "observed",
                                     futility = list(hypothesis = "H1", sf.fut = "OF",
                                                     binding = TRUE))),
               "Binding futility bounds need info.type = \"planned\".", fixed = TRUE)
  g0 <- graph_fast(c(A = 1, B = 0), matrix(c(0, 1, 0, 0), 2, byrow = TRUE))
  expect_error(size_fast(gen, looks = lk,
                         test = list(graph = g0, futility = list(hypothesis = "B",
                                                                 sf.fut = "OF"))),
               "need a positive initial weight of B", fixed = TRUE)
})

test_that("size_fast spends beta at the initial level of the hypothesis (weight 0.5)", {
  gen <- list(nsim = 150, n = c(80, 80), a.time = c(0, 8), a.rate = 20,
              h01.median = list(5, 9), h02.median = list(20, 36), seed = 15)
  an <- function(d, cut) {
    list(PFS = analysis_fast(d, control = 1, cutoff.looks = cut, tte.col = "e1_tte",
                             event.col = "e1_event"),
         OS = analysis_fast(d, control = 1, cutoff.looks = cut, tte.col = "e2_tte",
                            event.col = "e2_event"))
  }
  gr <- graph_fast(c(PFS = 0.5, OS = 0.5), matrix(c(0, 1, 1, 0), 2))
  fut <- list(hypothesis = "PFS", sf.fut = "HSD", param.fut = -2)
  r <- size_fast(gen, looks = list(fraction = c(0.4, 0.7, 1)), power = 0.5, analyze = an,
                 tte.col = "e1_tte", event.col = "e1_event", target = "PFS",
                 test = list(graph = gr, futility = fut))
  b <- gsbound_fast(r$futility$info.frac, alpha = 0.025 * 0.5, futility = "beta",
                    sf.fut = "HSD", param.fut = -2, beta = 1 - 0.5,
                    mean = r$futility$z.mean)
  # the interim futility bounds after the first depend on the level
  expect_equal(r$futility$lower[1:2], b$lower[1:2], tolerance = 1e-10)
})
