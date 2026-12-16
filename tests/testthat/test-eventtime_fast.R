# Expected values: tools/size/test_expected.py, which counts the events of
# the trials one by one (independently of the R code); the values are
# written into this file by tools/size/make_r_test.py.

et_data <- function() {
  sim <- c(1, 1, 1, 1, 1, 1, 2, 2, 2, 2, 2, 2, 3, 3, 3, 3, 3, 3, 4, 4, 4, 4, 4, 4)
  acc <- c(0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 0.0, 0.5, 1.0, 1.5, 2.0,
    2.5, 0.0, 0.5, 1.0, 1.5, 2.0, 2.5)
  tte <- c(2.0, 4.5, 1.0, 3.5, 6.0, 0.5, 3.0, 1.5, 7.0, 0.5, 2.0, 4.5, 5.0, 2.5, 2.0, 9.0, 1.0,
    8.5, 1.0, 3.5, 3.0, 2.5, 2.0, 6.5)
  event <- c(1, 1, 0, 1, 1, 1, 1, 1, 1, 0, 1, 1, 0, 1, 1, 0, 1, 0, 1, 1, 1, 1, 1, 1)
  group <- c(1, 2, 1, 2, 1, 1, 2, 1, 1, 2, 2, 1, 1, 1, 2, 2, 1, 2, 2, 1, 1, 2, 1, 2)
  data.frame(sim = sim, accrual_time = acc, tte = tte, event = event, group = group)
}

test_that("eventtime_fast gives the times of the reference", {
  d <- et_data()
  r <- eventtime_fast(d, events = c(1, 2.5, 3, 4, 6))
  expect_identical(names(r), c("events", "time", "reached", "time.mean", "time.sd",
                               "time.q5", "time.q25", "time.q50", "time.q75", "time.q95"))
  expect_identical(attr(r, "nsim"), 4L)
  expect_equal(r$events, c(1, 2.5, 3, 4, 6))
  tr <- c(3.0, 4.0, 4.0, 7.0, NA)
  expect_identical(is.na(r$time), is.na(tr))
  expect_equal(r$time[!is.na(tr)], tr[!is.na(tr)], tolerance = 1e-12)
  rr <- c(1.0, 1.0, 1.0, 0.75, 0.25)
  expect_equal(r$reached, rr, tolerance = 1e-12)
  mr <- c(2.0, 4.0, 4.0, 5.333333333333333, 9.0)
  expect_equal(r$time.mean, mr, tolerance = 1e-12)
  sr <- c(0.816496580927726, 0.816496580927726, 0.816496580927726, 1.5275252316519465, NA)
  expect_identical(is.na(r$time.sd), is.na(sr))
  expect_equal(r$time.sd[!is.na(sr)], sr[!is.na(sr)], tolerance = 1e-12)
  qr <- cbind(c(1.15, 3.15, 3.15, 4.1, 9.0),
              c(1.75, 3.75, 3.75, 4.5, 9.0),
              c(2.0, 4.0, 4.0, 5.0, 9.0),
              c(2.25, 4.25, 4.25, 6.0, 9.0),
              c(2.8499999999999996, 4.85, 4.85, 6.8, 9.0))
  expect_equal(unname(as.matrix(r[, 6:10])), unname(qr), tolerance = 1e-12)
})

test_that("eventtime_fast counts only the events of the subset", {
  d <- et_data()
  r <- eventtime_fast(d, events = c(1, 1.75, 3), event.subset = d$group == 1,
                      probs = c(0.05, 0.25, 0.5, 0.75, 0.95))
  tr <- c(3.0, 4.0, NA)
  expect_identical(is.na(r$time), is.na(tr))
  expect_equal(r$time[!is.na(tr)], tr[!is.na(tr)], tolerance = 1e-12)
  rr <- c(1.0, 1.0, 0.75)
  expect_equal(r$reached, rr, tolerance = 1e-12)
  mr <- c(2.75, 4.25, 6.666666666666667)
  expect_equal(r$time.mean, mr, tolerance = 1e-12)
  sr <- c(0.9574271077563381, 1.8929694486000912, 2.309401076758503)
  expect_equal(r$time.sd, sr, tolerance = 1e-12)
  qr <- cbind(c(2.0, 3.0, 4.4),
              c(2.0, 3.0, 6.0),
              c(2.5, 3.5, 8.0),
              c(3.25, 4.75, 8.0),
              c(3.8499999999999996, 6.549999999999999, 8.0))
  expect_equal(unname(as.matrix(r[, 6:10])), unname(qr), tolerance = 1e-12)
})

test_that("the time of eventtime_fast is where the mean number of events reaches the target", {
  d <- simdata_fast(nsim = 200, n = c(100, 100), a.time = c(0, 10), a.rate = 20,
                    e.median = list(8, 12), d.hazard = 0.01, seed = 3)
  ev <- c(40, 97.5, 150)
  r <- eventtime_fast(d, events = ev, probs = 0.5)
  expect_identical(names(r)[6L], "time.q50")
  cal <- d$accrual_time[d$event == 1] + d$tte[d$event == 1]
  for (i in seq_along(ev)) {
    # the mean count reaches the target at the time and not before it
    expect_gte(sum(cal <= r$time[i]) / 200, ev[i])
    expect_lt(sum(cal < r$time[i]) / 200, ev[i])
  }
  # the times of the trials are the cutoffs of cutoff_fast()
  cut <- cutoff_fast(d, event.looks = c(40, 98, 150))
  expect_equal(r$reached, unname(colMeans(!is.na(cut))))
  expect_equal(r$time.mean, unname(colMeans(cut, na.rm = TRUE)), tolerance = 1e-12)
  expect_equal(r$time.q50, unname(apply(cut, 2, stats::median, na.rm = TRUE)),
               tolerance = 1e-12)
})

test_that("eventtime_fast uses the columns of the endpoint", {
  d <- simdata_fast(nsim = 50, n = c(60, 60), a.time = c(0, 6), a.rate = 20,
                    h01.median = list(6, 9), h02.median = list(24, 30), seed = 4)
  r <- eventtime_fast(d, events = 30, tte.col = "e2_tte", event.col = "e2_event")
  cut <- cutoff_fast(d, event.looks = 30, tte.col = "e2_tte", event.col = "e2_event")
  expect_equal(r$time.mean, mean(cut[, 1], na.rm = TRUE), tolerance = 1e-12)
  cal <- d$accrual_time[d$e2_event == 1] + d$e2_tte[d$e2_event == 1]
  expect_identical(r$time, sort(cal)[30 * 50])
})

test_that("eventtime_fast stops with clear errors", {
  d <- et_data()
  expect_error(eventtime_fast(d, events = 0), "'events' must be positive numbers")
  expect_error(eventtime_fast(d, events = c(1, NA)), "'events' must be positive numbers")
  expect_error(eventtime_fast(d, events = 1, probs = 1.5), "'probs' must be numbers")
  expect_error(eventtime_fast(d[, -2], events = 1), "'accrual_time'")
  expect_error(eventtime_fast(d, events = 1, tte.col = "e1_tte"), "'e1_tte'")
  expect_error(eventtime_fast(d, events = 1, event.subset = TRUE),
               "'event.subset' must be a logical vector")
  d$event[1] <- 2
  expect_error(eventtime_fast(d, events = 1), "must be 0 or 1")
})
