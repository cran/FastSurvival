# Expected values of the first two blocks are worked out by hand from the rule
# of simbound_fast(): with N trials and cumulative alpha a_k, floor(N a_k)
# trials cross by look k, and the bound is the midpoint between the values of
# the statistic of the trials still in the study ranked at that number and the
# next.

sb_z <- cbind(c(5, 4, 3, 2, 1, 0, -1, -2, -3, -4),
              c(9, 8, 7, 6, 5, 4, 3, 2, 1, 0))

test_that("simbound_fast gives the bounds of the rule on a small matrix", {
  # alpha 0.3 with user spending 1/3 and 1: a = (0.1, 0.3), so one trial
  # crosses at look 1 (bound (5 + 4) / 2) and two more at look 2 among the
  # nine trials left (values 8, 7, 6, ...: bound (7 + 6) / 2)
  b <- simbound_fast(sb_z, alpha = 0.3, sf.eff = "user", param.eff = c(1 / 3, 1),
                     info.frac = c(0.5, 1), direction = "upper")
  expect_s3_class(b, c("gsbound_fast", "data.frame"), exact = TRUE)
  expect_identical(attr(b, "method"), "simulation")
  expect_identical(attr(b, "nsim"), 10L)
  expect_equal(b$upper, c(4.5, 6.5))
  expect_equal(b$lower, c(-Inf, 6.5))
  expect_equal(b$alpha.spent, c(0.1, 0.3))
  expect_equal(b$alpha.empirical, c(0.1, 0.3))
  expect_equal(b$alpha.empirical.se, sqrt(c(0.1 * 0.9, 0.3 * 0.7) / 10))
  expect_equal(b$nominal.p, pnorm(c(4.5, 6.5), lower.tail = FALSE))
  # The same with the sign of logrank.z and with one-sided p-values
  bl <- simbound_fast(-sb_z, alpha = 0.3, sf.eff = "user", param.eff = c(1 / 3, 1),
                      info.frac = c(0.5, 1))
  expect_equal(bl$upper, b$upper)
  bp <- simbound_fast(pnorm(sb_z, lower.tail = FALSE), alpha = 0.3, sf.eff = "user",
                      param.eff = c(1 / 3, 1), info.frac = c(0.5, 1), scale = "p")
  expect_equal(bp$upper, b$upper, tolerance = 1e-10)
})

test_that("simbound_fast reads the output of analysis_fast", {
  df <- data.frame(sim = rep(1:10, each = 2), look = rep(1:2, 10),
                   look.value = rep(c(50, 100), 10),
                   logrank.z = as.vector(t(-sb_z)))
  b <- simbound_fast(df, alpha = 0.3, sf.eff = "user", param.eff = c(1 / 3, 1))
  expect_equal(b$info.frac, c(0.5, 1))
  expect_equal(b$upper, c(4.5, 6.5))
  # A missing statistic never crosses: trial 1 is then left at look 1, and the
  # next value (4) is ranked first
  df$logrank.z[1] <- NA
  b_na <- simbound_fast(df, alpha = 0.3, sf.eff = "user", param.eff = c(1 / 3, 1))
  expect_equal(b_na$upper[1], 3.5)
  expect_error(simbound_fast(df, col = "cox.z"), "'col' must name")
  expect_error(simbound_fast(rbind(cbind(df, population = "All"),
                                   cbind(df, population = "Sub"))), "one population")
  # A column with one value is accepted, as by the other functions
  expect_identical(simbound_fast(cbind(df, arm = 2), alpha = 0.3, sf.eff = "user",
                                 param.eff = c(1 / 3, 1)),
                   simbound_fast(df, alpha = 0.3, sf.eff = "user", param.eff = c(1 / 3, 1)))
  expect_error(simbound_fast(rbind(df, df)), "at most one row")
  expect_error(simbound_fast(sb_z), "'info.frac' must be given")
  expect_error(simbound_fast(sb_z, info.frac = 1), "one value per look")
  expect_error(simbound_fast(list(1)), "data frame from analysis_fast")
})

test_that("simbound_fast agrees with gsbound_fast for normal statistics", {
  # Statistics with independent increments under the null hypothesis; the
  # tolerance is about four Monte Carlo standard errors of the bound at the
  # first look (alpha 0.0015 spent, 2e5 trials)
  set.seed(2026)
  tt <- c(0.5, 0.75, 1)
  nsim <- 200000L
  # Increments of the score with variances diff(t), their cumulative sums,
  # and the standardized statistics at the looks
  inc <- matrix(stats::rnorm(nsim * 3L), nsim, 3L) %*%
    diag(sqrt(diff(c(0, tt))))
  score <- inc %*% (upper.tri(diag(3L), diag = TRUE) * 1)
  z <- score %*% diag(1 / sqrt(tt))
  b_sim <- simbound_fast(z, info.frac = tt, direction = "upper")
  b_nrm <- gsbound_fast(tt)
  expect_lt(max(abs(b_sim$upper - b_nrm$upper)), 0.08)
  expect_true(all(abs(b_sim$alpha.empirical - b_nrm$alpha.spent) <=
                    4 * b_sim$alpha.empirical.se + 1 / nsim))
})

test_that("simbound_fast warns when too few trials are simulated", {
  set.seed(1)
  z <- matrix(stats::rnorm(200), 100, 2)
  expect_warning(b <- simbound_fast(z, info.frac = c(0.3, 1), direction = "upper"),
                 "No simulated trial is left to cross the bound at look 1")
  expect_identical(b$upper[1], Inf)
  expect_true(is.finite(b$upper[2]))
})

test_that("simbound_fast asks for info.frac when the looks are at calendar times", {
  d <- simdata_fast(nsim = 100, n = c(60, 60), a.time = c(0, 12), a.rate = 10,
                    e.median = list(12, 12), seed = 3)
  r <- analysis_fast(d, control = 1, time.looks = c(9, 30))
  expect_error(simbound_fast(r), "looks of 'stat' are at calendar times")
  b <- simbound_fast(r, alpha = 0.3, info.frac = c(0.3, 1))
  expect_equal(b$info.frac, c(0.3, 1))
})
