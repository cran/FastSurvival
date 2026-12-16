# Expected values: DesignComplexSurvival 0.4.0,
# inst/validation/python/results/gs_prob.csv
# The values of the first block were computed again, independently, by
# tools/dcs_port/py/verify_dcs_values.py of FastSurvival and agree within
# 1e-10.

test_that("gsprob_fast matches the reference stopping probabilities", {
  lower <- c(-1.128537662917749, 0.19207987721354994, 2.0140836682405148)
  upper <- c(2.962588042727569, 2.3590177072405347, 2.0140836682405148)
  tt <- c(0.5, 0.75, 1)
  corr <- sqrt(outer(tt, tt, pmin) / outer(tt, tt, pmax))
  h1 <- gsprob_fast(lower, upper, mean = c(0.8, 1.9, 2.8), sigma = corr)
  expect_lt(max(abs(h1$prob.upper - c(0.015286439374457172, 0.30789497811439753,
                                      0.4569427960945711))), 1e-6)
  expect_lt(max(abs(h1$prob.lower - c(0.026894142136999408, 0.027600434470659366,
                                      0.16538120980891566))), 1e-6)
  expect_equal(h1$cum.upper[3] + h1$cum.lower[3], 1, tolerance = 1e-6)
  h0 <- gsprob_fast(lower, upper, mean = 0, sigma = corr)
  expect_lt(max(abs(h0$prob.upper - c(0.0015253227579888895, 0.00812400205057425,
                                      0.015343484178349576))), 1e-6)
  expect_lt(max(abs(h0$prob.lower - c(0.12954646011832432, 0.44776793447248414,
                                      0.39769279642227906))), 1e-6)
})

test_that("gsprob_fast is exact with five looks and a covariance that is not Markov", {
  # design V2_K5_T2_alternative (helper-pmvn.R); with the Miwa algorithm
  # (DesignComplexSurvival 0.2.0) the probabilities of looks 4 and 5 were off by up to
  # 4.0e-3
  x <- pmvn_v2k5
  p <- with_abseps(gsprob_fast(x$lower, x$upper, x$mean, x$sigma), 1e-6)
  expect_lt(max(abs(p$prob.upper - x$gs_prob_upper)), 2e-6)
  expect_lt(max(abs(p$prob.lower - x$gs_prob_lower)), 2e-6)
})

test_that("gsprob_fast without futility spends exactly alpha under the null", {
  b <- gsbound_fast(c(0.5, 0.75, 1))
  tt <- c(0.5, 0.75, 1)
  corr <- sqrt(outer(tt, tt, pmin) / outer(tt, tt, pmax))
  p0 <- gsprob_fast(rep(-Inf, 3), b$upper, 0, corr)
  expect_lt(max(abs(p0$cum.upper - b$alpha.spent)), 1e-8)
  expect_error(gsprob_fast(0, c(1, 2), 0, diag(2)), "same length")
  expect_error(gsprob_fast(c(0, 0), c(1, 2), 0, diag(3)), "sigma")
})
