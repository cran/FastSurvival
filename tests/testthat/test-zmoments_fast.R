# Expected values: the statistics are arranged by hand into a trials x looks
# matrix, negated (direction = "lower"), and summarized with colMeans() and
# cov(); this checks the reshaping, the sign and the standard errors.

zm_one <- data.frame(sim = rep(1:5, each = 2), look = rep(1:2, 5),
                     look.value = rep(c(100, 200), 5),
                     logrank.z = c(-1.0, -1.5, 0.2, -0.4, -2.1, -2.9, -0.7, -1.1, 0.5, 0.1))
zm_two <- data.frame(sim = 5:1, look = 1L, look.value = 150,
                     logrank.z = c(0.3, -0.8, -1.9, 0.0, -1.2))

test_that("zmoments_fast gives the moments of one hypothesis", {
  zm <- zmoments_fast(zm_one)
  z <- -matrix(zm_one$logrank.z, 5, 2, byrow = TRUE)
  expect_equal(unname(zm$mean), colMeans(z), tolerance = 1e-14)
  expect_equal(unname(zm$sigma), unname(stats::cov(z)), tolerance = 1e-14)
  expect_equal(unname(zm$sd), sqrt(diag(stats::cov(z))), tolerance = 1e-14)
  expect_equal(unname(zm$cor[1, 2]), stats::cor(z)[1, 2], tolerance = 1e-14)
  expect_identical(names(zm$mean), c("1", "2"))
  expect_identical(dimnames(zm$sigma), list(c("1", "2"), c("1", "2")))
  expect_identical(zm$n, 5L)
  expect_identical(zm$nsim, 5L)
  expect_equal(unname(zm$se.mean), unname(zm$sd) / sqrt(5))
  expect_equal(unname(zm$se.sd), unname(zm$sd) / sqrt(8))
  expect_equal(unname(zm$se.cor[1, 2]), (1 - stats::cor(z)[1, 2]^2) / sqrt(5),
               tolerance = 1e-14)
  expect_equal(unname(diag(zm$se.cor)), c(0, 0))
  expect_identical(zm$looks$look, c(1L, 2L))
  expect_identical(zm$looks$n.available, c(5, 5))
  expect_equal(zm$looks$mean, unname(colMeans(z)), tolerance = 1e-14)
  expect_identical(zmoments_fast(transform(zm_one, logrank.z = -logrank.z),
                                 direction = "upper"), zm)
})

test_that("zmoments_fast combines hypotheses and uses the complete trials", {
  two <- zm_two
  two$logrank.z[two$sim == 4] <- NA
  zm <- zmoments_fast(list(OS = zm_one, PFS = two), direction = c("lower", "upper"))
  z <- cbind(-matrix(zm_one$logrank.z, 5, 2, byrow = TRUE),
             two$logrank.z[order(two$sim)])
  z <- z[-4, ]
  expect_identical(names(zm$mean), c("OS.1", "OS.2", "PFS.1"))
  expect_identical(zm$n, 4L)
  expect_equal(unname(zm$mean), colMeans(z), tolerance = 1e-14)
  expect_equal(unname(zm$sigma), unname(stats::cov(z)), tolerance = 1e-14)
  expect_identical(zm$looks$hypothesis, c("OS", "OS", "PFS"))
  expect_identical(zm$looks$n.available, c(5, 5, 4))
})

test_that("zmoments_fast checks its inputs", {
  expect_error(zmoments_fast(list(zm_one, zm_two)), "named list")
  expect_error(zmoments_fast(list(A = zm_one, B = zm_two[-1, ])), "same simulated trials")
  expect_error(zmoments_fast(zm_one[zm_one$sim <= 2, ]), "At least three")
  expect_error(zmoments_fast(zm_one, col = "cox.z"), "'cox.z'")
  expect_error(zmoments_fast(zm_one, direction = "left"), "'direction' must be")
  expect_error(zmoments_fast(cbind(zm_one, population = rep(c("A", "B"), 5))),
               "one population")
  expect_error(zmoments_fast(rbind(zm_one, zm_one)), "at most one row")
})
