test_that("adapt_fast: staged data equal the independent Python reference", {
  # Expected values: tools/generation/test_expected.py
  d <- simdata_fast(nsim = 3, n = c(6, 6), a.time = c(0, 12), a.rate = 1,
                    e.hazard = list(0.1, 0.05), d.hazard = 0.02, seed = 11,
                    adaptable = TRUE)
  a <- adapt_fast(d, cutoff = c(5, NA, 8), arms = c(TRUE, FALSE, TRUE),
                  n = 15, alloc = c(1, 1, 2), a.rate = 2,
                  e.hazard = list(0.1, 0.05, 0.04))
  ref <- list(
    sim = c(1L, 1L, 1L, 1L, 1L, 1L, 1L, 1L, 1L, 1L, 1L, 1L, 1L, 1L, 1L, 2L, 2L,
      2L, 2L, 2L, 2L, 2L, 2L, 2L, 2L, 2L, 2L, 3L, 3L, 3L, 3L, 3L, 3L, 3L, 3L,
      3L, 3L, 3L, 3L, 3L, 3L, 3L),
    group = c(1L, 1L, 1L, 1L, 1L, 2L, 2L, 2L, 3L, 3L, 3L, 3L, 3L, 3L, 3L, 1L,
      1L, 1L, 1L, 1L, 1L, 2L, 2L, 2L, 2L, 2L, 2L, 1L, 1L, 1L, 1L, 1L, 2L, 2L,
      2L, 2L, 2L, 3L, 3L, 3L, 3L, 3L),
    stage = c(0L, 0L, 1L, 1L, 1L, 0L, 0L, 0L, 1L, 1L, 1L, 1L, 1L, 1L, 1L, 0L,
      0L, 0L, 0L, 0L, 0L, 0L, 0L, 0L, 0L, 0L, 0L, 0L, 0L, 0L, 1L, 1L, 0L, 0L,
      0L, 0L, 0L, 1L, 1L, 1L, 1L, 1L),
    accrual_time = c(2.711040492418803, 3.0316037142892958, 5.505856583569932,
      7.7355973437280285, 9.008712597156322, 0.07883765900310269,
      1.8769095782868925, 4.938348079179821, 5.480713804273554,
      6.278707017242965, 6.629929074542491, 7.02358776908727, 8.0335074864465,
      8.565018637375774, 9.965851066505472, 0.9536650935901034,
      3.5670138850832975, 4.385782560287659, 5.39494255225937, 8.70175380394685,
      10.665249623740058, 1.5191806294315733, 2.8117590421321363,
      6.7796855196821575, 7.63397542753156, 9.749471086509718,
      11.271707446013167, 2.353313238260825, 3.2472073897652, 5.597354835928862,
      9.167826984800733, 9.64591521274438, 0.609518818316937,
      1.8560368831661451, 4.015039881625773, 6.889607490151965,
      7.969252647121495, 8.130682440198985, 8.557585640840035,
      10.480155397185124, 10.957329293838953, 11.390187871861336),
    surv_time = c(12.071542371077983, 3.90918229749838, 4.442566387453631,
      10.161394811533286, 10.271928798301548, 0.24424786027266293,
      13.27513028128838, 15.502117920017211, 24.44921122034676,
      24.427720944312163, 14.461350970668827, 1.1134384738729202,
      5.318280047389324, 11.521528169150862, 30.73623834597573,
      2.0872716931177626, 3.7207905550263485, 4.886587152410464,
      12.846015024721037, 6.783335529301322, 0.4277705204569233,
      14.561714231000003, 26.03354431720068, 2.5144120665030387,
      8.574236212724662, 24.049473336927285, 45.29634068276736,
      23.91671058789069, 15.481413694038899, 7.304806637947012,
      29.893363818684303, 40.23703435071976, 16.33850490195603,
      4.64416367862616, 47.59436949464881, 34.14269764026259,
      11.815418439632067, 5.36972259709915, 15.183151938520494,
      5.8752767812377416, 0.005545510386377119, 0.7263313808184496),
    dropout_time = c(164.1140558186775, 32.39780332482073, 13.088513239908862,
      14.902295595423789, 143.26419189012864, 70.9406465197245,
      20.2523570814416, 7.102245821049487, 4.550625253452995, 98.46622071767436,
      25.455480253799216, 27.576616505170886, 26.551618469776503,
      46.17597434290684, 51.42461707650274, 175.36090452264136,
      44.065827645620736, 46.40935121795834, 52.42974633549277,
      30.11717697041631, 54.06242233375493, 34.42057607506444,
      1.6215233046518527, 31.238506396847953, 49.54699052885248,
      9.226482425664305, 28.47117219272021, 70.58639466746016,
      5.239938817060838, 9.327732275492293, 47.16986244137053,
      32.57817373431514, 14.414419428986353, 18.95844743871116,
      64.96911563191094, 11.158041064881422, 66.41263253914991,
      14.90139368997462, 150.70732957661693, 44.740709247154655,
      40.12488134291712, 20.090186082519672),
    tte = c(12.071542371077983, 3.90918229749838, 4.442566387453631,
      10.161394811533286, 10.271928798301548, 0.24424786027266293,
      13.27513028128838, 7.102245821049487, 4.550625253452995,
      24.427720944312163, 14.461350970668827, 1.1134384738729202,
      5.318280047389324, 11.521528169150862, 30.73623834597573,
      2.0872716931177626, 3.7207905550263485, 4.886587152410464,
      12.846015024721037, 6.783335529301322, 0.4277705204569233,
      14.561714231000003, 1.6215233046518527, 2.5144120665030387,
      8.574236212724662, 9.226482425664305, 28.47117219272021,
      23.91671058789069, 5.239938817060838, 7.304806637947012,
      29.893363818684303, 32.57817373431514, 14.414419428986353,
      4.64416367862616, 47.59436949464881, 11.158041064881422,
      11.815418439632067, 5.36972259709915, 15.183151938520494,
      5.8752767812377416, 0.005545510386377119, 0.7263313808184496),
    event = c(1L, 1L, 1L, 1L, 1L, 1L, 1L, 0L, 0L, 1L, 1L, 1L, 1L, 1L, 1L, 1L,
      1L, 1L, 1L, 1L, 1L, 1L, 0L, 1L, 1L, 0L, 0L, 1L, 0L, 1L, 1L, 0L, 0L, 1L,
      1L, 0L, 1L, 1L, 1L, 1L, 1L, 1L))
  for (nm in names(ref)) expect_equal(a[[nm]], ref[[nm]], tolerance = 1e-12)
  expect_identical(names(a), c("sim", "group", "accrual_time", "surv_time",
                               "dropout_time", "tte", "event",
                               "calendar_time", "stage"))
  expect_equal(a$calendar_time, a$accrual_time + a$tte)
  g <- attr(a, "generator")
  expect_identical(g$seed, 11)
  expect_length(g$stages, 1L)
  expect_identical(g$stages[[1L]]$target_mode, 1L)
  expect_identical(g$stages[[1L]]$n_groups, 3L)

  # Three groups, the illness-death model with subgroups, enrichment, the
  # follow-up of a dropped group stopped, and a second stage with group sizes
  # and switching
  d2 <- simdata_fast(nsim = 2, n = c(5, 5, 5), a.time = c(0, 6), a.rate = 2.5,
                     h01.hazard = list(0.1, 0.08, list(0.07, 0.05)),
                     h02.hazard = 0.02, d.hazard = 0.01,
                     prevalence = c(0.4, 0.6), seed = 5, adaptable = TRUE)
  a1 <- adapt_fast(d2, cutoff = c(2, 3), arms = c(TRUE, TRUE, FALSE),
                   cells = c(FALSE, TRUE),
                   stop.followup = c(FALSE, FALSE, TRUE),
                   h01.hazard = list(0.1, 0.06, list(0.07, 0.05)))
  a2 <- adapt_fast(a1, cutoff = c(4, NA), n = matrix(c(10, 8, 0), 1),
                   switch.prop = list(0.5, 0, 0), h12.switch.hazard = 0.03)
  ref2 <- list(
    sim = c(1L, 1L, 1L, 1L, 1L, 1L, 1L, 1L, 1L, 1L, 1L, 1L, 1L, 1L, 1L, 1L, 1L,
      1L, 2L, 2L, 2L, 2L, 2L, 2L, 2L, 2L, 2L, 2L, 2L, 2L),
    group = c(1L, 1L, 1L, 1L, 1L, 1L, 1L, 1L, 1L, 1L, 2L, 2L, 2L, 2L, 2L, 2L,
      2L, 2L, 1L, 1L, 1L, 1L, 1L, 2L, 2L, 2L, 2L, 2L, 3L, 3L),
    subgroup = c(1L, 2L, 2L, 2L, 2L, 2L, 2L, 2L, 2L, 2L, 1L, 2L, 2L, 2L, 2L, 2L,
      2L, 2L, 2L, 2L, 2L, 2L, 2L, 2L, 1L, 2L, 2L, 2L, 1L, 2L),
    stage = c(0L, 0L, 0L, 1L, 1L, 2L, 2L, 2L, 2L, 2L, 0L, 0L, 1L, 1L, 1L, 2L,
      2L, 2L, 0L, 0L, 1L, 1L, 1L, 0L, 0L, 0L, 0L, 1L, 0L, 0L),
    accrual_time = c(0.30434653253669186, 0.6119303352217966,
      1.7242803505964077, 2.252371360999779, 2.455136007868183,
      4.180932444896465, 5.165037896539678, 5.256205786209162,
      5.841763083468974, 6.544564134093345, 0.9181576538200835,
      1.513982230110336, 3.182368539474511, 3.495472138937228,
      3.7584231830540125, 4.572578875608644, 6.054402646470915,
      6.944313636265191, 1.8140353961744835, 2.7776292832489644,
      3.21192078478225, 4.04437057542829, 4.660084578636899, 0.2776022483908109,
      0.6927366456531514, 1.2900227884406372, 2.2577906070413594,
      3.9312502733358965, 1.0521270282092425, 2.8482002017104153),
    e1_surv_time = c(3.4737074598980193, 12.002021090647204, 6.18694795813113,
      10.555779066210862, 3.4513006634477232, 26.671493401174466,
      13.436346660150546, 1.9164686935950594, 5.923192257732599,
      47.036740841863555, 23.746588377532145, 16.4186733345113,
      1.986682724510405, 9.0627077778245, 5.212154423038525, 6.535462630362311,
      2.544720970802349, 3.2349708839968194, 4.081666359889455,
      4.17605410481807, 10.434108389570646, 3.632712590156093,
      20.175773135579757, 18.90477449538895, 33.20539268675556,
      7.816043158929327, 8.342371783997185, 13.743179299791386,
      6.089214072463222, 2.301118551034902),
    e2_surv_time = c(9.168531576879285, 84.0277467826422, 15.89659646691803,
      36.5741471593066, 95.14055452219051, 26.671493401174466,
      30.043153249022083, 61.24016168035243, 8.010237515370669,
      171.6306874387619, 34.21503172336425, 16.4186733345113, 1.986682724510405,
      18.20769945955292, 15.66674213367172, 6.535462630362311,
      15.493463266791652, 3.2349708839968194, 284.21926140429355,
      76.7824015585523, 23.20267156790809, 30.027702649948953,
      51.96151990765425, 20.262524878753297, 33.20539268675556,
      114.45451054749547, 69.1405481801132, 13.743179299791386,
      6.089214072463222, 41.2096757481759),
    dropout_time = c(154.3788600916482, 89.76177356846632, 147.5483427246898,
      49.52173140322394, 23.951764419315147, 230.60493434070173,
      328.99041302465037, 216.07653962424246, 242.5154650683112,
      114.3268257329344, 101.69935021931855, 347.24551701225334,
      6.451028315706907, 61.66230583945542, 0.29396511064586195,
      10.29078813360422, 344.156914697586, 46.74252580629645,
      117.25488133749073, 82.44148179025257, 25.77238713208798,
      41.43405843971426, 81.43025704296015, 24.99961991230201,
      77.72530621078005, 16.304967856022202, 34.166412826789006,
      188.87186461378414, 132.13080246453117, 2.5952863723755573),
    e1_tte = c(3.4737074598980193, 12.002021090647204, 6.18694795813113,
      10.555779066210862, 3.4513006634477232, 26.671493401174466,
      13.436346660150546, 1.9164686935950594, 5.923192257732599,
      47.036740841863555, 23.746588377532145, 16.4186733345113,
      1.986682724510405, 9.0627077778245, 0.29396511064586195,
      6.535462630362311, 2.544720970802349, 3.2349708839968194,
      4.081666359889455, 4.17605410481807, 10.434108389570646,
      3.632712590156093, 20.175773135579757, 18.90477449538895,
      33.20539268675556, 7.816043158929327, 8.342371783997185,
      13.743179299791386, 1.9478729717907575, 0.15179979828958468),
    e1_event = c(1L, 1L, 1L, 1L, 1L, 1L, 1L, 1L, 1L, 1L, 1L, 1L, 1L, 1L, 0L, 1L,
      1L, 1L, 1L, 1L, 1L, 1L, 1L, 1L, 1L, 1L, 1L, 1L, 0L, 0L),
    e2_tte = c(9.168531576879285, 84.0277467826422, 15.89659646691803,
      36.5741471593066, 23.951764419315147, 26.671493401174466,
      30.043153249022083, 61.24016168035243, 8.010237515370669,
      114.3268257329344, 34.21503172336425, 16.4186733345113, 1.986682724510405,
      18.20769945955292, 0.29396511064586195, 6.535462630362311,
      15.493463266791652, 3.2349708839968194, 117.25488133749073,
      76.7824015585523, 23.20267156790809, 30.027702649948953,
      51.96151990765425, 20.262524878753297, 33.20539268675556,
      16.304967856022202, 34.166412826789006, 13.743179299791386,
      1.9478729717907575, 0.15179979828958468),
    e2_event = c(1L, 1L, 1L, 1L, 0L, 1L, 1L, 1L, 1L, 0L, 1L, 1L, 1L, 1L, 0L, 1L,
      1L, 1L, 0L, 1L, 1L, 1L, 1L, 1L, 1L, 0L, 0L, 1L, 0L, 0L),
    switched = c(0L, 0L, 0L, 0L, 0L, 0L, 0L, 1L, 0L, 1L, 0L, 0L, 0L, 0L, 0L, 0L,
      0L, 0L, 0L, 0L, 0L, 0L, 0L, 0L, 0L, 0L, 0L, 0L, 0L, 0L),
    switch_time = c(NA, NA, NA, NA, NA, NA, NA, 1.9164686935950594, NA,
      47.036740841863555, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA,
      NA, NA, NA, NA, NA, NA, NA))
  for (nm in names(ref2)) {
    expect_equal(a2[[nm]], ref2[[nm]], tolerance = 1e-12)
  }
  expect_length(attr(a2, "generator")$stages, 2L)
  # The second stage does not change the columns of the second trial (the
  # attribute "generator", which the subset of rows keeps, has the stage).
  one <- function(x, s) {
    y <- x[x$sim == s, ]
    attr(y, "generator") <- NULL
    as.list(y)
  }
  expect_identical(one(a2, 2), one(a1, 2))
})

test_that("adapt_fast: a stage that changes nothing gives the same data", {
  strip <- function(x) {
    x$stage <- NULL
    attr(x, "generator") <- NULL
    x
  }
  # An open last accrual interval; some cutoffs after the last patient
  cut <- c(seq(0.5, 14, length.out = 15), NA, NA)
  d <- simdata_fast(nsim = 17, n = c(40, 40), a.time = c(0, 6),
                    a.rate = c(5, 10), e.median = list(12, 18),
                    d.hazard = 0.01, seed = 41, adaptable = TRUE)
  a <- adapt_fast(d, cutoff = cut)
  expect_identical(strip(a), strip(d))
  # Only the column of the stage differs: the patients after the cutoff are
  # generated again in stage 1.
  after <- !is.na(cut[a$sim]) & a$accrual_time > cut[a$sim]
  expect_true(any(after))
  expect_identical(a$stage, as.integer(after))
  # Simple randomization and accrual by proportions
  ds <- simdata_fast(nsim = 17, n = c(40, 40), a.time = c(0, 4, 10),
                     a.prop = c(0.3, 0.7), e.median = list(12, 18),
                     alloc.method = "simple", seed = 42, adaptable = TRUE)
  expect_identical(strip(adapt_fast(ds, cutoff = cut)), strip(ds))
  # Three groups, the illness-death model, fixed subgroup counts, two stages
  di <- simdata_fast(nsim = 17, n = c(20, 20, 20), a.time = c(0, 6),
                     a.rate = 10, h01.median = list(8, 10, list(10, 14)),
                     h02.median = 30, switch.prop = list(0.3, 0, 0),
                     h12.switch.median = 20, d.hazard = 0.01,
                     d1.hazard = 0.02, prevalence = c(0.3, 0.7),
                     fixed.alloc = TRUE, seed = 43, adaptable = TRUE)
  ai <- adapt_fast(adapt_fast(di, cutoff = cut), cutoff = cut + 1)
  expect_identical(strip(ai), strip(di))
  expect_length(attr(ai, "generator")$stages, 2L)
})

test_that("adapt_fast: the patients enrolled by the cutoff keep their data", {
  d <- simdata_fast(nsim = 30, n = c(50, 50, 50), a.time = c(0, 10),
                    a.rate = 15, e.median = list(10, 14, 18),
                    d.hazard = 0.01, seed = 44, adaptable = TRUE)
  cut <- seq(2, 9, length.out = 30)
  a <- adapt_fast(d, cutoff = cut, arms = c(TRUE, FALSE, TRUE), n = 200,
                  a.rate = 30, e.median = list(10, 14, 12))
  before <- function(x) {
    x <- x[x$accrual_time <= cut[x$sim], ]
    x[order(x$sim, x$accrual_time), ]
  }
  b0 <- before(d)
  b1 <- before(a)
  for (nm in c("sim", "group", "accrual_time", "surv_time", "dropout_time",
               "tte", "event")) {
    expect_identical(b1[[nm]], b0[[nm]])
  }
  after <- a$accrual_time > cut[a$sim]
  expect_true(all(a$stage == as.integer(after)))
  expect_true(all(table(a$sim) == 200L))
  # The dropped group has only its patients enrolled by the cutoff.
  expect_false(any(after & a$group == 2L))
  expect_identical(as.vector(table(factor(a$sim[a$group == 2L], 1:30))),
                   as.vector(table(factor(b0$sim[b0$group == 2L], 1:30))))
  # The patients after the cutoff are split over groups 1 and 3 in the ratios
  # of the group sizes (equal), by the largest remainders.
  n13 <- table(factor(a$sim[after], 1:30), factor(a$group[after], 1:3))
  expect_true(all(abs(n13[, 1] - n13[, 3]) <= 1))
  expect_true(all(n13[, 2] == 0L))
  # Accrual at the rate 30 from the cutoff: the k-th patient (from 0) is
  # enrolled at c + (k + u - 15 c) / 30 with u in [0, 1).
  k <- stats::ave(a$accrual_time, a$sim, FUN = function(t) rank(t) - 1)
  x <- (a$accrual_time - cut[a$sim]) * 30 + 15 * cut[a$sim] - k
  expect_true(all(x[after] > -1e-8 & x[after] < 1 + 1e-8))
})

test_that("adapt_fast: group sizes, added groups and simple randomization", {
  d <- simdata_fast(nsim = 20, n = c(50, 50, 50), a.time = c(0, 10),
                    a.rate = 15, e.median = list(10, 14, 18), seed = 45,
                    adaptable = TRUE)
  a <- adapt_fast(d, cutoff = 5, arms = c(TRUE, TRUE, TRUE, TRUE),
                  n = matrix(c(60, 50, 50, 40), 1),
                  e.median = list(10, 14, 18, 20))
  tab <- table(a$sim, a$group)
  expect_true(all(tab[, 1] == 60L) && all(tab[, 2] == 50L) &&
                all(tab[, 3] == 50L) && all(tab[, 4] == 40L))
  expect_true(all(a$stage[a$group == 4L] == 1L))
  expect_true(all(a$accrual_time[a$group == 4L] > 5))
  # One row per simulated trial in a matrix of group sizes
  nm <- cbind(rep(c(55, 60), 10), 50, 50)
  b <- adapt_fast(d, cutoff = 5, n = nm)
  expect_equal(as.vector(table(b$sim, b$group)[, 1]), nm[, 1])

  # Simple randomization: the total and the ratios after the cutoff
  ds <- simdata_fast(nsim = 20, n = c(50, 50), a.time = c(0, 10),
                     a.rate = 10, e.median = list(10, 14),
                     alloc.method = "simple", seed = 46, adaptable = TRUE)
  s1 <- adapt_fast(ds, cutoff = 4, n = 150, alloc = c(1, 3))
  expect_true(all(table(s1$sim) == 150L))
  share <- mean(s1$group[s1$stage == 1L] == 2L)
  expect_equal(share, 0.75, tolerance = 0.06)
  s2 <- adapt_fast(ds, cutoff = 4, arms = c(TRUE, FALSE))
  expect_false(any(s2$group == 2L & s2$stage == 1L))
  # Without 'n' the total keeps the share of the group that continues.
  kc <- tapply(ds$accrual_time <= 4, ds$sim, sum)
  expect_equal(as.vector(table(s2$sim)),
               as.vector(kc + floor((100 - kc) * 0.5 + 0.5)))
})

test_that("adapt_fast: enrichment, fixed subgroup counts and stopped follow-up", {
  d <- simdata_fast(nsim = 20, n = c(60, 60), a.time = c(0, 12), a.rate = 10,
                    e.median = list(12, list(14, 18, 20)),
                    prevalence = c(0.2, 0.3, 0.5), d.hazard = 0.01, seed = 47,
                    adaptable = TRUE)
  a <- adapt_fast(d, cutoff = 4, cells = c(FALSE, TRUE, TRUE))
  expect_false(any(a$subgroup == 1L & a$stage == 1L))
  expect_true(all(table(a$sim, a$group) == 60L))
  # A later stage keeps the enrichment by default.
  a2 <- adapt_fast(a, cutoff = 8, e.median = list(12, list(14, 18, 24)))
  expect_false(any(a2$subgroup == 1L & a2$stage >= 1L))
  # Fixed counts: the final size of a group, less its patients of cell 1
  # enrolled by the cutoff, split over cells 2 and 3 in the ratios 0.3 : 0.5
  df <- simdata_fast(nsim = 20, n = c(60, 60), a.time = c(0, 12),
                     a.rate = 10, e.median = list(12, 16),
                     prevalence = c(0.2, 0.3, 0.5), fixed.alloc = TRUE,
                     seed = 48, adaptable = TRUE)
  af <- adapt_fast(df, cutoff = 4, cells = c(FALSE, TRUE, TRUE))
  for (s in 1:5) {
    for (g in 1:2) {
      x <- af[af$sim == s & af$group == g, ]
      e1 <- sum(x$subgroup == 1L)
      expect_identical(e1, sum(x$subgroup == 1L & x$accrual_time <= 4))
      fin <- fixed_cell_counts(60L - e1, c(0.3, 0.5) / 0.8)
      expect_identical(c(sum(x$subgroup == 2L), sum(x$subgroup == 3L)), fin)
    }
  }

  # Stopped follow-up of a dropped group (single endpoint)
  d3 <- simdata_fast(nsim = 20, n = c(50, 50, 50), a.time = c(0, 10),
                     a.rate = 15, e.median = list(10, 14, 18),
                     d.hazard = 0.01, seed = 49, adaptable = TRUE)
  arms <- c(TRUE, FALSE, TRUE)
  a3 <- adapt_fast(d3, cutoff = 6, arms = arms, stop.followup = !arms)
  g2 <- a3[a3$group == 2L, ]
  o2 <- d3[d3$group == 2L & d3$accrual_time <= 6, ]
  expect_identical(g2$surv_time, o2$surv_time)
  expect_true(all(g2$calendar_time <= 6 + 1e-12))
  cens <- g2$accrual_time + pmin(g2$surv_time, g2$dropout_time) > 6
  expect_true(any(cens))
  expect_true(all(g2$event[cens] == 0L))
  expect_equal(g2$tte[cens], 6 - g2$accrual_time[cens], tolerance = 1e-12)
  g1 <- a3[a3$group == 1L & a3$accrual_time <= 6, ]
  expect_identical(g1$tte, d3$tte[d3$group == 1L & d3$accrual_time <= 6])

  # Illness-death: both endpoints are censored at the cutoff.
  di <- simdata_fast(nsim = 10, n = c(30, 30), a.time = c(0, 6), a.rate = 10,
                     h01.median = list(6, 9), h02.median = 30,
                     seed = 50, adaptable = TRUE)
  ai <- adapt_fast(di, cutoff = 4, arms = c(TRUE, FALSE),
                   stop.followup = c(FALSE, TRUE))
  h2 <- ai[ai$group == 2L, ]
  expect_true(all(h2$e1_calendar_time <= 4 + 1e-12))
  expect_true(all(h2$e2_calendar_time <= 4 + 1e-12))
})

test_that("adapt_fast: a dropped group with fixed subgroup counts", {
  # With fixed.alloc = TRUE a group that does not continue keeps the subgroups
  # of its patients enrolled by the cutoff, and a group that continues has the
  # fixed counts of its final size (12 and 28 of 40).
  d <- simdata_fast(nsim = 200, n = c(40, 40, 40), a.time = c(0, 12),
                    a.rate = 10, e.hazard = list(0.05, 0.04, 0.03),
                    prevalence = c(0.3, 0.7), fixed.alloc = TRUE, seed = 1,
                    adaptable = TRUE)
  pre <- function(x) {
    x <- x[x$accrual_time <= 6, ]
    x[order(x$sim, x$accrual_time), ]
  }
  b0 <- pre(d)
  expect_identical(fixed_cell_counts(40L, c(0.3, 0.7)), c(12L, 28L))
  for (arms in list(c(TRUE, FALSE, TRUE), c(TRUE, FALSE, FALSE))) {
    a <- adapt_fast(d, cutoff = 6, arms = arms)
    b1 <- pre(a)
    for (nm in c("sim", "group", "subgroup", "accrual_time", "tte", "event")) {
      expect_identical(b1[[nm]], b0[[nm]])
    }
    for (g in which(!arms)) {
      expect_false(any(a$group == g & a$stage == 1L))
    }
    for (g in which(arms)) {
      x <- a[a$group == g, ]
      tab <- table(factor(x$sim, 1:200), factor(x$subgroup, 1:2))
      expect_true(all(tab[, 1] == 12L) && all(tab[, 2] == 28L))
    }
  }
})

test_that("adapt_fast: cutoffs of cutoff_fast(), missing cutoffs and two stages", {
  d <- simdata_fast(nsim = 10, n = c(40, 40), a.time = c(0, 8), a.rate = 10,
                    e.median = list(8, 12), seed = 51, adaptable = TRUE)
  cut <- cutoff_fast(d, event.looks = 20)
  a <- adapt_fast(d, cutoff = cut, n = 100)
  expect_identical(a, adapt_fast(d, cutoff = cut[, 1], n = 100))
  reached <- !is.na(cut[, 1])
  expect_true(all(table(a$sim)[reached] == 100L))
  # A trial with a missing cutoff is not changed.
  c2 <- c(NA, rep(4, 9))
  b <- adapt_fast(d, cutoff = c2, n = 100)
  b1 <- b[b$sim == 1L, ]
  expect_true(all(b1$stage == 0L))
  expect_identical(b1$surv_time, d$surv_time[d$sim == 1L])
  # Two stages: group 2 is dropped at month 3 and stays dropped.
  a1 <- adapt_fast(d, cutoff = 3, arms = c(TRUE, FALSE))
  a12 <- adapt_fast(a1, cutoff = 6, n = 70)
  expect_false(any(a12$group == 2L & a12$accrual_time > 3))
  expect_true(all(table(a12$sim) == 70L))
  expect_identical(sort(unique(a12$stage)), 0:2)
  keep <- function(x) {
    x <- x[x$accrual_time <= 6, ]
    x[order(x$sim, x$accrual_time), c("group", "accrual_time", "surv_time")]
  }
  expect_identical(as.list(keep(a12)), as.list(keep(a1)))
})

test_that("adapt_fast: input validation", {
  d <- simdata_fast(nsim = 4, n = c(20, 20), a.time = c(0, 4), a.rate = 10,
                    e.median = list(8, 12), seed = 52, adaptable = TRUE)
  expect_error(adapt_fast(data.frame(x = 1), cutoff = 1),
               "has no attribute \"generator\"")
  d0 <- simdata_fast(nsim = 4, n = c(20, 20), a.time = c(0, 4), a.rate = 10,
                     e.median = list(8, 12), seed = 52)
  expect_error(adapt_fast(d0, cutoff = 1), "has no attribute \"generator\"")
  de <- simdata_fast(nsim = 2, n = c(5, 5), a.time = c(0, 1), a.rate = 10,
                     e.fun = function(group, subgroup, n) rep(1, n),
                     seed = 53, adaptable = TRUE)
  expect_error(adapt_fast(de, cutoff = 0.5), "generated with 'e.fun'")
  expect_error(adapt_fast(d), "'cutoff' must be supplied")
  # cutoff
  expect_error(adapt_fast(d, cutoff = c(1, 2)), "'cutoff' must be a single")
  expect_error(adapt_fast(d, cutoff = -1), "must be non-negative and finite")
  expect_error(adapt_fast(d, cutoff = Inf), "must be non-negative and finite")
  two <- cutoff_fast(d, event.looks = c(5, 10))
  expect_error(adapt_fast(d, cutoff = two), "choose one look")
  bad_rows <- matrix(1, 4, 1, dimnames = list(as.character(2:5), NULL))
  expect_error(adapt_fast(d, cutoff = bad_rows), "The rows of 'cutoff'")
  # arms
  expect_error(adapt_fast(d, cutoff = 2, arms = c(1, 0)),
               "'arms' must be a logical")
  expect_error(adapt_fast(d, cutoff = 2, arms = TRUE),
               "fewer than the 2 groups")
  expect_error(adapt_fast(d, cutoff = 2, arms = c(FALSE, FALSE)),
               "no group continues")
  expect_error(adapt_fast(d, cutoff = 2, arms = c(TRUE, TRUE, TRUE),
                          e.median = list(8, 12, 10)), "give 'n'")
  expect_error(adapt_fast(d, cutoff = 2, arms = c(TRUE, TRUE, TRUE), n = 60,
                          e.median = list(8, 12, 10)), "give 'alloc'")
  expect_error(adapt_fast(d, cutoff = 2, arms = c(TRUE, TRUE, FALSE),
                          n = matrix(c(20, 20, 5), 1),
                          e.median = list(8, 12, 10)),
               "an added group does not continue")
  expect_error(adapt_fast(d, cutoff = 2, arms = c(TRUE, TRUE, TRUE),
                          n = matrix(c(20, 20, 5), 1)),
               "list with one element per group")
  # n, alloc, a.rate
  expect_error(adapt_fast(d, cutoff = 2, n = 10.5), "'n' must be a total")
  expect_error(adapt_fast(d, cutoff = 2, n = matrix(c(20, 20, 20), 1)),
               "'n' must be a total")
  expect_error(adapt_fast(d, cutoff = 2, alloc = c(1, 2)),
               "'alloc' is used only with")
  expect_error(adapt_fast(d, cutoff = 2, n = 50, alloc = c(1, 0)),
               "'alloc' must be positive")
  expect_error(adapt_fast(d, cutoff = 2, a.rate = -1), "'a.rate' must be")
  ds <- simdata_fast(nsim = 4, n = c(20, 20), a.time = c(0, 4), a.rate = 10,
                     e.median = list(8, 12), alloc.method = "simple",
                     seed = 54, adaptable = TRUE)
  expect_error(adapt_fast(ds, cutoff = 2, n = matrix(c(20, 20), 1)),
               "the group sizes are random")
  # cells and stop.followup
  expect_error(adapt_fast(d, cutoff = 2, cells = c(TRUE, FALSE)),
               "'cells' is used only with subgroups")
  dp <- simdata_fast(nsim = 4, n = c(20, 20), a.time = c(0, 4), a.rate = 10,
                     e.median = list(8, 12), prevalence = c(0.5, 0.5),
                     seed = 55, adaptable = TRUE)
  expect_error(adapt_fast(dp, cutoff = 2, cells = c(FALSE, FALSE)),
               "allows no subgroup cell")
  expect_error(adapt_fast(dp, cutoff = 2, cells = c(TRUE, TRUE, TRUE)),
               "'cells' must be a logical")
  expect_error(adapt_fast(d, cutoff = 2, stop.followup = 1),
               "'stop.followup' must be")
  # The specification arguments
  expect_error(adapt_fast(d, 2, NULL, NULL, NULL, NULL, NULL, FALSE, 5),
               "must be named")
  expect_error(adapt_fast(d, cutoff = 2, e.medain = 5),
               "Unknown argument in '...': 'e.medain'")
  expect_error(adapt_fast(d, cutoff = 2, a.time = c(0, 5)),
               "'a.time' cannot be changed by adapt_fast()")
  expect_error(adapt_fast(d, cutoff = 2, h01.median = 5),
               "used only with the illness-death model")
  expect_error(adapt_fast(d, cutoff = 2, e.median = 5, e.median = 6),
               "given more than once")
  expect_error(adapt_fast(d, cutoff = 2, e.dist = "gamma"),
               "'e.dist' must be")
  expect_error(adapt_fast(d, cutoff = 2, e.dist = "weibull"),
               "'e.shape' and 'e.scale' must be supplied")
  expect_error(adapt_fast(d, cutoff = 2, d.hazard = 0.1),
               "only when the call of simdata_fast\\(\\) had a dropout")
  dd <- simdata_fast(nsim = 4, n = c(20, 20), a.time = c(0, 4), a.rate = 10,
                     e.median = list(8, 12), d.hazard = 0.01, seed = 56,
                     adaptable = TRUE)
  expect_error(adapt_fast(dd, cutoff = 2, d.hazard = NULL),
               "cannot be removed by adapt_fast")
  di <- simdata_fast(nsim = 4, n = c(20, 20), a.time = c(0, 4), a.rate = 10,
                     h01.median = list(6, 9), h02.median = 30, seed = 57,
                     adaptable = TRUE)
  expect_error(adapt_fast(di, cutoff = 2, e.median = 5),
               "is not used with the illness-death model")
  expect_error(adapt_fast(di, cutoff = 2, d1.hazard = 0.1),
               "had 'd1.\\*'")
  dg <- simdata_fast(nsim = 4, n = c(20, 20), a.time = c(0, 4), a.rate = 10,
                     e.median = 10,
                     prevalence = list(control = c(0.5, 0.5),
                                       treatment = c(0.3, 0.7)),
                     seed = 58, adaptable = TRUE)
  expect_error(adapt_fast(dg, cutoff = 2, arms = c(TRUE, TRUE, TRUE),
                          n = matrix(20, 1, 3)), "no group can be added")
  d1g <- simdata_fast(nsim = 4, n = 40, a.time = c(0, 4), a.rate = 10,
                      e.median = list(8, 12), prevalence = c(0.5, 0.5),
                      seed = 59, adaptable = TRUE)
  expect_error(adapt_fast(d1g, cutoff = 2, arms = c(TRUE, TRUE),
                          n = matrix(c(40, 20), 1)),
               "With one group in the data, 'e.median' is a list")
  # Errors of the generation, with the simulated trial and the stage
  expect_error(adapt_fast(d, cutoff = 3, n = matrix(c(1, 1), 1)),
               "In simulated trial 1, stage 1 gives a group a target below")
  expect_error(adapt_fast(d, cutoff = 3, n = 1),
               "In simulated trial 1, stage 1 gives a total below")
  a1 <- adapt_fast(d, cutoff = 2)
  expect_error(adapt_fast(a1, cutoff = 1),
               "stage 2 has a cutoff that is not after")
})

test_that("adapt_fast: functions of the data in a chain with the native pipe", {
  d <- simdata_fast(nsim = 10, n = c(40, 40, 40), a.time = c(0, 8), a.rate = 15,
                    e.median = list(8, 10, 12), seed = 61, adaptable = TRUE)
  cut <- cutoff_fast(d, event.looks = 30)
  worse <- function(x, cut) {
    r1 <- pairwise_fast(x, control = 1, cutoff.looks = cut)
    z2 <- r1$logrank.z[r1$arm == 2]
    z3 <- r1$logrank.z[r1$arm == 3]
    cbind(TRUE, z2 <= z3, z3 < z2)
  }
  keep <- worse(d, cut)
  ref <- adapt_fast(d, cutoff = cut, arms = keep, n = 150, a.rate = 20,
                    stop.followup = !keep)
  expect_identical(
    d |> adapt_fast(cutoff = function(x) cutoff_fast(x, event.looks = 30),
                    arms = worse, n = function(x, cut) 150,
                    a.rate = function(x, cut) 20,
                    stop.followup = function(x, cut) !worse(x, cut)),
    ref)
  # The functions receive the data and the cutoff as given
  seen <- new.env()
  a <- adapt_fast(d, cutoff = cut, n = 150, alloc = function(x, cut) {
    seen$x <- x
    seen$cut <- cut
    c(1, 2, 1)
  })
  expect_identical(seen$x, d)
  expect_identical(seen$cut, cut)
  expect_identical(a, adapt_fast(d, cutoff = cut, n = 150, alloc = c(1, 2, 1)))
  ds <- simdata_fast(nsim = 5, n = c(30, 30), a.time = c(0, 6), a.rate = 10,
                     e.median = list(8, 10), prevalence = c(0.5, 0.5),
                     seed = 62, adaptable = TRUE)
  expect_identical(ds |> adapt_fast(cutoff = 3, cells = function(x, cut) c(FALSE, TRUE)),
                   adapt_fast(ds, cutoff = 3, cells = c(FALSE, TRUE)))
  expect_error(adapt_fast(d, cutoff = function(x) "a"),
               "the function given as 'cutoff' must return a numeric")
})

test_that("adapt_fast: d.dist in the generation in one stream and in the stages", {
  strip <- function(x) {
    attr(x, "generator") <- NULL
    x
  }
  base <- list(nsim = 10, n = c(40, 40), a.time = c(0, 6), a.rate = c(5, 10),
               e.median = list(12, 18), seed = 91, adaptable = TRUE)
  # The unit exponential draws E of the dropout (draw 7 of each patient)
  d_e <- do.call(simdata_fast, c(base, list(d.hazard = 1)))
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
    expect_equal(s, exp(-d_e$dropout_time), tolerance = 1e-10)
    expect_identical(d[keep], d_e[keep])
  }
  # Shape 1 and scale b give the exponential dropout with hazard 1 / b
  d_w <- do.call(simdata_fast, c(base, list(d.dist = "weibull", d.shape = 1,
                                            d.scale = list(16, 32))))
  d_x <- do.call(simdata_fast, c(base, list(d.hazard = list(1 / 16, 1 / 32))))
  expect_identical(d_w[keep], d_x[keep])
  expect_equal(strip(d_w), strip(d_x), tolerance = 1e-14)
  # Three arms of the illness-death model with subgroups (generated only in
  # one stream): a shape per arm and per cell in arm 3
  b3 <- list(nsim = 10, n = c(30, 30, 30), a.time = c(0, 6), a.rate = 15,
             h01.median = list(8, 10, list(10, 14)), h02.median = 30,
             prevalence = c(0.3, 0.7), seed = 92, adaptable = TRUE)
  d3_e <- do.call(simdata_fast, c(b3, list(d.hazard = 1)))
  d3 <- do.call(simdata_fast, c(b3, list(d.dist = "weibull",
                                         d.shape = list(0.8, 1.2, list(1.5, 2)),
                                         d.scale = 40)))
  a3 <- ifelse(d3$group == 3L, c(1.5, 2)[d3$subgroup], c(0.8, 1.2, NA)[d3$group])
  expect_equal(stats::pweibull(d3$dropout_time, a3, 40, lower.tail = FALSE),
               exp(-d3_e$dropout_time), tolerance = 1e-10)
  k3 <- c("sim", "group", "subgroup", "accrual_time", "e1_surv_time",
          "e2_surv_time")
  expect_identical(d3[k3], d3_e[k3])

  # A stage that changes only the dropout: the patients after the cutoff get
  # the dropout of the stage from the same random numbers, and the patients
  # enrolled by the cutoff keep theirs.
  cut <- seq(1, 8, length.out = 10)
  aw <- adapt_fast(d_e, cutoff = cut, d.dist = "weibull", d.shape = 1.5,
                   d.scale = 40)
  after <- aw$accrual_time > cut[aw$sim]
  expect_true(any(after) && any(!after))
  expect_identical(aw$stage, as.integer(after))
  expect_identical(aw[keep], d_e[keep])
  expect_identical(aw$dropout_time[!after], d_e$dropout_time[!after])
  expect_equal(stats::pweibull(aw$dropout_time[after], 1.5, 40, lower.tail = FALSE),
               exp(-d_e$dropout_time[after]), tolerance = 1e-10)
  expect_identical(statediagram_fast(aw, stage = 1)$notes$note,
                   rep("Dropout (censors all the endpoints): Weibull (shape 1.5, scale 40)", 2))
  # And back to the exponential dropout
  dw <- do.call(simdata_fast, c(base, list(d.dist = "weibull", d.shape = 1.5,
                                           d.scale = 40)))
  ax <- adapt_fast(dw, cutoff = cut, d.hazard = 1)
  expect_identical(ax$dropout_time[after], d_e$dropout_time[after])
  expect_identical(ax$dropout_time[!after], dw$dropout_time[!after])
  expect_identical(attr(ax, "generator")$stages[[1]]$args$d.dist, "exponential")
  # Errors
  d0 <- do.call(simdata_fast, base)
  expect_error(adapt_fast(d0, cutoff = 2, d.dist = "weibull", d.shape = 1,
                          d.scale = 10),
               "only when the call of simdata_fast\\(\\) had a dropout")
  expect_error(adapt_fast(d_e, cutoff = 2, d.dist = "weibull", d.shape = 1),
               "'d.shape' and 'd.scale' must be supplied")
  expect_error(adapt_fast(d_e, cutoff = 2, d.dist = "gamma"),
               "'d.dist' must be")
  expect_error(adapt_fast(dw, cutoff = 2, d.dist = "exponential"),
               "cannot be removed by adapt_fast")
})

test_that("adapt_fast: gumbel.theta in the generation in one stream and in the stages", {
  base <- list(nsim = 10, n = c(40, 40), a.time = c(0, 6), a.rate = c(5, 10),
               d.hazard = 0.01, seed = 93, adaptable = TRUE)
  run <- function(...) do.call(simdata_fast, c(base, list(...)))
  # The unit exponential draws E1 and E2 of the latent times (draws 3 and 4)
  e01 <- run(h01.hazard = 1, h02.hazard = 1e-300, gumbel.theta = 1)$e1_surv_time
  e02 <- run(h01.hazard = 1, h02.hazard = 1, gumbel.theta = 1)$e2_surv_time
  hz <- list(h01.hazard = list(0.10, 0.07), h02.hazard = list(0.03, 0.04))
  d0 <- do.call(run, hz)
  d1 <- do.call(run, c(hz, list(gumbel.theta = 1)))
  k1 <- c("sim", "group", "accrual_time", "dropout_time", "e1_surv_time",
          "intermediate")
  expect_identical(d1[k1], d0[k1])
  p0 <- d0$intermediate == 0L
  expect_identical(d1$e2_surv_time[p0], d0$e2_surv_time[p0])
  d <- do.call(run, c(hz, list(gumbel.theta = list(1.5, 3))))
  a <- ifelse(d$group == 1, 0.10, 0.07)
  b <- ifelse(d$group == 1, 0.03, 0.04)
  th <- ifelse(d$group == 1, 1.5, 3)
  expect_identical(d[k1[1:4]], d0[k1[1:4]])
  expect_equal(as.integer(d$intermediate),
               as.integer(e01^(1 / th) / a < e02^(1 / th) / b))
  p <- d$intermediate == 1L
  expect_true(any(p) && any(!p))
  expect_equal(th[p] * (log(a[p] * d$e1_surv_time[p]) - log(b[p] * d$e2_surv_time[p])),
               log(e01[p]) - log(e02[p]), tolerance = 1e-10)
  expect_identical(d$e1_surv_time[!p], d$e2_surv_time[!p])
  expect_true(all(d$switched == 0L))

  # Three arms with subgroups (generated only in one stream): theta per arm
  # and per cell in arm 3
  b3 <- list(nsim = 10, n = c(30, 30, 30), a.time = c(0, 6), a.rate = 15,
             prevalence = c(0.3, 0.7), seed = 94, adaptable = TRUE)
  run3 <- function(...) do.call(simdata_fast, c(b3, list(...)))
  f01 <- run3(h01.hazard = 1, h02.hazard = 1e-300, gumbel.theta = 1)$e1_surv_time
  f02 <- run3(h01.hazard = 1, h02.hazard = 1, gumbel.theta = 1)$e2_surv_time
  d3 <- run3(h01.hazard = list(0.10, 0.08, list(0.08, 0.05)), h02.hazard = 0.03,
             gumbel.theta = list(2, 1, list(1.5, 4)))
  th3 <- ifelse(d3$group == 3L, c(1.5, 4)[d3$subgroup], c(2, 1, NA)[d3$group])
  a3 <- ifelse(d3$group == 3L, c(0.08, 0.05)[d3$subgroup],
               c(0.10, 0.08, NA)[d3$group])
  expect_equal(as.integer(d3$intermediate),
               as.integer(f01^(1 / th3) / a3 < f02^(1 / th3) / 0.03))
  q <- d3$intermediate == 1L
  expect_equal(th3[q] * (log(a3[q] * d3$e1_surv_time[q]) - log(0.03 * d3$e2_surv_time[q])),
               log(f01[q]) - log(f02[q]), tolerance = 1e-10)

  # A stage that changes theta: the patients after the cutoff get the copula
  # of the stage from the same random numbers, and the patients enrolled by
  # the cutoff keep their times.
  cut <- seq(1, 8, length.out = 10)
  ad <- adapt_fast(d, cutoff = cut, gumbel.theta = 2)
  after <- ad$accrual_time > cut[ad$sim]
  expect_true(any(after) && any(!after))
  expect_identical(ad$stage, as.integer(after))
  expect_identical(ad[k1[1:4]], d[k1[1:4]])
  expect_identical(ad$e1_surv_time[!after], d$e1_surv_time[!after])
  expect_identical(ad$e2_surv_time[!after], d$e2_surv_time[!after])
  r <- after & ad$intermediate == 1L
  expect_true(any(r))
  expect_equal(2 * (log(a[r] * ad$e1_surv_time[r]) - log(b[r] * ad$e2_surv_time[r])),
               log(e01[r]) - log(e02[r]), tolerance = 1e-10)
  expect_identical(attr(ad, "generator")$stages[[1]]$args$gumbel.theta, 2)
  # Back to the hazard after the intermediate event: gumbel.theta is removed
  # with NULL
  expect_error(adapt_fast(d, cutoff = cut, h12.hazard = 0.05),
               "'gumbel.theta' cannot be combined", fixed = TRUE)
  ah <- adapt_fast(d, cutoff = cut, h12.hazard = 0.05, gumbel.theta = NULL)
  expect_identical(ah$e1_surv_time[after], d0$e1_surv_time[after])
  expect_identical(ah$intermediate[after], d0$intermediate[after])
  expect_identical(ah$e1_surv_time[!after], d$e1_surv_time[!after])
  # gumbel.theta is not used with a single endpoint
  ds <- run(e.median = list(12, 18))
  expect_error(adapt_fast(ds, cutoff = 2, gumbel.theta = 2),
               "used only with the illness-death model")
})
