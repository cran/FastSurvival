# The expected tables follow the order of the transitions in id_subject() of
# src/idsubject_algo.h and the defaults of id_group_cells(): h12.* is h02.*
# when it is not given, and a transition with a hazard of 0 is left out.

tr_of <- function(sd, g) {
  tr <- sd$transitions[sd$transitions$group == g, , drop = FALSE]
  rownames(tr) <- NULL
  tr
}

test_that("statediagram_fast describes the illness-death model of each group", {
  sd <- statediagram_fast(list(n = c(150, 150), h01.median = list(6, 9),
                               h02.median = list(20, 24)))
  expect_s3_class(sd, "statediagram_fast")
  expect_identical(sd$model, "illness-death")
  expect_identical(sd$groups, 2L)
  expect_identical(sd$cells, 1L)
  expect_identical(sd$states$state, c("0", "1", "2"))
  expect_identical(names(sd$transitions),
                   c("group", "cell", "from", "to", "argument", "given", "value",
                     "start", "end", "clock", "label"))
  t1 <- tr_of(sd, 1)
  expect_identical(paste(t1$from, t1$to), c("0 1", "0 2", "1 2"))
  # Without h12.*, the transition from 1 to 2 is that of h02.*
  expect_identical(t1$argument, c("h01.median", "h02.median", "h02.median"))
  expect_equal(t1$value, c(6, 20, 20))
  expect_equal(t1$start, c(0, 0, 0))
  expect_equal(t1$end, rep(Inf, 3))
  expect_identical(t1$clock, c("randomization", "randomization", "intermediate event"))
  expect_identical(t1$label, c("median 6", "median 20", "median 20"))
  expect_equal(tr_of(sd, 2)$value, c(9, 24, 24))
  expect_identical(nrow(sd$notes), 0L)

  # h12.* given, and a hazard of 0 (no terminal event without the
  # intermediate event in group 2, and none after it either)
  s2 <- statediagram_fast(list(n = c(150, 150), h01.hazard = 0.1,
                               h02.hazard = list(0.02, 0), h12.hazard = list(0.05, 0)))
  expect_identical(tr_of(s2, 1)$argument, c("h01.hazard", "h02.hazard", "h12.hazard"))
  expect_identical(tr_of(s2, 1)$label[3L], "hazard 0.05")
  expect_identical(paste(tr_of(s2, 2)$from, tr_of(s2, 2)$to), "0 1")
})

test_that("statediagram_fast includes the switching rules where a switch can occur", {
  sw <- statediagram_fast(list(n = c(150, 150), h01.median = list(6, 9),
                               h02.median = 24, switch.prop = list(0.3, 0),
                               h1s.hazard = list(0.1, 0), h12.switch.median = 30,
                               d.median = 60))
  expect_identical(sw$states$state, c("0", "1", "2", "1s"))
  t1 <- tr_of(sw, 1)
  expect_identical(paste(t1$from, t1$to),
                   c("0 1", "0 2", "1 2", "1 1s", "1 1s", "1s 2"))
  expect_identical(t1$argument, c("h01.median", "h02.median", "h02.median",
                                  "switch.prop", "h1s.hazard", "h12.switch.median"))
  expect_identical(t1$given, c("median", "median", "median", "probability", "hazard",
                               "median"))
  expect_equal(t1$value, c(6, 24, 24, 0.3, 0.1, 30))
  expect_true(is.na(t1$start[4L]) && is.na(t1$clock[4L]))
  expect_identical(t1$clock[5:6], c("intermediate event", "switch"))
  expect_identical(t1$label[4:5], rep("p = 0.3\nhazard 0.1", 2))
  expect_identical(t1$label[6L], "median 30")
  # No switch in group 2
  expect_identical(paste(tr_of(sw, 2)$from, tr_of(sw, 2)$to), c("0 1", "0 2", "1 2"))
  expect_identical(sw$notes$group, 1:2)
  expect_identical(sw$notes$note, rep("Dropout (censors all the endpoints): median 60", 2))

  # The acceleration factor, and switching from a calendar time
  sa <- statediagram_fast(list(n = c(150, 150), h01.median = 6, h02.median = 24,
                               switch.prop = list(0.5, 0), switch.aft.factor = 1.5,
                               switch.start = 12))
  t1 <- tr_of(sa, 1)
  expect_identical(t1$argument[5L], "switch.aft.factor")
  expect_identical(t1$label[5L], "AFT factor 1.5")
  expect_identical(sa$notes$note,
                   paste("Switching after the intermediate event is possible from",
                         "calendar time 12 on (switch.start)."))

  # Switching before the intermediate event: the states 0s and 1s, with the
  # defaults of h02.switch.*
  s0 <- statediagram_fast(list(n = 200, h01.median = 6, h02.median = 24,
                               h0s.hazard = 0.05, h01.switch.median = 8,
                               h12.switch.hazard = 0.04, e1.censor.switch = TRUE))
  expect_identical(s0$groups, 1L)
  expect_identical(s0$states$state, c("0", "1", "2", "0s", "1s"))
  t1 <- tr_of(s0, 1)
  expect_identical(paste(t1$from, t1$to),
                   c("0 1", "0 2", "1 2", "1s 2", "0 0s", "0s 1s", "0s 2"))
  expect_identical(t1$argument, c("h01.median", "h02.median", "h02.median",
                                  "h12.switch.hazard", "h0s.hazard",
                                  "h01.switch.median", "h02.median"))
  # After a switch before the intermediate event, 1s to 2 is on switch.clock
  expect_identical(t1$clock[4L], "intermediate event")
  expect_true(any(grepl("e1.censor.switch = TRUE", s0$notes$note, fixed = TRUE)))
  # Without h0s.* there is no state 0s
  expect_false("0s" %in% sw$states$state)
})

test_that("statediagram_fast shows piecewise hazards, clocks and subgroups", {
  sp <- statediagram_fast(list(n = 200, h01.hazard = c(0.1, 0.05),
                               h01.time = c(0, 6, Inf), h02.median = 24,
                               h12.hazard = c(0.02, 0.04), h12.time = c(0, 3, Inf),
                               switch.clock = "forward"))
  t1 <- tr_of(sp, 1)
  expect_identical(paste(t1$from, t1$to), c("0 1", "0 1", "0 2", "1 2", "1 2"))
  expect_equal(t1$start, c(0, 6, 0, 0, 3))
  expect_equal(t1$end, c(6, Inf, Inf, 3, Inf))
  expect_identical(t1$label[1L], "piecewise,\n2 intervals")
  expect_identical(t1$clock[4:5], rep("randomization", 2))
  expect_identical(sp$notes$note,
                   paste("The pieces of the hazards from state 1 are on the time",
                         "since randomization (switch.clock = \"forward\")."))

  sc <- statediagram_fast(list(n = c(100, 100), prevalence = c(0.4, 0.6),
                               h01.hazard = list(list(0.1, 0.08), 0.06),
                               h02.hazard = 0.02))
  expect_identical(sc$cells, 2L)
  t1 <- tr_of(sc, 1)
  expect_identical(t1$cell, c(1L, 1L, 1L, 2L, 2L, 2L))
  expect_equal(t1$value[t1$from == "0" & t1$to == "1"], c(0.1, 0.08))
  expect_identical(unique(t1$label[t1$from == "0" & t1$to == "1"]), "by subgroup")
  expect_identical(unique(t1$label[t1$from == "0" & t1$to == "2"]), "hazard 0.02")
  expect_identical(unique(tr_of(sc, 2)$label[tr_of(sc, 2)$to == "1"]), "hazard 0.06")
})

test_that("statediagram_fast describes a single endpoint", {
  se <- statediagram_fast(list(n = c(100, 100), e.median = list(12, 18),
                               d.hazard = 0.01))
  expect_identical(se$model, "single")
  expect_identical(se$states$state, c("0", "1"))
  expect_identical(se$states$name, c("Event-free", "Event"))
  expect_identical(se$transitions$argument, rep("e.median", 2))
  expect_equal(se$transitions$value, c(12, 18))
  expect_identical(se$notes$note,
                   rep("Dropout (censors all the endpoints): hazard 0.01", 2))

  sw <- statediagram_fast(list(n = 100, e.dist = "weibull", e.shape = 1.5,
                               e.scale = 10))
  expect_identical(sw$groups, 1L)
  expect_identical(sw$transitions$argument, c("e.shape", "e.scale"))
  expect_equal(sw$transitions$value, c(1.5, 10))
  expect_identical(unique(sw$transitions$label), "Weibull\n(shape 1.5, scale 10)")

  sf <- statediagram_fast(list(n = c(50, 50), e.fun = function(group, subgroup, n) {
    stats::rexp(n)
  }))
  expect_identical(sf$transitions$argument, rep("e.fun", 2))
  expect_identical(unique(sf$transitions$label), "function of the user")
})

test_that("statediagram_fast notes the distribution of the dropout (d.dist)", {
  sd <- statediagram_fast(list(n = c(100, 100), e.median = list(12, 18),
                               d.dist = "weibull", d.shape = 1.5, d.scale = 40))
  expect_identical(sd$notes$note,
                   rep("Dropout (censors all the endpoints): Weibull (shape 1.5, scale 40)", 2))
  # The transitions are those of the survival times only
  expect_identical(sd$transitions$argument, rep("e.median", 2))
  si <- statediagram_fast(list(n = c(100, 100), h01.median = list(6, 9),
                               h02.median = 24, d.dist = "loglogistic",
                               d.shape = list(1.2, 2), d.scale = 60))
  expect_identical(si$notes$note[si$notes$group == 2],
                   "Dropout (censors all the endpoints): Log-logistic (shape 2, scale 60)")
  # Shapes that differ by subgroup
  ss <- statediagram_fast(list(n = 200, e.median = 12, prevalence = c(0.4, 0.6),
                               d.dist = "lognormal", d.shape = list(0.8, 1.1),
                               d.scale = 50))
  expect_identical(ss$notes$note, "Dropout (censors all the endpoints): by subgroup")
  expect_error(statediagram_fast(list(n = 100, e.median = 12, d.dist = "gamma",
                                      d.shape = 1, d.scale = 10)),
               "'d.dist' must be")
})

test_that("statediagram_fast gives the same tables for the three forms of input", {
  args <- list(n = c(100, 100), h01.median = list(6, 9), h02.median = list(20, 24),
               d.median = 50)
  sd <- statediagram_fast(args)
  d <- do.call(simdata_fast, c(args, list(nsim = 5, a.time = c(0, 12),
                                          a.rate = 200 / 12, adaptable = TRUE,
                                          seed = 1)))
  expect_identical(statediagram_fast(d), sd)
  expect_identical(d |> statediagram_fast(), sd)

  se <- statediagram_fast(list(n = c(100, 100), e.median = list(12, 18), d.median = 50))
  scn <- gen_scenario_fast(list(A = list(e.hazard = 0.1),
                                B = list(e.median = list(12, 18))),
                           shared = list(n = c(100, 100), a.time = c(0, 12),
                                         a.rate = 200 / 12, d.median = 50))
  expect_identical(statediagram_fast(scn, scenario = "B"), se)
  expect_identical(statediagram_fast(scn, scenario = 2), se)
  expect_identical(statediagram_fast(scn)$transitions$argument, rep("e.hazard", 2))
})

test_that("statediagram_fast takes the stages of adapt_fast()", {
  d <- simdata_fast(nsim = 5, n = c(50, 50), a.time = c(0, 10), a.rate = 10,
                    e.median = list(10, 14), seed = 45, adaptable = TRUE)
  a <- adapt_fast(d, cutoff = 5, arms = c(TRUE, TRUE, TRUE),
                  n = matrix(c(60, 50, 40), 1), e.median = list(10, 14, 20))
  s0 <- statediagram_fast(a)
  expect_identical(s0$groups, 2L)
  expect_identical(s0, statediagram_fast(d))
  s1 <- statediagram_fast(a, stage = 1)
  expect_identical(s1$groups, 3L)
  expect_identical(s1$stage, 1)
  expect_equal(s1$transitions$value, c(10, 14, 20))
  expect_identical(s1$transitions$group, 1:3)
  expect_error(statediagram_fast(a, stage = 2), "from 0 to 1")
})

test_that("statediagram_fast checks its input", {
  expect_error(statediagram_fast(data.frame(a = 1)), "without the attribute")
  expect_error(statediagram_fast(1), "must be a named list")
  expect_error(statediagram_fast(list(h01.median = 6)), "must contain 'n'")
  expect_error(statediagram_fast(list(n = 100, e.median = 12, foo = 1)),
               "'foo' in 'x' is not an argument")
  expect_error(statediagram_fast(list(n = 100, e.median = 12), stage = 1),
               "'stage' is used only with data")
  expect_error(statediagram_fast(list(n = 100, e.median = 12), stage = -1),
               "'stage' must be a whole number")
  scn <- gen_scenario_fast(list(A = list(e.hazard = 0.1)), shared = list(n = 100))
  expect_error(statediagram_fast(scn, scenario = 3), "'scenario' must be the number")
  expect_error(statediagram_fast(scn, scenario = "B"), "'scenario' must be the number")
  # The checks of simdata_fast()
  expect_error(statediagram_fast(list(n = 100, e.median = 12, e.hazard = 0.1)),
               "exactly one of 'e.hazard' and 'e.median'")
  expect_error(statediagram_fast(list(n = 100, e.median = 12, e.dist = "gamma")),
               "'e.dist' must be")
})

test_that("statediagram_fast shows the Gumbel copula of the latent times", {
  sd <- statediagram_fast(list(n = c(100, 100), h01.median = list(6, 9),
                               h02.median = 24, gumbel.theta = list(1.5, 2),
                               d.median = 60))
  expect_identical(sd$states$state, c("0", "1", "2"))
  tr <- sd$transitions
  t12 <- tr[tr$from == "1" & tr$to == "2", , drop = FALSE]
  expect_identical(t12$group, 1:2)
  expect_identical(t12$argument, rep("gumbel.theta", 2))
  expect_identical(t12$given, rep("theta", 2))
  expect_identical(t12$value, c(1.5, 2))
  expect_identical(t12$label, c("Gumbel copula\ntheta = 1.5", "Gumbel copula\ntheta = 2"))
  expect_false(any(grepl("^h12", tr$argument)))
  n2 <- sd$notes$note[sd$notes$group == 2]
  expect_true(any(grepl("joined by a Gumbel copula (theta = 2)", n2, fixed = TRUE)))
  expect_true(any(grepl("Dropout (censors all the endpoints)", n2, fixed = TRUE)))
  # Different values in the subgroup cells of one group
  sg <- statediagram_fast(list(n = 100, h01.median = 6, h02.median = 24,
                               gumbel.theta = list(1.5, 2), prevalence = c(0.5, 0.5)))
  s12 <- sg$transitions[sg$transitions$from == "1", , drop = FALSE]
  expect_identical(s12$cell, 1:2)
  expect_identical(unique(s12$label), "by subgroup")
  expect_true(any(grepl("joined by a Gumbel copula (by subgroup)", sg$notes$note,
                        fixed = TRUE)))
  # The checks of simdata_fast()
  expect_error(statediagram_fast(list(n = 100, h01.median = 6, h02.median = 24,
                                      h12.median = 10, gumbel.theta = 2)),
               "'gumbel.theta' cannot be combined", fixed = TRUE)
})
