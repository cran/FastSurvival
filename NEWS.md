# FastSurvival 2.1.0

## New features

* Group sequential bounds. `gsspend_fast()` gives the cumulative error spent
  by the Lan-DeMets O'Brien-Fleming and Pocock type, Hwang-Shih-DeCani,
  Kim-DeMets power and user-defined spending functions. `gsbound_fast()`
  computes efficacy bounds by alpha spending and fixed or beta-spending
  futility bounds, binding or non-binding, for statistics with a multivariate
  normal distribution, and bounds of Haybittle-Peto type
  (`sf.eff = "HP"`). `gsprob_fast()` computes the probabilities of stopping
  at each look. The bounds have `print()` and `plot()` methods (Z, nominal
  p-value and hazard ratio scales). The computation is that of `gs_spend()`,
  `gs_bounds()` and `gs_prob()` of the DesignComplexSurvival package, which
  has the same author, so that the two packages give the same bounds;
  `tools/dcs_port/check_port.py` in the development repository checks that
  the code is the same.
* `simbound_fast()` determines efficacy bounds by alpha spending from trials
  simulated under the null hypothesis, for statistics whose values at the
  looks are not jointly normal with the correlation of independent
  increments, such as the max-combo test.
* `inst/validation/validate_bounds.R` compares the bounds with
  DesignComplexSurvival, gsDesign, rpact, lrstat and gsDesign2.
* Conditional power. `condpower_fast()` computes, for every simulated trial,
  the conditional power at an interim look, with and without the futility
  bounds of the later looks, under the current trend, a given hazard ratio,
  the null hypothesis, or a given mean and covariance of the statistics.
  With independent increments the probabilities are computed in C++ by
  numerical integration on the grid of `gsCP()` of gsDesign; for a given
  mean and covariance the code is that of
  `ms_cond_power()` of DesignComplexSurvival. `zmoments_fast()` estimates
  the mean, the standard deviation and the correlations of the Z statistics
  of simulated trials, with their Monte Carlo standard errors, for
  `condpower_fast()`.
* `inst/validation/validate_condpower.R` compares the conditional power with
  `gsCP()` of gsDesign and `ms_cond_power()` of DesignComplexSurvival.
* Graphical multiple testing in simulated group sequential trials.
  `graph_fast()` defines the initial weights and the transition matrix of a
  Bonferroni-based graphical procedure (Bretz et al. 2009), and
  `graphtest_fast()` applies the procedure with group sequential tests of
  each hypothesis (Maurer and Bretz 2013) to every simulated trial, with the
  levels passed on after each rejection and the hypotheses tested again at
  the same analysis, hypotheses that start with level 0, an optional look
  back at earlier looks, and an optional futility stop. The hypotheses can
  be endpoints, comparisons of arms with a common control, or populations,
  each with its own statistic (a Z statistic or a one-sided p-value), its own
  spending function and its own analyses, which are ordered by their calendar
  times in each trial. A missing statistic is not tested, so that a group
  dropped at an interim look is left out at the later looks. The bounds of
  each level are computed once, and the
  decisions are made in C++. The procedure with recycling between two
  endpoints of DesignComplexSurvival is a special case, and the tests compare
  the rejection probabilities with its `gs_prob_mtp()`.
* `inst/validation/validate_graph.R` compares the decisions of
  `graphtest_fast()` in every simulated trial with graphicalMCP, lrstat,
  gMCPLite and an independent implementation in Python, compares the
  rejection probabilities with `gs_prob_mtp()` of DesignComplexSurvival,
  and checks the familywise error rate for every set of true null
  hypotheses, also with binding futility bounds.
* New arguments of `simdata_fast()` for the data generation. In the
  illness-death model, `d1.hazard`, `d1.median` and `d1.time` add a censoring
  of the first endpoint only (for example the end of tumor assessments,
  `dropout_pfs` of DesignComplexSurvival), given in the new column
  `e1_dropout_time`, and `switch.start` makes switching after the
  intermediate event possible only from a calendar time on (`switch_start`
  of DesignComplexSurvival). For a single endpoint, `e.dist`, `e.shape` and
  `e.scale` give Weibull, lognormal and log-logistic survival times, made
  from the same random numbers as the exponential times, and `e.fun` takes
  the survival times of all subjects from a function of the user. Calls
  without these arguments give the same data as before.
  `inst/validation/validate_switching.R` adds `d1.hazard` to its
  scenario in which a switch before the intermediate event censors
  PFS, as `dropout_pfs` of DesignComplexSurvival and of its Python
  simulation, so that the comparisons of PFS in that scenario,
  reported for information before, are judged.
* Generation in one enrollment stream per simulated trial. With
  `adaptable = TRUE`, and for more than two groups with subgroups or the
  illness-death model (an error before), the patients of a trial are
  enrolled in one stream and then allocated to the groups, by fixed group
  sizes in a random order or by simple randomization (`alloc.method`). The
  random numbers come from generators of each simulated trial made from
  `seed` and `stream`, and every patient receives the same random numbers
  whatever the sample size and the rules, for the modification of trials
  after an interim analysis and for designs solved with common random
  numbers. The generation is checked against an independent implementation
  in Python in `tools/generation/` of the development repository.
* `adapt_fast()` changes the simulated trials of `simdata_fast()` with
  `adaptable = TRUE` after an interim analysis at a calendar time of each
  trial (for example the cutoffs of `cutoff_fast()`): groups dropped or
  added, the sample size, the allocation ratios, the accrual rate, the
  subgroup cells enrolled (enrichment), the follow-up of some groups stopped
  at the cutoff, and the specifications of the patients enrolled after it.
  The patients enrolled by the cutoff keep their data, and the others are
  generated again from their own random numbers. The changes can be repeated
  at later cutoffs, and the column `stage` gives the stage of enrollment of
  each patient.
* `combtest_fast()` applies the inverse normal combination test with weights
  fixed in advance (Lehmacher and Wassmer 1999; Wassmer 2006) to the
  increments of the log-rank statistics of every simulated trial, so that
  the number of events, the groups, or the population can be changed at the
  interim looks. With bounds, the hypotheses are tested by the closed
  testing principle with intersection tests of Bonferroni, Simes, Sidak, or
  Dunnett type, and hypotheses can be dropped at the interim looks, as in
  `getClosedCombinationTestResults()` of rpact; without bounds, the combined
  statistics of each hypothesis can be passed to `graphtest_fast()`. A
  stage-wise statistic that cannot be computed (a missing statistic, or no
  new events) gets the p-value 1, so that the stage adds no evidence against
  the null hypothesis; without bounds, the combined statistic of that look
  is `NA`, so that `graphtest_fast()` does not test it. The
  decisions are checked against an independent implementation in Python in
  `tools/combtest/` of the development repository. With
  `combination = "fisher"`, the closed test uses the Fisher combination test
  (Bauer and Koehne 1994; Wassmer 1999) with the exponents of rpact, and its
  critical values are given or computed from the alpha spent at the looks.
* `inst/validation/validate_adapt.R` compares trials with three arms and a
  shared control in which the best arm is selected at an interim analysis,
  simulated with `simdata_fast()`, `adapt_fast()`, `cutoff_fast()` and
  `combtest_fast()`, with `getSimulationMultiArmSurvival()` of rpact;
  compares the closed tests of `combtest_fast()`, with the inverse normal
  and the Fisher combination tests, with
  `getClosedCombinationTestResults()` of rpact; compares the critical values
  of the Fisher combination test with rpact and with an independent
  numerical integration; checks the type I error rate
  of the combination tests after changes of the number of events and of the
  sample size at an interim analysis and after the selection of an arm; and
  checks the patients generated after the cutoff by `adapt_fast()`.
* Design by simulation. `size_fast()` solves for the final number of events,
  the follow-up after the end of accrual, the sample size, or the accrual
  duration that gives a target power, with the other design parameters
  fixed, as `ms_size()` of DesignComplexSurvival does without simulation.
  The candidate designs are generated by `simdata_fast(adaptable = TRUE)`
  with common random numbers, cut by `cutoff_fast()`, analyzed by a function
  of the user (by default the log-rank test), and tested by
  `graphtest_fast()`; with two or more hypotheses the target is the power of
  one hypothesis, of each, of at least one, or of all. The result has the
  Monte Carlo standard error of the power, an interval for the solution, and
  the evaluated candidates, with `print()` and `plot()` methods (the plot
  shows the power of the candidates with their intervals, the target power,
  the solution and its interval). `eventtime_fast()` gives
  the calendar time at which the mean number of events of the simulated
  trials reaches a target, as `ms_event_time()` of DesignComplexSurvival
  does for the expected number of events, and the distribution of the times
  at which the trials reach it.
* Binding futility bounds and beta spending. The futility rule of
  `graphtest_fast()` takes `binding = TRUE`: the efficacy bounds of the
  hypothesis with the futility rule are then computed at every level with the
  futility bounds as binding bounds, the rule of `ms_test(binding = TRUE)` of
  DesignComplexSurvival. Where the futility bounds leave no trial at a level
  to continue past an interim look, or leave a probability of continuing to a
  look that is not larger than the alpha to spend there (cases in which
  `gsbound_fast()` stops with an error), the efficacy bounds of the level are
  `-Inf` from there on, which spends at most the alpha of the level.
  `size_fast()` takes futility bounds by beta spending (`test$futility` with
  `sf.fut`, `param.fut` and `binding`): the bounds of each candidate design
  are computed with beta equal to 1 minus the target power, from the mean
  numbers of events and the mean Z statistics of its simulated trials, as
  `ms_size()` with `ms_test(futility = "beta")` does. The futility bounds of
  the solution are returned in `futility` and printed.
* `inst/validation/validate_size.R` checks the solutions of `size_fast()` by
  direct evaluations of the designs and compares them with `ms_size()` of
  DesignComplexSurvival, also for designs with futility bounds by beta
  spending, binding and non-binding.
* `pairwise_fast()` has the argument `cutoff.by`: with `"each"` and
  `event.looks`, every contrast is analyzed at the events of its own two
  arms instead of at the cutoffs of the primary contrast.
* Chains with the native pipe `|>` extend to the new functions.
  `adapt_fast()` takes a function of the data in `cutoff`, and functions of
  the data and the cutoff in `arms`, `n`, `alloc`, `a.rate`, `cells`, and
  `stop.followup`; `graphtest_fast()` and `combtest_fast()` take the output
  of `pairwise_fast()` as one hypothesis per experimental arm; and
  `graphtest_fast()` tests the combined statistics of the output of
  `combtest_fast()` without further arguments. A trial with the selection
  of an arm is then one chain from `simdata_fast()` to `graphtest_fast()`.
* Diagrams. `plot()` methods of `graph_fast()` and `graphtest_fast()` draw
  the graph of the procedure (Bretz et al. 2009): the hypotheses with their
  initial weights or local levels and, for `graphtest_fast()`, their
  probabilities of rejection, and the transitions with their weights.
  `statediagram_fast()` describes the states and transitions by which
  `simdata_fast()` generates the data of each group (a single endpoint, or
  the illness-death model with its switching rules), with the arguments and
  values of each transition and notes on the censoring and the clocks, from
  the arguments of `simdata_fast()`, a scenario of `gen_scenario_fast()`, or
  the data of `simdata_fast(adaptable = TRUE)` and each stage of
  `adapt_fast()`; it has `print()` and `plot()` methods. The diagrams are
  drawn with base graphics, without new dependencies.
* Parameters of the simulation models. `pfsos_fast()` gives the constant
  transition hazards of the illness-death model of `simdata_fast()` from the
  medians of PFS and OS: the model of Fleischer, Gaschler-Markefski and
  Bluhmki (2009), in which the hazard of death does not change at
  progression (`ms_fleischer()` of DesignComplexSurvival), or the Markov
  model with a given hazard of death after progression or a given Pearson
  correlation of PFS and OS, computed by a closed formula (the counterpart
  of `solveThreeStateModel()` of TrialSimulator, which uses Monte Carlo
  correlations). `pwexp_fast()` gives piecewise exponential hazards from
  survival probabilities at given times (`solvePiecewiseConstantExponentialDistribution()`
  of TrialSimulator), for the survival, the dropout or a transition of the
  illness-death model, and `mixexp_fast()` gives the median of a mixture of
  exponential distributions or the median of one component for a given
  median of the mixture (`solveMixtureExponentialDistribution()` of
  TrialSimulator, for two or more components). `pfsos_fast()` and
  `pwexp_fast()` return arguments of `simdata_fast()` for one or more groups
  and subgroup cells, with a `print()` method.
  `inst/validation/validate_helpers.R` compares the helpers with
  DesignComplexSurvival and TrialSimulator and checks them on simulated
  data.
* Futility bounds on the hazard ratio scale. `gsbound_fast()` gets
  `fut.scale = "hr"`, `events` and `alloc`: fixed futility bounds given as
  hazard ratios are converted with `z = -log(hr) sqrt(p0 p1 d)`
  (`ms_test(fut_scale = "hr")` of DesignComplexSurvival), and with `events`
  the result has the bounds as hazard ratios (`hr.upper`, `hr.lower`), which
  `plot()` uses. The futility rule of `graphtest_fast()`, and of
  `size_fast()`, takes `scale = "hr"` and `alloc`, and converts the hazard
  ratio in each simulated trial with the observed number of events of the
  hypothesis at the look. `inst/validation/validate_bounds.R` compares the
  bounds with `ms_power()` of DesignComplexSurvival.
* Weibull, lognormal and log-logistic dropout. `simdata_fast()` gets
  `d.dist`, `d.shape` and `d.scale`, which give the dropout times by the
  distributions of `e.dist`, made from the same random numbers as the
  exponential dropout times, in all the paths (one, two or more groups,
  subgroups, the illness-death model and the generation in one enrollment
  stream) and in the stages of `adapt_fast()`. Calls without these
  arguments give the same data as before. `dropout_fast()` gives the
  dropout arguments of `simdata_fast()` from the cumulative proportions of
  dropout at given times: a Weibull distribution through two times
  (`weibullDropout()` of TrialSimulator), an exponential distribution
  through one time, or piecewise exponential hazards through any number of
  times. In `gen_scenario_fast()`, a dropout distribution of a scenario
  replaces the shared dropout hazards, and the reverse.
* Gumbel copula of PFS and OS. `simdata_fast()` gets `gumbel.theta`, which
  joins the latent times of progression and death of the illness-death
  model by a Gumbel copula: OS is the latent time of death whether or not
  progression comes first, PFS is the earlier of the two times, and
  `h01.*` and `h02.*` (piecewise exponential) are the marginal hazards of
  the latent times (the model of `CorrelatedPfsAndOs2()` of TrialSimulator,
  which has exponential latent times). The copula uses random numbers that
  every patient of the illness-death model already draws, and it can be
  combined with the dropout, subgroups, more than two groups,
  `adaptable = TRUE` and `adapt_fast()`, but not with `h12.*` and the
  switching rules. `pfsos_fast(model = "gumbel")` gives `h01.hazard`,
  `h02.hazard` and `gumbel.theta` from the medians of PFS and OS and
  Kendall's tau of PFS and OS, which has a closed form.
  `statediagram_fast()` shows the copula.
* Bounds at the observed information. `gsbound_fast()` gets `info` and
  `info.max`: the efficacy bounds at the information observed at the looks,
  with the spending function at `min(info / info.max, 1)` and the rest of
  alpha at the final look, whether the final information is below or above
  the plan (the boundary update of rpact with `typeOfDesign = "asUser"`, and
  `GroupSequentialTest` of TrialSimulator); with `final = FALSE` all the
  looks are interim looks. `graphtest_fast(info.type = "observed")` computes
  the bounds of every simulated trial at its own numbers of events (or
  another column, `info.col`) for every level of the graph, in C++ by the
  recursive numerical integration of Armitage, McPherson and Rowe (1969) on
  the grid of gsDesign, which `gsbound_fast(info = )` also uses (unless
  binding futility bounds enter the computation) and which stays accurate
  when two looks are close, and `size_fast()` passes the setting on.
  `inst/validation/validate_bounds.R` compares the bounds with rpact,
  gsDesign, lrstat and TrialSimulator, and `inst/validation/validate_graph.R`
  compares the decisions with `fseqbon()` of lrstat given the information of
  each trial and checks the familywise error rate. The C++ code is checked
  against an independent implementation in Python in `tools/gsbound/` of the
  development repository.

## Documentation

* New vignettes. "Graphical multiple testing" tests PFS and OS in a
  two-group trial and in a trial with two experimental groups with
  `graph_fast()` and `graphtest_fast()`, compares the probabilities of
  rejection with DesignComplexSurvival, and checks the familywise error rate
  under null hypotheses, with non-binding and binding futility bounds.
  "Adaptive designs" re-estimates the number of events
  in the promising zone, selects the best of three experimental groups, and
  enriches a subgroup at an interim analysis with `adapt_fast()`, tests the
  trials with `combtest_fast()`, and checks the type I error rates by
  simulation. "Design calculations" covers the spending functions and the
  bounds, bounds of the max-combo test from simulated trials, the moments of
  the statistics and the conditional power, the calendar times of the
  analyses, and `size_fast()`, also with futility bounds by beta spending,
  with the values of DesignComplexSurvival alongside.
* The group sequential design vignette computes the bounds with
  `gsbound_fast()` and the crossing probabilities of the closed form with
  `gsprob_fast()`, and plots the bounds on the hazard ratio scale. The
  correlated PFS and OS vignette computes the bounds with `gsbound_fast()`,
  tests the fixed sequence with `graph_fast()` and `graphtest_fast()`, which
  give the decisions of the hand-written rule in every simulated trial, and
  draws the graph and the states of the model. The multi-arm vignette
  simulates three groups with the illness-death model and compares the
  analyses at the cutoffs of the primary contrast and of each contrast
  (`cutoff.by`). The treatment-switching vignette shows `switch.start` and
  `d1.hazard` and draws the states of the model. The introduction describes
  the design and testing functions and the `plot()` methods, and the
  validation vignette tabulates the verdicts of the scripts of
  `inst/validation/`.
* "Design calculations" shows futility bounds on the hazard ratio scale, the
  bounds at the observed information (under- and over-running, with the
  example of Wassmer and Brannath (2025) reproduced), and
  `pwexp_fast()`, `dropout_fast()` and `mixexp_fast()`, checked with a
  simulated trial. The help of `simdata_fast()`, `gsbound_fast()`,
  `graphtest_fast()` and `condpower_fast()` cites the sources of the Gumbel
  copula, of its generation, of the bounds at the observed information, and
  of the numerical integration. "Graphical multiple testing" computes the bounds at the
  numbers of events of each trial and their familywise error rates. The
  correlated PFS and OS vignette simulates the design again with the Markov
  illness-death model and the Gumbel copula from `pfsos_fast()`.
* The articles of the website are grouped into five sections (Basics,
  Design and testing, Trial settings, Comparing methods, Validation and
  speed), and three vignettes have shorter titles: "Multi-arm trials with a
  shared control", "Correlated PFS and OS in a group sequential design" and
  "Regional consistency in multiregional trials".

## Other changes

* DesignComplexSurvival is now on CRAN. It is a suggested package (the tests
  of `gsbound_fast()` compare the bounds with it), and the links to it in
  `?simdata_fast`, the treatment-switching vignette and `inst/validation/`
  point to CRAN.

# FastSurvival 2.0.0

## Breaking changes

* `coxph_fast()` now returns the maximum partial likelihood estimate of the
  Cox model instead of the closed-form Pike-Halley approximation of earlier
  versions. The estimate is found by Newton-Raphson iteration on the numbers
  at risk and of events at the distinct event times, with the starting
  value, convergence criterion, and maximum number of iterations of
  `survival::coxph()`, and the standard error is computed from the observed
  information at the estimate (earlier versions used the information at the
  starting value of the approximation). The estimates and standard errors
  therefore differ from those of earlier versions and agree with those of
  `survival::coxph()`. The same holds for the `"coxph"` statistic of
  `analysis_fast()` and `pairwise_fast()` and for the Cox hazard ratio shown
  by the `plot()` and `print()` methods of `kmcurve_fast()`.

* The new argument `ties` of `coxph_fast()` and `analysis_fast()` selects the
  Efron handling of tied event times (the default, as in
  `survival::coxph()`) or the Breslow handling, which earlier versions used.
  Results without tied event times do not depend on it.

* `coxph_fast()` returns `NA` whenever the estimate is infinite, which it
  detects from the numbers at risk (for example, when all events are in one
  group); earlier versions returned a finite approximation in some of these
  cases. If the iteration does not converge in 20 iterations, the result is
  `NA` with a warning; `analysis_fast()` then sets the `cox.` columns of the
  row to `NA` and gives one warning for all such rows. The result of
  `coxph_fast()` has the new attributes `ties`, `iter`, and `converged`, and
  its `print()` method names the Cox model in its title and shows the
  handling of tied event times.

* In the two-group mode, `rmst_fast()` also returns the standard errors of
  the restricted mean survival times of the two groups, `se.ctrl` and
  `se.trt`, after `rmst.trt`, so the elements from `diff` onward have moved
  by two positions. The rows `rmst.ctrl` and `rmst.trt` of `as.data.frame()`
  and `confint()`, which were `NA` except for the estimate, now have these
  standard errors and the Wald limits, as in the single-group mode, and the
  `print()` method shows them.

* The variance of `wkm_fast()` and of the `"wkm"` statistic of
  `analysis_fast()` is now the pooled estimator of Pepe and Fleming (1989,
  p. 501), in which each jump of the pooled Kaplan-Meier estimate S at t is
  divided by S(t) S(t-). Earlier versions divided by S(t-)^2, which gave a
  variance 1 to 10 percent smaller in our checks and a slightly
  anticonservative test. Without censoring the test is now the two-sample z
  test with the variance of the pooled sample, as Pepe and Fleming (1989)
  note. The standard errors, confidence limits, z statistics, and p-values
  change; the weighted difference does not. The documentation no longer
  states that the result reproduces `nphsim::wkm.Stat()`.

* `medsurv_fast()` no longer has the argument `method`, and `analysis_fast()`
  no longer has the argument `medsurv.method`. The removed `method = "nph"`
  reproduced the computation of `nph::nphparams()`, for which no published
  description exists. The standard error is always that of the former
  `method = "km"`: the delta method for a percentile with a kernel estimate of
  the hazard at the median. The `print()` method of `medsurv_fast()` shows
  `conf.type` in place of the method. The arguments after the removed ones
  move up by one position, so calls that pass them by position must name
  them.

* The default kernel bandwidth of `medsurv_fast()` and of the `"medsurv"`
  statistic of `analysis_fast()` is now (40 sqrt(pi))^(1/5) s m^(-1/5), about
  2.34 s m^(-1/5), where m is the number of events of the group and s the
  standard deviation of their times. This is the normal-reference bandwidth of
  the Epanechnikov kernel that the hazard estimate uses; earlier versions used
  1.06 s m^(-1/5), the constant for a Gaussian kernel. In our checks with
  exponential times (50 to 250 subjects, about 30 percent censored), the
  coverage of the default 95 percent interval of the median was 0.94 to 0.96
  with the new default and 0.93 to 0.94 with the earlier one; without
  censoring the new default gives slightly conservative intervals (coverage
  about 0.96, against 0.94 to 0.95 with the earlier one). The standard errors
  with the default bandwidth change; the medians do not.

## New features

* The estimation and testing functions and `kmcurve_fast()` take a data frame
  piped into their formula interface with the native pipe:
  `d |> coxph_fast(Surv(time, status) ~ arm)` is the same as
  `coxph_fast(Surv(time, status) ~ arm, data = d)`. Giving `data` as well is
  an error.

* `cutoff.looks` of `analysis_fast()` and `pairwise_fast()` and `cutoff` of
  `switch_fast()` also accept a function of the data, such as
  `function(x) cutoff_fast(x, event.looks = 150)`, so that a simulation study
  can be written as one chain from `simdata_fast()` to `simsummary_fast()`
  with `|>`. `pairwise_fast()` applies the function to the data of all arms.

* `analysis_fast()` and `pairwise_fast()` have the arguments `tte.col` and
  `event.col` of `cutoff_fast()`, which name the columns of the endpoint to
  analyze, such as `"e2_tte"` and `"e2_event"` for the terminal endpoint of
  the illness-death model of `simdata_fast()`. The endpoint no longer needs
  to be copied into the columns `tte` and `event` first, and the subgroup
  columns of the data are kept. A function given as `cutoff.looks` receives
  the data as given, so its call of `cutoff_fast()` names the columns of the
  endpoint that triggers the looks.

* `simdata_fast()` has further switching rules in the illness-death model:
  switching after the intermediate event with a hazard (`h1s.*`); switching
  before it with a hazard (`h0s.*`), with the hazards of the intermediate and
  terminal events after such a switch (`h01.switch.*`, `h02.switch.*`) and
  the censoring of the first endpoint at the switch (`e1.censor.switch`);
  the forward clock of the post-event hazards (`switch.clock = "forward"`,
  the time since randomization); the clock of the post-switch hazard
  (`h12.switch.clock`); and an accelerated failure time effect of a switch
  (`switch.aft.factor`). The data of a call without these arguments are
  unchanged. The rules follow the multistate model of the
  DesignComplexSurvival package
  (<https://CRAN.R-project.org/package=DesignComplexSurvival>), and
  `inst/validation/validate_switching.R` checks the simulated data against its
  analytic values and against independent simulations in Python.

* `switch_fast()` recomputes the observed columns only for the subjects it
  switches, so it keeps those of the other subjects, such as a first endpoint
  censored at a switch before the intermediate event.

## Documentation

* The new vignette "Simulation studies with the native pipe" writes
  simulation studies as chains of calls from `simdata_fast()` to
  `simsummary_fast()`: looks from combined rules, several statistics from
  one analysis, illness-death data with treatment switching, multi-arm
  trials, and studies run in batches. The other vignettes now chain the
  simulation functions with the native pipe, and they select the endpoints
  of illness-death data with `tte.col` and `event.col` instead of a helper
  function that copied them into the columns `tte` and `event`.

* The treatment-switching vignette refers to TrialSimulator 1.39.0, the
  version on CRAN in November 2026, and shows the new switching rules of
  `simdata_fast()`.

* The validation vignette checks `wkm_fast()` against the two-sample z test
  without censoring, and explains why the weighted Kaplan-Meier test of
  `ComparisonSurv::Overall.test()` gives different values. It no longer
  states that no CRAN package provides this test.

* The documentation names the sources of methods that it did not cite, checked
  against the original articles: Collett (2023) for the Greenwood variance,
  the confidence intervals, the stratified tests, and the median
  (`survfit_fast()`, `survdiff_fast()`, `medsurv_fast()`); Breslow (1970) and
  Tarone and Ware (1977) for the variance of the Gehan-Breslow test and
  Magirr and Öhrn (2026) for the evaluation of the pooled Kaplan-Meier
  estimate just before each time in the weight of the modestly weighted test
  (`survdiff_fast()`); Tang (2021) for the variance of the
  restricted mean survival time (`rmst_fast()`); Ramlau-Hansen (1983) for the
  kernel estimate of the hazard (`medsurv_fast()`, `plot.kmcurve_fast()`);
  Genz (1992, 2004) and Miwa, Hayter, and Kuriki (2003) for the multivariate
  normal probabilities (`maxcombo_fast()`, `rmw_fast()`); Bender, Augustin,
  and Blettner (2005) for the generation of survival times
  (`simdata_fast()`); and Zou and Donner (2008) for the MOVER method
  (`milestone_fast()`). The documentation of `ahr_fast()` gives the sections
  of Kalbfleisch and Prentice (1981) that its estimator and variance follow,
  and that of `wmst_fast()` states that its variance is that of Paukner and
  Chappell (2021). `medsurv_fast()` no longer cites Fleming and Harrington
  (1991).

* The package overview, `DESCRIPTION`, the README, and the introduction
  vignette cite the fourth edition of Collett (2023) in place of the third
  edition (2014).

* The validation and speed-comparison vignettes no longer use the removed
  `method = "nph"` of `medsurv_fast()`.

* The README, the introduction vignette, and the examples show the use of the
  functions with the native pipe.

## Tests

* The values that `plot.simsummary_fast()` draws are computed by an internal
  function, and new tests check them against values computed independently.

* New tests check that `wkm_fast()` reduces to the two-sample z test without
  censoring and that it gives the values computed independently from the
  formulas of Pepe and Fleming (1989).

* New tests check that the default bandwidth and the standard error of
  `medsurv_fast()` equal values computed independently, and that the `"rmw"`
  and `"ahr"` statistics of `analysis_fast()` equal the results of
  `rmw_fast()` and `ahr_fast()`.

* New tests check that the calls with the native pipe give the same results
  as the calls without it, and that `tte.col` and `event.col` of
  `analysis_fast()` and `pairwise_fast()` give the same results as data with
  the endpoint copied into the columns `tte` and `event`.

* New tests check the switching rules of `simdata_fast()` against state
  occupation probabilities of Markov models computed independently (matrix
  exponentials) and against closed forms, and that the data without the
  rules are unchanged.

* New tests check the summaries printed by `print.kmcurve_fast()` and
  `print.survdiff_fast()` against values computed independently.

# FastSurvival 1.2.0

This release corrects errors and documentation found while preparing an
article on the package. It also adds a formula interface, methods that return
the results as data frames, and two plots.

## New features

* The estimation and testing functions and `kmcurve_fast()` accept a model
  formula `Surv(time, event) ~ group` (or `~ 1` for the functions that allow
  a single group) with a data frame, in place of the vectors of times, event
  indicators, and group labels; `survdiff_fast()` and `coxph_fast()` also
  accept `strata()` terms. The control group defaults to the first level of
  the group variable. The result is that of the vector interface, which is
  unchanged and remains the choice inside simulation loops. See
  `?formula_interface`.

* The results of the estimation and testing functions have the additional
  class `"fastsurv"`. Its `as.data.frame()` method returns the estimates and
  tests of any result, including the lists returned by `milestone_fast()` and
  `ahr_fast()`, as rows of a data frame with the columns `term`, `estimate`,
  `std.error`, `conf.low`, `conf.high`, `statistic`, and `p.value`, so that
  the results of a loop can be stacked with `rbind()`. Its `coef()` and
  `confint()` methods return the estimates and their confidence limits.
  Ratios are reported on the log scale. The results are otherwise unchanged.
  Code that compares `class()` of a result with a single class name should
  use `inherits()` instead, and `as.data.frame()` and `data.frame()` of a
  result, and functions that call them such as `write.csv()`, now return the
  table described in `?as.data.frame.fastsurv`; with R 4.3.0 or later they
  returned the elements of a numeric result as a one-column data frame, which
  `as.data.frame(unclass(x))` still gives.

* `plot.kmcurve_fast()` can print the numbers at risk below the survival
  panel (`risk_table` and `risk_times`) and draw the pointwise confidence
  limits as a shaded band (`conf.style = "band"`). `as.data.frame()` returns
  the Kaplan-Meier curves of a `kmcurve_fast` object as a data frame, with the
  numbers at risk, events, and censored times at each observed time.

* `simsummary_fast()` results have a `plot()` method, which draws the
  cumulative probabilities of stopping for efficacy and for futility by look,
  or the stopping probabilities at each look, for every arm and population.

## Bug fixes

* `print.simsummary_fast()` failed with an error for a selection of the
  columns of a `simsummary_fast()` result, which keeps the class but not the
  boundary settings, and for a selection of rows without any look row. Such
  subsets are now printed as ordinary data frames. A selection of rows that
  keeps only some of the looks, or rows in a different order, paired the
  boundaries and information fractions with the wrong looks or failed; it is
  now also printed as an ordinary data frame, and the report is printed only
  when every block keeps all its looks in their original order. Results
  combined by `rbind()`, which keep the boundary settings of the first result
  only, are printed as an ordinary data frame when the rows of a block differ
  from those of the first result (for example rows of a population summarized
  with other boundaries, even under the same population name), instead of
  pairing them with the boundaries of the first. The boundary columns are
  labeled `Efficacy Bound` and `Futility Bound`, because the statistic need
  not be a Z-score.

* The median survival time of `medsurv_fast()` and of the `"medsurv"`
  statistic of `analysis_fast()` was infinite when the Kaplan-Meier estimate
  of a group stayed at 0.5 up to an infinite observed time (subjects with
  `tte = Inf` at a look that is not reached), and with `method = "nph"` the
  test then gave `z = Inf` and `p = 0`. The midpoint of such a stretch is not
  defined, and the median and the statistics that depend on it are now `NA`.
  The median printed by `print.kmcurve_fast()` follows the same rule.

* `simdata_fast()` truncated a group size that is a whole number up to
  rounding error, such as `90 * 0.7` (62.99999999999999), to the integer
  below, so the group had one subject fewer, and with `fixed.alloc = TRUE` and
  subgroups the C++ kernel wrote past the end of a buffer. The sizes are now
  rounded, and the kernels check that the fixed subgroup counts add up to the
  group size. The data simulated for such sizes change. The `nsim` argument
  of `simdata_fast()` and the `stream` argument of `simdata_fast()` and
  `switch_fast()`, which were truncated in the same way, are now rounded too.

* The modestly-weighted log-rank test (`weight = "mwlrt"` in
  `survdiff_fast()` and `analysis_fast()`) capped the weights at 1, which
  gives the ordinary log-rank test, when the pooled Kaplan-Meier estimate
  reached 0 before `t_star` (within a stratum for the stratified test). The
  weights `1 / S(t-)` are now not capped in this case, as the definition
  `1 / max(S(t-), S(t_star-))` and nphRCT imply.

* `analysis_fast()` and `cutoff_fast()` accepted negative event times, which
  the analysis kernel sorted after all positive times, and `analysis_fast()`
  placed a negative zero (`-0`) last, unlike the stand-alone functions.
  Negative times are now an error, and `-0` is treated as 0.

* An event indicator given as a factor with the levels "0" and "1" passed the
  checks of most functions and was then replaced by its integer codes 1 and
  2, which exchanges events and censored observations (for example in
  `milestone_fast()`, `ahr_fast()`, `analysis_fast()`, and `cutoff_fast()`).
  Factor and character event indicators are now an error. `medsurv_fast()`,
  `wmst_fast()`, and `wkm_fast()` now also reject non-numeric and negative
  times, which they sorted as text or accepted. Times of class `difftime`,
  which `is.numeric()` does not count as numeric, are rejected by these
  functions and in the `tte` column of `analysis_fast()` and `cutoff_fast()`;
  convert them with `as.numeric()` in the intended unit.

* `wmst_fast()` returned infinite or `NaN` values when `tau2` was not
  supplied and each group had an infinite observed time. `tau2` must now be
  finite, and an error asks for it when its default is infinite.

* `simdata_fast()` with the illness-death model and without `prevalence` did
  not check `switch.prop` (a percentage such as 40 made every subject switch)
  or the length of per-group lists (a third element was ignored). Both are now
  checked as with `prevalence`. A multi-arm `n` with the illness-death model
  now gives the error message intended for it.

* `gen_scenario_fast()` kept a shared `e.hazard` when a scenario gave
  `e.median` (and likewise for the other hazard and median pairs), so the
  printed and plotted scenario used the shared hazard, and `simdata_fast()`
  failed with the merged arguments. A scenario value now replaces the other
  member of the pair in `shared`.

* `analysis_fast()` reported `NA` for the per-group average hazards of
  `"ahsw"` whenever the contrasts were not defined, for example for a group
  without events up to `tau`. Finite average hazards are now reported, as in
  `ahsw_fast()`.

* `analysis_fast()` combined several `strata` columns through pasted labels,
  so values containing "." could merge two strata. The columns are now
  combined through their integer codes.

* Clearer errors: `analysis_fast()` for an empty `mc.rho`, a `conf.level`
  that is `NA` or not a single value, and a `by.subgroup` that is not `TRUE`
  or `FALSE`, and it names `event.looks` or `time.looks` in the message about
  non-positive looks; `simdata_fast()` names the breakpoint argument
  (`d.time`, `h01.time`, and so on) in the messages about piecewise hazards
  and requires a whole-number `nsim`; `kmcurve_fast()` rejects missing group
  values.

* The weighted Kaplan-Meier test (`wkm_fast()` and the `"wkm"` statistic of
  `analysis_fast()`) returned `NaN` or an infinite weighted difference when an
  observed time was infinite, for example for a subject without a finite event
  or dropout time (a cure fraction without dropout) at a look of
  `analysis_fast()` that is not reached. The integral over the observed range
  is not defined in this case, and all the statistics are now `NA`.

## Documentation

* `maxcombo_fast()` and `analysis_fast()` now describe the precision of the
  max-combo p-value correctly. The weights of G(0,1) and G(1,0) add up to the
  weight of G(0,0), so the correlation matrix of the default weights is
  singular, and the quasi-Monte-Carlo GenzBretz integral converges slowly:
  with the default `maxpts` the error of the p-value is of the order of 1e-4
  rather than `abseps`. The statement that `abseps` can be loosened with
  negligible effect is removed.

* The description of `mc.alpha` in `analysis_fast()`, the README, and three
  vignettes is corrected. The decisions that the Bonferroni bounds settle are
  those of the exact p-values. The other p-values are integrated as without
  `mc.alpha`, but the GenzBretz integration uses random numbers, so near the
  level a decision can differ from that of a run without `mc.alpha`, as it can
  between two runs with different seeds. The statement that the decisions are
  the same as with every p-value integrated is removed.

* The speed-comparison vignette now gives the ratio of the time per simulated
  trial with simtrial or TrialSimulator to that with FastSurvival as about two
  orders of magnitude, because the ratio varies between runs, and states that
  the one-second timing of 10,000 trials comes from a separate benchmark with
  a delayed treatment effect.

* The page ranges of Cox (1972) and Gehan (1965) follow the publishers'
  records (187-202 and 203-224), and the `mrct-regional-consistency` vignette
  states the result of Homma (2024) for binary outcomes more precisely. The
  `group-sequential-design` vignette attributes its planning assumptions to
  the trial protocol.

* The reference to an unpublished manuscript on the Pike-Halley Estimator is
  removed. The documentation of `coxph_fast()` describes the computation.

* The documentation of `coxph_fast()` and the README describe the correction
  as a Halley correction expanded to second order, and no longer cite Berry,
  Kitchin, and Mock (1991) for the statement that the error of the Pike
  anchor does not vanish with the sample size (their simulation has a fixed
  sample size). The README no longer quotes a result on the `pharmacoSmoking`
  data that has no source in the package, and describes `survfit_fast()` as
  more than an order of magnitude faster than `survfit()` plus `summary()`.

* `milestone_fast()` defines its three test statistics. The `"mover"`
  statistic is obtained by inverting the interval at `conf.level`, so the
  statistic and its p-value depend on `conf.level` (a code comment said the
  opposite), and the `"loglog"` statistic is negative when treatment is
  better. The print methods of `coxph_fast()`, `rmst_fast()`,
  `milestone_fast()`, `medsurv_fast()`, `ahr_fast()`, `wkm_fast()`, and
  `wmst_fast()` label the p-value of a one-sided test `Pr(<z)` or `Pr(>z)`,
  and their documentation no longer calls the p-value two-sided.

* `analysis_fast()` states that no warning is given when `tau`, `t.eval`, or
  `wmst.tau2` exceeds the follow-up of a group at a look (the stand-alone
  functions warn), that `conf.level` applies to every confidence interval,
  that `maxcombo.stat` and `rmw.stat` depend on `side`, that all events at the
  calendar time of the target event are included, and when the stratified
  test reduces to the ordinary one within a subgroup.

* `simdata_fast()` and `switch_fast()` describe the random numbers used when
  `seed` is not supplied, which `set.seed()` does not control. The package now
  requires dqrng 0.4.0 or later, whose default generator is the
  Xoroshiro128++ generator described in the documentation.
  `simdata_fast()` also states the rounding rule of `fixed.alloc = TRUE` and
  cites Fleischer, Gaschler-Markefski, and Bluhmki (2009) for the
  maximal-independence model.

* `wkm_fast()` explains that the constant and square-root weights can be
  biased when follow-up differs between the groups, because the curve of the
  group with shorter follow-up is carried forward.

* Vignettes: `compare-logrank-rmst` says that the sample size comes from the
  Lachin and Foulkes method of `gsDesign::nSurv()` (not the Schoenfeld
  formula); `group-sequential-design` says that the trial planned to enroll
  482 patients, gives the section of the protocol, and states the type I
  error for overall survival; `correlated-pfs-os-gsd` requires a median
  overall survival longer than the median progression-free survival;
  `investigate-freidlin-and-korn` attributes the parameters of its strong
  null scenario to Fig. A1 of Freidlin and Korn (2019), which the `simtrial`
  documentation also uses; and the computing times are described as they
  were measured.

* Smaller corrections: the variances of the two group shares of `ahr_fast()`
  are equal algebraically (code comments); the example of a zero variance in
  `survdiff_fast()` and `rmw_fast()`; "orthant" instead of "half-space" for
  the one-sided max-combo and rMW regions; the left-continuous form of the
  modestly-weighted weight; "Kalbfleisch and Prentice" and the spelling
  "Öhrn"; the print-edition ISBN of Collett (2014) in `DESCRIPTION`; the issue
  numbers of Gehan (1965) and Tarone and Ware (1977); and the formatting of
  several references.

## Tests

* New tests cover the formula interface of every function (compared with the
  vector interface), the `as.data.frame()`, `coef()`, and `confint()`
  methods, the numbers at risk and the Kaplan-Meier table of a
  `kmcurve_fast` object (compared with `summary()` of a
  `survival::survfit()` object and with a hand calculation), and the plot
  methods.

* The one-sided max-combo p-values with three and four weights, whose
  correlation matrices are singular, are compared with an independent
  numerical integral that uses this structure.

* New tests cover the printing of subsets of `simsummary_fast()` results and
  the weighted Kaplan-Meier test with infinite times. The tests of
  `print.simsummary_fast()` are moved to their own file.

* A test checks that the switching proportion, the hazard after switching,
  and the dropout hazard of the illness-death model of `simdata_fast()` can
  differ by subgroup.

* New tests cover each bug fix above. The comparisons of the max-combo
  p-values with the pure-R reference set the seed and use an absolute
  tolerance, so that they no longer depend on the state left by earlier tests.
  The rMW p-value is compared with an independent one-dimensional integral.
  The data generated without `stream` are compared with data printed by
  FastSurvival 1.0.0, before `stream` existed. A test no longer turns an error
  of `medsurv_fast()` into a skip, and the error expectations give the
  expected messages.

# FastSurvival 1.1.0

## New features

* New `cutoff_fast()` computes the calendar time of each analysis look in
  every simulated trial in a single C++ pass, from a target number of events, a
  planned calendar time, a maximum calendar time, a minimum time after the
  previous look, and a minimum follow-up after a given number of enrolled
  subjects, combined as `min(max(...), maximum time)` as in
  `simtrial::get_analysis_date()`. Events can be counted on a subset of the
  subjects (for example the control group) or on another endpoint (for example
  the PFS columns of an illness-death simulation), and the event targets can be
  given per simulated trial.

* `analysis_fast()` gains a `cutoff.looks` argument, a matrix of per-simulation
  calendar cutoffs (such as the output of `cutoff_fast()`), as an alternative
  to `event.looks` and `time.looks`. This analyzes an endpoint at cutoffs
  determined by another endpoint, by a subset of the subjects, or by combined
  trigger rules, within the same fused C++ loop.

* `pairwise_fast()` gains a `cutoff.looks` argument, and its event-driven mode
  now computes the shared cutoffs with `cutoff_fast()` and analyzes every
  contrast through `cutoff.looks` instead of re-cutting the data in R. The
  results are unchanged.

* New `switch_fast()` applies treatment switching to simulated data, changing
  only the outcomes after each subject's switch: at the intermediate event of
  an illness-death simulation (for example progression), at an opening time
  after an interim analysis (crossover at a milestone, optionally only in the
  simulated trials selected by an interim decision), or at the later of the
  two. The remaining time to the terminal event is multiplied by an
  acceleration factor (the causal model of the RPSFT method) or redrawn from a
  new (piecewise) exponential hazard. Outcomes observed before the opening
  time are unchanged, so an interim analysis is unaffected by the switching.

* `analysis_fast()` gains an `mc.alpha` argument, the nominal levels at which
  the `"maxcombo"` p-values are compared. The p-value is then integrated only
  when the Bonferroni bounds `p_min <= p <= K * p_min` do not decide the
  comparison with the level; otherwise the bound on the same side of the level
  is reported. The decisions at the levels (for example in
  `simsummary_fast(p.col = "maxcombo.p", alpha = mc.alpha)`) are those of the
  exact p-values, and a `maxcombo.p.exact` column marks the integrated rows.
  The default (`NULL`) computes every p-value as before.

* The illness-death model of `simdata_fast()` now supports subgroups through
  `prevalence` and `fixed.alloc` (#3, suggested by Isaac Gravestock). The
  transition hazards, `switch.prop`, and the dropout specification accept
  per-group and per-cell nested lists with the same rules as `e.hazard`, for
  example `h01.hazard = list(list(0.10, 0.06), 0.05)`, so a mixture of
  illness-death models is simulated in one call. All subjects share one
  accrual process and the subgroups are assigned after accrual, so they enroll
  over the same calendar in proportion to their prevalence. Without
  `prevalence` the results are unchanged.

* `simdata_fast()` gains a `stream` argument that selects an independent
  `dqrng` random-number stream for the given `seed`, so that a large
  simulation can be generated in reproducible batches, sequentially or in
  parallel. Without `stream` the results are unchanged.

## Bug fixes

* `analysis_fast()` with `stat = "maxcombo"`, `side = 2`, and two or three
  weights failed with "TVPACK either needs all(lower == -Inf) or all(upper ==
  Inf)", because the two-sided rectangle was passed to the TVPACK algorithm,
  which handles only half-spaces. It now uses the GenzBretz algorithm in that
  case, as `maxcombo_fast()` does.

* `wkm_fast()` and `stat = "wkm"` of `analysis_fast()` divided the variance
  terms by the selected weight instead of the Pepe-Fleming weight, which is
  the censoring factor of the variance whatever weight is used. The results
  with `weight = "PF"` (the default) are unchanged. With `"sqrtPF"` and
  `"constant"` the standard error was too small and the test anti-conservative;
  for the constant weight under uniform censoring, the empirical standard
  deviation of the weighted difference was about 1.15 times the mean standard
  error. The error dates from version 0.2.0.

* `simdata_fast()` recorded a subject with neither a finite survival time nor
  a finite dropout time (possible with a zero hazard in the last piece, such
  as a cure fraction, and no dropout) as an event at an infinite time, so an
  event-driven look of `analysis_fast()` could be reached at an infinite
  cutoff. Such a subject now has `tte = Inf` and `event = 0`, in the
  single-endpoint and illness-death models and in `switch_fast()`, and is
  counted as in follow-up, not as a dropout, at an unreached look of
  `analysis_fast()`. A zero hazard no longer gives `NaN` when the draw equals
  the cumulative hazard at the last breakpoint.

* In the illness-death model of `simdata_fast()`, a switch through
  `switch.prop` could occur at an intermediate event after dropout, which is
  not observed. A switch now requires the intermediate event on or before
  dropout. The observed columns are unchanged; only the latent terminal time,
  `switched`, and `switch_time` of the affected subjects (who have dropped out
  before the intermediate event) change. The column `intermediate` describes
  the latent process, as the documentation now states.

* `milestone_fast()` and `stat = "milestone"` with `method = "loglog"` or
  `"mover"` returned missing confidence limits when the Kaplan-Meier estimate
  of a group was 0 or 1 at `tau`. The one-sample interval of that group now
  degenerates to the estimate, so the interval of the difference is reported;
  the `"loglog"` test statistic remains `NA` in that case.

* `simdata_fast()` with a single-level prevalence (for example
  `prevalence = 1`) did not output the subgroup column.

* `analysis_fast()` converted an `event.looks` target beyond the integer range
  to an undefined integer in C++. Such a target is now capped, as in
  `cutoff_fast()`, and is never reached.

* `switch_fast()` matched a named `cutoff` vector by position. The names are
  now matched to `data$sim`, as in the `cutoff.looks` argument of
  `analysis_fast()`.

## Input validation

* With `presorted = TRUE`, `survdiff_fast()`, `coxph_fast()`, `rmst_fast()`,
  `wmst_fast()`, `milestone_fast()`, `medsurv_fast()`, `maxcombo_fast()`,
  `rmw_fast()`, `wkm_fast()`, `ahsw_fast()`, and `ahr_fast()` now check the
  order in a single pass (with strata, also that the rows of each stratum are
  contiguous) and give an error for unsorted input instead of a wrong result,
  as `survfit_fast()` already did. The fused kernel of `analysis_fast()` is not
  affected.

* `simdata_fast()` checks that `n` contains positive whole numbers.

* `milestone_fast()`, `ahr_fast()`, and `kmcurve_fast()` check the event
  indicator before converting it to integer, so a value such as 0.7 is an
  error rather than a censoring, and `kmcurve_fast()` also rejects missing
  values. Negative times are rejected by `milestone_fast()`,
  `kmcurve_fast()`, and the functions that share the internal time and event
  check.

* `cutoff_fast()` warns when the cutoff of a look precedes that of the
  previous look in some simulated trials, for example when only the later look
  has a calendar cap.

## Documentation

* New vignette "Treatment switching and crossover after an interim analysis"
  simulates crossover after a positive PFS analysis and switching at
  progression, and checks the switching model with the RPSFT estimator of the
  rpsftm package, which is added to Suggests and used only when it is
  installed.

* The correlated PFS and OS vignette now analyzes OS at the PFS-driven cutoffs
  with `cutoff_fast()` and `cutoff.looks`.

* The validation vignette compares `cutoff_fast()` with
  `simtrial::get_analysis_date()` and the survival times generated by
  `switch_fast()` with their analytic distribution. It no longer states a
  reproduction of published p-values that the package sources do not contain,
  and it describes the p-values of `nph::logrank.maxtest()` correctly (they are
  two-sided).

* New vignette "Using your own data generator" analyzes trials generated
  outside the package (Weibull survival with a cure fraction) with
  `cutoff_fast()`, `analysis_fast()`, `switch_fast()`, and
  `simsummary_fast()`, and lists the columns each function reads.

* The group sequential design vignette is now evaluated when it is built
  instead of showing static output. The closed-form reference is computed with
  `gsDesign::gsProbability()` and the expected-event curve, and the
  non-proportional hazards example compares the log-rank and max-combo tests
  with `mc.alpha`. The rpact package is no longer used and is removed from
  Suggests.

* In the correlated PFS and OS vignette, the hierarchical rule now claims OS at
  the first look, from the PFS claim onward, at which OS crosses its boundary
  (Glimm, Maurer, and Bretz, 2010). The previous code used only the first OS
  crossing, so an OS crossing before the PFS claim prevented a later OS claim
  and the hierarchical OS power was understated. A duplicated row of the power
  table is removed.

* The multi-arm vignette computes the global-null error rates with
  `pairwise_fast()`, the multiregional vignette generates the regions from
  `dqrng` streams, and the Freidlin and Korn vignette draws the scenario with
  `gen_scenario_fast()` and uses `mc.alpha` for the max-combo test.

* The convergence statement of `coxph_fast()` (help page and README) is
  corrected. The residual error of the Pike-Halley Estimator is of the order
  of the cube of the error of the Pike anchor; it is negligible near the null
  hypothesis, but at a fixed hazard ratio away from 1 the Pike anchor keeps a
  bias that does not vanish with the sample size, so the residual error levels
  off at a small value rather than decreasing at the rate O_p(n^{-3/2})
  stated before.

* Help pages corrected or completed: the eligibility condition of
  `switch_fast()` for single-endpoint data includes dropout; the rules of
  `cutoff_fast()` for a look with only `max.time`, after an unreached look, and
  for looks out of order; the treatment of an unreached look in
  `analysis_fast()`, `pairwise_fast()`, and `simsummary_fast()`; the meaning of
  `intermediate` and `switched` in `simdata_fast()`; the scale of `std.err` in
  `survfit_fast()` compared with `survival::survfit()`; the `side` argument of
  `coxph_fast()`, whose return value has no p-value; the tests of
  `rmst_fast()` and `ahsw_fast()`, which follow `side`; and the description of
  `kmcurve_fast()` in the package overview, which has no risk table.

* The validation vignette compares `coxph_fast()` with `coxph()` using
  `ties = "breslow"`, the partial likelihood that the Pike-Halley Estimator
  approximates, and reports the difference from the computed values.

* The correlated PFS and OS vignette corrects the description of the events
  shared by the two endpoints and states that the OS information fractions are
  planning values and that the family-wise error rate is not evaluated there.

* Other vignette corrections: the Freidlin and Korn vignette describes the
  FH(0,1) weights correctly (bounded, but close to zero for early events); the
  multiregional vignette no longer attributes the hazard-reduction criterion
  to Teng et al. (2018), states the comparison of Method 1 and Method 2 as an
  observation, and removes a statement on scope that its three-region example
  contradicted; the multi-arm vignette reports the family-wise error rate with
  its Monte Carlo standard error and its normal approximation; the
  compare-logrank-rmst vignette draws the Kaplan-Meier curves of the data
  censored at the analysis; the speed comparison states the measurement
  conditions; and references listed but not cited are now cited in the text.

* README: the nominal levels of the workflow example are now those of the
  Lan-DeMets O'Brien-Fleming-type spending at 300 and 450 events; the return
  values of `milestone_fast()` and `ahr_fast()` are lists; and the agreement of
  `medsurv_fast(method = "nph")` with the nph package is stated for coinciding
  Kaplan-Meier and Nelson-Aalen medians.

## Tests

* New tests for `gen_scenario_fast()`, `plot.scenario_fast()`, and the print
  methods that had none, and for the `mc.alpha` shortcut of `analysis_fast()`.

* New tests for the fixes above: the variance of `wkm_fast()` for every weight
  against an independent reference and a calibration of its standard error by
  simulation; data with infinite latent times; switching and dropout in the
  illness-death model; degenerate milestone intervals; the order check of
  `presorted = TRUE`; and the input checks.

* New tests for subgroups in the illness-death model: a single cell
  reproduces the data without subgroups, each cell follows its own transition
  hazards, a subgroup matches its separate simulation with the accrual rate
  scaled by the prevalence, and the output works with `analysis_fast()`,
  `cutoff_fast()`, and `switch_fast()`.

# FastSurvival 1.0.0

## New features

* `coxph_fast()` gains a `strata` argument for a stratified Pike-Halley
  estimate of a common hazard ratio with a separate baseline hazard in each
  stratum (#1, suggested by Isaac Gravestock). The risk sets are formed within
  each stratum, and the observed and expected totals, the score, the
  information, and the curvature term are summed over strata, so the result
  approximates `coxph(... + strata(s), ties = "breslow")`. The `strata`
  argument of `analysis_fast()` now also stratifies `stat = "coxph"`.

## Bug fixes

* `simdata_fast()` with subgroups failed when the sample size was given as a
  scalar `n` with `alloc` (#2, reported by Isaac Gravestock), because a scalar
  `n` with a common prevalence was always treated as a single group. A scalar
  `n` now gives a two-group simulation when `alloc` is supplied explicitly or
  when a survival or dropout specification is a per-group list with per-cell
  elements (such as `list(list(0.10, 0.08, 0.06), 0.05)`), and the result is
  identical to the per-group `n` specification. Without either signal, a list
  with subgroups is still read as per-cell values of a single group. The rules
  are described in the Details of `?simdata_fast`. In the same area:
  * a shared (non-list) survival or dropout specification is accepted in a
    two-group simulation with subgroups;
  * lists of the wrong length are reported instead of being silently
    truncated or failing with "subscript out of bounds";
  * per-cell `e.time` and `d.time` lists are honored in a one-group
    simulation with subgroups;
  * group-specific prevalence must use the same number of levels for each
    factor in both groups;
  * the illness-death model also treats an explicit `alloc` as a two-group
    request;
  * without subgroups, a scalar `n` with an explicit `alloc` and a shared
    (non-list) hazard now gives two groups sharing that hazard, where it
    previously gave one group of size `n` and ignored `alloc`.
* `analysis_fast()` with `stat = "milestone"`, `ms.method = "loglog"`, and
  `side = 1` returned the upper-tail p-value although the log-log statistic
  is negative under treatment benefit, so the one-sided p-value was
  approximately one minus the correct value. It now uses the lower tail, as
  `milestone_fast()` does.
* `analysis_fast()` now reports the `"ahsw"` p-values according to `side`, as
  `ahsw_fast()` does; they were always two-sided before.
* `pairwise_fast()` in event-driven mode reported every administratively
  censored subject as a dropout (`n.pipeline` was always 0). Dropout and
  pipeline counts are now computed at the per-simulation cutoff. The
  event-driven mode also keeps the other columns of `data`, so `strata` works
  there, and an ambiguous `p.col` (several statistics) is reported clearly.
* The log-rank family (`survdiff_fast()`, `maxcombo_fast()`, `rmw_fast()`, and
  the weighted and stratified variants) left out of the observed and expected
  counts an event at a time when only one subject was at risk. The test
  statistics were unaffected, but the printed counts differed from
  `survival::survdiff()`.
* `medsurv_fast()` (and `stat = "medsurv"` in `analysis_fast()`) now follows
  the `survival::survfit()` median convention: the comparison with 0.5 uses a
  tolerance, and a curve that equals 0.5 on a flat stretch gives the midpoint
  of that stretch. Before, floating-point rounding could move the median to
  the next event time. With `method = "km"` the kernel hazard is evaluated at
  the new median, so its standard error changes in the flat-stretch case as
  well. The printed median of `kmcurve_fast()` objects uses the
  same step-function rule instead of linear interpolation.
* `simdata_fast()` with a scalar `n` split the total with `round()`, which
  could lose or add a subject (for example `n = 7` gave 4 + 4). The split now
  always adds up to `n`, and `alloc` is validated.
* `simdata_fast()` with `fixed.alloc = TRUE` assigned the subgroup cells in
  contiguous blocks, so subgroup membership was tied to the accrual interval.
  The fixed labels are now randomly permuted within each simulation, which
  changes the generated data for `fixed.alloc = TRUE` (only) for a given seed.
  The fixed counts are also protected against floating-point shares such as
  `100 * 0.29`.
* `simdata_fast()` in the illness-death model now treats a per-group
  `d.hazard` or `d.median` list as a two-group request, as in the
  single-endpoint model.
* `milestone_fast()` (and `stat = "milestone"`) returned a `NaN` standard
  error when a Kaplan-Meier curve reached zero by the milestone; it is now 0,
  as in `survfit_fast()`.
* `survfit_fast()` caps the upper limit of the `"log"` interval at 1 and gives
  a degenerate interval when the standard error is zero, as
  `survival::survfit()` does.
* The print method of `survdiff_fast()` labels the unweighted stratified
  test as stratified.
* `simsummary_fast()` silently kept only the last row when `data` had more
  than one row per simulation and look, such as the stacked arms of
  `pairwise_fast()` output. It now summarizes each arm separately when `data`
  has an `arm` column (the output gains an `arm` column and the print method a
  heading per arm), and stops with an error for other duplicated rows.
* The print method of `simsummary_fast()` no longer runs the label "Expected
  analysis time at stop:" into its value.

## Input validation

* `rmst_fast()`, `ahsw_fast()`, `milestone_fast()`, `wmst_fast()` (a supplied
  `tau2`), and `ahr_fast()` (a supplied `tau`) warn when the truncation time
  or milestone exceeds the largest observed time of a group, where the
  Kaplan-Meier curve is not estimated and is carried forward flat.
* `survdiff_fast()`, `coxph_fast()`, `rmst_fast()`, `maxcombo_fast()`,
  `rmw_fast()`, `ahsw_fast()`, `survfit_fast()`, and `analysis_fast()` now
  check that `event` is coded 0/1 without missing values and, for the
  two-group functions, that `group` has exactly two values without missing
  values and that `control` is one of them. Before, a wrong `control` label or a
  1/2 event coding silently produced wrong or missing results.
* `analysis_fast()` requires whole-number `event.looks` and recodes factor and
  character subgroup columns consistently, so `by.subgroup = TRUE` labels the
  populations correctly for such columns.
* `survfit_fast()` checks that `t_sorted` and `e_sorted` have the same length
  and, with `presorted = TRUE`, that the times are sorted.
* `simdata_fast()` checks that hazards are non-negative and that piecewise
  breakpoints start at 0 and increase, and that the output fits in an R
  vector.
* `milestone_fast()`, `medsurv_fast()`, and `wmst_fast()` reject missing
  times or groups.

## Documentation

* The modestly-weighted weight cap is documented as `1 / S(t_star-)`, the
  pooled Kaplan-Meier value just before `t_star`, which is what the code
  computes (as in nphRCT).
* The speed-comparison vignette reports speed gains re-measured for this
  release.
* The validation vignette compares the stratified `coxph_fast()` with
  `coxph()` using `strata()`.
* The `ahr_fast()` documentation explains that, as in the `AHR` package, the
  estimate is not symmetric in the groups when both groups have events at the
  same time, so `control` should be the actual reference group.
* The `ahsw_fast()` documentation states the actual condition for `NA`
  results (no events up to `tau` in a group).
* The `analysis_fast()` documentation no longer lists a `look.type` column,
  which the function does not return.

# FastSurvival 0.2.0

* New estimation and testing functions:
  * `rmst_fast()`: restricted mean survival time for a single group or a
    two-group comparison (difference and ratio contrasts), integrating the
    Kaplan-Meier survival step function in a single C++ scan.
  * `wmst_fast()`: window mean survival time over an interval, generalizing
    `rmst_fast()` (which is the special case with a lower window limit of
    zero), for a single group or a two-group difference, computed in the same
    single C++ scan with a Greenwood-type variance in which each event time
    contributes its squared remaining window area.
  * `milestone_fast()`: two-group comparison of Kaplan-Meier survival at a
    milestone timepoint, with Wald, log-log, and MOVER inference methods.
  * `medsurv_fast()`: median survival time for a single group or a two-group
    difference, with a native kernel-hazard variance method and an
    `nph`-compatible local-constant-hazard method that reproduces the median
    comparison of the `nph` package to numerical precision; the point estimate
    is the same under both methods.
  * `maxcombo_fast()`: max-combo test over a set of Fleming-Harrington
    weighted log-rank statistics, with the joint p-value obtained from the
    implied multivariate normal distribution.
  * `rmw_fast()`: robust modestly-weighted log-rank test of Magirr and Öhrn,
    the maximum of the standard log-rank and a modestly-weighted log-rank
    statistic, with the joint p-value obtained from the implied bivariate
    normal distribution.
  * `wkm_fast()`: weighted Kaplan-Meier (Pepe-Fleming) test, the weighted
    integrated difference between two Kaplan-Meier curves, with Pepe-Fleming,
    square-root, and constant weights, reproducing the weighted Kaplan-Meier
    statistic of the `nphsim` package.
  * `ahsw_fast()`: average hazard with survival weight of Uno and Horiguchi,
    reporting the ratio (RAH) and difference (DAH) contrasts.
  * `ahr_fast()`: Kalbfleisch-Prentice average hazard ratio between two groups
    over a restricted interval, the estimator used by Dormuth et al. (2024)
    for sample-size calculation under non-proportional hazards, with a test on
    the group-share scale and an equivalent test and confidence interval on
    the log scale.
* `survdiff_fast()` gains weighted log-rank tests (Fleming-Harrington,
  modestly-weighted, Gehan-Breslow, Tarone-Ware) and stratified and
  stratified-weighted variants, all sharing the single-scan C++ backend.
* New simulation layer:
  * `simdata_fast()` extended with optional subgroups defined by a prevalence
    specification and a flexible accrual specification: `a.rate` gives absolute
    accrual rates (with the end of an open final interval solved from the total
    when a trailing rate is supplied) and `a.prop` gives accrual proportions,
    with deterministic per-interval accrual counts. The entire generation
    pipeline runs in a single C++ kernel that materializes the output data
    frame once. It can also generate two correlated time-to-event
    endpoints (for example progression-free and overall survival) from an
    illness-death model with three transition hazards and optional
    treatment switching, reducing to the Fleischer maximal-independence
    model when the post-event hazard equals the direct terminal hazard.
    A vector `n` of length greater than two together with a per-arm
    survival list generates a multi-arm trial, each arm produced with the
    single-group kernel over a common accrual window and labeled 1 to
    `length(n)`, for analysis as pairwise contrasts against a shared control.
  * `analysis_fast()`: interim or sequential analysis of simulated data at one
    or more looks, defined by target event counts or calendar times, computed
    by a fused C++ kernel that reuses the analysis cores of the standalone
    functions. Supports subgroup analyses.
  * `pairwise_fast()`: runs `analysis_fast()` for each experimental arm against a
    shared control on multi-arm data, at either fixed calendar looks or the
    per-simulation cutoffs of a designated primary contrast, and stacks the
    results with an optional Bonferroni adjustment across contrasts.
  * `simsummary_fast()`: operating-characteristic summary (rejection and
    futility rates, stopping-look distribution, expected timing) from
    `analysis_fast()` output and supplied group-sequential boundaries, with a
    `print()` method that lays the results out as a group-sequential design
    report.
* New visualization layer:
  * `gen_scenario_fast()`: assembles one or more two-group scenarios into a
    `scenario_fast` object for design-stage exploration, with a `plot()`
    method that draws the analytic survival curves and the piecewise hazard
    ratio of each scenario and a `print()` method that summarizes the
    medians, the start and end hazard ratios, and whether the curves cross.
  * `kmcurve_fast()`: builds the Kaplan-Meier curves of a single trial
    realization (for example one replicate of `simdata_fast()`) into a
    `kmcurve_fast` object, with a `plot()` method that draws the curves with
    optional restricted-mean shading and a smoothed time-varying hazard-ratio
    panel, and a `print()` method that summarizes the events and medians.
* Each estimation and testing function has a corresponding `print()` method,
  and the print methods share a unified display format.
* New vignettes accompany the analysis, simulation, and visualization layers:
  validation against established packages, a speed comparison, a group-sequential
  design reproduction, a log-rank versus RMST comparison under nonproportional
  hazards, the Freidlin-Korn strong-null investigation, a correlated PFS and OS
  group-sequential design under the Fleischer model, a multiregional
  regional-consistency evaluation, and a multi-arm design analyzed as pairwise
  contrasts against a shared control.

# FastSurvival 0.1.0

* Initial release.
* Core computations implemented in `C++` via `Rcpp` for use inside large
  simulation loops.
* `survfit_fast()`: single-time-point Kaplan-Meier estimator with Greenwood
  standard error and plain / log / log-log confidence intervals. The C++
  backend locates the evaluation cutoff via binary search and accumulates
  the Kaplan-Meier product and Greenwood variance sum in a single scan over
  event positions. Returns an object of class `"survfit_fast"` with a
  `print()` method.
* `survdiff_fast()`: log-rank test returning a one-sided Z-score or a
  two-sided chi-square statistic. The C++ backend uses a two-pointer merge
  scan over pooled sorted vectors, eliminating the rank construction,
  `tabulate()`, and reverse cumulative sum operations of the standard
  implementation. Returns an object of class `"survdiff_fast"` with a
  `print()` method.
* `coxph_fast()`: closed-form hazard ratio estimator via the Pike-Halley
  Estimator method with Wald confidence interval. The C++ backend performs
  group splitting, at-risk counting, and per-distinct-event-time
  accumulation in a single pass. Returns an object of class `"coxph_fast"`
  with a `print()` method.
* `simdata_fast()`: clinical trial data simulator supporting one- and
  two-group designs, piecewise uniform accrual, and simple and piecewise
  exponential survival and dropout times. C++ backends handle piecewise
  sampling and two-group interleaving, and random number generation uses
  `dqrng`.
