# FastSurvival <img src="man/figures/logo.png" align="right" height="139" alt="FastSurvival logo" />

<!-- badges: start -->
[![R-CMD-check](https://github.com/gosukehommaEX/FastSurvival/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/gosukehommaEX/FastSurvival/actions/workflows/R-CMD-check.yaml)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![CRAN status](https://www.r-pkg.org/badges/version/FastSurvival)](https://CRAN.R-project.org/package=FastSurvival)
[![CRAN downloads](https://cranlogs.r-pkg.org/badges/FastSurvival)](https://cran.r-project.org/package=FastSurvival)
[![CRAN downloads total](https://cranlogs.r-pkg.org/badges/grand-total/FastSurvival)](https://cran.r-project.org/package=FastSurvival)
[![pkgdown site](https://img.shields.io/badge/docs-pkgdown-blue.svg)](https://gosukehommaEX.github.io/FastSurvival/)
[![Codecov test coverage](https://codecov.io/gh/gosukehommaEX/FastSurvival/graph/badge.svg)](https://app.codecov.io/gh/gosukehommaEX/FastSurvival)
<!-- badges: end -->

FastSurvival provides fast alternatives to the standard survival analysis
functions in the
[survival](https://cran.r-project.org/package=survival) package, together
with a simulation layer for designing and evaluating time-to-event trials.
Every function is designed for repeated evaluation inside large simulation
loops — adaptive sample-size re-estimation, probability-of-success
calculations, regional consistency evaluation in multi-regional trials —
where the standard iterative or object-building overhead of `survfit()`,
`survdiff()`, and `coxph()` becomes a computational bottleneck. Core
computations are implemented in C++ via
[Rcpp](https://cran.r-project.org/package=Rcpp) for maximum performance.
Collett (2023) gives the methodological background of the standard methods.

The full documentation site, including function references and articles, is
available at <https://gosukehommaEX.github.io/FastSurvival/>.

## Functions

### Estimation and testing

| Function | Description |
|----------|-------------|
| `survfit_fast()` | Single-time-point Kaplan-Meier estimate with Greenwood standard error and plain / log / log-log confidence intervals. |
| `survdiff_fast()` | Log-rank test, including weighted (Fleming-Harrington, modestly-weighted, Gehan-Breslow, Tarone-Ware) and stratified variants. |
| `coxph_fast()` | Cox proportional hazards model for two groups: maximum partial likelihood hazard ratio with a Wald confidence interval, Efron or Breslow ties, optionally stratified. |
| `rmst_fast()` | Restricted mean survival time for a single group or a two-group comparison (difference and ratio). |
| `wmst_fast()` | Window mean survival time over an interval, generalizing the restricted mean survival time, for a single group or a two-group comparison. |
| `milestone_fast()` | Two-group comparison of Kaplan-Meier survival at a milestone timepoint (Wald, log-log, and MOVER methods). |
| `medsurv_fast()` | Median survival time for a single group or a two-group comparison, with a delta-method standard error. |
| `maxcombo_fast()` | Max-combo test, the maximum over a set of Fleming-Harrington weighted log-rank statistics, for non-proportional hazards. |
| `rmw_fast()` | Robust modestly-weighted test (Magirr and Öhrn): the maximum of the standard log-rank and a modestly-weighted log-rank statistic, for non-proportional hazards. |
| `wkm_fast()` | Weighted Kaplan-Meier (Pepe-Fleming) test, the weighted integrated difference between two Kaplan-Meier curves, for non-proportional hazards. |
| `ahsw_fast()` | Average hazard with survival weight of Uno and Horiguchi, with ratio and difference contrasts. |
| `ahr_fast()` | Kalbfleisch-Prentice average hazard ratio between two groups over a restricted interval, for non-proportional hazards. |

### Simulation

| Function | Description |
|----------|-------------|
| `simdata_fast()` | Individual patient data simulator for one-, two-, or multi-arm trials, with piecewise-uniform accrual, piecewise-exponential, Weibull, lognormal, log-logistic, or user-supplied survival times, piecewise-exponential, Weibull, lognormal, or log-logistic dropout, optional subgroups, and two correlated endpoints from an illness-death model with treatment switching before, at, or after the intermediate event or with a Gumbel copula of the latent times, which can also be combined with subgroups; with `adaptable = TRUE`, the trials can be changed after an interim analysis by `adapt_fast()`. |
| `cutoff_fast()` | Per-simulation calendar cutoffs of the analysis looks from combined trigger rules (target events, planned and maximum calendar times, minimum time after the previous look, minimum follow-up after a number of enrolled subjects). |
| `adapt_fast()` | Modification of the simulated trials after an interim analysis at per-simulation cutoffs (dropping or adding groups, sample size, allocation ratios, accrual rate, enrichment of subgroups, stopped follow-up, new hazards), with the same random numbers for every patient. |
| `analysis_fast()` | Interim or sequential analysis of simulated data at one or more looks, defined by target event counts, calendar times, or per-simulation cutoffs from `cutoff_fast()`. |
| `switch_fast()` | Treatment switching in simulated data: switching at an intermediate event (such as progression), at an opening time after an interim analysis, or at the later of the two, optionally only in the trials selected by an interim decision, with an accelerated-failure-time or new-hazard effect after the switch. |
| `pairwise_fast()` | Pairwise comparison of each experimental arm against a shared control on multi-arm data, at fixed calendar looks, a primary contrast's event-driven cutoffs, or supplied per-simulation cutoffs, with an optional Bonferroni adjustment. |
| `simsummary_fast()` | Operating-characteristic summary (rejection and futility rates, stopping-look distribution, expected timing) from `analysis_fast()` output and supplied boundaries, with `print()` and `plot()` methods. |

### Group sequential bounds

| Function | Description |
|----------|-------------|
| `gsspend_fast()` | Error spending functions: Lan-DeMets O'Brien-Fleming and Pocock type, Hwang-Shih-DeCani, Kim-DeMets power, and user-defined cumulative proportions. |
| `gsbound_fast()` | Efficacy bounds by alpha spending and fixed (Z or hazard ratio scale) or beta-spending futility bounds (binding or non-binding), bounds of Haybittle-Peto type, and efficacy bounds at the observed information, with `print()` and `plot()` methods; the same computation as `gs_bounds()` of DesignComplexSurvival. |
| `gsprob_fast()` | Probabilities of stopping for efficacy and for futility at each look for statistics with a multivariate normal distribution. |
| `simbound_fast()` | Efficacy bounds by alpha spending determined from trials simulated under the null hypothesis, for statistics that are not jointly normal, such as the max-combo test. |

### Conditional power

| Function | Description |
|----------|-------------|
| `condpower_fast()` | Conditional power of every simulated trial at an interim look under the current trend, a hazard ratio, the null hypothesis, or a given mean and covariance, with and without the later futility bounds; the same definition as `gsCP()` of gsDesign and `ms_cond_power()` of DesignComplexSurvival. |
| `zmoments_fast()` | Mean, standard deviation and correlations of the Z statistics of simulated trials across looks and hypotheses, with Monte Carlo standard errors. |

### Design by simulation

| Function | Description |
|----------|-------------|
| `size_fast()` | Final number of events, follow-up, sample size, or accrual duration for a target power (of one hypothesis, of each, of at least one, or of all), solved by simulation with common random numbers, with fixed futility bounds or futility bounds by beta spending (binding or non-binding), the Monte Carlo standard error of the power, and an interval for the solution, with `print()` and `plot()` methods; the counterpart of `ms_size()` of DesignComplexSurvival. |
| `eventtime_fast()` | Calendar time at which the mean number of events of the simulated trials reaches a target, and the distribution of the times at which the trials reach it; the counterpart of `ms_event_time()` of DesignComplexSurvival. |

### Model parameters

| Function | Description |
|----------|-------------|
| `pfsos_fast()` | Constant transition hazards of the illness-death model of `simdata_fast()` from the medians of PFS and OS, for the model of Fleischer et al. (2009) or the Markov model with a given hazard of death after progression or a given Pearson correlation of PFS and OS, or the parameters of a Gumbel copula of PFS and OS with a given Kendall's tau; the counterparts of `ms_fleischer()` of DesignComplexSurvival and `solveThreeStateModel()` and `CorrelatedPfsAndOs2()` of TrialSimulator. |
| `pwexp_fast()` | Piecewise exponential hazards from survival probabilities at given times, as arguments of `simdata_fast()` for the survival, the dropout, or a transition of the illness-death model. |
| `mixexp_fast()` | Median of a mixture of exponential distributions, or the median of one component for a given median of the mixture, for the subgroup cells of `simdata_fast()`. |
| `dropout_fast()` | Weibull, exponential, or piecewise exponential dropout of `simdata_fast()` from the cumulative proportions of dropout at given times; the Weibull distribution is that of `weibullDropout()` of TrialSimulator. |

### Multiple testing

| Function | Description |
|----------|-------------|
| `graph_fast()` | Initial weights and transition matrix of a Bonferroni-based graphical multiple testing procedure (Holm, fixed sequence, fallback, gatekeeping, and recycling between endpoints as special cases), with `print()` and `plot()` (the graph with its weights) methods. |
| `graphtest_fast()` | The graphical procedure with group sequential tests of each hypothesis applied to every simulated trial (or to one observed trial): rejection probabilities of each hypothesis, of at least one, and of all, with hypothesis-specific statistics, spending functions, and analyses, a non-binding or binding futility rule, and bounds at the planned information fractions or at the observed information of each trial, with `print()` and `plot()` (the graph with the probabilities of rejection) methods. |
| `combtest_fast()` | Closed combination test of every simulated trial with changes at the interim looks: inverse normal or Fisher combination of the stage-wise increments of the log-rank statistics with weights fixed in advance, intersection tests of Bonferroni, Simes, Sidak, or Dunnett type, and hypotheses dropped at interim looks; or the combined statistics of each hypothesis for `graphtest_fast()`. |

### Visualization

| Function | Description |
|----------|-------------|
| `gen_scenario_fast()` | Assemble one or more two-group scenarios into a `scenario_fast` object for design-stage exploration, with `plot()` (analytic survival curves and the piecewise hazard ratio) and `print()` methods. |
| `kmcurve_fast()` | Build the Kaplan-Meier curves of a single trial realization into a `kmcurve_fast` object, with `plot()` (curves, confidence limits or band, restricted-mean shading, a smoothed time-varying hazard-ratio panel, and a number-at-risk table), `print()`, and `as.data.frame()` methods. |
| `statediagram_fast()` | States and transitions by which `simdata_fast()` generates the data of each group (a single endpoint, or the illness-death model with its switching rules), with the arguments and values of each transition, from the arguments of `simdata_fast()`, a scenario of `gen_scenario_fast()`, or the data of `simdata_fast(adaptable = TRUE)` and each stage of `adapt_fast()`, with `print()` and `plot()` (a diagram of each group) methods. |

The estimation and testing functions return S3-class objects with `print()`
methods that display the results in a format similar to the corresponding
`survival` package functions. Besides vectors, they accept a model formula
`Surv(time, event) ~ group` with a data frame (see `?formula_interface`), and
`as.data.frame()` returns any of their results as a data frame with the same
columns, while `coef()` and `confint()` give the estimates and their
confidence limits (see `?as.data.frame.fastsurv`).

## Installation

```r
# Install the released version from CRAN
install.packages("FastSurvival")

# Or install the development version from GitHub
# install.packages("remotes")
remotes::install_github("gosukehommaEX/FastSurvival")
```

The version on GitHub is the development version, whose version number ends
in `.9000` (for example 2.0.0.9000 while the next release is prepared), and
the version on CRAN is the released version. The documentation site shows
the released version at <https://gosukehommaEX.github.io/FastSurvival/> and
the development version at <https://gosukehommaEX.github.io/FastSurvival/dev/>.

## Quick start

```r
library(FastSurvival)
library(survival)

# ----------------------------------------------------------------
# survfit_fast(): Kaplan-Meier at a single time point
# ----------------------------------------------------------------
ord <- order(ovarian$futime)
t_s <- ovarian$futime[ord]
e_s <- ovarian$fustat[ord]

survfit_fast(t_s, e_s, t_eval = 500, conf.type = "log")

# ----------------------------------------------------------------
# survdiff_fast(): log-rank test
# ----------------------------------------------------------------
survdiff_fast(ovarian$futime, ovarian$fustat, ovarian$rx,
              control = 1, side = 2)

# ----------------------------------------------------------------
# coxph_fast(): hazard ratio from the Cox model
# ----------------------------------------------------------------
coxph_fast(ovarian$futime, ovarian$fustat, ovarian$rx, control = 1)

# The same with a formula (the control group is the first level of rx),
# and the result as a data frame with the log hazard ratio
fit <- coxph_fast(Surv(futime, fustat) ~ rx, data = ovarian)
as.data.frame(fit)

# ----------------------------------------------------------------
# rmst_fast(): restricted mean survival time (two-group)
# ----------------------------------------------------------------
rmst_fast(ovarian$futime, ovarian$fustat, ovarian$rx,
          control = 1, tau = 500)

# ----------------------------------------------------------------
# wmst_fast(): window mean survival time over [100, 500]
# ----------------------------------------------------------------
wmst_fast(ovarian$futime, ovarian$fustat, ovarian$rx,
          control = 1, tau1 = 100, tau2 = 500)

# ----------------------------------------------------------------
# medsurv_fast(): median survival time (two-group)
# ----------------------------------------------------------------
medsurv_fast(ovarian$futime, ovarian$fustat, ovarian$rx, control = 1)

# ----------------------------------------------------------------
# wkm_fast(): weighted Kaplan-Meier (Pepe-Fleming) test
# ----------------------------------------------------------------
wkm_fast(ovarian$futime, ovarian$fustat, ovarian$rx, control = 1)

# ----------------------------------------------------------------
# simdata_fast(): clinical trial simulation
# ----------------------------------------------------------------

# Two-group trial, simple exponential, no dropout
df <- simdata_fast(
  nsim     = 1000,
  n        = c(100, 100),
  a.time   = c(0, 12),
  a.rate   = 200 / 12,
  e.median = list(18, 24),
  seed     = 1
)
head(df)

# Two-group trial, piecewise exponential (delayed treatment effect)
df2 <- simdata_fast(
  nsim     = 1000,
  n        = c(100, 100),
  a.time   = c(0, 12),
  a.rate   = 200 / 12,
  e.hazard = list(c(0.08, 0.08), c(0.08, 0.04)),
  e.time   = c(0, 6, Inf),
  seed     = 2
)

# Two correlated endpoints (e.g. PFS and OS) from an illness-death model:
# an intermediate event (h01) and a terminal event (h02). With the post-event
# hazard defaulting to h02 this is the Fleischer maximal-independence model.
df3 <- simdata_fast(
  nsim       = 1000,
  n          = c(100, 100),
  a.time     = c(0, 12),
  a.rate     = 200 / 12,
  h01.median = list(6, 9),     # intermediate event (e.g. progression)
  h02.median = list(14, 18),   # terminal event (e.g. death)
  seed       = 3
)
```

## Design principles

**survfit_fast** evaluates the Kaplan-Meier estimator at a single specified
time point. A C++ backend locates the evaluation cutoff via binary search,
then accumulates the Kaplan-Meier product and the Greenwood variance sum in
a single scan over event positions, without constructing intermediate
vectors. This makes it more than an order of magnitude faster than
`survfit()` plus `summary()` (see the speed-comparison vignette) when the same
sorted data are evaluated repeatedly at a fixed landmark time inside a
simulation loop.

**survdiff_fast** computes the log-rank statistic (Mantel, 1966) using a
two-pointer merge
scan over the pooled sorted data, walking the time axis once while
maintaining per-group at-risk counters and processing tied event times
atomically. The C++ backend avoids the rank construction, `tabulate()`, and
reverse cumulative sum operations of the standard R implementation, and the
function itself bypasses the S3 object construction and formula parsing of
`survdiff()`. Beyond the ordinary unweighted test, it supports the
Fleming-Harrington, modestly-weighted, Gehan-Breslow, and Tarone-Ware
weighted tests, as well as stratified and stratified-weighted variants, all
sharing the same single-scan backend.

**coxph_fast** fits the Cox (1972) proportional hazards model with a single
treatment indicator and returns the maximum partial likelihood estimate of the
hazard ratio, with the Efron (1977) handling of tied event times by default and
the Breslow (1974) handling on request. The C++ backend forms the risk sets in
one pass over the pooled sorted data and runs the Newton-Raphson iteration on
the numbers at risk and of events at the distinct event times, with the
starting value, convergence criterion, and maximum number of iterations of
`coxph()`. The estimate therefore agrees with that of `coxph()` to rounding
error, except in data, usually with an extreme hazard ratio or a small group,
in which a step of the iteration must be halved (see `?coxph_fast`). The
standard error comes from the observed information at
the estimate, and the confidence interval is a Wald interval. An infinite
estimate, for example when all events are in one group, is returned as `NA`.
With `strata`, the risk sets are formed within each stratum, which gives the
stratified Cox model `coxph(... + strata(s))`. The validation vignette compares
the estimates and standard errors with `coxph()` on the `gbsg` data.

**rmst_fast** integrates the Kaplan-Meier survival step function up to a
horizon (Royston and Parmar, 2013) in a single C++ scan, reused once per
group. With a single group it
returns the RMST with a Greenwood-type standard error and a Wald confidence
interval; with two groups it returns the RMST and its standard error for
each group and adds the RMST difference and ratio contrasts, each with a
standard error, confidence interval, and test.

**wmst_fast** computes the window mean survival time, the area under the
Kaplan-Meier curve between a lower and an upper window limit, generalizing the
restricted mean survival time (which is the special case with a lower limit of
zero). It targets late differences and early crossings by focusing the mean
on a clinically relevant window, following Paukner and Chappell (2021). The
same single C++ scan as `rmst_fast` accumulates the windowed area and a
Greenwood-type variance in which each event time contributes its squared
remaining window area. With two groups it reports the difference (treatment
minus control) with a standard error, confidence interval, and test.

**milestone_fast** compares the Kaplan-Meier survival probabilities of two
groups at a prespecified milestone timepoint, estimating the difference
(treatment minus control). Three inference methods are provided: a Greenwood
Wald interval, and two methods that build the difference interval by the
method of variance estimates recovery (MOVER) from complementary log-log and
log transformed one-sample intervals, following Tang (2021).

**medsurv_fast** estimates the Kaplan-Meier median survival time and, for two
groups, the difference (treatment minus control), in a single C++ scan that
locates the median on the Kaplan-Meier curve. The standard error follows the
delta method for a percentile (Collett, 2023): Greenwood's variance of the
Kaplan-Meier estimate at the median divided by the squared density, which is
estimated from a kernel-smoothed hazard (Ramlau-Hansen, 1983).

**maxcombo_fast** computes the max-combo test, the maximum over a set of
Fleming-Harrington weighted log-rank statistics, for comparing survival
under non-proportional hazards (Karrison, 2016; Lin et al., 2020). The C++
backend evaluates every weighted
numerator and the full between-scheme covariance matrix in a single scan,
and the p-value follows from the implied multivariate normal distribution.
Taking the most extreme of several complementary weights makes the test
robust to the shape of the hazard difference, with the multiplicity
accounted for through the joint distribution.

**rmw_fast** computes the robust modestly-weighted (rMW) test of Magirr and
Öhrn (2026), the maximum of the standard log-rank statistic and a single
modestly-weighted log-rank statistic. The modestly-weighted component uses
the survival-threshold parameterization, with the weight capped at the
reciprocal of `s_star` (so `s_star = 0.5` caps the weight at 2 and `s_star = 1`
recovers the log-rank test). The C++ backend computes both component
numerators, both variances, and their null covariance in a single scan, and
the combined statistic and p-value follow from the implied bivariate normal
distribution. Because the standard log-rank statistic is one of the two
components and the components are strongly correlated under the null, the
multiplicity adjustment is small, so the test loses little power relative to
the log-rank test in worst-case scenarios while gaining power under delayed
effects.

**wkm_fast** computes the weighted Kaplan-Meier test of Pepe and Fleming
(1989), the weighted integral of the difference between the two Kaplan-Meier
curves, standardized to a Wald z statistic. Unlike weighted log-rank tests it
targets the integrated difference in survival and remains sensitive when the
hazards cross. The default Pepe-Fleming combined weight, built from the
censoring distributions of the two groups, gives less weight to regions with
heavy
censoring; square-root and constant weights are also available. The single C++
scan evaluates the per-group Kaplan-Meier curves, the censoring weights, and
the pooled variance estimator of Pepe and Fleming (1989) over the pooled event
grid. Without censoring the test reduces to the two-sample z test, as Pepe and
Fleming (1989) note.

**ahsw_fast** computes the average hazard with survival weight of Uno and
Horiguchi for two groups. The average hazard on the window up to a horizon
is the ratio of the cumulative event probability to the restricted mean
survival time, both from the Kaplan-Meier estimate. The function returns the
per-group average hazard, the ratio of average hazards (RAH) on the log
scale, and the difference of average hazards (DAH) on the identity scale,
each with a confidence interval and a two-sided test.

**ahr_fast** computes the average hazard ratio of Kalbfleisch and Prentice
(1981) between two groups over a restricted interval, the estimator used by
Dormuth et al. (2024) for sample-size calculation under non-proportional
hazards. Writing the two survival functions as S0 and S1, each group's share
of the total hazard is obtained by integrating one survival curve against the
increments of the other; the average hazard ratio is the ratio of the two
shares, and equals the true hazard ratio under proportional hazards. A C++
backend builds both Kaplan-Meier curves and their Greenwood variances on the
pooled event grid, then evaluates the shares, their direct variances, and the
double-integral covariance terms in linear scans. The primary test is on the
group-share scale, as in the source method, with an equivalent test and a
confidence interval reported on the log scale.

**simdata_fast** generates individual patient data for one-group, two-group,
or multi-arm time-to-event trials. Accrual times follow a piecewise-uniform distribution,
and survival and dropout times follow either a simple or piecewise
exponential distribution, selected automatically based on whether a scalar
or vector hazard is supplied. Optional subgroups are defined by a prevalence
specification. It can also generate two correlated time-to-event
endpoints, such as progression-free and overall survival, from an
illness-death model with transition hazards for the intermediate event,
the direct terminal event, and the post-event terminal event, and with
optional treatment switching. A subject can switch before, at, or after the
intermediate event, with hazards of its own or an accelerated-failure-time
effect after the switch, and switching after the intermediate event can be
allowed only from a calendar time on (`switch.start`); the first endpoint
can also be censored on its own (`d1.hazard`, for example at the end of
tumor assessments). Instead of the hazard after the intermediate event, the
latent times of the intermediate and the terminal event can be joined by a
Gumbel copula (`gumbel.theta`), so that OS is the latent time of death and
PFS is never longer than OS. For a single endpoint, Weibull, lognormal, and
log-logistic survival times (`e.dist`) are made from the same random
numbers as the exponential times, and `e.fun` takes the survival times from
a function of the user. The dropout times can follow the same distributions
(`d.dist`), also in the illness-death model. With `adaptable = TRUE`, the patients of each trial
are enrolled in one stream and then allocated to the groups, and every
patient receives the same random numbers whatever the sample size and the
rules, so that `adapt_fast()` can change the trials after an interim
analysis and `size_fast()` can compare designs with common random numbers.
The entire generation pipeline runs in a
single C++ kernel
that materializes the output data frame once, avoiding intermediate R-level
vector operations and copies, and random-number generation uses
[dqrng](https://cran.r-project.org/package=dqrng) for speed. With the
`stream` argument a large study can be generated in batches from independent
random-number streams, sequentially or in parallel, with results that do not
depend on how the batches are distributed.

**cutoff_fast** determines the calendar time of every analysis look in every
simulated trial in a single C++ pass, from a target number of events (on the
whole trial, a subset of subjects, or another endpoint), a planned calendar
time, a maximum calendar time, a minimum time after the previous look, and a
minimum follow-up after a given number of enrolled subjects, combined as in
`get_analysis_date()` of the
[simtrial](https://cran.r-project.org/package=simtrial) package. The resulting
cutoffs are passed to `analysis_fast()`, `pairwise_fast()`, and
`switch_fast()`, so that the same analysis times can drive several endpoints,
several contrasts, and a modification of the data after an interim analysis.

**analysis_fast** performs interim or sequential analyses of simulated
two-group data at one or more looks, defined by a target cumulative number
of events, by a calendar time, or by per-simulation cutoffs from
`cutoff_fast()`. At every look the data are
administratively censored at the corresponding calendar cutoff, and the
requested statistics are computed for each simulated trial. The censoring,
time sorting, and per-cell statistics are handled by a fused C++ kernel that
reuses the same analysis cores as the standalone functions, so the same
results are obtained without the per-iteration overhead of repeated wrapper
calls. Statistics can also be reported within each subgroup. The max-combo
p-value, a multivariate normal integral per trial and look, dominates the
computing time; when only the decisions at nominal levels are needed,
`mc.alpha` integrates only the p-values that the Bonferroni bounds do not
already place on one side of the level; the decisions that the bounds settle
are those of the exact p-values.

**pairwise_fast** compares each experimental arm against a shared control on
multi-arm data by running `analysis_fast()` once per contrast and stacking the
results with an `arm` column. With fixed calendar looks every contrast shares
the same data cutoff. With an event-driven design a designated primary contrast
fixes the per-simulation calendar cutoff at which all contrasts are analyzed,
reproducing the standard rule that the primary analysis defines a single data
cutoff. Per-simulation cutoffs from `cutoff_fast()` can also be supplied
directly. An optional Bonferroni adjustment controls the family-wise error rate
across the contrasts at each look.

**switch_fast** applies a treatment-switching rule to simulated data by
changing only the outcomes after each subject's switch: switching at the
intermediate event of an illness-death simulation (for example at
progression), at an opening time after an interim analysis (crossover at a
milestone), or at the later of the two, with the remaining time to the terminal
event multiplied by an acceleration factor (the causal model of the
rank-preserving structural failure time method of Robins and Tsiatis, 1991) or
redrawn from a new hazard. Because
the history before the switch is kept, an interim analysis is unaffected, so a
crossover decided by an interim result is simulated for all trials at once:
analyze the interim, select the trials, switch, and analyze the later looks.

**simsummary_fast** aggregates the per-simulation, per-look output of
`analysis_fast()` into operating characteristics: the rejection rate, the
futility-stopping rate, the distribution of the stopping look, and the
expected analysis timing. It consumes group sequential boundaries computed
elsewhere (for example by gsDesign or rpact) and estimates the stopping
probabilities by Monte Carlo over the simulated trials; it does not compute
or spend alpha itself.

**gen_scenario_fast** assembles one or more two-group scenarios, each a
complete set of `simdata_fast()` arguments, into a single object for
design-stage exploration. Its `plot()` method draws, for every scenario, the
analytic control and experimental survival curves with the piecewise-constant
hazard ratio on a secondary axis, computed directly from the
piecewise-exponential parameters without simulation, and its `print()` method
summarizes the medians, the hazard ratio at the start and end of the window,
and whether the curves cross. The same object can be passed to
`simdata_fast()` to generate the data.

**kmcurve_fast** builds the Kaplan-Meier step functions of a single realized
data set, for example one replicate from `simdata_fast()`, for both the
two-group and single-group cases. Its `plot()` method draws the curves and can
shade the area under each curve up to a truncation time to visualize the
restricted mean survival time, and can add a second panel showing the smoothed
time-varying hazard ratio, a kernel-smoothed Nelson-Aalen estimate, together
with the constant Cox proportional-hazards estimate. Its `print()` method
reports the sample sizes, events, and medians, with the Cox hazard ratio in
the two-group case.

**adapt_fast** generates the simulated trials of `simdata_fast()` with
`adaptable = TRUE` again, with changes after an interim analysis at a
calendar time of each trial (for example the cutoffs of `cutoff_fast()`):
groups dropped or added, the sample size, the allocation ratios, the accrual
rate, the subgroup cells that are enrolled (enrichment), the follow-up of
some groups stopped at the cutoff, and the specifications of the patients
enrolled after it. The patients enrolled by the cutoff keep their data, and
the others are generated again in C++ with the random numbers that they had
in the original data. All the trials are changed in one call, with values
per trial for the interim decisions, which can also be given as functions of
the data and the cutoff in a chain with `|>`.

**gsspend_fast**, **gsbound_fast**, **gsprob_fast**, and **simbound_fast**
give group sequential bounds. `gsspend_fast()` gives the Lan-DeMets spending
functions of O'Brien-Fleming and Pocock type, the Hwang-Shih-DeCani and
Kim-DeMets power families, and user-defined cumulative proportions.
`gsbound_fast()` computes efficacy bounds by alpha spending and fixed (on
the Z or the hazard ratio scale) or beta-spending futility bounds, binding
or non-binding, for standardized
statistics with a multivariate normal distribution whose mean may take any
value at each look, so that non-proportional hazards are allowed, and bounds
of Haybittle-Peto type (`sf.eff = "HP"`). With `info` and `info.max` it
computes the efficacy bounds at the information observed at the looks, with
the rest of alpha spent at the final look, as in the boundary update of
rpact. `gsprob_fast()` gives the
probabilities of stopping for efficacy and for futility at each look. The
computation is that of `gs_spend()`, `gs_bounds()`, and `gs_prob()` of the
DesignComplexSurvival package, which has the same author. `simbound_fast()`
determines efficacy bounds by alpha spending from the statistics of trials
simulated under the null hypothesis instead, for statistics whose values at
the looks are not jointly normal with the correlation of independent
increments, such as the max-combo test.

**condpower_fast** computes, for every simulated trial, the conditional
power at an interim look, with and without the futility bounds of the later
looks, under the current trend, a given hazard ratio, the null hypothesis,
or a given mean and covariance of the statistics; this is the conditional
power of `gsCP()` of gsDesign and of `ms_cond_power()` of
DesignComplexSurvival, applied trial by trial, for example to re-estimate
the number of events. **zmoments_fast** estimates the mean, the standard
deviation, and the correlations of the Z statistics of simulated trials,
with their Monte Carlo standard errors, for `condpower_fast()`.

**size_fast** solves by simulation for the final number of events, the
follow-up after the end of accrual, the sample size, or the accrual
duration that gives a target power, with the other design parameters fixed,
as `ms_size()` of DesignComplexSurvival does without simulation. The
candidate designs are generated by `simdata_fast(adaptable = TRUE)`, so that
the patient in a given place of the enrollment order gets the same random
numbers in all of them (common random numbers), and the result has the
Monte Carlo standard error of the power and an interval for the solution.
Futility bounds by beta spending, binding or non-binding, are computed for
each candidate design from the mean statistics of its simulated trials.
**eventtime_fast** gives the calendar time at which the mean number of
events of the simulated trials reaches a target, and the distribution of
the times at which the trials reach it.

**graph_fast**, **graphtest_fast**, and **combtest_fast** control the
familywise error rate over several hypotheses. `graph_fast()` defines the
initial weights and the transition matrix of a Bonferroni-based graphical
procedure (Bretz et al., 2009), and `graphtest_fast()` applies the procedure
with group sequential tests of each hypothesis (Maurer and Bretz, 2013) to
every simulated trial: the analyses are taken in the order of their
calendar times, the level of a rejected hypothesis is passed on along the
graph, and the remaining hypotheses are tested again at the same analysis.
The hypotheses can be endpoints, arms compared with a common control, or
populations, each with its own statistic, spending function, and analyses,
and the bounds of each level are computed once for all the trials or, with
`info.type = "observed"`, at the numbers of events of each trial. A futility
rule on one hypothesis can be non-binding or binding; binding futility
bounds lower the efficacy bounds of that hypothesis at every level.
`combtest_fast()` applies the inverse normal combination test with weights
fixed in advance (Lehmacher and Wassmer, 1999; Wassmer, 2006) to the
increments of the log-rank statistics, so that trials changed by
`adapt_fast()` keep the type I error; with bounds, it tests the hypotheses
by the closed testing principle with intersection tests of Bonferroni,
Simes, Sidak, or Dunnett type, and without bounds it gives the combined
statistics of each hypothesis for `graphtest_fast()`; with
`combination = "fisher"` the closed test uses the Fisher combination test
(Bauer and Köhne, 1994; Wassmer, 1999). The `plot()` methods of
`graph_fast()` and `graphtest_fast()` draw the graph with its weights and
the probabilities of rejection.

**statediagram_fast** describes the states and transitions by which
`simdata_fast()` generates the data of each group (a single endpoint, or the
illness-death model with its switching rules), with the argument and the
value that give each transition and notes on the censoring and the clocks,
from the arguments of `simdata_fast()`, a scenario of `gen_scenario_fast()`,
or the data of `simdata_fast(adaptable = TRUE)` and each stage of
`adapt_fast()`. Its `plot()` method draws one diagram per group; nothing is
simulated.

**pfsos_fast**, **pwexp_fast**, **mixexp_fast**, and **dropout_fast** give
the parameters of the simulation models from quantities that are easier to
specify. With
constant transition hazards, `pfsos_fast()` finds the hazards of the
illness-death model from the medians of PFS and OS, either with the hazard
of death unchanged at progression (Fleischer, Gaschler-Markefski, and
Bluhmki, 2009) or with a given hazard of death after progression or a given
Pearson correlation of PFS and OS, which has a closed form (OS is PFS plus
an exponential time after a progression), so that the same input always
gives the same hazards; it also gives the parameters of a Gumbel copula of
PFS and OS from the medians and Kendall's tau of PFS and OS, which also has
a closed form. `pwexp_fast()` turns survival probabilities at given
times into piecewise exponential hazards, and `mixexp_fast()` relates the
medians of subgroups to the median of the population. `dropout_fast()`
turns the proportions of dropout at given times into a Weibull, exponential,
or piecewise exponential dropout. `pfsos_fast()`, `pwexp_fast()`, and
`dropout_fast()` return lists of arguments of `simdata_fast()`, for one or
more groups and subgroup cells, to be combined with the other arguments by
`c()`.

## Using the functions together

A typical simulation workflow combines the simulation and analysis layers.
`simdata_fast()` generates the data once, `analysis_fast()` performs the
looks and computes the statistics for every simulated trial, and
`simsummary_fast()` aggregates the operating characteristics against the
supplied boundaries:

```r
library(FastSurvival)

# 1. Simulate a two-group trial with a delayed treatment effect
df <- simdata_fast(
  nsim     = 1000,
  n        = c(350, 350),
  a.time   = c(0, 12),
  a.rate   = 700 / 12,
  e.hazard = list(c(0.08, 0.08), c(0.08, 0.04)),
  e.time   = c(0, 6, Inf),
  d.hazard = list(0.01, 0.01),
  seed     = 42
)

# 2. Analyze at an interim and a final look defined by target event counts
res <- analysis_fast(
  df, control = 1,
  event.looks = c(300, 450),
  stat = "logrank", side = 1
)

# 3. Summarize operating characteristics against efficacy boundaries:
#    nominal one-sided levels of Lan-DeMets O'Brien-Fleming-type spending
#    (one-sided alpha 0.025) at 300 and 450 events, from
#    gsDesign::gsDesign(k = 2, test.type = 1, timing = 300 / 450,
#                       sfu = gsDesign::sfLDOF)
oc <- simsummary_fast(
  res,
  p.col = "logrank.p",
  alpha = c(0.0060, 0.0231)
)
oc

# 4. Plot the cumulative stopping probabilities against the expected events
plot(oc, xaxis = "events")
```

The same steps can be chained with the native pipe `|>` (R 4.1 or later).
`cutoff.looks` of `analysis_fast()` and `pairwise_fast()`, and `cutoff` of
`switch_fast()`, also accept a function of the data, so that cutoffs from a
rule of `cutoff_fast()` are computed inside the chain; here the final analysis
is at 450 events or at month 48, whichever comes first. The estimation and
testing functions take a data frame piped into their formula interface:

```r
simdata_fast(nsim = 1000, n = c(350, 350), a.time = c(0, 12),
             a.rate = 700 / 12,
             e.hazard = list(c(0.08, 0.08), c(0.08, 0.04)),
             e.time = c(0, 6, Inf), d.hazard = list(0.01, 0.01), seed = 42) |>
  analysis_fast(control = 1, stat = "logrank", side = 1,
                cutoff.looks = \(x) cutoff_fast(x, event.looks = c(300, 450),
                                                max.time = c(NA, 48))) |>
  simsummary_fast(p.col = "logrank.p", alpha = c(0.0060, 0.0231)) |>
  plot(xaxis = "events")

library(survival)
ovarian |> coxph_fast(Surv(futime, fustat) ~ rx) |> as.data.frame()
```

The vignette *Simulation studies with the native pipe* gives further examples
of such chains: looks from combined event and calendar-time rules, several
statistics from one analysis, illness-death data with treatment switching,
multi-arm trials, and studies run in batches.

The estimation functions can also be used directly inside a loop. Except for
`milestone_fast()` and `ahr_fast()`, which return lists, each returned object
is internally a numeric vector, so after stripping the class with
`unclass()` the per-simulation results can be combined with `rbind()` into an
ordinary numeric matrix:

```r
results <- vector("list", 1000L)
for (s in seq_len(1000L)) {
  d <- df[df$sim == s, ]
  results[[s]] <- coxph_fast(d$tte, d$event, d$group, control = 1)
}

hr_mat <- do.call(rbind, lapply(results, unclass))
colMeans(hr_mat)
```

Alternatively, `as.data.frame()` returns every result, including the lists of
`milestone_fast()` and `ahr_fast()`, as rows with the same columns, which
stack into one data frame:

```r
hr_df <- do.call(rbind, lapply(results, as.data.frame))
head(hr_df)
```

## References
 
Kaplan, E. L., & Meier, P. (1958). Nonparametric estimation from incomplete
observations. *Journal of the American Statistical Association*, 53(282),
457-481.
 
Mantel, N. (1966). Evaluation of survival data and two new rank order
statistics arising in its consideration. *Cancer Chemotherapy Reports*,
50(3), 163-170.
 
Gehan, E. A. (1965). A generalized Wilcoxon test for comparing arbitrarily
singly-censored samples. *Biometrika*, 52(1-2), 203-224.
 
Tarone, R. E., & Ware, J. (1977). On distribution-free tests for equality of
survival distributions. *Biometrika*, 64(1), 156-160.
 
Fleming, T. R., & Harrington, D. P. (1991). *Counting Processes and Survival
Analysis*. New York: John Wiley & Sons.
 
Pepe, M. S., & Fleming, T. R. (1989). Weighted Kaplan-Meier statistics: a
class of distance tests for censored survival data. *Biometrics*, 45(2),
497-507.
 
Pepe, M. S., & Fleming, T. R. (1991). Weighted Kaplan-Meier statistics: large
sample and optimality considerations. *Journal of the Royal Statistical
Society. Series B (Methodological)*, 53(2), 341-352.
 
Magirr, D., & Burman, C.-F. (2019). Modestly weighted logrank tests.
*Statistics in Medicine*, 38(20), 3782-3790.
 
Cox, D. R. (1972). Regression models and life-tables. *Journal of the Royal
Statistical Society. Series B (Methodological)*, 34(2), 187-202.
 
Breslow, N. (1974). Covariance analysis of censored survival data.
*Biometrics*, 30(1), 89-99.

Efron, B. (1977). The efficiency of Cox's likelihood function for censored
data. *Journal of the American Statistical Association*, 72(359), 557-565.
 
Royston, P., & Parmar, M. K. B. (2013). Restricted mean survival time: an
alternative to the hazard ratio for the design and analysis of randomized
trials with a time-to-event outcome. *BMC Medical Research Methodology*, 13,
152.
 
Paukner, M., & Chappell, R. (2021). Window mean survival time. *Statistics in
Medicine*, 40(25), 5521-5533.
 
Uno, H., Claggett, B., Tian, L., et al. (2014). Moving beyond the hazard
ratio in quantifying the between-group difference in survival analysis.
*Journal of Clinical Oncology*, 32(22), 2380-2385.
 
Tang, Y. (2021). Some new confidence intervals for Kaplan-Meier based
estimators from one and two sample survival data. *Statistics in Medicine*,
40(23), 4961-4976.
 
Tang, Y. (2022). Complex survival trial design by the product integration
method. *Statistics in Medicine*, 41(4), 798-814.
 
Karrison, T. G. (2016). Versatile tests for comparing survival curves based
on weighted log-rank statistics. *The Stata Journal*, 16(3), 678-690.
 
Lin, R. S., Lin, J., Roychoudhury, S., et al. (2020). Alternative analysis
methods for time to event endpoints under nonproportional hazards: a
comparative analysis. *Statistics in Biopharmaceutical Research*, 12(2),
187-198.
 
Magirr, D., & Öhrn, F. (2026). Robust modestly weighted log-rank tests.
*Pharmaceutical Statistics*, 25(1), e70066.
 
Uno, H., & Horiguchi, M. (2023). Ratio and difference of average hazard with
survival weight: new measures to quantify survival benefit of new therapy.
*Statistics in Medicine*, 42(7), 936-952.
 
Kalbfleisch, J. D., & Prentice, R. L. (1981). Estimation of the average
hazard ratio. *Biometrika*, 68(1), 105-112.
 
Dormuth, I., Pauly, M., Rauch, G., & Herrmann, C. (2024). Sample size
calculation under nonproportional hazards using average hazard ratios.
*Biometrical Journal*, 66(6), e202300271.
 
Robins, J. M., & Tsiatis, A. A. (1991). Correcting for non-compliance in
randomized trials using rank preserving structural failure time models.
*Communications in Statistics - Theory and Methods*, 20(8), 2609-2631.
 
Ramlau-Hansen, H. (1983). Smoothing counting process intensities by means of
kernel functions. *The Annals of Statistics*, 11(2), 453-466.
 
Collett, D. (2023). *Modelling Survival Data in Medical Research* (4th ed.).
Chapman and Hall/CRC.

Bretz, F., Maurer, W., Brannath, W., & Posch, M. (2009). A graphical approach
to sequentially rejective multiple test procedures. *Statistics in
Medicine*, 28, 586-604.

Maurer, W., & Bretz, F. (2013). Multiple testing in group sequential trials
using graphical approaches. *Statistics in Biopharmaceutical Research*,
5(4), 311-320.

Lehmacher, W., & Wassmer, G. (1999). Adaptive sample size calculations in
group sequential trials. *Biometrics*, 55, 1286-1290.

Wassmer, G. (2006). Planning and analyzing adaptive group sequential
survival trials. *Biometrical Journal*, 48(4), 714-729.

Bauer, P., & Köhne, K. (1994). Evaluation of experiments with adaptive
interim analyses. *Biometrics*, 50(4), 1029-1041.

Wassmer, G. (1999). Multistage adaptive test procedures based on Fisher's
product criterion. *Biometrical Journal*, 41(3), 279-293.

## License

MIT © 2026 Gosuke Homma
