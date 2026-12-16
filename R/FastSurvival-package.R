#' @description
#' FastSurvival provides fast alternatives to the standard survival analysis
#' functions in the \pkg{survival} package, together with a simulation layer
#' for designing and evaluating time-to-event trials. Every function is
#' designed for repeated evaluation inside large simulation loops, such as
#' adaptive sample-size re-estimation, probability-of-success calculations, and
#' regional consistency evaluation in multi-regional clinical trials. Core
#' computations are implemented in C++ via \pkg{Rcpp}.
#'
#' @details
#' Most estimation and testing functions return S3-class objects that are
#' internally named numeric vectors, so a result can be used directly in
#' arithmetic, subsetting, and aggregation after stripping the class with
#' \code{\link[base]{unclass}}. The exceptions are \code{\link{milestone_fast}}
#' and \code{\link{ahr_fast}}, which return named lists whose elements are
#' extracted with \code{$}. Each class has a \code{print()} method that
#' formats the result similarly to the corresponding \pkg{survival} package
#' output. All these results also have the class \code{"fastsurv"}, whose
#' \code{as.data.frame()} method returns any of them as a data frame with the
#' same columns, and whose \code{coef()} and \code{confint()} methods return
#' the estimates and their confidence limits
#' (\code{\link{as.data.frame.fastsurv}}). Besides vectors, the functions
#' accept a model formula \code{Surv(time, event) ~ group} with a data frame
#' (\code{\link{formula_interface}}).
#'
#' Estimation and testing:
#' \describe{
#'   \item{\code{\link{survfit_fast}}}{Kaplan-Meier survival probability,
#'     standard error, and confidence interval at a single specified time
#'     point. The C++ backend locates the evaluation cutoff by binary search
#'     and accumulates the Kaplan-Meier product and the Greenwood sum in a
#'     single scan over event positions only.}
#'   \item{\code{\link{survdiff_fast}}}{Log-rank test for two-group survival
#'     data, including Fleming-Harrington, modestly-weighted, Gehan-Breslow,
#'     and Tarone-Ware weights, and stratified and stratified-weighted
#'     variants. The C++ backend uses a two-pointer merge scan over pooled
#'     sorted vectors.}
#'   \item{\code{\link{coxph_fast}}}{Cox proportional hazards model for two
#'     groups: the maximum partial likelihood estimate of the hazard ratio by
#'     Newton-Raphson iteration on the counts at the distinct event times,
#'     with the Efron or Breslow handling of tied event times, a Wald
#'     confidence interval, and an optional stratified model.}
#'   \item{\code{\link{rmst_fast}}}{Restricted mean survival time for a single
#'     group or a two-group comparison, with difference and ratio contrasts.}
#'   \item{\code{\link{wmst_fast}}}{Window mean survival time over an
#'     interval, generalizing \code{\link{rmst_fast}} to a nonzero lower
#'     window limit.}
#'   \item{\code{\link{milestone_fast}}}{Two-group comparison of Kaplan-Meier
#'     survival at a milestone timepoint, with Wald, log-log, and MOVER
#'     inference methods.}
#'   \item{\code{\link{medsurv_fast}}}{Median survival time for a single group
#'     or a two-group difference, with a kernel-hazard variance method and a
#'     local-constant-hazard method.}
#'   \item{\code{\link{maxcombo_fast}}}{Max-combo test over a set of
#'     Fleming-Harrington weighted log-rank statistics, with the joint p-value
#'     obtained from the implied multivariate normal distribution.}
#'   \item{\code{\link{rmw_fast}}}{Robust modestly-weighted log-rank test, the
#'     maximum of the standard log-rank and a modestly-weighted log-rank
#'     statistic.}
#'   \item{\code{\link{wkm_fast}}}{Weighted Kaplan-Meier (Pepe-Fleming) test,
#'     the weighted integrated difference between two Kaplan-Meier curves.}
#'   \item{\code{\link{ahsw_fast}}}{Average hazard with survival weight,
#'     reporting the ratio and difference contrasts.}
#'   \item{\code{\link{ahr_fast}}}{Kalbfleisch-Prentice average hazard ratio
#'     over a restricted interval, with a test on the group-share scale and an
#'     equivalent test and confidence interval on the log scale.}
#' }
#'
#' Simulation and sequential analysis:
#' \describe{
#'   \item{\code{\link{simdata_fast}}}{Individual patient data simulator for
#'     one-group, two-group, and K-arm time-to-event trials. Supports
#'     piecewise uniform accrual, piecewise exponential survival and dropout
#'     times, Weibull, lognormal, log-logistic, and user-supplied survival
#'     times, subgroups, and correlated two-endpoint illness-death
#'     generation with treatment switching, and the generation in one
#'     enrollment stream for \code{\link{adapt_fast}}. Random number
#'     generation uses \pkg{dqrng}.}
#'   \item{\code{\link{cutoff_fast}}}{Per-simulation calendar cutoffs of
#'     the analysis looks from combined event, calendar-time, and enrollment
#'     trigger rules.}
#'   \item{\code{\link{adapt_fast}}}{Modification of simulated trials after
#'     an interim analysis at per-simulation cutoffs (dropping or adding
#'     groups, sample size, allocation, accrual, enrichment, new hazards),
#'     with the same random numbers for every patient.}
#'   \item{\code{\link{analysis_fast}}}{Interim and final analyses of
#'     simulated trials at a set of information times, calendar cutoffs, or
#'     per-simulation cutoffs, returning one row of test statistics per
#'     replicate and look.}
#'   \item{\code{\link{switch_fast}}}{Treatment switching in simulated
#'     data, at an intermediate event or after an interim analysis, changing
#'     only the outcomes after the switch.}
#'   \item{\code{\link{pairwise_fast}}}{Pairwise comparisons of each
#'     experimental arm against a shared control in a multi-arm trial.}
#'   \item{\code{\link{simsummary_fast}}}{Aggregation of replicate-level
#'     results into operating characteristics, given efficacy and futility
#'     boundaries, with \code{print()} and \code{plot()} methods.}
#' }
#'
#' Model parameters:
#' \describe{
#'   \item{\code{\link{pfsos_fast}}}{Transition hazards of the illness-death
#'     model from the medians of PFS and OS.}
#'   \item{\code{\link{pwexp_fast}}}{Piecewise exponential hazards from
#'     survival probabilities.}
#'   \item{\code{\link{mixexp_fast}}}{Medians of a mixture of exponential
#'     distributions.}
#'   \item{\code{\link{dropout_fast}}}{Weibull, exponential, or piecewise
#'     exponential dropout from proportions of dropout.}
#' }
#'
#' Group sequential bounds:
#' \describe{
#'   \item{\code{\link{gsspend_fast}}}{Error spending functions.}
#'   \item{\code{\link{gsbound_fast}}}{Efficacy bounds by alpha spending and
#'     fixed (Z or hazard ratio scale) or beta-spending futility bounds, and
#'     bounds of Haybittle-Peto type, with \code{print()} and \code{plot()}
#'     methods.}
#'   \item{\code{\link{gsprob_fast}}}{Probabilities of stopping at each look.}
#'   \item{\code{\link{simbound_fast}}}{Efficacy bounds from trials
#'     simulated under the null hypothesis.}
#' }
#'
#' Conditional power:
#' \describe{
#'   \item{\code{\link{condpower_fast}}}{Conditional power of every simulated
#'     trial at an interim look.}
#'   \item{\code{\link{zmoments_fast}}}{Moments of the Z statistics of
#'     simulated trials.}
#' }
#'
#' Multiple testing:
#' \describe{
#'   \item{\code{\link{graph_fast}}}{Graph of a Bonferroni-based graphical
#'     multiple testing procedure, with \code{print()} and \code{plot()}
#'     methods.}
#'   \item{\code{\link{graphtest_fast}}}{The graphical procedure with group
#'     sequential tests applied to every simulated trial, with
#'     \code{print()} and \code{plot()} methods.}
#'   \item{\code{\link{combtest_fast}}}{Closed combination test of simulated
#'     trials with changes at the interim looks.}
#' }
#'
#' Design by simulation:
#' \describe{
#'   \item{\code{\link{size_fast}}}{Number of events, follow-up, sample size or
#'     accrual duration for a target power, solved by simulation.}
#'   \item{\code{\link{eventtime_fast}}}{Calendar times at which numbers of
#'     events are reached.}
#' }
#'
#' Visualization:
#' \describe{
#'   \item{\code{\link{gen_scenario_fast}}}{Design-stage assembly of survival,
#'     dropout, and accrual scenarios, with \code{plot()} and \code{print()}
#'     methods.}
#'   \item{\code{\link{statediagram_fast}}}{States and transitions of the
#'     data generation of each group, with \code{print()} and \code{plot()}
#'     methods.}
#'   \item{\code{\link{kmcurve_fast}}}{Analysis-stage Kaplan-Meier curves of a
#'     single data set, with \code{plot()} (optionally with restricted-mean
#'     shading, a smoothed hazard-ratio panel, and a number-at-risk table),
#'     \code{print()}, and \code{as.data.frame()} methods.}
#' }
#'
#' @references
#' Collett, D. (2023). \emph{Modelling Survival Data in Medical Research}
#' (4th ed.). Chapman and Hall/CRC.
#'
#' @useDynLib FastSurvival, .registration = TRUE
#' @importFrom Rcpp sourceCpp
#' @keywords internal
"_PACKAGE"
