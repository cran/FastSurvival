#' Fast Simulation of Two-Group Time-to-Event Trial Data
#'
#' @description
#' Simulates time-to-event trial data for one or two groups across many
#' simulated trials, with piecewise accrual, piecewise-exponential survival and
#' dropout, and optional subgroups defined by a prevalence specification. The
#' entire generation pipeline (accrual, survival, dropout, derived columns, and
#' two-group interleaving) runs in a single C++ kernel that materializes the
#' output data frame once, avoiding intermediate R-level vector operations and
#' copies. The random-number stream is consumed in the same order as a per-group
#' reference implementation, so results are reproducible from \code{seed}.
#'
#' @details
#' For each subject the observed time-to-event is
#' \code{tte = pmin(surv_time, dropout_time)} and \code{event} is 1 when the
#' survival time occurs first. The calendar time of the observed event is
#' \code{accrual_time + tte}.
#'
#' A hazard of zero in the last piece (for example a cure fraction, as in
#' \code{e.hazard = c(0.1, 0)} with \code{e.time = c(0, 24, Inf)}) gives an
#' infinite latent time to some subjects. A subject with neither a finite
#' survival time nor a finite dropout time has \code{tte = Inf} and
#' \code{event = 0}, and an analysis at a finite cutoff censors the subject at
#' the cutoff.
#'
#' The total enrolled is fixed at \code{sum(n)}. With \code{a.rate} the rates are
#' absolute (subjects per unit time): when the accrual period is fully specified
#' the rates must accrue exactly \code{sum(n)}, and when one extra rate is given
#' the end of the final interval is solved so the total is met. With \code{a.prop}
#' the values are relative proportions that distribute \code{sum(n)} across the
#' fully specified intervals. Each accrual interval receives a deterministic
#' number of subjects (the rate or proportion times the group total, rounded to
#' keep the per-group total exact), placed uniformly within the interval.
#'
#' Survival and dropout are exponential when a single hazard (or median) is
#' supplied and piecewise-exponential when a vector is supplied together with
#' the corresponding \code{e.time} or \code{d.time} breakpoints, whose last
#' element must be \code{Inf}. Group-specific parameters are supplied as a
#' two-element list (control first, treatment second). The times are generated
#' by applying the inverse of the cumulative hazard to a unit exponential
#' variable (Bender, Augustin, and Blettner, 2005).
#'
#' With \code{e.dist} the survival time of the single endpoint can instead
#' follow a Weibull distribution, with survival function
#' \eqn{S(t) = \exp(-(t/b)^a)} (as \code{pweibull(t, shape = a, scale = b)}),
#' a lognormal distribution, with \eqn{\log T} normal with mean \eqn{\log b}
#' and standard deviation \eqn{a} (as \code{plnorm(t, log(b), a)}), or a
#' log-logistic distribution, with \eqn{S(t) = 1/(1 + (t/b)^a)}, where
#' \eqn{a} is \code{e.shape} and \eqn{b} is \code{e.scale} (the median for
#' the lognormal and log-logistic distributions). The time is obtained from
#' the same unit exponential variable \eqn{E} as the exponential time, by
#' solving \eqn{S(T) = \exp(-E)}, so the random numbers are used in the same
#' way. \code{e.shape} and \code{e.scale} follow the structure of
#' \code{e.hazard} (shared, per group, or per subgroup cell), and
#' \code{e.dist} applies to all groups. With \code{e.fun} the survival times
#' are instead returned by a function of the user (see the argument), and the
#' accrual, the groups, the subgroups, and the dropout are generated as with
#' an exponential survival time with hazard 1.
#'
#' With \code{d.dist} the dropout time can follow the same Weibull,
#' lognormal, or log-logistic distributions, with \code{d.shape} and
#' \code{d.scale} in the roles of \code{e.shape} and \code{e.scale}. The time
#' is obtained from the same unit exponential variable as the exponential
#' dropout time, so a call with \code{d.dist} draws the same random numbers
#' as the call with \code{d.hazard} (only the dropout times differ).
#' \code{d.dist} is used by all the paths (one, two or more groups,
#' subgroups, the illness-death model, and the generation in one enrollment
#' stream) and applies to all groups; the censoring of the first endpoint
#' only (\code{d1.*}) remains piecewise exponential.
#'
#' When \code{prevalence} is supplied the trial has subgroups. A numeric vector
#' defines a single factor; a list of numeric vectors defines several
#' independent factors; a multi-dimensional array defines the joint
#' distribution of correlated factors. Per-cell hazards may be supplied as a
#' list with one element per cell (cells in column-major order, the first
#' factor varying fastest). With \code{fixed.alloc = TRUE} the subgroup
#' sizes are deterministic and the fixed labels are assigned to subjects in a
#' random order within each simulated trial, so subgroup membership does not
#' depend on the accrual time; otherwise subgroup membership is drawn from the
#' prevalence distribution.
#'
#' The number of groups is determined as follows. A length-two \code{n} always
#' gives two groups. A scalar \code{n} gives two groups, with the total split
#' by \code{alloc}, in any of these cases: \code{alloc} is supplied explicitly;
#' the prevalence is group-specific; without subgroups, any of \code{e.hazard},
#' \code{e.median}, \code{d.hazard}, and \code{d.median} is a list; with
#' subgroups, one of them is a length-two list with a list element (per-cell
#' values within a group, as in \code{list(list(0.10, 0.08, 0.06), 0.05)}).
#' Otherwise a scalar \code{n} gives one group, and with subgroups a list is
#' read as one element per cell of that group. So with subgroups and a scalar
#' \code{n}, \code{e.hazard = list(0.10, 0.05)} means per-cell hazards of a
#' single group unless \code{alloc} is supplied, in which case it means
#' per-group hazards. In a two-group simulation each specification is either
#' shared by both groups (not a list) or a list of length two (control first),
#' and each group's element may be a per-cell list when there are subgroups.
#' Without subgroups, a length-two \code{n} requires at least one of the
#' survival and dropout specifications to be such a list.
#' The breakpoints \code{e.time} and \code{d.time} follow the same structure
#' (per group in a two-group simulation, per cell in a one-group simulation with
#' subgroups).
#'
#' When \code{n} is a vector of length greater than two together with a per-arm
#' survival list, the simulation is a multi-arm trial. Each arm is generated in
#' turn with the validated single-group kernel over a common accrual window, and
#' the arms are stacked into one data frame with a \code{group} column labeled 1
#' to \code{length(n)} in the order of \code{n}. Per-arm survival is supplied as
#' an \code{e.hazard} or \code{e.median} list with one element per arm, and
#' optional dropout as a shared value or a per-arm list through \code{d.hazard}
#' or \code{d.median}. The arms share the master \code{seed}, so the result is
#' reproducible. A multi-arm design is analyzed as a set of pairwise contrasts by
#' subsetting the output to the control arm and one other arm and calling
#' \code{\link{analysis_fast}} once per contrast, which
#' \code{\link{pairwise_fast}} does for every experimental arm. A multi-arm
#' trial with subgroups or with the illness-death model is generated in one
#' enrollment stream (see the section on that generation); the per-arm
#' specifications are then shared or lists with one element per arm, and the
#' element of an arm can be a per-cell list. The prevalence is shared by the
#' arms.
#'
#' The illness-death model (activated by \code{h01.*} or \code{h02.*}) also
#' accepts \code{prevalence} and \code{fixed.alloc}. The transition hazards
#' (\code{h01.*}, \code{h02.*}, \code{h12.*}, \code{h12.switch.*}),
#' \code{switch.prop}, and the dropout specification then follow the rules of
#' \code{e.hazard} with subgroups: in a two-group simulation each is shared or
#' a list with one element per group, and each group's element is shared or a
#' list with one element per subgroup cell, for example
#' \code{h01.hazard = list(list(0.10, 0.06), 0.05)}; with a scalar \code{n}
#' and no \code{alloc}, a list without list elements holds one element per
#' cell of a single group. All subjects share one accrual process and the
#' subgroup cells are assigned after accrual, so the subgroups enroll over the
#' same calendar in proportion to their prevalence. This gives a mixture of
#' illness-death models without generating the subgroups separately and
#' adjusting their accrual rates. With a single cell (for example
#' \code{prevalence = 1}) the data equal those without \code{prevalence}, with
#' the subgroup column added.
#'
#' @param nsim Number of simulated trials.
#' @param n Either a single total sample size (split by \code{alloc}), a
#'   length-two vector of per-group sample sizes, or, for a multi-arm trial, a
#'   vector of length greater than two giving the per-arm sample sizes (which
#'   requires a per-arm \code{e.hazard} or \code{e.median} list, or, with
#'   subgroups or the illness-death model, uses the generation in one
#'   enrollment stream). When \code{n} is a per-arm vector, \code{alloc} is
#'   ignored.
#' @param alloc A length-two allocation ratio (control, treatment), used when
#'   \code{n} is scalar. Supplying it explicitly requests a two-group
#'   simulation (see Details). The total is split in proportion to \code{alloc} and any rounding
#'   remainder goes to the group with the larger fractional share, so the two
#'   group sizes always add up to \code{n}.
#' @param a.time A numeric vector of accrual-interval breakpoints.
#' @param a.rate Absolute accrual rates (subjects per unit time), interpreted in
#'   one of two ways. With length \code{length(a.time) - 1} the accrual period is
#'   fully specified and the rates must accrue exactly \code{sum(n)} subjects (an
#'   inconsistent total is an error). With length \code{length(a.time)} the final
#'   rate applies to an open last interval whose end time is computed so the
#'   total is \code{sum(n)}. Supply exactly one of \code{a.rate} and \code{a.prop}.
#' @param a.prop Accrual proportions, one per accrual interval (length
#'   \code{length(a.time) - 1}), giving the fraction of subjects enrolled in each
#'   interval. Values are normalized to sum to one and distribute the fixed total
#'   \code{sum(n)}. Unlike \code{a.rate} this carries no rate, so the accrual
#'   period must be fully specified by \code{a.time}. Supply exactly one of
#'   \code{a.rate} and \code{a.prop}.
#' @param e.hazard Survival hazard(s). A scalar or vector (piecewise, with
#'   \code{e.time}) shared by all groups and cells, a two-element list for two
#'   groups, or, with subgroups, a per-cell list (for one group, or as an
#'   element of the two-element list). See Details for how the number of
#'   groups is determined.
#' @param e.median Survival median(s); an alternative to \code{e.hazard}.
#' @param e.time Survival breakpoints for piecewise hazards (last element
#'   \code{Inf}).
#' @param d.hazard Dropout hazard(s), same structure as \code{e.hazard}. See
#'   also \code{d.dist}.
#' @param d.median Dropout median(s); an alternative to \code{d.hazard}.
#' @param d.time Dropout breakpoints for piecewise hazards.
#' @param seed Optional integer seed for the \code{dqrng} generator. If
#'   \code{NULL} (default), the data are drawn from the current state of that
#'   generator, which \code{set.seed()} does not control: the state is
#'   initialized from R's random-number generator when \code{dqrng} is
#'   loaded, so repeated calls give different data, and processes forked from
#'   one R session (for example by \code{parallel::mclapply()}) start from the
#'   same state. Supply \code{seed} (and \code{stream} for parallel batches)
#'   for reproducible data.
#' @param stream Optional non-negative whole number selecting an independent
#'   \code{dqrng} random-number stream for the given \code{seed}; requires
#'   \code{seed}. A large simulation can be split into batches that are
#'   generated with the same \code{seed} and \code{stream = 1, 2, ...},
#'   sequentially or in parallel, and the result of each batch does not depend
#'   on how the batches are distributed. With the default Xoroshiro128++
#'   generator of \code{dqrng}, stream \code{k} starts \code{k} jumps of
#'   \eqn{2^{64}} draws ahead of the seeded state, so \code{stream = 0} gives
#'   the same numbers as no stream. See the section on batches.
#' @param prevalence Optional subgroup prevalence specification (numeric
#'   vector, list of vectors, array, or a named \code{control}/\code{treatment}
#'   list for group-specific prevalence), for the single-endpoint and the
#'   illness-death models.
#' @param fixed.alloc Logical; when \code{TRUE} subgroup sizes are
#'   deterministic rather than drawn. In a group of \code{n} subjects, each
#'   cell with probability \code{p} receives \code{floor(n * p)} subjects, and
#'   the remaining subjects are added one at a time to the cells in order,
#'   starting from the first cell.
#' @param h01.hazard Transition hazard(s) for the non-terminal (intermediate)
#'   event (state 0 to state 1) in the illness-death model. A scalar or vector
#'   for one group, or a two-element list for two groups. Supplying any of
#'   \code{h01.*} or \code{h02.*} activates the illness-death model with two
#'   correlated endpoints, and is mutually exclusive with \code{e.hazard} /
#'   \code{e.median}.
#' @param h01.median Median(s) for the intermediate event; an alternative to
#'   \code{h01.hazard}.
#' @param h01.time Breakpoints for a piecewise \code{h01.hazard} (last element
#'   \code{Inf}).
#' @param h02.hazard Transition hazard(s) for the terminal event without a prior
#'   intermediate event (state 0 to state 2). Same group and piecewise
#'   conventions as \code{h01.hazard}.
#' @param h02.median Median(s) for the direct terminal event; an alternative to
#'   \code{h02.hazard}.
#' @param h02.time Breakpoints for a piecewise \code{h02.hazard}.
#' @param h12.hazard Transition hazard(s) for the terminal event after an
#'   intermediate event (state 1 to state 2) for subjects who do not switch.
#'   Defaults to \code{h02.hazard}, which gives the maximal-independence model
#'   of Fleischer, Gaschler-Markefski, and Bluhmki (2009): with constant
#'   hazards and no switching, the time to the intermediate event and the time
#'   to the terminal event are independent exponential variables, and their
#'   Theorem 1 gives the correlation of the two endpoints (PFS and OS) as the
#'   ratio of their medians. A different constant \code{h12.hazard} gives their
#'   more general model. With a piecewise \code{h02.hazard} the clock-reset
#'   \code{h12} restarts the piecewise profile at the intermediate event.
#' @param h12.median Median(s) for the post-event terminal event; an alternative
#'   to \code{h12.hazard}.
#' @param h12.time Breakpoints for a piecewise \code{h12.hazard}, measured on
#'   the clock of \code{switch.clock} (by default from the intermediate
#'   event).
#' @param switch.prop Probability that a subject whose intermediate event is
#'   observed (on or before dropout) switches treatment at that event, a
#'   scalar or a two-element list (control, treatment).
#'   Defaults to zero (no switching); the treatment group is typically left at
#'   zero.
#' @param h12.switch.hazard Transition hazard(s) to the terminal event for
#'   subjects who switch. Required when a switch is possible
#'   (\code{switch.prop}, \code{h1s.*}, or \code{h0s.*}), unless
#'   \code{switch.aft.factor} is given for switches at or after the
#'   intermediate event.
#' @param h12.switch.median Median(s) for the post-switch terminal event; an
#'   alternative to \code{h12.switch.hazard}.
#' @param h12.switch.time Breakpoints for a piecewise \code{h12.switch.hazard},
#'   measured on the clock of \code{h12.switch.clock} (by default from the
#'   switch) after a switch at or after the intermediate event, and on the
#'   clock of \code{switch.clock} after an intermediate event that follows a
#'   switch before it.
#' @param switch.clock Clock of the post-event hazards (\code{h12.*},
#'   \code{h1s.*}, \code{h12.switch.*} after an intermediate event that
#'   follows a switch before it, and, with
#'   \code{h12.switch.clock = "same"}, \code{h12.switch.*} after the
#'   other switches): \code{"reset"} (default, the time since the
#'   intermediate event) or \code{"forward"} (the time since
#'   randomization, so that their breakpoints are also times since
#'   randomization). See the section on switching rules.
#' @param h1s.hazard Hazard(s) of switching after the intermediate event, for
#'   subjects who did not switch at it, on the clock of
#'   \code{switch.clock}. Same group, subgroup, and piecewise conventions as
#'   \code{h12.hazard}. Defaults to no switching after the intermediate
#'   event.
#' @param h1s.median Median(s) of the time to a switch after the intermediate
#'   event; an alternative to \code{h1s.hazard}.
#' @param h1s.time Breakpoints for a piecewise \code{h1s.hazard} (last element
#'   \code{Inf}).
#' @param h12.switch.clock Clock of \code{h12.switch.*} after a switch at or
#'   after the intermediate event: \code{"switch"} (default, the time since
#'   the switch) or \code{"same"} (the clock of \code{switch.clock}). The two
#'   give the same data for a switch at the intermediate event with
#'   \code{switch.clock = "reset"}.
#' @param switch.aft.factor Optional acceleration factor of an accelerated
#'   failure time effect of a switch at or after the intermediate event: the
#'   remaining time to the terminal event without switching is multiplied by
#'   it, as with the \code{aft.factor} argument of \code{\link{switch_fast}},
#'   so that a value above 1 prolongs survival. A single positive value or a
#'   two-element list (control, treatment). It replaces
#'   \code{h12.switch.*} and cannot be combined with \code{h0s.*}.
#' @param h0s.hazard Hazard(s) of switching before the intermediate event,
#'   measured from randomization. Same conventions as \code{h01.hazard}.
#'   Defaults to no switching before the intermediate event. A switch before
#'   the intermediate event requires \code{h12.switch.*}.
#' @param h0s.median Median(s) of the time to a switch before the
#'   intermediate event; an alternative to \code{h0s.hazard}.
#' @param h0s.time Breakpoints for a piecewise \code{h0s.hazard} (last element
#'   \code{Inf}).
#' @param h01.switch.hazard Hazard(s) of the intermediate event after a switch
#'   before it, measured from randomization. Defaults to \code{h01.hazard}.
#' @param h01.switch.median Median(s); an alternative to
#'   \code{h01.switch.hazard}.
#' @param h01.switch.time Breakpoints for a piecewise
#'   \code{h01.switch.hazard}.
#' @param h02.switch.hazard Hazard(s) of the terminal event without an
#'   intermediate event after a switch before the intermediate event,
#'   measured from randomization. Defaults to \code{h02.hazard}.
#' @param h02.switch.median Median(s); an alternative to
#'   \code{h02.switch.hazard}.
#' @param h02.switch.time Breakpoints for a piecewise
#'   \code{h02.switch.hazard}.
#' @param e1.censor.switch Logical; when \code{TRUE}, the first endpoint is
#'   censored at a switch before the intermediate event (for example
#'   progression-free survival censored at the start of a new therapy).
#'   Defaults to \code{FALSE}, under which the first endpoint is followed up
#'   to the intermediate or terminal event after such a switch.
#' @param d1.hazard Hazard(s) of a censoring of the first endpoint only in the
#'   illness-death model (for example the end of tumor assessments, which
#'   censors progression-free survival but not overall survival), measured
#'   from randomization and independent of everything else, as
#'   \code{dropout_pfs} of \code{DesignComplexSurvival::ms_model()}. Same
#'   group, subgroup, and piecewise conventions as \code{d.hazard}. It does
#'   not change the switching rules (a switch at the intermediate event
#'   requires the event to be on or before \code{dropout_time} only). When it
#'   is given the output has the column \code{e1_dropout_time}, and
#'   \code{e1_tte} is the minimum of the time of the first endpoint,
#'   \code{dropout_time}, and \code{e1_dropout_time}.
#' @param d1.median Median(s) of the censoring of the first endpoint only; an
#'   alternative to \code{d1.hazard}.
#' @param d1.time Breakpoints for a piecewise \code{d1.hazard} (last element
#'   \code{Inf}).
#' @param switch.start Calendar time (time since the start of accrual) before
#'   which nobody switches treatment after the intermediate event, for
#'   example when switching is allowed only after an interim analysis, as
#'   \code{switch_start} of \code{DesignComplexSurvival::ms_scenario()}. A
#'   subject enrolled at time \eqn{e} can switch from the follow-up time
#'   \eqn{o = \max(s - e, 0)} on, where \eqn{s} is \code{switch.start}: an
#'   intermediate event before \eqn{o} does not lead to a switch at it
#'   (\code{switch.prop}), and the switching hazard \code{h1s.*} after it
#'   starts at \eqn{o}. A single
#'   non-negative value shared by all groups; the default 0 means that
#'   switching is possible from randomization. It cannot be combined with
#'   switching before the intermediate event (\code{h0s.*}).
#' @param e.dist Distribution of the survival time of the single endpoint:
#'   \code{"exponential"} (default; piecewise exponential with
#'   \code{e.hazard} or \code{e.median}), \code{"weibull"},
#'   \code{"lognormal"}, or \code{"loglogistic"} (with \code{e.shape} and
#'   \code{e.scale}; see Details). A single value shared by all groups.
#' @param e.shape,e.scale Shape and scale of the distribution given by
#'   \code{e.dist} (see Details), with the structure of \code{e.hazard}:
#'   shared, a list with one element per group, or per subgroup cell.
#' @param e.fun A function that returns the survival times of all subjects of
#'   all simulated trials at once, for a single endpoint. It is called once as
#'   \code{e.fun(group = , subgroup = , n = )}, where \code{group} is the group
#'   of every row of the output (1 to the number of groups), \code{subgroup}
#'   is the subgroup cell of every row (cells numbered as the per-cell lists
#'   of \code{e.hazard}; \code{NULL} without subgroups), and \code{n} is the
#'   number of rows, and it must return \code{n} non-negative times
#'   (\code{Inf} is allowed). The other columns are those of the same call
#'   with \code{e.hazard = 1}. A function that draws random numbers uses R's
#'   generator, so \code{set.seed()} is needed for reproducible times.
#'   Cannot be combined with \code{e.hazard}, \code{e.median},
#'   \code{e.time}, \code{e.dist}, \code{e.shape}, and \code{e.scale}.
#' @param adaptable Logical; when \code{TRUE} the data are generated in one
#'   enrollment stream per simulated trial, from random numbers of each
#'   simulated trial and patient (see the section on that generation), for
#'   data that are to be modified after an interim analysis by
#'   \code{\link{adapt_fast}}. The output then has the attribute
#'   \code{"generator"} with the seed and the arguments of the call. Defaults
#'   to \code{FALSE}, which keeps the generation of the other paths.
#' @param alloc.method Allocation to the groups in the generation in one
#'   enrollment stream: \code{"permuted"} (default; the group sizes are fixed
#'   and given to the patients in the order of a random key of each patient,
#'   a random order in every simulated trial) or \code{"simple"}
#'   (simple randomization with probabilities proportional to the group
#'   sizes, so that the group sizes vary between the simulated trials).
#' @param d.dist Distribution of the dropout time: \code{"exponential"}
#'   (default; piecewise exponential with \code{d.hazard} or
#'   \code{d.median}), \code{"weibull"}, \code{"lognormal"}, or
#'   \code{"loglogistic"} (with \code{d.shape} and \code{d.scale}, as the
#'   distributions of \code{e.dist}; see Details). A single value shared by
#'   all groups. \code{\link{dropout_fast}} gives these arguments from the
#'   proportions of dropout at given times.
#' @param d.shape,d.scale Shape and scale of the distribution given by
#'   \code{d.dist}, with the structure of \code{d.hazard}: shared, a list
#'   with one element per group, or per subgroup cell.
#' @param gumbel.theta Optional parameter \eqn{\theta \ge 1} of a Gumbel
#'   copula of the latent times of the illness-death model (see the section
#'   on the Gumbel copula), with the structure of \code{switch.prop}: shared,
#'   a list with one element per group, or per subgroup cell. With it,
#'   \code{h01.*} and \code{h02.*} are the marginal hazards of the latent
#'   times, and \code{h12.*} and the switching rules cannot be given.
#'   \code{\link{pfsos_fast}} with \code{model = "gumbel"} gives
#'   \code{h01.hazard}, \code{h02.hazard}, and \code{gumbel.theta} from the
#'   medians of PFS and OS and Kendall's tau.
#'
#' @section Gumbel copula of the latent times:
#' In the illness-death model the latent time \eqn{T_{01}} of the
#' intermediate event and the latent time \eqn{T_{02}} of the terminal event
#' are independent, and after the intermediate event the terminal event
#' follows \code{h12.*}. With \code{gumbel.theta} they are instead dependent,
#' with the joint survival function
#' \deqn{P(T_{01} > s, T_{02} > t) = \exp[-\{H_{01}(s)^\theta + H_{02}(t)^\theta\}^{1/\theta}],}
#' where \eqn{H_{01}} and \eqn{H_{02}} are the cumulative hazards of
#' \code{h01.*} and \code{h02.*} (piecewise exponential), the marginal
#' hazards of the latent times. This is the Gumbel-Hougaard copula (Hougaard
#' 1986; Nelsen 2006, family 4.2.4 of Table 4.1), under which Kendall's tau
#' of the latent times is \eqn{1 - 1/\theta} (Nelsen 2006, Example 5.4).
#' The first endpoint (for example PFS) is
#' \eqn{\min(T_{01}, T_{02})}, the terminal endpoint (for example OS) is
#' \eqn{T_{02}} whether or not the intermediate event occurs, and the
#' intermediate event occurs when \eqn{T_{01} < T_{02}}, so that PFS is never
#' longer than OS. With \eqn{\theta = 1} the latent times are independent and
#' the data equal those of the model without \code{gumbel.theta} and without
#' \code{h12.*} (\eqn{h_{12} = h_{02}}) in distribution, and the first
#' endpoint, the intermediate event, and the terminal event of the subjects
#' without an intermediate event are the same numbers. A larger \eqn{\theta}
#' gives a stronger dependence. With constant hazards, PFS is exponential
#' with hazard \eqn{(h_{01}^\theta + h_{02}^\theta)^{1/\theta}}, and
#' Kendall's tau of PFS and OS is \eqn{1 - (1 - r^\theta)/\theta}, where
#' \eqn{r} is the ratio of the medians of PFS and OS.
#'
#' The times are made by the mixture construction of Marshall and Olkin
#' (1988, Section 5 and Example 4.1) from \eqn{V}, a positive stable variable
#' with the Laplace transform \eqn{\exp(-s^{1/\theta})} (the frailty of
#' Hougaard 1986): \eqn{H_{01}(T_{01}) = (E_1/V)^{1/\theta}} and
#' \eqn{H_{02}(T_{02}) = (E_2/V)^{1/\theta}}, where \eqn{E_1} and \eqn{E_2}
#' are the unit exponential variables of the latent times without the copula.
#' \eqn{V} is made by the representation of Kanter (1975, Corollary 4.1; see
#' also Chambers, Mallows and Stuck 1976, equation 2.2) from the uniform
#' variable of the switch at the intermediate event and the unit exponential
#' variable of the time after it, which are drawn for every subject. So the call draws
#' the same random numbers as the call without \code{gumbel.theta}, and the
#' accrual, the groups, the subgroups, and the dropout are the same. The
#' copula cannot be combined with \code{h12.*} and the switching rules, and
#' can be combined with the dropout (\code{d.*} and \code{d.dist}),
#' \code{d1.*}, subgroups, more than two groups, \code{adaptable = TRUE}, and
#' \code{\link{adapt_fast}}.
#'
#' @section Switching rules in the illness-death model:
#' A subject can switch treatment before, at, or after the intermediate
#' event. A switch before the intermediate event occurs with hazard
#' \code{h0s.*} (time since randomization) when it comes before the
#' intermediate event, the terminal event, and dropout. After it, the
#' intermediate and terminal events follow \code{h01.switch.*} and
#' \code{h02.switch.*} (time since randomization, given survival to the
#' switch), and the terminal event after an intermediate event follows
#' \code{h12.switch.*} on the clock of \code{switch.clock}. At an
#' intermediate event observed before dropout, a subject switches with
#' probability \code{switch.prop}. After the intermediate event, a subject
#' who did not switch at it switches with hazard \code{h1s.*} when the
#' switch comes before the terminal event (hazard \code{h12.*}) and before
#' dropout. After a switch at or after the intermediate event, the terminal
#' event follows \code{h12.switch.*} on the clock of
#' \code{h12.switch.clock}, given survival to the switch on that clock, or,
#' with \code{switch.aft.factor}, the remaining time without switching
#' multiplied by the factor.
#'
#' With \code{switch.clock = "reset"} the post-event hazards are functions of
#' the time since the intermediate event (a semi-Markov model); with
#' \code{"forward"} they are functions of the time since randomization (a
#' Markov model when the post-switch hazard is on the same clock). The two
#' clocks give the same model when the post-event hazards are constant.
#' Competing events are generated as independent latent times, and a time
#' after a switch, or after the intermediate event on the forward clock, by
#' the inverse of the cumulative hazard given survival to that time (Bender,
#' Augustin, and Blettner, 2005). The rules follow the multistate model of
#' the DesignComplexSurvival package
#' (\url{https://CRAN.R-project.org/package=DesignComplexSurvival}),
#' and the script
#' \code{validation/validate_switching.R} of the installed package compares
#' the simulated data with its analytic values.
#'
#' With \code{switch.start}, switching after the intermediate event is
#' possible only from that calendar time on (the rule of
#' \code{switch_start} of DesignComplexSurvival): a subject enrolled at time
#' \eqn{e} whose intermediate event comes before the follow-up time
#' \eqn{o = \max(s - e, 0)}, where \eqn{s} is \code{switch.start}, does not
#' switch at it, and can switch with hazard \code{h1s.*} from \eqn{o} on,
#' given no switch before (on the clock of \code{switch.clock}, whose value at \eqn{o} is
#' \eqn{o - t_1} for an intermediate event at \eqn{t_1} with the reset
#' clock and \eqn{o} with the forward clock). The censoring of the first
#' endpoint only (\code{d1.*}) does not change these rules.
#'
#' The columns \code{switched} and \code{switch_time} record all three kinds
#' of switch: \code{switch_time} is before \code{e1_surv_time} for a switch
#' before the intermediate event, equal to it for a switch at the
#' intermediate event, and after it for a switch after the intermediate
#' event. \code{e1_surv_time} is always the time of leaving the event-free
#' states; with \code{e1.censor.switch = TRUE} only the observed columns of
#' the first endpoint (\code{e1_tte}, \code{e1_event}, and
#' \code{e1_calendar_time}) are censored at a switch before the intermediate
#' event. The random numbers of these rules are drawn after the others and
#' only in the groups (and subgroup cells) that use them, so the data of a
#' call without them are unchanged.
#'
#' @section Generation in one enrollment stream:
#' With \code{adaptable = TRUE}, and for more than two groups with subgroups or
#' the illness-death model, every simulated trial is generated as one stream
#' of \code{sum(n)} patients in the order of enrollment, who are then
#' allocated to the groups. The \eqn{k}-th patient (\eqn{k = 1, 2, \ldots})
#' is enrolled at \eqn{A^{-1}(k - 1 + u_k)}, where \eqn{A} is the expected
#' cumulative number enrolled given by \code{a.time} and \code{a.rate} (or
#' \code{a.prop}) and \eqn{u_k} is uniform, so that the accrual follows the
#' same expected curve as in the other paths. The groups are allocated by
#' \code{alloc.method}, and the subgroup cells are drawn from the prevalence
#' or, with \code{fixed.alloc}, given in fixed numbers within each group.
#' Fixed numbers (the group sizes with \code{alloc.method = "permuted"}, and
#' the subgroup counts with \code{fixed.alloc}) are given in the order of a
#' random key of each patient: the \code{n[1]} patients with the smallest keys
#' form the first group, the next \code{n[2]} the second, and so on, so that a
#' group size larger by one changes the group of at most one of the other
#' patients. The rows of a simulated trial are in the order of the groups and,
#' within a group, of enrollment.
#'
#' The random numbers do not come from the \code{dqrng} stream of the
#' session: every simulated trial has a generator of its own (Xoroshiro128++,
#' the default generator of \code{dqrng}), whose state is made from
#' \code{seed}, \code{stream}, and the number of the simulated trial by
#' splitmix64, so that a simulated trial gets the same data whatever the
#' value of \code{nsim}. Every patient receives the same number of random
#' numbers, used in a fixed order whatever the rules that use them, so that
#' the patient in a given place of the enrollment order gets the same random
#' numbers when the sample size, the allocation, or the rules change (common
#' random numbers); with accrual rates (\code{a.rate}) the entry times of the
#' first patients do not depend on the total either. Without \code{seed} the
#' seed is taken from the current state of the \code{dqrng} generator. The
#' data are therefore not the same as those of the other paths for the same
#' \code{seed}. They follow the same model, except that the entry times are
#' spread evenly along the expected accrual curve (one patient in each unit
#' of the expected cumulative number) instead of independently within each
#' accrual interval, so that the number enrolled by a calendar time varies
#' less.
#'
#' @section Batches and parallel execution:
#' The output has \code{nsim * sum(n)} rows, so memory rather than time limits
#' the number of simulated trials in one call. A large study can be run in
#' batches: each batch is generated with the same \code{seed} and its own
#' \code{stream}, analyzed with \code{\link{analysis_fast}}, and only the
#' analysis results are kept. Because each stream is an independent sequence of
#' the \code{dqrng} generator, the data of batch \code{b} are the same whether
#' the batches are run one after another or distributed over parallel workers
#' (for example with \code{parallel::mclapply()} or the future framework), and
#' whatever the number of workers. The simulation identifiers start at 1 in
#' every batch, so they are renumbered before the batch results are combined.
#' Functions that draw further random numbers, such as \code{\link{switch_fast}},
#' continue the same stream within a batch. The max-combo p-values of
#' \code{\link{analysis_fast}} with four or more weights (or a two-sided test)
#' are computed with R's own random-number generator, so a batch should also
#' call \code{set.seed()} before the analysis for p-values that are identical
#' across runs.
#'
#' @return A \code{data.frame} with \code{nsim * sum(n)} rows. The columns are
#'   \code{sim}, \code{group}, any subgroup columns, \code{accrual_time},
#'   \code{surv_time}, \code{dropout_time}, \code{tte}, \code{event}, and
#'   \code{calendar_time}.
#'   In the illness-death model the columns are instead \code{sim},
#'   \code{group}, any subgroup columns, \code{accrual_time},
#'   \code{e1_surv_time},
#'   \code{e2_surv_time}, \code{dropout_time}, \code{e1_tte}, \code{e1_event},
#'   \code{e2_tte}, \code{e2_event}, \code{e1_calendar_time},
#'   \code{e2_calendar_time}, \code{intermediate}, \code{switched}, and
#'   \code{switch_time}, where \code{e1} is the first (state-0 exit) endpoint
#'   and \code{e2} is the terminal endpoint. In oncology \code{e1} is
#'   progression-free survival, \code{e2} is overall survival, and
#'   \code{intermediate} flags progression. The column \code{intermediate}
#'   describes the latent process (an intermediate event before the terminal
#'   event, \code{e1_surv_time < e2_surv_time}), also when it would occur
#'   after dropout; the observed intermediate event is \code{intermediate == 1}
#'   with \code{e1_event == 1}. With \code{switch.prop} only, a switch
#'   (\code{switched == 1}, at \code{switch_time}, the intermediate-event
#'   time) occurs only at an observed intermediate event; with \code{h1s.*}
#'   or \code{h0s.*}, \code{switch_time} can also be after or before it (see
#'   the section on switching rules). With \code{d1.*} the column
#'   \code{e1_dropout_time} follows \code{dropout_time}. With
#'   \code{adaptable = TRUE} the data frame has the attribute
#'   \code{"generator"}, a list with the \code{seed} and \code{stream} that
#'   were used, the group sizes \code{n}, and the arguments \code{args} of the
#'   call, from which \code{\link{adapt_fast}} generates the data again; with
#'   \code{e.fun} the list also has \code{e.fun = TRUE}, and the data cannot be
#'   changed by \code{adapt_fast()}.
#'
#' @examples
#' # Batches from independent random-number streams: the simulations of each
#' # batch are renumbered before the analysis results are combined.
#' run_batch <- function(b, nsim = 20) {
#'   d <- simdata_fast(nsim = nsim, n = c(100, 100), a.time = c(0, 12),
#'                     a.rate = 200 / 12, e.median = list(12, 16),
#'                     seed = 2026, stream = b)
#'   r <- analysis_fast(d, control = 1, event.looks = 120)
#'   r$sim <- r$sim + (b - 1) * nsim
#'   r
#' }
#' res <- do.call(rbind, lapply(1:3, run_batch))
#' range(res$sim)
#'
#' # One-group simulation, simple exponential, no dropout
#' df1 <- simdata_fast(
#'   nsim     = 100,
#'   n        = 50,
#'   a.time   = c(0, 12),
#'   a.rate   = 50 / 12,
#'   e.median = 18,
#'   seed     = 1
#' )
#' head(df1)
#'
#' # Accrual rate with the final interval computed from the total: 20 per unit
#' # time for the first 12 units, then 30 per unit time until 500 are enrolled
#' df1b <- simdata_fast(
#'   nsim     = 100,
#'   n        = 500,
#'   a.time   = c(0, 12),
#'   a.rate   = c(20, 30),
#'   e.median = 18,
#'   seed     = 1
#' )
#' head(df1b)
#'
#' # Accrual by proportion: 30% enrolled in [0, 6], 70% in [6, 12]
#' df1c <- simdata_fast(
#'   nsim     = 100,
#'   n        = 50,
#'   a.time   = c(0, 6, 12),
#'   a.prop   = c(0.3, 0.7),
#'   e.median = 18,
#'   seed     = 1
#' )
#' head(df1c)
#'
#' # Two-group simulation, simple exponential, with dropout
#' df2 <- simdata_fast(
#'   nsim     = 100,
#'   n        = c(60, 60),
#'   a.time   = c(0, 6, 12),
#'   a.rate   = c(8, 12),
#'   e.median = list(18, 24),
#'   d.hazard = list(0.01, 0.01),
#'   seed     = 2
#' )
#' head(df2)
#'
#' # One factor with three levels: single subgroup column
#' df3 <- simdata_fast(
#'   nsim       = 100,
#'   n          = c(150, 150),
#'   a.time     = c(0, 12),
#'   a.rate     = 300 / 12,
#'   e.hazard   = list(list(0.10, 0.08, 0.06), 0.05),
#'   prevalence = c(0.5, 0.3, 0.2),
#'   seed       = 3
#' )
#' head(df3)
#'
#' # The same trial specified by the total sample size and the allocation ratio
#' df3b <- simdata_fast(
#'   nsim       = 100,
#'   n          = 300,
#'   alloc      = c(1, 1),
#'   a.time     = c(0, 12),
#'   a.rate     = 300 / 12,
#'   e.hazard   = list(list(0.10, 0.08, 0.06), 0.05),
#'   prevalence = c(0.5, 0.3, 0.2),
#'   seed       = 3
#' )
#' identical(df3, df3b)
#'
#' # Two independent factors (2 x 2): columns subgroup1 and subgroup2.
#' # Four cells in column-major order: (1,1), (2,1), (1,2), (2,2).
#' df4 <- simdata_fast(
#'   nsim       = 100,
#'   n          = 200,
#'   a.time     = c(0, 12),
#'   a.rate     = 200 / 12,
#'   e.hazard   = list(0.10, 0.08, 0.07, 0.05),
#'   prevalence = list(c(0.5, 0.5), c(0.6, 0.4)),
#'   seed       = 4
#' )
#' head(df4)
#'
#' # Two correlated factors via a joint-distribution array (2 x 2)
#' df5 <- simdata_fast(
#'   nsim       = 100,
#'   n          = 200,
#'   a.time     = c(0, 12),
#'   a.rate     = 200 / 12,
#'   e.hazard   = 0.08,
#'   prevalence = array(c(0.40, 0.10, 0.15, 0.35), dim = c(2, 2)),
#'   seed       = 5
#' )
#' head(df5)
#'
#' # Two correlated endpoints, no switching (the maximal-independence model of
#' # Fleischer et al., 2009, because h12 defaults to h02). In oncology e1 is PFS
#' # and e2 is OS; here the
#' # control has faster intermediate events and faster direct terminal events.
#' dfid <- simdata_fast(
#'   nsim       = 100,
#'   n          = c(150, 150),
#'   a.time     = c(0, 12),
#'   a.rate     = 300 / 12,
#'   h01.median = list(8, 12),
#'   h02.median = list(24, 30),
#'   seed       = 6
#' )
#' head(dfid)
#'
#' # With treatment switching: 40 percent of control subjects who reach the
#' # intermediate event switch and then follow a more favorable post-event hazard
#' dfsw <- simdata_fast(
#'   nsim              = 100,
#'   n                 = c(150, 150),
#'   a.time            = c(0, 12),
#'   a.rate            = 300 / 12,
#'   h01.median        = list(8, 12),
#'   h02.median        = list(24, 30),
#'   switch.prop       = list(0.4, 0),
#'   h12.switch.median = list(36, 36),
#'   seed              = 7
#' )
#' head(dfsw)
#'
#' # Switching rules: control subjects also switch after the intermediate
#' # event with hazard 0.03 and before it with hazard 0.01, and the first
#' # endpoint is censored at a switch before the intermediate event. The sign
#' # of switch_time - e1_surv_time gives the kind of switch.
#' dfr <- simdata_fast(
#'   nsim              = 20,
#'   n                 = c(150, 150),
#'   a.time            = c(0, 12),
#'   a.rate            = 300 / 12,
#'   h01.median        = list(8, 12),
#'   h02.median        = list(24, 30),
#'   switch.prop       = list(0.4, 0),
#'   h12.switch.median = list(36, 36),
#'   h1s.hazard        = list(0.03, 0),
#'   h0s.hazard        = list(0.01, 0),
#'   e1.censor.switch  = TRUE,
#'   seed              = 9
#' )
#' table(dfr$group, sign(dfr$switch_time - dfr$e1_surv_time),
#'       useNA = "ifany")
#'
#' # Illness-death model with two subgroups (prevalence 0.4 and 0.6): the
#' # treatment effect on progression is larger in subgroup 2.
#' dfsg <- simdata_fast(
#'   nsim       = 100,
#'   n          = c(150, 150),
#'   a.time     = c(0, 12),
#'   a.rate     = 300 / 12,
#'   h01.median = list(8, list(10, 14)),
#'   h02.median = list(24, 30),
#'   prevalence = c(0.4, 0.6),
#'   seed       = 8
#' )
#' table(dfsg$group, dfsg$subgroup) / 100
#'
#' # PFS and OS from a Gumbel copula with medians of 6 and 18 months and a
#' # Kendall's tau of 0.6 (pfsos_fast() gives h01.hazard, h02.hazard, and
#' # gumbel.theta)
#' gb <- pfsos_fast(median.pfs = 6, median.os = 18, model = "gumbel", tau = 0.6)
#' dfgb <- do.call(simdata_fast, c(list(nsim = 20, n = c(150, 150),
#'                                      a.time = c(0, 12), a.rate = 300 / 12,
#'                                      seed = 15), gb))
#' c(median(dfgb$e1_surv_time), median(dfgb$e2_surv_time))
#'
#' # Three-arm trial (one control and two treatment arms) analyzed as pairwise
#' # contrasts against the shared control.
#' dfk <- simdata_fast(
#'   nsim     = 100,
#'   n        = c(120, 120, 120),
#'   a.time   = c(0, 12),
#'   a.rate   = 360 / 12,
#'   e.median = list(12, 16, 20),
#'   seed     = 8
#' )
#' # Control arm (group 1) versus treatment arm 2, one-sided log-rank at month 24.
#' sub12 <- dfk[dfk$group %in% c(1, 2), ]
#' res12 <- analysis_fast(sub12, control = 1, time.looks = 24, side = 1)
#' head(res12)
#'
#' # Censoring of PFS only (the end of tumor assessments) and switching in the
#' # control group that is possible only from month 15
#' dfd1 <- simdata_fast(
#'   nsim              = 20,
#'   n                 = c(150, 150),
#'   a.time            = c(0, 12),
#'   a.rate            = 300 / 12,
#'   h01.median        = list(8, 12),
#'   h02.median        = list(24, 30),
#'   switch.prop       = list(0.4, 0),
#'   h1s.hazard        = list(0.03, 0),
#'   h12.switch.median = list(36, 36),
#'   d1.hazard         = 0.01,
#'   switch.start      = 15,
#'   seed              = 10
#' )
#' summary(dfd1$switch_time[dfd1$switched == 1])
#'
#' # Weibull survival times with a decreasing hazard (shape below 1)
#' dfw <- simdata_fast(nsim = 20, n = c(100, 100), a.time = c(0, 12),
#'                     a.rate = 200 / 12, e.dist = "weibull", e.shape = 0.8,
#'                     e.scale = list(15, 20), seed = 11)
#' tapply(dfw$surv_time, dfw$group, median)
#'
#' # Weibull dropout with 5 percent of dropout by month 12 and 15 percent by
#' # month 24 (dropout_fast() gives d.dist, d.shape, and d.scale)
#' dw <- dropout_fast(time = c(12, 24), prob = c(0.05, 0.15))
#' dfdw <- do.call(simdata_fast, c(list(nsim = 20, n = c(100, 100),
#'                                      a.time = c(0, 12), a.rate = 200 / 12,
#'                                      e.median = list(12, 16), seed = 14),
#'                                 dw))
#' mean(dfdw$dropout_time <= 12)
#'
#' # Survival times from a function of the user (a cure fraction of 20 percent
#' # in group 2)
#' set.seed(12)
#' cure <- function(group, subgroup, n) {
#'   t <- stats::rexp(n, log(2) / 12)
#'   t[group == 2 & stats::runif(n) < 0.2] <- Inf
#'   t
#' }
#' dff <- simdata_fast(nsim = 20, n = c(100, 100), a.time = c(0, 12),
#'                     a.rate = 200 / 12, e.fun = cure, seed = 12)
#' tapply(is.infinite(dff$surv_time), dff$group, mean)
#'
#' # Three arms with the illness-death model and two subgroups, generated in
#' # one enrollment stream per trial
#' dfk3 <- simdata_fast(
#'   nsim       = 20,
#'   n          = c(100, 100, 100),
#'   a.time     = c(0, 12),
#'   a.rate     = 300 / 12,
#'   h01.median = list(8, 10, list(10, 14)),
#'   h02.median = 30,
#'   prevalence = c(0.4, 0.6),
#'   seed       = 13
#' )
#' table(dfk3$group, dfk3$subgroup) / 20
#'
#' @references
#' Bender, R., Augustin, T., & Blettner, M. (2005). Generating survival times
#' to simulate Cox proportional hazards models. \emph{Statistics in Medicine},
#' \emph{24}(11), 1713-1723.
#'
#' Chambers, J. M., Mallows, C. L., & Stuck, B. W. (1976). A method for
#' simulating stable random variables. \emph{Journal of the American
#' Statistical Association}, \emph{71}(354), 340-344.
#'
#' Fleischer, F., Gaschler-Markefski, B., & Bluhmki, E. (2009). A statistical
#' model for the dependence between progression-free survival and overall
#' survival. \emph{Statistics in Medicine}, \emph{28}(21), 2669-2686.
#'
#' Hougaard, P. (1986). A class of multivariate failure time distributions.
#' \emph{Biometrika}, \emph{73}(3), 671-678.
#'
#' Kanter, M. (1975). Stable densities under change of scale and total
#' variation inequalities. \emph{The Annals of Probability}, \emph{3}(4),
#' 697-707.
#'
#' Marshall, A. W., & Olkin, I. (1988). Families of multivariate
#' distributions. \emph{Journal of the American Statistical Association},
#' \emph{83}(403), 834-841.
#'
#' Nelsen, R. B. (2006). \emph{An Introduction to Copulas} (2nd ed.).
#' Springer, New York.
#'
#' @seealso \code{\link{analysis_fast}}, \code{\link{cutoff_fast}},
#'   \code{\link{switch_fast}}, \code{\link{pairwise_fast}},
#'   \code{\link{dropout_fast}}
#'
#' @export
simdata_fast <- function(nsim       = 1000,
                         n,
                         alloc      = c(1, 1),
                         a.time,
                         a.rate     = NULL,
                         a.prop     = NULL,
                         e.hazard   = NULL,
                         e.median   = NULL,
                         e.time     = NULL,
                         d.hazard   = NULL,
                         d.median   = NULL,
                         d.time     = NULL,
                         seed       = NULL,
                         prevalence = NULL,
                         fixed.alloc = FALSE,
                         h01.hazard   = NULL,
                         h01.median   = NULL,
                         h01.time     = NULL,
                         h02.hazard   = NULL,
                         h02.median   = NULL,
                         h02.time     = NULL,
                         h12.hazard   = NULL,
                         h12.median   = NULL,
                         h12.time     = NULL,
                         switch.prop  = NULL,
                         h12.switch.hazard = NULL,
                         h12.switch.median = NULL,
                         h12.switch.time   = NULL,
                         switch.clock = "reset",
                         stream     = NULL,
                         h1s.hazard = NULL,
                         h1s.median = NULL,
                         h1s.time   = NULL,
                         h12.switch.clock  = "switch",
                         switch.aft.factor = NULL,
                         h0s.hazard = NULL,
                         h0s.median = NULL,
                         h0s.time   = NULL,
                         h01.switch.hazard = NULL,
                         h01.switch.median = NULL,
                         h01.switch.time   = NULL,
                         h02.switch.hazard = NULL,
                         h02.switch.median = NULL,
                         h02.switch.time   = NULL,
                         e1.censor.switch  = FALSE,
                         d1.hazard  = NULL,
                         d1.median  = NULL,
                         d1.time    = NULL,
                         switch.start = 0,
                         e.dist     = "exponential",
                         e.shape    = NULL,
                         e.scale    = NULL,
                         e.fun      = NULL,
                         adaptable  = FALSE,
                         alloc.method = "permuted",
                         d.dist     = "exponential",
                         d.shape    = NULL,
                         d.scale    = NULL,
                         gumbel.theta = NULL) {

  if (missing(n) || !is.numeric(n) || length(n) < 1L || anyNA(n) ||
      any(!is.finite(n)) || any(n < 1) || any(abs(n - round(n)) > 1e-8)) {
    stop("'n' must contain positive whole numbers")
  }
  # A value within the tolerance of a whole number, such as 90 * 0.7 =
  # 62.99999999999999, is rounded here, so that every path below works with the
  # whole number rather than truncating it.
  n <- round(n)
  if (!is.null(stream)) {
    if (is.null(seed)) stop("'stream' requires 'seed'")
    if (length(stream) != 1L || !is.finite(stream) || stream < 0 ||
        stream > .Machine$integer.max ||
        abs(stream - round(stream)) > 1e-8) {
      stop("'stream' must be a single non-negative whole number")
    }
    # dqrng would truncate a value such as 100 * 0.29 to the integer below.
    stream <- round(stream)
  }
  # Arguments added in 2.1.0
  if (!is.numeric(switch.start) || length(switch.start) != 1L ||
      !is.finite(switch.start) || switch.start < 0) {
    stop("'switch.start' must be a single non-negative number")
  }
  if (!is.logical(adaptable) || length(adaptable) != 1L || is.na(adaptable)) {
    stop("'adaptable' must be TRUE or FALSE")
  }
  if (!is.character(alloc.method) || length(alloc.method) != 1L ||
      !alloc.method %in% c("permuted", "simple")) {
    stop("'alloc.method' must be \"permuted\" or \"simple\"")
  }
  if (!is.character(e.dist) || length(e.dist) != 1L ||
      !e.dist %in% c("exponential", "weibull", "lognormal", "loglogistic")) {
    stop("'e.dist' must be \"exponential\", \"weibull\", \"lognormal\", ",
         "or \"loglogistic\"")
  }
  # The distribution of the dropout (d.dist, added in 2.1.0) is checked here
  # for every path.
  d_dist_code <- dropout_dist_code(d.dist, d.shape, d.scale, d.hazard,
                                   d.median, d.time)
  idm <- !is.null(h01.hazard) || !is.null(h01.median) ||
    !is.null(h02.hazard) || !is.null(h02.median)
  # The Gumbel copula (gumbel.theta, added in 2.1.0) joins the latent times
  # of the illness-death model.
  if (!idm && !is.null(gumbel.theta)) {
    stop("'gumbel.theta' is used only with the illness-death model ",
         "('h01.*' / 'h02.*')")
  }
  if (!is.null(seed)) dqrng::dqset.seed(seed, stream = stream)

  # A survival function of the user (e.fun) replaces the survival times of a
  # single-endpoint simulation with hazard 1, so that the accrual, the groups,
  # the subgroups, and the dropout are those of that simulation.
  if (!is.null(e.fun)) {
    if (!is.function(e.fun)) stop("'e.fun' must be a function")
    if (idm) {
      stop("'e.fun' is used with a single endpoint, not with the ",
           "illness-death model ('h01.*' / 'h02.*')")
    }
    if (!is.null(e.hazard) || !is.null(e.median) || !is.null(e.time) ||
        !is.null(e.shape) || !is.null(e.scale) ||
        !identical(e.dist, "exponential")) {
      stop("'e.fun' replaces 'e.hazard', 'e.median', 'e.time', 'e.dist', ",
           "'e.shape', and 'e.scale'; do not combine it with them")
    }
    args <- list(nsim = nsim, n = n, a.time = a.time, a.rate = a.rate,
                 a.prop = a.prop,
                 e.hazard = if (length(n) >= 2L) as.list(rep(1, length(n))) else 1,
                 d.hazard = d.hazard, d.median = d.median, d.time = d.time,
                 seed = seed, stream = stream, prevalence = prevalence,
                 fixed.alloc = fixed.alloc, adaptable = adaptable,
                 alloc.method = alloc.method, d.dist = d.dist,
                 d.shape = d.shape, d.scale = d.scale)
    if (!missing(alloc)) args$alloc <- alloc
    out <- simdata_fast_efun(do.call(simdata_fast, args), e.fun, prevalence)
    # adapt_fast() cannot generate the survival times of e.fun again.
    if (!is.null(attr(out, "generator"))) {
      attr(out, "generator")$e.fun <- TRUE
    }
    return(out)
  }

  # The generation in one enrollment stream per simulated trial
  # (simdata_core_trial()), for data that can be modified after an interim
  # analysis (adaptable = TRUE) and for more than two groups with the
  # illness-death model or subgroups. Every other call takes the paths of
  # 2.0.0 below, which are unchanged.
  if (adaptable || (length(n) > 2L && (idm || !is.null(prevalence)))) {
    return(simdata_fast_trial(
      nsim = nsim, n = n, alloc = alloc, alloc_given = !missing(alloc),
      a.time = a.time, a.rate = a.rate, a.prop = a.prop,
      e.hazard = e.hazard, e.median = e.median, e.time = e.time,
      e.dist = e.dist, e.shape = e.shape, e.scale = e.scale,
      d.hazard = d.hazard, d.median = d.median, d.time = d.time,
      seed = seed, stream = stream,
      prevalence = prevalence, fixed.alloc = fixed.alloc,
      h01.hazard = h01.hazard, h01.median = h01.median, h01.time = h01.time,
      h02.hazard = h02.hazard, h02.median = h02.median, h02.time = h02.time,
      h12.hazard = h12.hazard, h12.median = h12.median, h12.time = h12.time,
      switch.prop = switch.prop,
      h12.switch.hazard = h12.switch.hazard,
      h12.switch.median = h12.switch.median,
      h12.switch.time = h12.switch.time,
      switch.clock = switch.clock,
      h1s.hazard = h1s.hazard, h1s.median = h1s.median, h1s.time = h1s.time,
      h12.switch.clock = h12.switch.clock,
      switch.aft.factor = switch.aft.factor,
      h0s.hazard = h0s.hazard, h0s.median = h0s.median, h0s.time = h0s.time,
      h01.switch.hazard = h01.switch.hazard,
      h01.switch.median = h01.switch.median,
      h01.switch.time = h01.switch.time,
      h02.switch.hazard = h02.switch.hazard,
      h02.switch.median = h02.switch.median,
      h02.switch.time = h02.switch.time,
      e1.censor.switch = e1.censor.switch,
      d1.hazard = d1.hazard, d1.median = d1.median, d1.time = d1.time,
      switch.start = switch.start, alloc.method = alloc.method,
      adaptable = adaptable, d.dist = d.dist, d.shape = d.shape,
      d.scale = d.scale, gumbel.theta = gumbel.theta))
  }
  if (!identical(alloc.method, "permuted")) {
    stop("'alloc.method' is used by the generation with 'adaptable = TRUE' ",
         "(or with more than two groups and the illness-death model or ",
         "subgroups)")
  }

  # Illness-death (two correlated endpoints, optional switching) mode dispatches
  # to a separate kernel; the single-endpoint path below is left unchanged (same
  # output schema and same dqrng consumption order when these arguments are not
  # supplied).
  if (idm) {
    if (!is.null(e.hazard) || !is.null(e.median) || !is.null(e.shape) ||
        !is.null(e.scale) || !identical(e.dist, "exponential")) {
      stop("Specify the illness-death model with 'h01.*' / 'h02.*', not ",
           "'e.hazard' / 'e.median' / 'e.dist'.")
    }
    return(simdata_fast_id(
      nsim = nsim, n = n, alloc = alloc, a.time = a.time,
      a.rate = a.rate, a.prop = a.prop,
      h01.hazard = h01.hazard, h01.median = h01.median, h01.time = h01.time,
      h02.hazard = h02.hazard, h02.median = h02.median, h02.time = h02.time,
      h12.hazard = h12.hazard, h12.median = h12.median, h12.time = h12.time,
      switch.prop = switch.prop,
      h12.switch.hazard = h12.switch.hazard,
      h12.switch.median = h12.switch.median,
      h12.switch.time = h12.switch.time,
      switch.clock = switch.clock,
      d.hazard = d.hazard, d.median = d.median, d.time = d.time,
      prevalence = prevalence, fixed.alloc = fixed.alloc,
      alloc_given = !missing(alloc),
      h1s.hazard = h1s.hazard, h1s.median = h1s.median, h1s.time = h1s.time,
      h12.switch.clock = h12.switch.clock,
      switch.aft.factor = switch.aft.factor,
      h0s.hazard = h0s.hazard, h0s.median = h0s.median, h0s.time = h0s.time,
      h01.switch.hazard = h01.switch.hazard,
      h01.switch.median = h01.switch.median,
      h01.switch.time = h01.switch.time,
      h02.switch.hazard = h02.switch.hazard,
      h02.switch.median = h02.switch.median,
      h02.switch.time = h02.switch.time,
      e1.censor.switch = e1.censor.switch,
      d1.hazard = d1.hazard, d1.median = d1.median, d1.time = d1.time,
      switch.start = switch.start, d.dist = d.dist, d.shape = d.shape,
      d.scale = d.scale, gumbel.theta = gumbel.theta))
  }

  # The switching rules belong to the illness-death model.
  rule_args <- list(h1s.hazard, h1s.median, h1s.time, switch.aft.factor,
                    h0s.hazard, h0s.median, h0s.time,
                    h01.switch.hazard, h01.switch.median, h01.switch.time,
                    h02.switch.hazard, h02.switch.median, h02.switch.time)
  if (!all(vapply(rule_args, is.null, logical(1L))) ||
      !identical(h12.switch.clock, "switch") ||
      !identical(e1.censor.switch, FALSE)) {
    stop("'h1s.*', 'h0s.*', 'h01.switch.*', 'h02.switch.*', ",
         "'h12.switch.clock', 'switch.aft.factor', and 'e1.censor.switch' ",
         "are used only with the illness-death model ('h01.*' / 'h02.*')")
  }
  if (!is.null(d1.hazard) || !is.null(d1.median) || !is.null(d1.time) ||
      switch.start > 0) {
    stop("'d1.*' and 'switch.start' are used only with the illness-death ",
         "model ('h01.*' / 'h02.*')")
  }
  # A distribution other than the (piecewise) exponential is given by its
  # shape and scale instead of hazards or medians.
  e_dist_code <- match(e.dist, c("exponential", "weibull", "lognormal",
                                 "loglogistic")) - 1L
  if (e_dist_code > 0L) {
    if (!is.null(e.hazard) || !is.null(e.median) || !is.null(e.time)) {
      stop("With 'e.dist = \"", e.dist, "\"', give 'e.shape' and 'e.scale' ",
           "instead of 'e.hazard', 'e.median', and 'e.time'")
    }
    if (is.null(e.shape) || is.null(e.scale)) {
      stop("'e.shape' and 'e.scale' must be supplied with 'e.dist = \"",
           e.dist, "\"'")
    }
  } else if (!is.null(e.shape) || !is.null(e.scale)) {
    stop("'e.shape' and 'e.scale' are used with 'e.dist' other than ",
         "\"exponential\"")
  }

  # Multi-arm (K > 2) mode dispatches to a separate assembler that generates each
  # arm with the validated single-group kernel and stacks the results with
  # per-arm group labels 1 to K. It is entered only when 'n' has length greater
  # than two AND a matching per-arm survival list is supplied; a length-(>2) 'n'
  # without such a list falls through to the historical length check below, so
  # the one-group and two-group paths, their dqrng consumption order, and the
  # existing input-validation behavior are all unchanged. The master seed set
  # above is shared by every arm, so the multi-arm result is reproducible.
  if (length(n) > 2L) {
    surv_spec <- if (!is.null(e.hazard)) e.hazard else e.median
    per_arm   <- function(x) is.list(x) && length(x) == length(n)
    if (per_arm(surv_spec) ||
        (e_dist_code > 0L && (per_arm(e.shape) || per_arm(e.scale)))) {
      return(simdata_fast_karm(
        nsim = nsim, n = n, a.time = a.time,
        a.rate = a.rate, a.prop = a.prop,
        e.hazard = e.hazard, e.median = e.median, e.time = e.time,
        d.hazard = d.hazard, d.median = d.median, d.time = d.time,
        prevalence = prevalence,
        h01.hazard = h01.hazard, h01.median = h01.median,
        h02.hazard = h02.hazard, h02.median = h02.median,
        e.dist = e.dist, e.shape = e.shape, e.scale = e.scale,
        d.dist = d.dist, d.shape = d.shape, d.scale = d.scale))
    }
  }

  use_subgroup        <- !is.null(prevalence)
  group_specific_prev <- use_subgroup && is_group_specific_prev(prevalence)

  spec_ctrl <- NULL
  spec_trt  <- NULL
  if (use_subgroup) {
    if (group_specific_prev) {
      spec_ctrl <- build_prevalence_spec(prevalence[["control"]])
      spec_trt  <- build_prevalence_spec(prevalence[["treatment"]])
      lev_c <- apply(spec_ctrl$level_table, 2L, max)
      lev_t <- apply(spec_trt$level_table, 2L, max)
      if (spec_ctrl$n_cell != spec_trt$n_cell || length(lev_c) != length(lev_t) ||
          any(lev_c != lev_t)) {
        stop("'control' and 'treatment' prevalence must use the same ",
             "number of factors and the same number of levels per factor")
      }
    } else {
      spec_ctrl <- build_prevalence_spec(prevalence)
      spec_trt  <- spec_ctrl
    }
  }

  if (length(n) == 1L) {
    n_grp <- split_total(n, alloc)
  } else if (length(n) == 2L) {
    n_grp <- n
  } else {
    stop("'n' must be a scalar (total N), a vector of length 2 (per-group), ",
         "or, for a multi-arm trial, a vector of length greater than 2 ",
         "together with an 'e.hazard' or 'e.median' list (or, with an 'e.dist' ",
         "other than \"exponential\", an 'e.shape' or 'e.scale' list) with one ",
         "element per arm")
  }

  # Number of groups. A length-two 'n' always gives two groups. A scalar 'n'
  # gives two groups (split by 'alloc') when 'alloc' is supplied explicitly,
  # when the prevalence is group-specific, or when a survival or dropout
  # specification is per group: without subgroups any list is per group, and
  # with subgroups a length-two list with a list element (per-cell values
  # within a group) is per group. Otherwise, with subgroups, a list is per cell
  # of a single group.
  alloc_given <- !missing(alloc)
  spec_args   <- list(e.hazard = e.hazard, e.median = e.median,
                      d.hazard = d.hazard, d.median = d.median,
                      e.shape = e.shape, e.scale = e.scale,
                      d.shape = d.shape, d.scale = d.scale)
  any_list    <- any(vapply(spec_args, is.list, logical(1L)))
  any_nested  <- any(vapply(spec_args, function(x) {
    is.list(x) && length(x) == 2L && any(vapply(x, is.list, logical(1L)))
  }, logical(1L)))
  if (length(n) == 2L) {
    is_two_group <- TRUE
    if (!use_subgroup && !any_list) {
      stop("Two-group sample sizes supplied but hazard/median parameters are not lists.\n",
           "Wrap group-specific parameters in list().")
    }
  } else if (use_subgroup) {
    is_two_group <- group_specific_prev || alloc_given || any_nested
  } else {
    is_two_group <- any_list || alloc_given
  }
  n_groups <- if (is_two_group) 2L else 1L
  if (!is_two_group) n_grp <- n

  # In a two-group simulation every survival and dropout specification is
  # either shared (not a list) or a list with one element per group.
  if (is_two_group) {
    for (nm in names(spec_args)) {
      x <- spec_args[[nm]]
      if (is.list(x) && length(x) != 2L) {
        stop("For a two-group simulation, '", nm, "' must be a single ",
             "(shared) specification or a list of length 2 (one element per ",
             "group); it is a list of length ", length(x), ".")
      }
    }
  }

  if (!is.null(e.hazard) && !is.null(e.median)) {
    stop("Specify exactly one of 'e.hazard' and 'e.median', not both")
  }
  # The times of another distribution are made from the unit exponential
  # draws (hazard 1) of the kernel.
  if (e_dist_code > 0L) e.hazard <- 1
  if (is.null(e.hazard) && is.null(e.median)) {
    stop("One of 'e.hazard' or 'e.median' must be supplied")
  }
  if (!is.null(e.median)) e.hazard <- convert_median_to_hazard(e.median)

  # The dropout times of another distribution are made from the unit
  # exponential draws (hazard 1) of the dropout.
  if (d_dist_code > 0L) d.hazard <- 1
  has_dropout <- !is.null(d.hazard) || !is.null(d.median)
  if (!is.null(d.hazard) && !is.null(d.median)) {
    stop("Specify exactly one of 'd.hazard' and 'd.median', not both")
  }
  if (!is.null(d.median)) d.hazard <- convert_median_to_hazard(d.median)

  use_rate <- !is.null(a.rate)
  use_prop <- !is.null(a.prop)
  if (use_rate == use_prop) {
    stop("Supply exactly one of 'a.rate' and 'a.prop'")
  }
  if (length(a.time) < 2L) stop("'a.time' must have at least two elements")
  if (any(diff(a.time) <= 0)) stop("'a.time' must be strictly increasing")

  n_total    <- sum(n_grp)
  n_int_time <- length(a.time) - 1L
  acc_tol    <- 1e-8 * max(1, n_total)

  if (use_rate) {
    if (any(a.rate <= 0)) stop("All 'a.rate' values must be positive")
    if (length(a.rate) == n_int_time) {
      implied <- sum(a.rate * diff(a.time))
      if (abs(implied - n_total) > acc_tol) {
        stop("'a.rate' implies ", round(implied, 4), " subjects over the ",
             "accrual period but sum(n) is ", n_total, ".\n",
             "Make them consistent, drop the final 'a.time' breakpoint to let ",
             "it be computed from the rate, or use 'a.prop' for relative ",
             "accrual.")
      }
      a.time_full <- a.time
    } else if (length(a.rate) == n_int_time + 1L) {
      bounded <- if (n_int_time >= 1L) {
        sum(a.rate[seq_len(n_int_time)] * diff(a.time))
      } else {
        0
      }
      remaining <- n_total - bounded
      if (remaining <= 0) {
        stop("The specified accrual intervals already accrue ",
             round(bounded, 4), " subjects, at least sum(n) = ", n_total,
             "; the final interval cannot be extended.")
      }
      final_dur   <- remaining / a.rate[length(a.rate)]
      a.time_full <- c(a.time, a.time[length(a.time)] + final_dur)
    } else {
      stop("'a.rate' must have length equal to length(a.time) - 1 (fully ",
           "specified accrual) or length(a.time) (final interval end computed ",
           "from sum(n))")
    }
    weights_a <- a.rate * diff(a.time_full)
  } else {
    if (any(a.prop <= 0)) stop("All 'a.prop' values must be positive")
    if (length(a.prop) != n_int_time) {
      stop("'a.prop' must have length equal to length(a.time) - 1")
    }
    a.time_full <- a.time
    weights_a   <- as.numeric(a.prop)
  }

  a_int_prob <- weights_a / sum(weights_a)

  n_cell_ctrl <- if (use_subgroup) spec_ctrl$n_cell else 1L
  n_cell_trt  <- if (use_subgroup) spec_trt$n_cell  else 1L
  n_cell      <- n_cell_ctrl

  # Build the per-cell hazard / piecewise pre-computation lists for one group.
  # Each returned list has one element per cell: the hazard vector, the finite
  # breakpoints, and the cumulative hazard at those breakpoints. For a single
  # hazard the breakpoint / cumulative entries are empty (unused by the kernel).
  build_exp_specs <- function(hazard_grp, time_grp, n_cell, nm) {
    if (is.list(hazard_grp) && length(hazard_grp) != n_cell) {
      stop("A per-cell list of hazards or medians must have one element per ",
           "subgroup cell (", n_cell, " here) but has ", length(hazard_grp),
           if (n_cell == 1L) "; per-cell values require 'prevalence'" else "",
           ".")
    }
    if (n_cell > 1L && is.list(time_grp) && length(time_grp) != n_cell) {
      stop("A per-cell list of breakpoints must have one element per ",
           "subgroup cell (", n_cell, " here) but has ", length(time_grp), ".")
    }
    haz <- vector("list", n_cell)
    fin <- vector("list", n_cell)
    cum <- vector("list", n_cell)
    for (c in seq_len(n_cell)) {
      hz <- if (is.list(hazard_grp)) hazard_grp[[c]] else hazard_grp
      tm <- if (n_cell > 1L && is.list(time_grp)) time_grp[[c]] else time_grp
      pc <- piecewise_precompute(hz, tm, nm)
      haz[[c]] <- pc$hazard
      fin[[c]] <- pc$fin_time
      cum[[c]] <- pc$cum_haz
    }
    list(haz = haz, fin = fin, cum = cum)
  }

  # Resolve group-level survival and dropout specs for control and
  # treatment. In a two-group simulation a list holds one element per group
  # (each of which may itself be a per-cell list); in a one-group simulation a
  # list holds one element per subgroup cell and is passed on unchanged.
  pick_group <- function(x, g) if (is_two_group && is.list(x)) x[[g]] else x
  e_haz_c <- pick_group(e.hazard, 1L)
  e_haz_t <- pick_group(e.hazard, 2L)
  d_haz_c <- if (has_dropout) pick_group(d.hazard, 1L) else NULL
  d_haz_t <- if (has_dropout) pick_group(d.hazard, 2L) else NULL

  # Breakpoints follow the same structure: per group in a two-group
  # simulation, per cell in a one-group simulation with subgroups.
  if (!is_two_group && use_subgroup && n_cell_ctrl > 1L) {
    e.time_c <- e.time
    e.time_t <- e.time
    d.time_c <- if (has_dropout) d.time else NULL
    d.time_t <- d.time_c
  } else {
    e.time_c <- resolve_time_arg(e.time, 1L)
    e.time_t <- resolve_time_arg(e.time, 2L)
    d.time_c <- if (has_dropout) resolve_time_arg(d.time, 1L) else NULL
    d.time_t <- if (has_dropout) resolve_time_arg(d.time, 2L) else NULL
  }

  e_c <- build_exp_specs(e_haz_c, e.time_c, n_cell_ctrl, "e")
  e_t <- build_exp_specs(e_haz_t, e.time_t, n_cell_trt, "e")
  # Shape and scale per cell (c(1, 1), unused, for the exponential).
  e_par_c <- dist_cell_par(pick_group(e.shape, 1L), pick_group(e.scale, 1L),
                           n_cell_ctrl, e_dist_code)
  e_par_t <- dist_cell_par(pick_group(e.shape, 2L), pick_group(e.scale, 2L),
                           n_cell_trt, e_dist_code)
  d_c <- if (has_dropout) build_exp_specs(d_haz_c, d.time_c, n_cell_ctrl, "d") else
    list(haz = list(numeric(0)), fin = list(numeric(0)), cum = list(numeric(0)))
  d_t <- if (has_dropout) build_exp_specs(d_haz_t, d.time_t, n_cell_trt, "d") else
    list(haz = list(numeric(0)), fin = list(numeric(0)), cum = list(numeric(0)))
  # Shape and scale of the dropout per cell (c(1, 1), unused, for the
  # exponential).
  d_par_c <- dist_cell_par(pick_group(d.shape, 1L), pick_group(d.scale, 1L),
                           n_cell_ctrl, d_dist_code, "d")
  d_par_t <- dist_cell_par(pick_group(d.shape, 2L), pick_group(d.scale, 2L),
                           n_cell_trt, d_dist_code, "d")

  # Subgroup descriptors.
  if (use_subgroup) {
    cum_prev_c   <- spec_ctrl$cum_prev
    cum_prev_t   <- spec_trt$cum_prev
    level_tab_c  <- matrix(as.integer(spec_ctrl$level_table),
                           nrow = nrow(spec_ctrl$level_table))
    level_tab_t  <- matrix(as.integer(spec_trt$level_table),
                           nrow = nrow(spec_trt$level_table))
    sub_names    <- spec_ctrl$sub_names
    fixed_c      <- if (fixed.alloc) fixed_cell_counts(n_grp[1L], spec_ctrl$cell_prob) else integer(n_cell_ctrl)
    fixed_t      <- if (fixed.alloc) fixed_cell_counts(if (n_groups == 2L) n_grp[2L] else n_grp[1L], spec_trt$cell_prob) else integer(n_cell_trt)
  } else {
    cum_prev_c <- numeric(0); cum_prev_t <- numeric(0)
    level_tab_c <- matrix(integer(0), nrow = 1L, ncol = 0L)
    level_tab_t <- matrix(integer(0), nrow = 1L, ncol = 0L)
    sub_names  <- character(0)
    fixed_c    <- integer(0); fixed_t <- integer(0)
  }

  n_grp_int <- if (n_groups == 1L) as.integer(n_grp[1L]) else as.integer(n_grp[1:2])
  check_output_size(nsim, n_grp_int)
  # As for 'n', a whole number up to rounding error (such as 100 * 0.29) is
  # rounded rather than truncated.
  nsim <- round(nsim)

  # Deterministic per-interval accrual counts for each group. Each group's
  # counts sum to its size exactly (largest-remainder rounding), and the kernel
  # repeats them every simulation, placing subjects uniformly within intervals.
  acc_counts_c <- accrual_cell_counts(n_grp_int[1L], a_int_prob)
  acc_counts_t <- if (n_groups == 2L) {
    accrual_cell_counts(n_grp_int[2L], a_int_prob)
  } else {
    integer(0)
  }

  simdata_core_full(
    as.integer(nsim), n_grp_int,
    as.numeric(a.time_full), acc_counts_c, acc_counts_t,
    as.integer(n_cell),
    e_c$haz, e_c$fin, e_c$cum,
    e_t$haz, e_t$fin, e_t$cum,
    has_dropout,
    d_c$haz, d_c$fin, d_c$cum,
    d_t$haz, d_t$fin, d_t$cum,
    as.numeric(cum_prev_c), as.numeric(cum_prev_t),
    level_tab_c, level_tab_t,
    as.character(sub_names),
    fixed.alloc,
    as.integer(fixed_c), as.integer(fixed_t),
    as.integer(e_dist_code), e_par_c, e_par_t,
    as.integer(d_dist_code), d_par_c, d_par_t
  )
}
