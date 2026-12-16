#' Closed Combination Test of Simulated Adaptive Trials
#'
#' @description
#' Applies the inverse normal combination test with weights fixed in advance
#' (Lehmacher and Wassmer 1999; Wassmer 2006), or the Fisher combination test
#' (Bauer and Koehne 1994; Wassmer 1999), to the log-rank statistics of
#' every simulated trial, so that the number of events, the groups, or the
#' population can be changed at the interim looks, for example by
#' \code{\link{adapt_fast}}, under control of the type I error. With
#' \code{bounds}, the hypotheses are tested by the closed testing principle
#' with intersection tests of Bonferroni, Simes, Sidak, or Dunnett type, and
#' hypotheses can be dropped at the interim looks (Bauer and Kieser 1999).
#' Without \code{bounds}, the combined statistics of each hypothesis are
#' returned, for example for \code{\link{graphtest_fast}}.
#'
#' @details
#' Each look of the analysis output is the end of a stage. With
#' \code{increments = TRUE} (the default) the stage-wise statistic of a
#' hypothesis at look k is the increment of its cumulative statistic,
#' \code{(sqrt(d_k) Z_k - sqrt(d_(k-1)) Z_(k-1)) / sqrt(d_k - d_(k-1))},
#' where \code{Z_k} is the statistic of look k on the scale on which a large
#' value favors the treatment and \code{d_k} the number of events of the
#' comparison (\code{info.col}), and the statistic of the first look is
#' \code{Z_1} (Wassmer 2006, equation 3.2). The increments of the log-rank
#' statistic are approximately independent and standard normal under the null
#' hypothesis. With \code{increments = FALSE} the statistics of the looks are
#' the stage-wise statistics, for example log-rank statistics computed
#' separately for the patients enrolled in each stage (the column
#' \code{stage} of \code{\link{adapt_fast}}). A stage-wise statistic that
#' cannot be computed (a missing statistic or number of events, or no new
#' events) is given the p-value 1 (the statistic
#' \code{-qnorm(1e-100, lower.tail = FALSE)}, the truncation below), so that
#' the stage adds no evidence against the null hypothesis and the test keeps
#' its level, and a warning gives the number of such statistics of the
#' selected hypotheses. Without \code{bounds}, the stage-wise and the
#' combined statistics of such a look are \code{NA}, so that
#' \code{\link{graphtest_fast}} does not test it, for example after the
#' group was dropped.
#'
#' The stage-wise p-values \code{p_k = 1 - pnorm(Z_(k))} are combined into
#' \code{sum_(i <= k) w_i qnorm(1 - p_i) / sqrt(sum_(i <= k) w_i^2)} with the
#' weights \code{w} fixed in advance (Lehmacher and Wassmer 1999; Wassmer
#' 2006, equation 3.1). Under the null hypothesis the combined statistics have
#' the joint distribution of group sequential statistics with the information
#' fractions \code{t_k = sum_(i <= k) w_i^2 / sum_i w_i^2}, whatever the
#' numbers of events of the stages, so that bounds computed for these
#' fractions (\code{\link{gsbound_fast}}) keep the type I error when the
#' numbers of events are changed at the interim looks. By default the weights
#' are \code{sqrt(t_k - t_(k-1))} with the information fractions of
#' \code{bounds}, or \code{sqrt(n_k - n_(k-1))} with the planned numbers of
#' events \code{n_k} in the column \code{look.value}, which must then be the
#' same for all the hypotheses (Wassmer 2006, equation 3.4). With these
#' weights, a trial whose numbers of events are the planned ones has combined
#' statistics equal to its cumulative statistics.
#'
#' With \code{combination = "fisher"}, the stage-wise p-values are combined
#' into the product \code{prod_(i <= k) p_i^(v_i)} with the exponents
#' \code{v_i = w_i / w_1}, as in \code{getDesignFisher()} of the rpact
#' package (where they are \code{sqrt((t_i - t_(i-1)) / t_1)}, the default
#' weights above divided by the first), and an intersection is rejected at
#' look k when the product is at most the critical value \code{c_k} of
#' \code{bounds}. The p-values are not truncated, as in rpact. Critical values
#' can be given, or computed from the cumulative type I error spent at the
#' looks (the column \code{alpha.spent} of \code{bounds}): with independent
#' uniform stage-wise p-values, \code{-log(p_i)} are independent standard
#' exponential variables, and the probability of the first rejection at each
#' look is a one-dimensional integral over the trials that continue, computed
#' with Gauss-Legendre rules of 16 points on panels of width at most 0.5; in
#' the validation, the type I error spent by these critical values agreed
#' with an independent numerical integration within a relative error of 1e-9
#' (\code{inst/validation/validate_adapt.R}, part e). As
#' in rpact, the critical values must not increase over the looks, so that an
#' alpha spending of O'Brien-Fleming type, which spends little at the first
#' looks, is refused; spending of Pocock type gave decreasing critical values
#' in all the designs of the validation (\code{inst/validation/validate_adapt.R}).
#'
#' With \code{bounds}, every intersection of the hypotheses is tested with the
#' same bounds by the combination test, and the hypotheses are tested by the
#' closed testing principle (Bauer and Kieser 1999), as in
#' \code{getClosedCombinationTestResults()} of the rpact package. At look k,
#' an intersection is tested with the hypotheses that are selected at k, of
#' which there are h: the stage-wise p-value of the intersection is
#' \code{min(1, h min_j p_j)} for \code{"bonferroni"},
#' \code{min_j h p_(j) / j} over the ordered p-values for \code{"simes"}
#' (Simes 1986), \code{1 - (1 - min_j p_j)^h} for \code{"sidak"}, and, for
#' \code{"dunnett"}, the probability that the maximum of h standard normal
#' variables exceeds the largest stage-wise statistic, with the correlation
#' \code{sqrt(r_i / (1 + r_i)) sqrt(r_j / (1 + r_j))} of the comparisons of
#' two experimental groups with a shared control (Dunnett 1955), where
#' \code{r_i} is the planned ratio of the size of the experimental group of
#' hypothesis i to the size of the control (\code{alloc}), as in the
#' simulations of rpact. The Dunnett probability is a one-dimensional
#' integral, computed with a Gauss-Hermite rule of 128 points (errors below
#' 1e-12). The p-values are combined over the stages as above, with
#' \code{qnorm(1 - p)} truncated at plus or minus \code{qnorm(1e-100)}, as in
#' rpact, so that a p-value of 1 gives a finite statistic. An intersection is
#' rejected at the first look at which its combined statistic reaches the
#' bound and stays rejected; an intersection without a selected hypothesis at
#' a look is not tested at that look or later. A hypothesis is rejected at the
#' first look at which every intersection that contains it has been rejected,
#' at that look or before, so that a hypothesis that is no longer selected
#' can still be rejected through intersections rejected earlier (Bauer and
#' Kieser 1999, Section 3). The trials are not stopped by a rejection: all the
#' looks are evaluated, and the looks of the rejections give the stopping
#' rules. Only the efficacy bounds (\code{upper}) are used; a trial that stops
#' for futility selects no hypothesis.
#'
#' The type I error is kept when the stage-wise p-values are independent and
#' uniform under the null hypotheses, given the data used for the changes. For
#' the increments of the log-rank statistic, this holds when the changes
#' depend only on the log-rank statistics of the interim looks and on the
#' events observed by then; changes that use other information on patients
#' still in follow-up, such as an intermediate endpoint correlated with the
#' time to event, can inflate the type I error, because the follow-up of
#' these patients enters the later stages (Bauer and Posch 2004; Jenkins,
#' Stone and Jennison 2011). For such changes the stage-wise statistics can
#' be computed from the patients enrolled in each stage with a follow-up fixed
#' in advance (\code{increments = FALSE}; Jenkins, Stone and Jennison 2011).
#' The type I error of a design can be checked by simulation under the null
#' hypotheses. The looks of the hypotheses are the same stages, and with
#' \code{bounds} the looks of all the hypotheses must be at the same calendar
#' times (column \code{cutoff}), as with \code{\link{pairwise_fast}} or with
#' \code{\link{analysis_fast}} at the cutoffs of \code{\link{cutoff_fast}}.
#'
#' @param data The analysis output of one hypothesis, or a named list with one
#'   element per hypothesis: the output of \code{\link{analysis_fast}} or of
#'   one arm of \code{\link{pairwise_fast}} (one population and one
#'   comparison), with the columns \code{sim}, \code{look}, the statistic
#'   \code{col}, and, with \code{increments = TRUE}, the number of events
#'   \code{info.col}. All the elements must hold the same simulated trials and
#'   the same number of looks. The output of \code{\link{pairwise_fast}} with
#'   two or more arms gives one hypothesis per arm, named by the arm
#'   (\code{"2"}, \code{"3"}); in a named list, an element with two or more
#'   arms gives hypotheses named \code{"<name>.<arm>"}.
#' @param bounds \code{NULL} (default) for the combined statistics only, or the
#'   efficacy bounds of the looks on the benefit-positive scale for the closed
#'   test: a numeric vector, or a data frame with the column \code{upper},
#'   such as the result of \code{\link{gsbound_fast}}, whose column
#'   \code{info.frac} then gives the default weights. For the Fisher
#'   combination test: the critical values of the products, numbers in
#'   \code{(0, 1]}, or a data frame with the column \code{alpha.spent} (the
#'   cumulative type I error spent at the looks), such as the result of
#'   \code{\link{gsbound_fast}} with \code{sf.eff = "Pocock"}, from which the
#'   critical values are computed, and whose column \code{info.frac} then gives
#'   the default weights.
#' @param weights Positive weights of the stages, one per look, fixed in
#'   advance. Defaults to the weights from the information fractions of
#'   \code{bounds} or from the column \code{look.value} (the planned numbers
#'   of events of event-driven looks; for looks at calendar times,
#'   \code{weights} or the column \code{info.frac} of \code{bounds} must be
#'   given).
#' @param selected \code{NULL} (default; all the hypotheses at all the looks),
#'   or the hypotheses selected after the first look: a logical vector with
#'   one value per hypothesis, or a logical matrix with one row per simulated
#'   trial (in increasing order of \code{sim}) and one column per hypothesis,
#'   for all the later looks, or a list of such vectors and matrices with one
#'   element per look after the first. Used with \code{bounds}.
#' @param intersection The test of the intersection hypotheses (with
#'   \code{bounds}): \code{"bonferroni"} (default), \code{"simes"},
#'   \code{"sidak"}, or \code{"dunnett"}.
#' @param alloc For \code{intersection = "dunnett"}: the planned ratios of the
#'   size of the experimental group of each hypothesis to the size of the
#'   shared control, one value for all the hypotheses or one per hypothesis.
#'   Defaults to 1.
#' @param increments Whether the stage-wise statistics are the increments of
#'   the cumulative statistics of the looks (\code{TRUE}, default) or the
#'   statistics of the looks themselves (\code{FALSE}).
#' @param col Name of the column of the statistic, one value or one per
#'   hypothesis. Defaults to \code{"logrank.z"}.
#' @param direction \code{"lower"} (default; the treatment is better when the
#'   statistic is small, as for \code{logrank.z}) or \code{"upper"}, one value
#'   or one per hypothesis.
#' @param info.col Name of the column of the number of events. Defaults to
#'   \code{"n.event"}.
#' @param details Whether the result also holds the test of every
#'   intersection at every look (with \code{bounds}).
#' @param combination The combination test (with \code{bounds}):
#'   \code{"normal"} (default), the inverse normal combination test, or
#'   \code{"fisher"}, the Fisher combination test.
#'
#' @return Without \code{bounds}, the list of the data frames of \code{data}
#'   with the columns \code{stage.z} (the stage-wise statistic) and
#'   \code{comb.z} (the combined statistic) added, both on the
#'   benefit-positive scale, and the attributes \code{weights} and
#'   \code{info.frac}; \code{graphtest_fast(res, graph)} applies a graphical
#'   procedure to the combined statistics (with \code{col = "comb.z"},
#'   \code{direction = "upper"} and these information fractions).
#'
#'   With \code{bounds}, an object of class \code{"combtest_fast"}: a list
#' \describe{
#'   \item{\code{decisions}}{A data frame with one row per simulated trial
#'     and hypothesis: \code{sim}, \code{hypothesis}, \code{rejected},
#'     \code{look} (the look at which the hypothesis was rejected) and
#'     \code{cutoff} (its calendar time); \code{NA} for a hypothesis that was
#'     not rejected.}
#'   \item{\code{trials}}{A data frame with one row per simulated trial:
#'     \code{sim}, \code{n.rejected}, and \code{n.selected} (the number of
#'     hypotheses selected at the last look).}
#'   \item{\code{summary}}{A data frame with the probability of rejecting
#'     each hypothesis, at least one (\code{"any"}) and all (\code{"all"}),
#'     with their Monte Carlo standard errors.}
#'   \item{\code{intersections}}{With \code{details = TRUE}, a data frame with
#'     one row per simulated trial, intersection (named by its hypotheses,
#'     separated by commas) and look: \code{sim}, \code{intersection},
#'     \code{look}, \code{n.tested} (the number of selected hypotheses), the
#'     stage-wise p-value \code{p}, the combined statistic \code{z}
#'     (\code{product} for the Fisher combination test), and
#'     \code{rejected} (at that look or before).}
#'   \item{\code{weights}, \code{info.frac}, \code{bounds},
#'     \code{combination}, \code{intersection}, \code{alloc}, \code{nsim}}{The
#'     settings; \code{bounds} holds the critical values for the Fisher
#'     combination test.}
#' }
#'
#' @references
#' Bauer P, Koehne K (1994). Evaluation of experiments with adaptive interim
#' analyses. Biometrics 50:1029-1041.
#'
#' Bauer P, Kieser M (1999). Combining different phases in the development of
#' medical treatments within a single trial. Statistics in Medicine
#' 18:1833-1848.
#'
#' Bauer P, Posch M (2004). Letter to the editor: Modification of the sample
#' size and the schedule of interim analyses in survival trials based on data
#' inspections. Statistics in Medicine 23:1333-1335.
#'
#' Dunnett CW (1955). A multiple comparison procedure for comparing several
#' treatments with a control. Journal of the American Statistical Association
#' 50:1096-1121.
#'
#' Jenkins M, Stone A, Jennison C (2011). An adaptive seamless phase II/III
#' design for oncology trials with subpopulation selection using correlated
#' survival endpoints. Pharmaceutical Statistics 10:347-356.
#'
#' Lehmacher W, Wassmer G (1999). Adaptive sample size calculations in group
#' sequential trials. Biometrics 55:1286-1290.
#'
#' Simes RJ (1986). An improved Bonferroni procedure for multiple tests of
#' significance. Biometrika 73:751-754.
#'
#' Wassmer G (1999). Multistage adaptive test procedures based on Fisher's
#' product criterion. Biometrical Journal 41:279-293.
#'
#' Wassmer G (2006). Planning and analyzing adaptive group sequential survival
#' trials. Biometrical Journal 48:714-729.
#'
#' @seealso \code{\link{adapt_fast}}, \code{\link{gsbound_fast}},
#'   \code{\link{pairwise_fast}}, \code{\link{graphtest_fast}}
#'
#' @examples
#' # Two experimental groups (2 and 3) and a shared control (group 1). At the
#' # interim look at 150 events the group with the smaller log-rank statistic
#' # is dropped, a decision that uses only the interim log-rank statistics.
#' d <- simdata_fast(nsim = 100, n = c(150, 150, 150), a.time = c(0, 15),
#'                   a.rate = 30, e.median = list(12, 15, 18), seed = 1,
#'                   adaptable = TRUE)
#' cut1 <- cutoff_fast(d, event.looks = 150)
#' r1 <- pairwise_fast(d, control = 1, cutoff.looks = cut1)
#' z2 <- r1$logrank.z[r1$arm == 2]
#' z3 <- r1$logrank.z[r1$arm == 3]
#' keep <- cbind(H2 = z2 <= z3, H3 = z3 < z2)
#' a <- adapt_fast(d, cutoff = cut1, arms = cbind(TRUE, keep))
#' cut <- cutoff_fast(a, event.looks = c(150, 300))
#' r <- pairwise_fast(a, control = 1, cutoff.looks = cut)
#' b <- gsbound_fast(c(0.5, 1))
#' res <- combtest_fast(list(H2 = r[r$arm == 2, ], H3 = r[r$arm == 3, ]),
#'                      bounds = b, selected = keep, intersection = "dunnett")
#' res
#'
#' # The Fisher combination test, with critical values from an alpha spending
#' # function of Pocock type
#' bf <- gsbound_fast(c(0.5, 1), sf.eff = "Pocock")
#' combtest_fast(list(H2 = r[r$arm == 2, ], H3 = r[r$arm == 3, ]), bounds = bf,
#'               selected = keep, intersection = "dunnett", combination = "fisher")
#'
#' # Combined statistics without closed testing
#' cs <- combtest_fast(list(H2 = r[r$arm == 2, ], H3 = r[r$arm == 3, ]),
#'                     weights = c(1, 1))
#' head(cs$H2[, c("sim", "look", "logrank.z", "stage.z", "comb.z")])
#'
#' # The output of pairwise_fast() gives one hypothesis per arm ("2" and "3"),
#' # and the combined statistics can be tested by a graphical procedure
#' r |> combtest_fast(bounds = b, selected = unname(keep),
#'                    intersection = "dunnett")
#' g <- graph_fast(c("2" = 0.5, "3" = 0.5), matrix(c(0, 1, 1, 0), 2))
#' r |> combtest_fast(weights = c(1, 1)) |> graphtest_fast(g)
#'
#' @export
combtest_fast <- function(data, bounds = NULL, weights = NULL, selected = NULL,
                          intersection = c("bonferroni", "simes", "sidak", "dunnett"),
                          alloc = NULL, increments = TRUE, col = "logrank.z",
                          direction = "lower", info.col = "n.event", details = FALSE,
                          combination = c("normal", "fisher")) {
  intersection <- match.arg(intersection)
  combination <- match.arg(combination)
  # The output of pairwise_fast(): one hypothesis per arm (for a chain with |>)
  data <- .split_arms(data)
  if (is.data.frame(data)) {
    data <- list(H1 = data)
  }
  if (!is.list(data) || length(data) < 1L || is.null(names(data)) ||
      anyNA(names(data)) || any(names(data) == "") || anyDuplicated(names(data)) > 0L) {
    stop(paste0("'data' must be a data frame, or a list of data frames with one element ",
                "per hypothesis and distinct names."), call. = FALSE)
  }
  hyp_names <- names(data)
  m <- length(data)
  if (!is.logical(increments) || length(increments) != 1L || is.na(increments)) {
    stop("'increments' must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.logical(details) || length(details) != 1L || is.na(details)) {
    stop("'details' must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.character(col) || !(length(col) %in% c(1L, m)) || anyNA(col)) {
    stop("'col' must have one value or one value per hypothesis.", call. = FALSE)
  }
  col <- rep_len(col, m)
  if (!is.character(direction) || !(length(direction) %in% c(1L, m)) || anyNA(direction) ||
      !all(direction %in% c("lower", "upper"))) {
    stop("'direction' must have one value or one value per hypothesis, from: lower, upper.",
         call. = FALSE)
  }
  direction <- rep_len(direction, m)
  if (increments && (!is.character(info.col) || length(info.col) != 1L || is.na(info.col))) {
    stop("'info.col' must be the name of one column.", call. = FALSE)
  }

  # Statistics (benefit-positive scale), events, and calendar times of the looks
  sims <- NULL
  nlook <- NULL
  z <- vector("list", m)
  d <- vector("list", m)
  cut <- vector("list", m)
  lv <- vector("list", m)
  cal <- logical(m)
  rows <- vector("list", m)
  for (i in seq_len(m)) {
    x <- data[[i]]
    lab <- hyp_names[i]
    need <- c("sim", "look", col[i], if (increments) info.col)
    if (!is.data.frame(x) || !all(need %in% names(x))) {
      stop(sprintf("The data of %s must be a data frame with the columns %s.", lab,
                   paste0("'", need, "'", collapse = ", ")), call. = FALSE)
    }
    for (v in intersect(c("population", "arm"), names(x))) {
      if (length(unique(x[[v]])) > 1L) {
        stop(sprintf("The data of %s must hold one population and one comparison.", lab),
             call. = FALSE)
      }
    }
    if (anyDuplicated(x[, c("sim", "look")]) > 0L) {
      stop(sprintf("The data of %s must have at most one row per simulation and look.", lab),
           call. = FALSE)
    }
    s_i <- sort(unique(x$sim))
    if (is.null(sims)) {
      sims <- s_i
    } else if (!identical(as.numeric(s_i), as.numeric(sims))) {
      stop("All hypotheses must hold the same simulated trials.", call. = FALSE)
    }
    looks <- sort(unique(x$look))
    if (!identical(as.numeric(looks), as.numeric(seq_along(looks)))) {
      stop(sprintf("The looks of %s must be numbered 1, 2, ...", lab), call. = FALSE)
    }
    if (is.null(nlook)) {
      nlook <- length(looks)
    } else if (length(looks) != nlook) {
      stop("All hypotheses must have the same number of looks.", call. = FALSE)
    }
    rr <- match(x$sim, sims)
    kk <- match(x$look, looks)
    rows[[i]] <- cbind(rr, kk)
    fill <- function(v) {
      out <- matrix(NA_real_, length(sims), nlook)
      out[cbind(rr, kk)] <- as.numeric(v)
      out
    }
    zi <- fill(x[[col[i]]])
    if (any(is.infinite(zi))) {
      stop(sprintf("The statistics of %s must be finite or NA.", lab), call. = FALSE)
    }
    if (direction[i] == "lower") {
      zi <- -zi
    }
    z[[i]] <- zi
    if (increments) {
      d[[i]] <- fill(x[[info.col]])
    }
    if ("cutoff" %in% names(x)) {
      cut[[i]] <- fill(x$cutoff)
    }
    if ("look.value" %in% names(x)) {
      lv[[i]] <- as.numeric(x$look.value[match(looks, x$look)])
      cal[i] <- .calendar_looks(x)
    }
  }
  nsim <- length(sims)

  # Bounds and weights
  upper <- NULL
  bnd_frac <- NULL
  spent <- NULL
  if (is.null(bounds) && combination == "fisher") {
    stop("The Fisher combination test needs 'bounds' (closed testing).", call. = FALSE)
  }
  if (!is.null(bounds) && combination == "fisher") {
    # Critical values of the products, or the cumulative type I error spent
    msg_f <- sprintf(paste0("For the Fisher combination test, 'bounds' must be the critical ",
                            "values of the looks (%d numbers in (0, 1]) or a data frame with ",
                            "the column 'alpha.spent' (the cumulative type I error spent at ",
                            "the looks, such as the result of gsbound_fast())."), nlook)
    if (is.data.frame(bounds)) {
      spent <- bounds$alpha.spent
      if (!is.numeric(spent) || length(spent) != nlook || anyNA(spent)) {
        stop(msg_f, call. = FALSE)
      }
      spent <- as.numeric(spent)
      if ("info.frac" %in% names(bounds)) {
        bnd_frac <- as.numeric(bounds$info.frac)
      }
    } else {
      if (!is.numeric(bounds) || length(bounds) != nlook || anyNA(bounds) ||
          any(bounds <= 0) || any(bounds > 1)) {
        stop(msg_f, call. = FALSE)
      }
      upper <- as.numeric(bounds)
    }
  } else if (!is.null(bounds)) {
    msg_b <- sprintf(paste0("'bounds' must be a numeric vector or a data frame with the ",
                            "column 'upper' (such as the result of gsbound_fast()), with one ",
                            "bound per look (%d) and no missing value."), nlook)
    if (is.data.frame(bounds)) {
      if (!("upper" %in% names(bounds))) {
        stop(msg_b, call. = FALSE)
      }
      upper <- bounds$upper
      if ("info.frac" %in% names(bounds)) {
        bnd_frac <- as.numeric(bounds$info.frac)
      }
    } else {
      upper <- bounds
    }
    if (!is.numeric(upper) || length(upper) != nlook || anyNA(upper)) {
      stop(msg_b, call. = FALSE)
    }
    upper <- as.numeric(upper)
  }
  if (!is.null(weights)) {
    if (!is.numeric(weights) || length(weights) != nlook || anyNA(weights) ||
        !all(is.finite(weights)) || any(weights <= 0)) {
      stop(sprintf("'weights' must be positive numbers, one per look (%d).", nlook),
           call. = FALSE)
    }
    w <- as.numeric(weights)
    if (!is.null(bnd_frac) && !isTRUE(all(abs(cumsum(w^2) / sum(w^2) - bnd_frac) <= 1e-8))) {
      stop(paste0("'weights' do not give the information fractions of 'bounds' (the sums of ",
                  "the squared weights up to the looks divided by their total)."),
           call. = FALSE)
    }
  } else if (!is.null(bnd_frac)) {
    .check_info_frac(bnd_frac)
    w <- sqrt(diff(c(0, bnd_frac)))
  } else {
    if (any(cal)) {
      stop(paste0("'weights' must be given when 'bounds' has no column 'info.frac' and the ",
                  "looks are at calendar times (their 'look.value' is the cutoff)."),
           call. = FALSE)
    }
    l1 <- lv[[1L]]
    ok <- !is.null(l1) && all(vapply(lv, identical, logical(1), l1)) && !anyNA(l1) &&
      all(is.finite(l1)) && l1[1L] > 0 && all(diff(l1) > 0)
    if (!ok) {
      stop(paste0("'weights' must be given when 'bounds' has no column 'info.frac' and the ",
                  "hypotheses do not have the same increasing planned numbers of events in ",
                  "the column 'look.value'."), call. = FALSE)
    }
    w <- sqrt(diff(c(0, l1)))
  }
  cw <- cumsum(w^2)
  info.frac <- cw / cw[nlook]
  # Exponents of the stage-wise p-values in the Fisher combination test
  v_f <- w / w[1L]
  if (!is.null(spent)) {
    upper <- .fisher_crit(spent, v_f)
  }

  # Other arguments that are used only with bounds
  if (is.null(bounds)) {
    if (!is.null(selected)) {
      stop("'selected' is used only with 'bounds' (closed testing).", call. = FALSE)
    }
    if (!is.null(alloc)) {
      stop("'alloc' is used only with 'bounds' and intersection = \"dunnett\".", call. = FALSE)
    }
    if (details) {
      stop("'details' is used only with 'bounds'.", call. = FALSE)
    }
  } else {
    if (m > 8L) {
      stop("Closed testing is available for at most 8 hypotheses.", call. = FALSE)
    }
    if (intersection == "dunnett") {
      r_alloc <- if (is.null(alloc)) 1 else alloc
      if (!is.numeric(r_alloc) || !(length(r_alloc) %in% c(1L, m)) || anyNA(r_alloc) ||
          !all(is.finite(r_alloc)) || any(r_alloc <= 0)) {
        stop("'alloc' must have one positive value or one positive value per hypothesis.",
             call. = FALSE)
      }
      r_alloc <- rep_len(as.numeric(r_alloc), m)
    } else if (!is.null(alloc)) {
      stop("'alloc' is used only with intersection = \"dunnett\".", call. = FALSE)
    }
    have_cut <- which(!vapply(cut, is.null, logical(1)))
    if (length(have_cut) > 1L) {
      ref <- cut[[have_cut[1L]]]
      for (i in have_cut[-1L]) {
        ci <- cut[[i]]
        same <- (is.na(ref) & is.na(ci)) |
          (!is.na(ref) & !is.na(ci) & (ref == ci | abs(ref - ci) <= 1e-9 * pmax(1, abs(ref))))
        if (!isTRUE(all(same))) {
          stop("The looks of all hypotheses must be at the same calendar times (column 'cutoff').",
               call. = FALSE)
        }
      }
    }
  }
  sel <- .combtest_selected(selected, nsim, hyp_names, nlook)

  # Stage-wise statistics; those that cannot be computed get the p-value 1
  # (the statistic -qmax, which the truncation below would also give)
  qmax <- stats::qnorm(1e-100, lower.tail = FALSE)
  stage_z <- vector("list", m)
  stage_ok <- vector("list", m)
  n_miss <- 0L
  for (i in seq_len(m)) {
    zi <- z[[i]]
    ok <- !is.na(zi)
    si <- zi
    if (increments && nlook > 1L) {
      di <- d[[i]]
      kn <- seq_len(nlook)[-1L]
      zk <- zi[, kn, drop = FALSE]
      zp <- zi[, kn - 1L, drop = FALSE]
      dk <- di[, kn, drop = FALSE]
      dp <- di[, kn - 1L, drop = FALSE]
      ok_k <- !is.na(zk) & !is.na(zp) & !is.na(dk) & !is.na(dp) & dp >= 0 & dk > dp
      val <- (sqrt(pmax(dk, 0)) * zk - sqrt(pmax(dp, 0)) * zp) / sqrt(pmax(dk - dp, 0))
      ok[, kn] <- ok_k
      si[, kn] <- val
    }
    si[!ok] <- -qmax
    stage_z[[i]] <- si
    stage_ok[[i]] <- ok
    n_miss <- n_miss + sum(!ok & sel[, i, ])
  }
  if (n_miss > 0L) {
    warning(sprintf(paste0("%d stage-wise statistic%s of selected hypotheses could not be ",
                           "computed (missing statistic or number of events, or no new ",
                           "events) and %s given the p-value 1."), n_miss,
                    if (n_miss == 1L) "" else "s", if (n_miss == 1L) "was" else "were"),
            call. = FALSE)
  }

  # Combined statistics of the hypotheses
  if (is.null(bounds)) {
    out <- vector("list", m)
    names(out) <- hyp_names
    for (i in seq_len(m)) {
      si <- stage_z[[i]]
      comb <- si
      acc <- numeric(nsim)
      for (k in seq_len(nlook)) {
        acc <- acc + w[k] * si[, k]
        comb[, k] <- acc / sqrt(cw[k])
      }
      # A look whose stage-wise statistic could not be computed is not tested
      si[!stage_ok[[i]]] <- NA_real_
      comb[!stage_ok[[i]]] <- NA_real_
      x <- data[[i]]
      x$stage.z <- si[rows[[i]]]
      x$comb.z <- comb[rows[[i]]]
      out[[i]] <- x
    }
    attr(out, "weights") <- w
    attr(out, "info.frac") <- info.frac
    return(out)
  }

  # Closed testing: every intersection of the hypotheses, from the largest to
  # the smallest, for blocks of trials. Without details, a trial is not
  # computed for an intersection each of whose hypotheses belongs to an
  # intersection already found not rejected at any look in that trial (none
  # of them can then be rejected), nor at the looks after the rejection of the
  # intersection (which is kept). With Dunnett intersections, the matrices of
  # pnorm(log.p = TRUE) of each look are computed once, after the global
  # intersection and for the trials still needed, and shared by the other
  # intersections (.dunnett_lp()); the blocks keep them below about 2^24
  # numbers. Each intersection, trial and look that is computed gets the same
  # arithmetic as when every intersection is computed on its own over all the
  # trials, so that the results do not change
  # (tools/combtest/shared_same_values.R).
  zs <- array(NA_real_, c(nsim, m, nlook))
  for (i in seq_len(m)) {
    zs[, i, ] <- stage_z[[i]]
  }
  ps <- stats::pnorm(zs, lower.tail = FALSE)
  lambda <- if (intersection == "dunnett") sqrt(r_alloc / (1 + r_alloc)) else NULL
  gh <- if (intersection == "dunnett") .gauss_hermite(128L) else NULL
  bits <- 2^(seq_len(m) - 1L)
  n_int <- 2^m - 1
  rej_int <- matrix(NA_integer_, nsim, n_int)
  if (details) {
    det_n <- array(NA_integer_, c(nsim, n_int, nlook))
    det_p <- array(NA_real_, c(nsim, n_int, nlook))
    det_z <- det_p
    det_r <- array(NA, c(nsim, n_int, nlook))
  }
  n_mem <- vapply(seq_len(n_int), function(s) sum(bitwAnd(s, bits) > 0L), integer(1))
  ord <- order(-n_mem, seq_len(n_int))
  block <- if (intersection == "dunnett" && m > 1L) {
    max(256L, as.integer(2^24 %/% (length(gh$x) * m * length(unique(lambda)) * nlook)))
  } else {
    nsim
  }
  for (b0 in seq(1L, nsim, by = block)) {
    blk <- b0:min(nsim, b0 + block - 1L)
    nb <- length(blk)
    # Hypotheses of each trial that can still be rejected
    alive <- matrix(TRUE, nb, m)
    lp_k <- vector("list", nlook)
    keep <- NULL
    for (s in ord) {
      mem <- which(bitwAnd(s, bits) > 0L)
      h <- length(mem)
      need <- if (details) rep(TRUE, nb) else rowSums(alive[, mem, drop = FALSE]) > 0L
      if (!any(need)) {
        next
      }
      shared <- intersection == "dunnett" && s != n_int
      if (shared && is.null(keep)) {
        # Trials still needed after the global intersection
        keep <- which(rowSums(alive) > 0L)
        pos_keep <- integer(nb)
        pos_keep[keep] <- seq_along(keep)
      }
      acc <- if (combination == "normal") numeric(nb) else rep(1, nb)
      for (k in seq_len(nlook)) {
        todo <- if (details) which(need) else which(need & is.na(rej_int[blk, s]))
        if (length(todo) == 0L) {
          break
        }
        rows <- blk[todo]
        nt <- length(rows)
        sk <- matrix(sel[rows, mem, k], nt, h)
        get_s <- NULL
        if (shared) {
          if (is.null(lp_k[[k]])) {
            nk <- length(keep)
            lp_k[[k]] <- .dunnett_lp(matrix(zs[blk[keep], , k], nk, m),
                                     matrix(sel[blk[keep], , k], nk, m), lambda, gh)
          }
          lp_get <- lp_k[[k]]
          get_s <- function(lam, i, top) lp_get(lam, pos_keep[todo[i]], mem[top])
        }
        p_int <- .intersection_p(matrix(ps[rows, mem, k], nt, h),
                                 matrix(zs[rows, mem, k], nt, h), sk, intersection,
                                 lambda[mem], gh, get_s)
        if (combination == "normal") {
          zq <- stats::qnorm(p_int, lower.tail = FALSE)
          zq <- pmin(pmax(zq, -qmax), qmax)
          acc[todo] <- acc[todo] + w[k] * zq
          comb <- acc[todo] / sqrt(cw[k])
          hit <- comb >= upper[k]
        } else {
          # Fisher: the product of the p-values with exponents, not truncated
          acc[todo] <- acc[todo] * p_int^v_f[k]
          comb <- acc[todo]
          hit <- comb <= upper[k]
        }
        rl <- rej_int[rows, s]
        rl[!is.na(comb) & hit & is.na(rl)] <- k
        rej_int[rows, s] <- rl
        if (details) {
          det_n[rows, s, k] <- as.integer(rowSums(sk))
          det_p[rows, s, k] <- p_int
          det_z[rows, s, k] <- comb
          det_r[rows, s, k] <- !is.na(rl)
        }
      }
      if (!details) {
        alive[need & is.na(rej_int[blk, s]), mem] <- FALSE
      }
    }
  }
  det <- vector("list", if (details) n_int * nlook else 0L)
  if (details) {
    for (s in seq_len(n_int)) {
      mem <- which(bitwAnd(s, bits) > 0L)
      for (k in seq_len(nlook)) {
        det[[(s - 1L) * nlook + k]] <- data.frame(
          sim = sims, intersection = paste(hyp_names[mem], collapse = ","), look = k,
          n.tested = det_n[, s, k], p = det_p[, s, k], z = det_z[, s, k],
          rejected = det_r[, s, k], stringsAsFactors = FALSE)
      }
    }
  }

  # A hypothesis is rejected when all its intersections have been rejected
  rej <- matrix(NA_integer_, nsim, m)
  for (j in seq_len(m)) {
    cols <- which(bitwAnd(seq_len(n_int), bits[j]) > 0L)
    mx <- rej_int[, cols[1L]]
    for (cc in cols[-1L]) {
      mx <- pmax(mx, rej_int[, cc])
    }
    rej[, j] <- mx
  }

  # Results
  dec <- vector("list", m)
  for (j in seq_len(m)) {
    rj <- !is.na(rej[, j])
    cutoff <- rep(NA_real_, nsim)
    if (!is.null(cut[[j]]) && any(rj)) {
      cutoff[rj] <- cut[[j]][cbind(which(rj), rej[rj, j])]
    }
    dec[[j]] <- data.frame(sim = sims, hypothesis = hyp_names[j], rejected = rj,
                           look = rej[, j], cutoff = cutoff, stringsAsFactors = FALSE)
  }
  decisions <- do.call(rbind, dec)
  decisions <- decisions[order(match(decisions$sim, sims),
                               match(decisions$hypothesis, hyp_names)), ]
  rownames(decisions) <- NULL
  n_rej <- as.integer(rowSums(!is.na(rej)))
  trials <- data.frame(sim = sims, n.rejected = n_rej,
                       n.selected = as.integer(rowSums(matrix(sel[, , nlook], nsim, m))))
  pr <- c(colMeans(!is.na(rej)), mean(n_rej > 0L), mean(n_rej == m))
  summ <- data.frame(quantity = c(hyp_names, "any", "all"), probability = unname(pr),
                     se = unname(sqrt(pr * (1 - pr) / nsim)), stringsAsFactors = FALSE)
  res <- list(decisions = decisions, trials = trials, summary = summ)
  if (details) {
    inter <- do.call(rbind, det)
    inter <- inter[order(match(inter$sim, sims), rep(seq_len(n_int), each = nsim * nlook),
                         inter$look), ]
    rownames(inter) <- NULL
    if (combination == "fisher") {
      names(inter)[names(inter) == "z"] <- "product"
    }
    res$intersections <- inter
  }
  res$weights <- w
  res$info.frac <- info.frac
  res$bounds <- upper
  res$combination <- combination
  res$intersection <- intersection
  res$alloc <- if (intersection == "dunnett") r_alloc else NULL
  res$nsim <- nsim
  class(res) <- "combtest_fast"
  res
}
