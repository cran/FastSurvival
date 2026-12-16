#' Group Sequential Bounds from Simulated Trials under the Null Hypothesis
#'
#' @description
#' Determines efficacy bounds by alpha spending from the statistics of trials
#' simulated under the null hypothesis, without the normal approximation of
#' \code{\link{gsbound_fast}}. At each look the bound is set so that the
#' proportion of the simulated trials that cross it for the first time, among
#' those that have not crossed the bounds of the earlier looks, matches the
#' alpha spent at that look. This is useful for statistics whose values at the
#' looks are not jointly normal with the correlation \code{sqrt(t_j / t_k)},
#' such as the max-combo test, the Gehan and Tarone-Ware tests, the weighted
#' Kaplan-Meier test, or the restricted mean survival time with a horizon
#' that changes with the look.
#'
#' @details
#' The statistics are first put on the scale on which a large value favors
#' the treatment: Z statistics with \code{direction = "lower"} (the sign of
#' \code{logrank.z} of \code{\link{analysis_fast}}) are negated, and one-sided
#' p-values (\code{scale = "p"}) are converted to \code{qnorm(1 - p)}. With
#' N simulated trials and cumulative alpha \code{a_k} spent by look k (from
#' \code{\link{gsspend_fast}}), the number of trials that cross by look k is
#' the largest integer not above \code{N a_k}. The bound at look k is the
#' midpoint between the values of the statistic at look k of the trials still
#' in the study that are ranked at those numbers, so that the target number
#' of these trials cross it (more when values are tied). A missing statistic
#' never crosses a bound, as in \code{\link{simsummary_fast}}. When \code{N a_k}
#' leaves no trial to cross at look k, the bound is \code{Inf} with a warning;
#' more simulated trials are then needed.
#'
#' The bounds depend on the null scenario of the simulation (the hazard of the
#' control group, the accrual and the censoring) and carry Monte Carlo error:
#' the column \code{alpha.empirical} gives the proportion of the simulated
#' trials that cross by each look and \code{alpha.empirical.se} its binomial
#' standard error. With about \code{1e5} trials the standard error for a total
#' alpha of 0.025 is about 0.0005. Bounds by the normal approximation
#' (\code{\link{gsbound_fast}}) are deterministic and are the usual choice for
#' the log-rank test.
#'
#' @param stat Statistics of the trials simulated under the null hypothesis:
#'   a data frame from \code{\link{analysis_fast}} (one population and one
#'   comparison, with the columns \code{sim}, \code{look} and \code{col}), or
#'   a numeric matrix with one row per simulated trial and one column per
#'   look.
#' @param alpha One-sided type I error.
#' @param sf.eff,param.eff Alpha spending function and its parameter (see
#'   \code{\link{gsspend_fast}}).
#' @param info.frac Information fractions used for spending (strictly
#'   increasing and ending at 1). For a data frame with a \code{look.value}
#'   column (event-driven looks), the default is \code{look.value} divided by
#'   its value at the last look; for a matrix, and for looks at calendar
#'   times (\code{time.looks}, whose \code{look.value} is the calendar time),
#'   it must be given.
#' @param col For a data frame, the name of the column of the statistic.
#'   Defaults to \code{"logrank.z"}.
#' @param direction For \code{scale = "z"}, \code{"lower"} (default, the
#'   treatment is better when the statistic is small, as for
#'   \code{logrank.z}) or \code{"upper"}.
#' @param scale \code{"z"} for a statistic or \code{"p"} for a one-sided
#'   p-value in the direction of benefit (\code{side = 1} in
#'   \code{\link{analysis_fast}}).
#'
#' @return An object of class \code{c("gsbound_fast", "data.frame")} with the
#'   columns of \code{\link{gsbound_fast}} (the bounds \code{upper} on the
#'   benefit-positive scale, \code{lower} equal to \code{-Inf} at the interim
#'   looks and to \code{upper} at the last look, and \code{nominal.p}, which is
#'   the cutoff of the one-sided p-value when \code{scale = "p"}) and the
#'   columns \code{alpha.empirical} and \code{alpha.empirical.se}. The
#'   attributes \code{method} (\code{"simulation"}) and \code{nsim} record how
#'   the bounds were obtained.
#'
#' @seealso \code{\link{gsbound_fast}}, \code{\link{simsummary_fast}}
#'
#' @examples
#' # Null scenario: the same survival in both groups
#' d0 <- simdata_fast(nsim = 1000, n = c(150, 150), a.time = c(0, 12),
#'                    a.rate = 300 / 12, e.median = list(12, 12), seed = 1)
#' r0 <- analysis_fast(d0, control = 1, event.looks = c(100, 200), side = 1)
#' # Bounds for the log-rank statistic, close to those of gsbound_fast()
#' simbound_fast(r0, col = "logrank.z")
#' gsbound_fast(c(0.5, 1))
#'
#' \donttest{
#' # Bounds for the one-sided p-value of a max-combo test of two weights
#' # (proportional and late difference), which is computed by the
#' # deterministic TVPACK algorithm
#' r0mc <- analysis_fast(d0, control = 1, event.looks = c(100, 200),
#'                       stat = "maxcombo", mc.rho = c(0, 0), mc.gamma = c(0, 1),
#'                       side = 1)
#' simbound_fast(r0mc, col = "maxcombo.p", scale = "p")
#' }
#'
#' @export
simbound_fast <- function(stat, alpha = 0.025, sf.eff = "OF", param.eff = NULL,
                          info.frac = NULL, col = "logrank.z",
                          direction = c("lower", "upper"), scale = c("z", "p")) {
  direction <- match.arg(direction)
  scale <- match.arg(scale)
  .check_prob(alpha, "alpha")
  if (is.data.frame(stat)) {
    if (!is.character(col) || length(col) != 1L || !(col %in% names(stat))) {
      stop("'col' must name a column of 'stat'.", call. = FALSE)
    }
    if (!all(c("sim", "look") %in% names(stat))) {
      stop("'stat' must have the columns 'sim' and 'look'.", call. = FALSE)
    }
    for (v in intersect(c("population", "arm"), names(stat))) {
      if (length(unique(stat[[v]])) > 1L) {
        stop("'stat' must hold one population and one comparison.", call. = FALSE)
      }
    }
    if (anyDuplicated(stat[, c("sim", "look")]) > 0L) {
      stop("'stat' must have at most one row per simulation and look.", call. = FALSE)
    }
    sims <- sort(unique(stat$sim))
    looks <- sort(unique(stat$look))
    z <- matrix(NA_real_, length(sims), length(looks))
    z[cbind(match(stat$sim, sims), match(stat$look, looks))] <- stat[[col]]
    if (is.null(info.frac) && "look.value" %in% names(stat)) {
      if (.calendar_looks(stat)) {
        stop(paste0("'info.frac' must be given: the looks of 'stat' are at calendar times ",
                    "(its 'look.value' is the cutoff), not at numbers of events."),
             call. = FALSE)
      }
      lv <- stat$look.value[match(looks, stat$look)]
      info.frac <- as.numeric(lv) / as.numeric(lv[length(lv)])
    }
  } else if (is.matrix(stat) && is.numeric(stat)) {
    z <- stat
  } else {
    stop("'stat' must be a data frame from analysis_fast() or a numeric matrix.",
         call. = FALSE)
  }
  k_max <- ncol(z)
  nsim <- nrow(z)
  if (is.null(info.frac)) {
    stop("'info.frac' must be given.", call. = FALSE)
  }
  if (length(info.frac) != k_max) {
    stop("'info.frac' must have one value per look.", call. = FALSE)
  }
  .check_info_frac(info.frac)
  if (scale == "p") {
    z <- stats::qnorm(z, lower.tail = FALSE)
  } else if (direction == "lower") {
    z <- -z
  }
  a_cum <- gsspend_fast(info.frac, alpha, sf.eff, param.eff)
  upper <- rep(Inf, k_max)
  alive <- rep(TRUE, nsim)
  crossed <- 0
  emp <- numeric(k_max)
  for (k in seq_len(k_max)) {
    zk <- z[, k]
    ok <- alive & !is.na(zk)
    j <- floor(a_cum[k] * nsim + 1e-9) - crossed
    v <- sort(zk[ok], decreasing = TRUE)
    if (j >= 1 && length(v) > 0L) {
      j <- min(j, length(v))
      upper[k] <- if (j < length(v)) (v[j] + v[j + 1L]) / 2 else v[j] - 1
    } else if (a_cum[k] > (if (k > 1L) a_cum[k - 1L] else 0)) {
      warning(sprintf(paste("No simulated trial is left to cross the bound at look %d;",
                            "the bound is set to Inf. Use more simulated trials."), k),
              call. = FALSE)
    }
    cross_k <- ok & zk >= upper[k]
    crossed <- crossed + sum(cross_k)
    alive <- alive & !cross_k
    emp[k] <- crossed / nsim
  }
  out <- data.frame(look = seq_len(k_max), info.frac = info.frac,
                    alpha.spent = a_cum, beta.spent = NA_real_, upper = upper,
                    lower = c(rep(-Inf, k_max - 1L), upper[k_max]),
                    nominal.p = stats::pnorm(upper, lower.tail = FALSE),
                    alpha.empirical = emp,
                    alpha.empirical.se = sqrt(emp * (1 - emp) / nsim))
  attr(out, "method") <- "simulation"
  attr(out, "nsim") <- nsim
  class(out) <- c("gsbound_fast", "data.frame")
  out
}
