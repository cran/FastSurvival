#' Conditional Power of Simulated Trials at an Interim Look
#'
#' @description
#' Computes, for every simulated trial, the probability that the trial
#' crosses an efficacy bound at a later look, given its statistic at an
#' interim look, under a chosen distribution of the statistics. This is the
#' conditional power (Jennison and Turnbull 2025, Section 11.2) of
#' \code{ms_cond_power()} of the DesignComplexSurvival
#' package and of \code{gsCP()} of gsDesign, applied to the output of
#' \code{\link{analysis_fast}} so that, for example, the sample size or the
#' number of events can be re-estimated trial by trial.
#'
#' @details
#' At the interim look j with the statistic z (on the scale on which a large
#' value favors the treatment, as for \code{\link{gsbound_fast}}), the
#' statistics of the later looks given \code{Z_j = z} have the conditional
#' normal distribution of the joint normal distribution chosen by
#' \code{under}. The conditional power \code{cond.power} is the probability
#' that, at some later look k, the statistic crosses the efficacy bound
#' \code{upper} after the statistics of the looks between j and k have stayed
#' between the futility bound \code{lower} and the efficacy bound;
#' \code{cond.power.nonbinding} leaves out the futility bounds of the later
#' interim looks (a trial that continues despite non-binding futility
#' bounds). As in DesignComplexSurvival and gsDesign, the conditioning uses
#' the statistic at the interim look only, not the fact that the trial did
#' not stop at the earlier looks.
#'
#' The distributions (\code{under}):
#' \describe{
#'   \item{\code{"trend"}}{The current trend (Ortega-Villa et al. 2025): a
#'     constant hazard ratio \code{exp(-z / sqrt(p0 p1 d_j))} estimated from
#'     z, where p0 and p1 are
#'     the allocation probabilities (\code{alloc}) and \code{d_j} the events
#'     of the trial at the interim look (\code{n.event}), so that the mean of
#'     the statistic at a later look k is \code{z sqrt(d_k / d_j)}, with the
#'     correlations \code{sqrt(d_j / d_k)}.}
#'   \item{\code{"hr"}}{A constant hazard ratio \code{hr}: the mean at look k
#'     is \code{-log(hr) sqrt(p0 p1 d_k)}, with the same correlations.}
#'   \item{\code{"null"}}{Mean zero with the same correlations; the result
#'     is the conditional type I error.}
#'   \item{\code{"mean"}}{The mean vector \code{mean} and the covariance
#'     matrix \code{sigma} of the statistics at all looks, the same for all
#'     trials, for example from \code{\link{zmoments_fast}} or from
#'     \code{ms_power()} of DesignComplexSurvival (its \code{"design"} and
#'     \code{"scenario"}).}
#' }
#' \code{"trend"}, \code{"hr"} and \code{"null"} use the Schoenfeld
#' approximation with the events as the information: \code{d_k} are the
#' events of the later looks, by default the targets of the looks
#' (\code{look.value} of event-driven looks), or the values given in
#' \code{events}. A trial whose events of the later looks are not above its
#' events at the interim look gets \code{NA} with a warning.
#'
#' With \code{"trend"}, \code{"hr"} and \code{"null"} the statistics have
#' independent increments, and the probabilities are computed in C++ by the
#' recursion of Armitage, McPherson and Rowe (1969) with the numerical
#' integration of gsDesign (its grid and Simpson's rule; Jennison and
#' Turnbull 2025, Section 31.2); the
#' parameter \code{r} of the grid (18, as in gsDesign, by default) gives an
#' error below \code{1e-6}, and the error decreases as \code{r^-4} (at most
#' 5.4e-7 with \code{r = 18} and 1.1e-8 with \code{r = 48} in 600 random
#' cases checked against a fine grid; tools/condpower in the development
#' repository).
#' With one later look the probability is a normal probability. With
#' \code{"mean"} the probabilities are computed for every trial by the
#' multivariate normal integration of \code{\link{gsprob_fast}}, which is
#' slower (about 1 ms per trial). The code that conditions the statistics and
#' integrates them for \code{"mean"} is that of \code{ms_cond_power()} of
#' DesignComplexSurvival (version 0.4.0), which has the same author. The
#' columns \code{cond.power} and \code{cond.power.nonbinding} correspond to
#' the elements \code{cond_power} and \code{cond_power_nonbinding} of the
#' result of \code{ms_cond_power()}.
#'
#' The column \code{crossed} records whether the statistic of the trial
#' crossed the efficacy bound at the interim look or before it
#' (\code{"efficacy"}; such a trial has stopped and its conditional power is
#' \code{NA}), fell below the futility bound there or before
#' (\code{"futility"}; its conditional power is computed, since a trial may
#' continue despite a non-binding futility bound), or neither
#' (\code{"none"}). A trial whose statistic at the interim look is missing
#' (for example a look that was not reached) gets \code{NA}.
#'
#' @param data A data frame from \code{\link{analysis_fast}} with one
#'   population and one comparison, with the columns \code{sim}, \code{look},
#'   \code{col} and, unless \code{under = "mean"}, \code{n.event}.
#' @param look The interim look (an integer from 1 to the number of looks of
#'   \code{bounds} minus 1).
#' @param bounds A data frame with the columns \code{upper} and \code{lower},
#'   one row per look, on the benefit-positive scale, such as the result of
#'   \code{\link{gsbound_fast}} or \code{\link{simbound_fast}}.
#' @param under The distribution of the statistics: \code{"trend"}
#'   (default), \code{"hr"}, \code{"null"} or \code{"mean"} (see Details).
#' @param hr Hazard ratio (treatment versus control) for \code{under = "hr"}.
#' @param mean,sigma Mean vector and covariance matrix of the statistics at
#'   all looks, on the benefit-positive scale, for \code{under = "mean"}.
#' @param events The events of the looks after \code{look}: \code{NULL}
#'   (default) for the \code{look.value} of these looks in \code{data}
#'   (event-driven looks; for looks at calendar times it must be given), a
#'   numeric vector with one value per later look, or a matrix with one row
#'   per simulated trial (in increasing order of \code{sim}) and one column
#'   per later look. Not used with \code{under = "mean"}.
#' @param alloc Allocation ratio of the control and the treatment group (for
#'   \code{"trend"} and \code{"hr"}). Defaults to \code{c(1, 1)}.
#' @param col Name of the column of \code{data} with the Z statistic.
#'   Defaults to \code{"logrank.z"}.
#' @param direction \code{"lower"} (default; the treatment is better when the
#'   statistic is small, as for \code{logrank.z}) or \code{"upper"}.
#' @param r Parameter of the grid of the numerical integration (an integer of
#'   at least 2). Defaults to 18.
#'
#' @return A data frame with one row per simulated trial: \code{sim}, the
#'   statistic at the interim look on the benefit-positive scale \code{z},
#'   the events at the interim look \code{events} (\code{NA} when
#'   \code{data} has no column \code{n.event}), the hazard ratio of
#'   \code{"trend"} and \code{"hr"} \code{hr} (\code{NA} otherwise),
#'   \code{crossed} (see Details), \code{cond.power} and
#'   \code{cond.power.nonbinding}. The attributes \code{look} and
#'   \code{under} record the inputs.
#'
#' @references
#' Armitage P, McPherson CK, Rowe BC (1969). Repeated significance tests on
#' accumulating data. Journal of the Royal Statistical Society, Series A
#' 132:235-244.
#'
#' Jennison C, Turnbull BW (2025). Group Sequential and Adaptive Methods for
#' Clinical Trials, second edition. Chapman and Hall/CRC, Boca Raton.
#'
#' Ortega-Villa AM, Grieco MC, Rubenstein K, Wang J, Proschan MA (2025).
#' Futility monitoring in clinical trials. Statistics in Medicine 44:e70157.
#'
#' @seealso \code{\link{gsbound_fast}}, \code{\link{zmoments_fast}},
#'   \code{\link{cutoff_fast}}
#'
#' @examples
#' # Three looks at 100, 200 and 300 events, hazard ratio 0.75
#' d <- simdata_fast(nsim = 200, n = c(200, 200), a.time = c(0, 12),
#'                   a.rate = 400 / 12, e.median = list(12, 16), seed = 1)
#' r <- analysis_fast(d, control = 1, event.looks = c(100, 200, 300), side = 1)
#' b <- gsbound_fast(c(1, 2, 3) / 3, futility = "fixed", fut.bound = c(0, 0.5))
#' cp <- condpower_fast(r, look = 1, bounds = b)
#' head(cp)
#' # Conditional power under the hazard ratio of the design
#' head(condpower_fast(r, look = 1, bounds = b, under = "hr", hr = 0.75))
#'
#' @export
condpower_fast <- function(data, look, bounds,
                           under = c("trend", "hr", "null", "mean"),
                           hr = NULL, mean = NULL, sigma = NULL, events = NULL,
                           alloc = c(1, 1), col = "logrank.z",
                           direction = c("lower", "upper"), r = 18L) {
  under <- match.arg(under)
  direction <- match.arg(direction)
  if (!is.data.frame(bounds) || !all(c("upper", "lower") %in% names(bounds))) {
    stop(paste0("'bounds' must be a data frame with the columns 'upper' and 'lower', ",
                "such as the result of gsbound_fast()."), call. = FALSE)
  }
  upper <- as.numeric(bounds$upper)
  lower <- as.numeric(bounds$lower)
  k_max <- length(upper)
  if (k_max < 2L || anyNA(upper) || anyNA(lower)) {
    stop("'bounds' must have at least two looks and no missing bound.", call. = FALSE)
  }
  if (!is.numeric(look) || length(look) != 1L || is.na(look) || look != round(look) ||
      look < 1 || look > k_max - 1L) {
    stop(sprintf("'look' must be an interim look, an integer from 1 to %d.", k_max - 1L),
         call. = FALSE)
  }
  look <- as.integer(look)
  if (!is.numeric(r) || length(r) != 1L || is.na(r) || r != round(r) || r < 2) {
    stop("'r' must be an integer of at least 2.", call. = FALSE)
  }
  if (under == "hr") {
    if (!is.numeric(hr) || length(hr) != 1L || !is.finite(hr) || !(hr > 0)) {
      stop("'hr' must be a positive number for under = \"hr\".", call. = FALSE)
    }
  } else if (!is.null(hr)) {
    stop("'hr' is used only with under = \"hr\".", call. = FALSE)
  }
  if (under == "mean") {
    if (!is.numeric(mean) || length(mean) != k_max || anyNA(mean)) {
      stop(sprintf("'mean' must be a numeric vector with one value per look (%d).", k_max),
           call. = FALSE)
    }
    .check_sigma(sigma, k_max, "sigma")
    if (!is.null(events)) {
      stop("'events' is not used with under = \"mean\".", call. = FALSE)
    }
  } else if (!is.null(mean) || !is.null(sigma)) {
    stop("'mean' and 'sigma' are used only with under = \"mean\".", call. = FALSE)
  }
  if (!is.numeric(alloc) || length(alloc) != 2L || anyNA(alloc) || any(alloc <= 0)) {
    stop("'alloc' must hold two positive numbers.", call. = FALSE)
  }
  p <- alloc / sum(alloc)
  need <- c("sim", "look", col, if (under != "mean") "n.event")
  if (!is.data.frame(data) || !is.character(col) || length(col) != 1L ||
      !all(need %in% names(data))) {
    stop(sprintf("'data' must be a data frame from analysis_fast() with the columns %s.",
                 paste(sprintf("'%s'", need), collapse = ", ")), call. = FALSE)
  }
  for (v in intersect(c("population", "arm"), names(data))) {
    if (length(unique(data[[v]])) > 1L) {
      stop("'data' must hold one population and one comparison.", call. = FALSE)
    }
  }
  if (anyDuplicated(data[, c("sim", "look")]) > 0L) {
    stop("'data' must have at most one row per simulation and look.", call. = FALSE)
  }

  # Statistics of the looks 1 to 'look' (benefit-positive scale)
  sims <- sort(unique(data$sim))
  nsim <- length(sims)
  rr <- match(data$sim, sims)
  in_k <- !is.na(data$look) & data$look >= 1 & data$look <= look
  zmat <- matrix(NA_real_, nsim, look)
  zmat[cbind(rr[in_k], as.integer(data$look[in_k]))] <- as.numeric(data[[col]][in_k])
  if (direction == "lower") {
    zmat <- -zmat
  }
  z <- zmat[, look]
  crossed <- rep("none", nsim)
  for (k in seq_len(look)) {
    zk <- zmat[, k]
    crossed[!is.na(zk) & zk >= upper[k]] <- "efficacy"
  }
  for (k in seq_len(look)) {
    zk <- zmat[, k]
    crossed[crossed == "none" & !is.na(zk) & zk < lower[k]] <- "futility"
  }
  d_j <- rep(NA_real_, nsim)
  if ("n.event" %in% names(data)) {
    at <- !is.na(data$look) & data$look == look
    d_j[rr[at]] <- as.numeric(data$n.event[at])
  }

  fut <- seq.int(look + 1L, k_max)
  nf <- length(fut)
  lo_nb <- c(rep(-Inf, nf - 1L), lower[k_max])
  cp <- rep(NA_real_, nsim)
  cpn <- rep(NA_real_, nsim)
  hr_out <- rep(NA_real_, nsim)
  todo <- is.finite(z) & crossed != "efficacy"

  if (under == "mean") {
    for (i in which(todo)) {
      cpi <- .cond_probs(mean, sigma, look, z[i], lower, upper)
      cp[i] <- cpi$cond.power
      cpn[i] <- cpi$cond.power.nonbinding
    }
  } else {
    if (is.null(events)) {
      if (!("look.value" %in% names(data))) {
        stop("'events' must be given, since 'data' has no column 'look.value'.",
             call. = FALSE)
      }
      if (.calendar_looks(data)) {
        stop(paste0("'events' must be given: the looks of 'data' are at calendar times ",
                    "(its 'look.value' is the cutoff), not at numbers of events."),
             call. = FALSE)
      }
      lv <- as.numeric(data$look.value[match(fut, data$look)])
      if (anyNA(lv)) {
        stop(paste0("'data' must hold the looks after 'look' with their 'look.value', ",
                    "or 'events' must be given."), call. = FALSE)
      }
      d_f <- matrix(lv, nsim, nf, byrow = TRUE)
    } else if (is.matrix(events)) {
      if (!is.numeric(events) || nrow(events) != nsim || ncol(events) != nf) {
        stop(sprintf(paste0("'events' must be a numeric matrix with one row per simulated ",
                            "trial (%d) and one column per later look (%d)."), nsim, nf),
             call. = FALSE)
      }
      d_f <- matrix(as.numeric(events), nsim, nf)
    } else {
      if (!is.numeric(events) || length(events) != nf || anyNA(events)) {
        stop(sprintf("'events' must have one value per later look (%d).", nf),
             call. = FALSE)
      }
      d_f <- matrix(as.numeric(events), nsim, nf, byrow = TRUE)
    }
    inc <- if (nf > 1L) {
      rowSums(d_f[, -1L, drop = FALSE] <= d_f[, -nf, drop = FALSE]) == 0
    } else {
      rep(TRUE, nsim)
    }
    ok_info <- is.finite(d_j) & d_j > 0 & rowSums(!is.finite(d_f)) == 0 &
      d_f[, 1L] > d_j & inc
    bad <- todo & !ok_info
    if (any(bad)) {
      warning(sprintf(paste("For %d simulated trials the events of the later looks are not",
                            "above the events at look %d; their conditional power is NA."),
                      sum(bad), look), call. = FALSE)
    }
    todo <- todo & ok_info
    theta <- switch(under,
                    trend = z / sqrt(d_j),
                    hr = rep(-log(hr) * sqrt(p[1L] * p[2L]), nsim),
                    null = rep(0, nsim))
    if (under == "trend") {
      hr_out <- exp(-z / sqrt(p[1L] * p[2L] * d_j))
    } else if (under == "hr") {
      hr_out <- rep(hr, nsim)
    }
    idx <- which(todo)
    if (length(idx) > 0L) {
      z_i <- z[idx]
      d_i <- d_j[idx]
      f_i <- d_f[idx, , drop = FALSE]
      th_i <- theta[idx]
      cp[idx] <- condpower_core(z_i, d_i, f_i, th_i, lower[fut], upper[fut], as.integer(r))
      cpn[idx] <- if (nf > 1L) {
        condpower_core(z_i, d_i, f_i, th_i, lo_nb, upper[fut], as.integer(r))
      } else {
        cp[idx]
      }
    }
  }
  out <- data.frame(sim = sims, z = z, events = d_j, hr = hr_out, crossed = crossed,
                    cond.power = cp, cond.power.nonbinding = cpn,
                    stringsAsFactors = FALSE)
  attr(out, "look") <- look
  attr(out, "under") <- under
  out
}
