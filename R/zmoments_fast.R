#' Moments of the Z Statistics of Simulated Trials
#'
#' @description
#' Estimates, from simulated trials, the mean, the standard deviation and the
#' correlations of the Z statistics of one or more hypotheses at their looks,
#' with their Monte Carlo standard errors. This is the simulation counterpart
#' of the approximate moments of the log-rank statistics of
#' DesignComplexSurvival (\code{lr_moments()} and \code{lr_cov()}); the mean
#' and the covariance can be passed to \code{\link{condpower_fast}} with
#' \code{under = "mean"}.
#'
#' @details
#' The statistics are put on the scale on which a large value favors the
#' treatment: with \code{direction = "lower"} (the sign of \code{logrank.z}
#' of \code{\link{analysis_fast}}) they are negated. The moments are computed
#' from the trials in which every statistic is available (complete cases);
#' their number is \code{n}. The standard errors are those of large samples:
#' \code{sd / sqrt(n)} for the mean, \code{sd / sqrt(2 (n - 1))} for the
#' standard deviation and \code{(1 - r^2) / sqrt(n)} for a correlation
#' \code{r} (for normally distributed statistics).
#'
#' @param data A data frame from \code{\link{analysis_fast}} with one
#'   population and one comparison (one hypothesis), or a named list of such
#'   data frames (one per hypothesis) that hold the same simulated trials.
#' @param col Name of the column with the Z statistic, one value or one per
#'   hypothesis. Defaults to \code{"logrank.z"}.
#' @param direction \code{"lower"} (default; the treatment is better when the
#'   statistic is small, as for \code{logrank.z}) or \code{"upper"}, one value
#'   or one per hypothesis.
#'
#' @return A list with the mean vector \code{mean}, the covariance matrix
#'   \code{sigma}, the standard deviations \code{sd} and the correlation
#'   matrix \code{cor} of the statistics, named \code{"1"}, \code{"2"}, ...
#'   by look for one hypothesis and \code{"<hypothesis>.<look>"} for several;
#'   their standard errors \code{se.mean}, \code{se.sd} and \code{se.cor}
#'   (zero on the diagonal); the number of complete trials \code{n} and of
#'   simulated trials \code{nsim}; and a data frame \code{looks} with one row
#'   per statistic (\code{hypothesis}, \code{look}, \code{mean}, \code{sd},
#'   \code{se.mean}, \code{se.sd} and the number of trials in which the
#'   statistic is available, \code{n.available}).
#'
#' @seealso \code{\link{condpower_fast}}, \code{\link{graphtest_fast}}
#'
#' @examples
#' d <- simdata_fast(nsim = 500, n = c(200, 200), a.time = c(0, 12),
#'                   a.rate = 400 / 12, e.median = list(12, 16), seed = 1)
#' r <- analysis_fast(d, control = 1, event.looks = c(100, 200, 300), side = 1)
#' zm <- zmoments_fast(r)
#' zm$looks
#' round(zm$cor, 3)
#' # Conditional power under these moments
#' b <- gsbound_fast(c(1, 2, 3) / 3)
#' head(condpower_fast(r, look = 1, bounds = b, under = "mean",
#'                     mean = zm$mean, sigma = zm$sigma))
#'
#' @export
zmoments_fast <- function(data, col = "logrank.z", direction = "lower") {
  single <- is.data.frame(data)
  if (single) {
    data <- list(data)
  } else if (!is.list(data) || length(data) == 0L || is.null(names(data)) ||
             any(names(data) == "") || anyDuplicated(names(data)) > 0L) {
    stop(paste0("'data' must be a data frame from analysis_fast() or a named list of ",
                "such data frames."), call. = FALSE)
  }
  m <- length(data)
  if (!is.character(col) || !(length(col) %in% c(1L, m)) || anyNA(col)) {
    stop("'col' must have one value or one value per hypothesis.", call. = FALSE)
  }
  if (!is.character(direction) || !(length(direction) %in% c(1L, m)) ||
      !all(direction %in% c("lower", "upper"))) {
    stop("'direction' must be \"lower\" or \"upper\", one value or one per hypothesis.",
         call. = FALSE)
  }
  col <- rep_len(col, m)
  direction <- rep_len(direction, m)
  sims <- NULL
  z_list <- vector("list", m)
  lab_list <- vector("list", m)
  hyp_list <- vector("list", m)
  look_list <- vector("list", m)
  for (i in seq_len(m)) {
    d <- data[[i]]
    lab <- if (single) "'data'" else sprintf("the data of %s", names(data)[i])
    if (!is.data.frame(d) || !all(c("sim", "look", col[i]) %in% names(d))) {
      stop(sprintf("%s must be a data frame with the columns 'sim', 'look' and '%s'.",
                   lab, col[i]), call. = FALSE)
    }
    for (v in intersect(c("population", "arm"), names(d))) {
      if (length(unique(d[[v]])) > 1L) {
        stop(sprintf("%s must hold one population and one comparison.", lab), call. = FALSE)
      }
    }
    if (anyDuplicated(d[, c("sim", "look")]) > 0L) {
      stop(sprintf("%s must have at most one row per simulation and look.", lab),
           call. = FALSE)
    }
    s_i <- sort(unique(d$sim))
    if (is.null(sims)) {
      sims <- s_i
    } else if (!identical(s_i, sims)) {
      stop("All hypotheses must hold the same simulated trials.", call. = FALSE)
    }
    looks <- sort(unique(d$look))
    zi <- matrix(NA_real_, length(sims), length(looks))
    zi[cbind(match(d$sim, sims), match(d$look, looks))] <- as.numeric(d[[col[i]]])
    if (direction[i] == "lower") {
      zi <- -zi
    }
    z_list[[i]] <- zi
    lab_list[[i]] <- if (single) as.character(looks) else paste0(names(data)[i], ".", looks)
    hyp_list[[i]] <- rep(if (single) "" else names(data)[i], length(looks))
    look_list[[i]] <- looks
  }
  z <- do.call(cbind, z_list)
  labels <- unlist(lab_list)
  colnames(z) <- labels
  complete <- rowSums(is.na(z)) == 0
  n <- sum(complete)
  if (n < 3L) {
    stop("At least three simulated trials with all statistics are needed.", call. = FALSE)
  }
  zc <- z[complete, , drop = FALSE]
  mu <- colMeans(zc)
  sigma <- stats::cov(zc)
  sdv <- sqrt(diag(sigma))
  cr <- sigma / outer(sdv, sdv)
  diag(cr) <- 1
  se.cor <- (1 - cr^2) / sqrt(n)
  diag(se.cor) <- 0
  names(sdv) <- labels
  looks_df <- data.frame(hypothesis = unlist(hyp_list), look = unlist(look_list),
                         mean = unname(mu), sd = unname(sdv),
                         se.mean = unname(sdv) / sqrt(n),
                         se.sd = unname(sdv) / sqrt(2 * (n - 1)),
                         n.available = unname(colSums(!is.na(z))),
                         stringsAsFactors = FALSE)
  list(mean = mu, sigma = sigma, sd = sdv, cor = cr, se.mean = sdv / sqrt(n),
       se.sd = sdv / sqrt(2 * (n - 1)), se.cor = se.cor, n = n, nsim = length(sims),
       looks = looks_df)
}
