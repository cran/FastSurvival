#' Spending at the observed information for gsbound_fast()
#'
#' Checks the arguments \code{info}, \code{info.max} and \code{final} of
#' \code{\link{gsbound_fast}} and converts them into the arguments of the
#' computation with \code{sf.eff = "user"}: the information fractions
#' \code{info / info[K]} (which give the correlations \code{sqrt(I_j / I_k)})
#' and the cumulative proportions of \code{alpha} spent at the looks
#' (\code{.spend_observed()}; for \code{sf.eff = "HP"}, the proportions of the
#' fixed interim bounds with these correlations).
#'
#' @inheritParams gsbound_fast
#' @return \code{NULL} when \code{info} is \code{NULL}; otherwise a list with
#'   \code{info.frac}, \code{sf.eff} (\code{"user"}) and \code{param.eff} of
#'   the computation (with \code{final = FALSE}, with a final look added at
#'   twice the last information, which spends the rest of \code{alpha}),
#'   \code{time} (\code{info / info.max}, or \code{info / info[K]} without
#'   \code{info.max}), \code{props} (the cumulative proportions of
#'   \code{alpha} at the given looks) and \code{extended} (whether the final
#'   look was added).
#' @noRd
.gsbound_observed <- function(info.frac, info, info.max, final, alpha, sf.eff, param.eff,
                              futility, corr) {
  if (is.null(info)) {
    if (is.null(info.frac)) {
      stop("Give 'info.frac', or 'info' with 'info.max'.", call. = FALSE)
    }
    if (!is.null(info.max) || !isTRUE(final)) {
      stop("'info.max' and 'final' are used only with 'info'.", call. = FALSE)
    }
    return(NULL)
  }
  if (!is.null(info.frac)) {
    stop("Give either 'info.frac' or 'info', not both.", call. = FALSE)
  }
  if (!is.numeric(info) || length(info) < 1L || anyNA(info) || any(!is.finite(info)) ||
      any(info <= 0) || (length(info) > 1L && any(diff(info) <= 0))) {
    stop("'info' must be positive, finite and strictly increasing.", call. = FALSE)
  }
  if (!is.logical(final) || length(final) != 1L || is.na(final)) {
    stop("'final' must be TRUE or FALSE.", call. = FALSE)
  }
  if (futility == "beta") {
    stop("futility = \"beta\" is not available with 'info'.", call. = FALSE)
  }
  if (!is.null(corr)) {
    stop("'corr' is given by 'info' (sqrt(info[j] / info[k])); do not give it.",
         call. = FALSE)
  }
  .check_prob(alpha, "alpha")
  if (!is.character(sf.eff) || length(sf.eff) != 1L || is.na(sf.eff)) {
    stop("'sf.eff' must be one of \"OF\", \"Pocock\", \"HSD\", \"power\", \"user\", \"HP\".",
         call. = FALSE)
  }
  need_max <- !(sf.eff %in% c("user", "HP"))
  if (need_max || !is.null(info.max)) {
    if (!is.numeric(info.max) || length(info.max) != 1L || is.na(info.max) ||
        !is.finite(info.max) || info.max <= 0) {
      stop("'info.max' must be a positive number.", call. = FALSE)
    }
  }
  k <- length(info)
  tf <- info / info[k]
  if (identical(sf.eff, "HP")) {
    # the fixed interim bounds with the correlations of the observed
    # information; without the final look, a later look is added so that
    # the last given look is an interim look
    ext <- if (final) info else c(info, 2 * info[k])
    te <- ext / ext[length(ext)]
    props <- .hp_props(alpha, param.eff, sqrt(outer(te, te, pmin) / outer(te, te, pmax)))
    props <- props[seq_len(k)]
  } else {
    if (identical(sf.eff, "user") && final &&
        (!is.numeric(param.eff) || length(param.eff) != k || is.na(param.eff[k]) ||
         abs(param.eff[k] - 1) > 1e-12)) {
      stop("With sf.eff = \"user\" and final = TRUE, 'param.eff' must end at 1.",
           call. = FALSE)
    }
    props <- as.numeric(.spend_observed(matrix(info, 1L), info.max, alpha, sf.eff,
                                        param.eff, final)) / alpha
  }
  props <- pmin(props, 1)
  time <- if (is.null(info.max)) tf else info / info.max
  if (!final) {
    # the last given look is an interim look: a final look is added (at
    # twice its information, spending the rest of alpha) so that the
    # bounds of the given looks are computed as interim bounds; it does
    # not change them and is dropped by gsbound_fast()
    ext <- c(info, 2 * info[k])
    return(list(info.frac = ext / ext[k + 1L], sf.eff = "user", param.eff = c(props, 1),
                time = time, props = props, extended = TRUE))
  }
  list(info.frac = tf, sf.eff = "user", param.eff = props, time = time, props = props,
       extended = FALSE)
}
