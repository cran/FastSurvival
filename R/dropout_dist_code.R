#' Checks of the distribution of the dropout
#'
#' Checks \code{d.dist}, \code{d.shape}, and \code{d.scale} of
#' \code{simdata_fast()} against the other dropout arguments, as the checks
#' of \code{e.dist}: with a distribution other than the (piecewise)
#' exponential, the dropout is given by its shape and scale instead of
#' hazards, medians, and breakpoints. Used by \code{simdata_fast()},
#' \code{id_hazard_args()}, and \code{trial_model()}.
#'
#' @inheritParams simdata_fast
#' @return The code of the distribution: 0 exponential, 1 Weibull, 2
#'   lognormal, 3 log-logistic.
#' @noRd
dropout_dist_code <- function(d.dist, d.shape, d.scale, d.hazard, d.median,
                              d.time) {
  if (!is.character(d.dist) || length(d.dist) != 1L ||
      !d.dist %in% c("exponential", "weibull", "lognormal", "loglogistic")) {
    stop("'d.dist' must be \"exponential\", \"weibull\", \"lognormal\", ",
         "or \"loglogistic\"")
  }
  code <- match(d.dist, c("exponential", "weibull", "lognormal",
                          "loglogistic")) - 1L
  if (code > 0L) {
    if (!is.null(d.hazard) || !is.null(d.median) || !is.null(d.time)) {
      stop("With 'd.dist = \"", d.dist, "\"', give 'd.shape' and 'd.scale' ",
           "instead of 'd.hazard', 'd.median', and 'd.time'")
    }
    if (is.null(d.shape) || is.null(d.scale)) {
      stop("'d.shape' and 'd.scale' must be supplied with 'd.dist = \"",
           d.dist, "\"'")
    }
  } else if (!is.null(d.shape) || !is.null(d.scale)) {
    stop("'d.shape' and 'd.scale' are used with 'd.dist' other than ",
         "\"exponential\"")
  }
  code
}
