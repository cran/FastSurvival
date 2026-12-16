#' Critical values of the Fisher combination test from an alpha spending
#'
#' Computes the critical values \code{c_k} of the weighted Fisher combination
#' test \code{prod_(i <= k) p_i^(v_i) <= c_k} (Bauer and Koehne 1994;
#' Wassmer 1999) so that the probability of a rejection at look k or before
#' is the cumulative \code{alpha} of look k when the stage-wise p-values are
#' independent and uniform. With \code{E_i = -log(p_i)}, independent standard
#' exponential variables, the statistic is \code{S_k = sum_(i <= k) v_i E_i}
#' and the rejection region \code{S_k >= b_k = -log(c_k)}. The critical value
#' of the first look is \code{alpha_1}. For later looks, \code{f_k} is the
#' density of \code{S_k} on the trials that continue past the looks before
#' k: \code{f_1(s) = exp(-s)} and
#' \code{f_k(s) = J_k(s) / v_k} with
#' \code{J_k(s) = int_0^min(s, b_(k-1)) exp(-(s - x) / v_k) f_(k-1)(x) dx}.
#' For \code{b_k >= b_(k-1)} (critical values that do not increase), the
#' probability of a rejection at look k is
#' \code{J_k(b_(k-1)) exp(-(b_k - b_(k-1)) / v_k)}, which gives \code{b_k} in
#' closed form. \code{J_k} is computed on panels of width at most 0.5 between
#' the points \code{0, b_1, ..., b_(k-1)} (where the densities are not
#' smooth), each with a Gauss-Legendre rule of 16 points and its integration
#' matrix for the integrals up to the nodes; beyond \code{b_(k-1)} the density
#' is \code{J_k(b_(k-1)) exp(-(s - b_(k-1)) / v_k) / v_k}. As in
#' \code{getDesignFisher()} of rpact, the critical values must not increase
#' over the looks: an increment of \code{alpha} that is too large for this
#' stops with an error.
#'
#' @param alpha Cumulative type I error spent at the looks (increasing).
#' @param v Exponents of the stage-wise p-values, one per look, with
#'   \code{v[1] = 1}.
#' @return The critical values, one per look.
#' @noRd
.fisher_crit <- function(alpha, v) {
  nlook <- length(alpha)
  da <- diff(c(0, alpha))
  if (any(!is.finite(da)) || any(da <= 0) || alpha[nlook] >= 1) {
    stop(paste0("The cumulative type I error spent must increase at every look and stay ",
                "below 1 for the Fisher combination test."), call. = FALSE)
  }
  b <- numeric(nlook)
  b[1L] <- -log(alpha[1L])
  if (nlook > 1L) {
    gl <- .gauss_legendre(16L)
    xg <- (gl$x + 1) / 2
    # Panels [a, a + wd) with the density of the continuing trials at the
    # nodes: f_1(s) = exp(-s) on [0, b_1)
    panels <- function(lo, hi) {
      if (hi <= lo) {
        return(list(a = numeric(0), wd = numeric(0)))
      }
      np <- max(1L, as.integer(ceiling((hi - lo) / 0.5)))
      edge <- lo + (hi - lo) * (0:np) / np
      list(a = edge[-(np + 1L)], wd = diff(edge))
    }
    pn <- panels(0, b[1L])
    a <- pn$a
    wd <- pn$wd
    xs <- a + outer(wd, xg)
    fx <- exp(-xs)
    for (k in 2:nlook) {
      vk <- v[k]
      rel <- xs - a
      phi <- exp(rel / vk) * fx
      part <- (phi %*% t(gl$s)) * (wd / 2)
      full <- as.vector(phi %*% gl$w) * (wd / 2)
      np <- length(a)
      js <- numeric(np + 1L)
      for (p in seq_len(np)) {
        js[p + 1L] <- exp(-wd[p] / vk) * (js[p] + full[p])
      }
      jb <- js[np + 1L]
      if (da[k] > jb * (1 + 1e-12)) {
        stop(sprintf(paste0("The type I error spent at look %d (%s) is too large for the ",
                            "Fisher combination test: its critical value would exceed that ",
                            "of look %d."), k, format(signif(da[k], 4)), k - 1L), call. = FALSE)
      }
      b[k] <- b[k - 1L] + max(0, vk * (log(jb) - log(da[k])))
      if (k < nlook) {
        fx <- exp(-rel / vk) * (js[seq_len(np)] + part) / vk
        pn <- panels(b[k - 1L], b[k])
        xn <- pn$a + outer(pn$wd, xg)
        fx <- rbind(fx, (jb / vk) * exp(-(xn - b[k - 1L]) / vk))
        xs <- rbind(xs, xn)
        a <- c(a, pn$a)
        wd <- c(wd, pn$wd)
      }
    }
  }
  exp(-b)
}
