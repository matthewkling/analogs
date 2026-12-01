# Sigma dissimilarity (Mahony et al. 2017) ------------------------------------
#
# A Mahalanobis distance D between points in k dimensions is re-expressed as
# the one-dimensional distance (in standard deviations) with the same
# chi-square percentile:  sigma = sqrt(qchisq(pchisq(D^2, k), 1)).
# sigma rises monotonically with D for fixed k, so thresholds convert once
# and nearest-neighbor ordering is unchanged; only kernel weights and
# reported distances need the per-pair conversion.


# Map a radius between chi distributions: the value with the same percentile
# under `to` degrees of freedom as `r` has under `from`. Small radii use lower
# tails and large radii upper tails, both on the log scale, so the mapping
# stays accurate where the plain form rounds the percentile to 0 or 1 (e.g.
# sigma would otherwise saturate near 8).
.chisq_rescale <- function(r, from, to) {
      if (from == to) return(r)
      x <- r^2
      lo <- stats::pchisq(x, from, log.p = TRUE)
      use_lo <- !is.na(lo) & lo < log(0.5)
      out <- x                     # keeps dims
      out[] <- NA_real_
      out[use_lo] <- stats::qchisq(lo[use_lo], to, log.p = TRUE)
      hi <- !use_lo & !is.na(lo)
      out[hi] <- stats::qchisq(
            stats::pchisq(x[hi], from, lower.tail = FALSE, log.p = TRUE),
            to, lower.tail = FALSE, log.p = TRUE)
      sqrt(out)
}

.dist_to_sigma <- function(D, k) .chisq_rescale(D, k, 1)
.sigma_to_dist <- function(s, k) .chisq_rescale(s, 1, k)


# Lookup table of the environmental kernel weight w(sigma(D)) on an even grid
# over [0, d_end], for the C++ hot loop (linear interpolation, which also
# skips the kernel's exp). Attributes carry what the engine needs beyond the
# table: d_end, sigma there (s_end), and the constants of the large-D tail
# sigma^2 ~ D^2 - (k - 1) log(D^2) + C, with C fitted at d_end so the two
# pieces meet. The grid stops at `max_d` (no analogs lie beyond), at
# sigma = 30 (where the tail's error falls below ~1e-3 sigma), or, for a
# Gaussian, at 40 theta (where the weight underflows); its spacing resolves
# theta. Returns NULL for k = 1, where sigma equals D and the kernel's closed
# form is used directly.
.env_sigma_table <- function(k, max_d = Inf, kernel, theta) {
      if (k == 1L) return(NULL)
      theta <- if (is.null(theta) || is.na(theta)) 1 else theta
      s_cap <- if (kernel == "gaussian") min(30, 40 * theta) else 30
      d_end <- min(max_d, .sigma_to_dist(s_cap, k))
      h <- min(0.005, theta / 50)
      n <- as.integer(min(65536, max(1024, ceiling(d_end / h)))) + 1L
      D <- seq(0, d_end, length.out = n)
      s <- .dist_to_sigma(D, k)
      s_end <- s[n]
      structure(.kernel_weight_fn(kernel, theta)(s),
                d_end  = d_end,
                s_end  = s_end,
                tail_c = s_end^2 - d_end^2 + (k - 1) * log(d_end^2),
                tail_k = as.numeric(k - 1))
}
