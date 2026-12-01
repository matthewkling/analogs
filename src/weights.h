#pragma once

#include <Rcpp.h>
#include <cmath>
#include <limits>

namespace analogs {

// Per-family kernel shape. The overall weight for a candidate is the PRODUCT
// of the environment-family weight and the geographic-family weight, each computed
// independently from its own distance and shape. This product model replaces
// the old fused WeightCode enum: it reproduces every separable kernel (a
// single-family kernel is just the other family = UNIFORM) and additionally
// supports mixed shapes (e.g. INVERSE environment x GAUSSIAN geography). The old
// non-separable INVERSE_JOINT (a coupled 1/||(c,g)|| norm) is intentionally
// dropped; INVERSE x INVERSE now gives 1/((1+c/tc)(1+g/tg)), a clean product.
enum class FamilyKernel : int {
      UNIFORM  = 0,   // constant weight 1 (also the "no weighting" case)
            GAUSSIAN = 1,   // exp(-d^2 / (2 theta^2))
            INVERSE  = 2    // 1 / (1 + d / theta)   [reparameterized: theta = half-weight scale]
};

// Pre-compute the single per-family weight parameter from theta, so the hot
// loop avoids repeated divides. Returns:
//   GAUSSIAN -> -1/(2 theta^2)   (multiply by d^2 inside exp)
//   INVERSE  ->  1/theta         (multiply by d, add 1, reciprocate)
//   UNIFORM  ->  0.0             (unused)
// theta defaults: 1.0 if not finite/positive. For INVERSE, theta is the
// half-weight distance (weight = 1/2 at d = theta), bounded at d=0 (weight 1)
// with no epsilon needed.
inline double precompute_family_param(FamilyKernel k, double theta) {
      switch (k) {
      case FamilyKernel::GAUSSIAN: {
            double sigma = (std::isfinite(theta) && theta > 0.0) ? theta : 1.0;
            return -1.0 / (2.0 * sigma * sigma);
      }
      case FamilyKernel::INVERSE: {
            double scale = (std::isfinite(theta) && theta > 0.0) ? theta : 1.0;
            return 1.0 / scale;
      }
      case FamilyKernel::UNIFORM:
      default:
            return 0.0;
      }
}

// Compute one family's weight from its shape, distance, and precomputed param.
// UNIFORM short-circuits to 1.0 (skipping exp/divide), so a query that only
// weights one family pays nothing for the other.
inline double per_family_weight(FamilyKernel k, double dist, double wparam) {
      switch (k) {
      case FamilyKernel::GAUSSIAN:
            // wparam = -1/(2 sigma^2)
            return std::exp(wparam * dist * dist);
      case FamilyKernel::INVERSE:
            // wparam = 1/theta;  weight = 1 / (1 + d/theta)
            return 1.0 / (1.0 + dist * wparam);
      case FamilyKernel::UNIFORM:
      default:
            return 1.0;
      }
}

// Environmental kernel weight for sigma units (Mahony et al. 2017), where
// the weight is a function of sigma = sqrt(qchisq(pchisq(D^2, k), 1)) rather
// than of the Mahalanobis distance D. R tabulates the weight w(sigma(D)) on
// an even grid over [0, d_end] (linearly interpolated here, which also skips
// the kernel's exp). Beyond d_end, sigma comes from the large-D tail
// sigma^2 ~ D^2 - (k - 1) log(D^2) + C and the kernel is evaluated directly.
// Thresholds are converted to D units in R, so only the weight needs this.
struct EnvSigma {
      bool active = false;
      const double* tab = nullptr;
      int n = 0;
      double inv_step = 0.0;
      double d_end = 0.0;
      double s_end2 = 0.0;
      double tail_c = 0.0;
      double tail_k = 0.0;

      inline double weight(double d, FamilyKernel k, double wparam) const {
            if (d < d_end) {
                  const double u = d * inv_step;
                  int i = static_cast<int>(u);
                  if (i > n - 2) i = n - 2;
                  const double f = u - i;
                  return tab[i] + f * (tab[i + 1] - tab[i]);
            }
            if (!std::isfinite(d)) return per_family_weight(k, d, wparam);
            const double d2 = d * d;
            const double s2 = d2 - tail_k * std::log(d2) + tail_c;
            return per_family_weight(k, std::sqrt(s2 > s_end2 ? s2 : s_end2), wparam);
      }
};

// Parse the R-side table (NULL = inactive). See .env_sigma_table() in R.
inline EnvSigma parse_env_sigma(SEXP sexp) {
      EnvSigma es;
      if (Rf_isNull(sexp)) return es;
      Rcpp::NumericVector tab(sexp);
      if (tab.size() < 2) Rcpp::stop("env_sigma table must have at least 2 entries");
      es.active   = true;
      es.tab      = REAL(tab);
      es.n        = tab.size();
      es.d_end    = Rcpp::as<double>(tab.attr("d_end"));
      es.inv_step = (es.n - 1) / es.d_end;
      const double s_end = Rcpp::as<double>(tab.attr("s_end"));
      es.s_end2   = s_end * s_end;
      es.tail_c   = Rcpp::as<double>(tab.attr("tail_c"));
      es.tail_k   = Rcpp::as<double>(tab.attr("tail_k"));
      return es;
}

// Combined weight = product of the two per-family weights. This is the single
// entry point used by the workers.
inline double weight_from_families(FamilyKernel env_k, double env_dist, double env_wparam,
                                   FamilyKernel geog_k, double geog_dist, double geog_wparam) {
      return per_family_weight(env_k, env_dist, env_wparam) *
            per_family_weight(geog_k, geog_dist, geog_wparam);
}

} // namespace analogs
