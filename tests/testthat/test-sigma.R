# Sigma dissimilarity (kernel(units = "sigma")).

# Hand computations via closed-form chi-square upper tails, independent of
# qchisq(): with S the chi^2_k survival function at D^2, sigma solves
# P(chi^2_1 > sigma^2) = S, i.e. sigma = qnorm(S / 2, lower.tail = FALSE).
sigma_by_hand <- function(D, k) {
      x <- D^2
      S <- switch(as.character(k),
                  "2" = exp(-x / 2),
                  "6" = exp(-x / 2) * (1 + x / 2 + x^2 / 8))
      stats::qnorm(S / 2, lower.tail = FALSE)
}

# Whitened-looking test data with `n_env` environmental variables
sigma_test_data <- function(n_env, n_pool = 300, n_focal = 25, seed = 1) {
      set.seed(seed)
      pool <- cbind(runif(n_pool, 0, 100), runif(n_pool, 0, 100),
                    matrix(rnorm(n_pool * n_env), n_pool))
      focal <- cbind(runif(n_focal, 0, 100), runif(n_focal, 0, 100),
                     matrix(rnorm(n_focal * n_env), n_focal))
      list(pool = pool, focal = focal)
}


test_that("sigma conversion matches hand-computed values for k = 1, 2, 6", {
      D <- c(0, 0.1, 0.5, 1, 2, 4, 8, 12)

      expect_identical(.dist_to_sigma(D, 1), D)
      expect_equal(.dist_to_sigma(D, 2), sigma_by_hand(D, 2), tolerance = 1e-10)
      expect_equal(.dist_to_sigma(D, 6), sigma_by_hand(D, 6), tolerance = 1e-10)

      # A few reference values (k = 2: sigma(1) = qnorm(1 - exp(-1/2) / 2))
      expect_equal(.dist_to_sigma(1, 2), stats::qnorm(1 - exp(-0.5) / 2))
      expect_equal(.dist_to_sigma(2, 6), 0.41700272, tolerance = 1e-7)

      # Inverse conversion round-trips, including far into the tails
      for (k in c(2, 6)) {
            expect_equal(.sigma_to_dist(.dist_to_sigma(D, k), k), D,
                         tolerance = 1e-8)
      }
      expect_equal(.dist_to_sigma(c(Inf, NA), 6), c(Inf, NA))
})


test_that("for k = 1, sigma units reproduce distance units exactly", {
      d <- sigma_test_data(1)
      for (env_k in list(kernel("gaussian", theta = 0.5, max = 1.5),
                         kernel("inverse", theta = 0.3))) {
            args <- list(d$focal, d$pool, stat = c("count", "sum_weights"),
                         coord_type = "projected")
            dist <- do.call(analog_search, c(args, list(env = env_k)))
            env_s <- env_k
            env_s$units <- "sigma"
            sig <- do.call(analog_search, c(args, list(env = env_s)))
            expect_equal(sig$count, dist$count)
            expect_equal(sig$sum_weights, dist$sum_weights)
      }
})


test_that("sigma thresholds select the same analogs as converted distances", {
      d <- sigma_test_data(6)
      s_max <- 1.5
      sig <- analog_search(d$focal, d$pool, stat = "count",
                           env = kernel(max = s_max, units = "sigma"),
                           coord_type = "projected")
      dist <- analog_search(d$focal, d$pool, stat = "count",
                            env = kernel(max = .sigma_to_dist(s_max, 6)),
                            coord_type = "projected")
      expect_equal(sig$count, dist$count)
      expect_true(any(sig$count > 0))
      expect_identical(metadata(sig)$units_env, "sigma")
      expect_identical(metadata(sig)$max_env, s_max)
})


test_that("sigma kernel weights match brute force (Gaussian and inverse)", {
      d <- sigma_test_data(3)
      D <- unname(xdist(d$focal, d$pool))
      S <- .dist_to_sigma(D, 3)

      for (th in c(0.15, 0.8)) {
            g <- analog_search(d$focal, d$pool, stat = "sum_weights",
                               env = kernel("gaussian", theta = th, max = 2,
                                            units = "sigma"),
                               coord_type = "projected")
            bf_g <- rowSums(exp(-S^2 / (2 * th^2)) * (S <= 2))
            expect_equal(g$sum_weights, bf_g, tolerance = 1e-5)
      }

      i <- analog_search(d$focal, d$pool, stat = "sum_weights",
                         env = kernel("inverse", theta = 0.5, units = "sigma"),
                         coord_type = "projected")
      bf_i <- rowSums(1 / (1 + S / 0.5))
      expect_equal(i$sum_weights, bf_i, tolerance = 1e-5)
})


test_that("sigma weights stay accurate for very distant analogs", {
      # Pool points far beyond the lookup table (sigma > 30) use the tail form
      d <- sigma_test_data(6, n_pool = 50, n_focal = 5)
      d$pool[, 3:8] <- d$pool[, 3:8] + rep(c(15, 20, 0, 0, 10, 25), each = 50)
      D <- unname(xdist(d$focal, d$pool))
      expect_gt(min(.dist_to_sigma(D, 6)), 30)
      res <- analog_search(d$focal, d$pool, stat = "sum_weights",
                           env = kernel("inverse", theta = 1, units = "sigma"),
                           coord_type = "projected")
      bf <- rowSums(1 / (1 + .dist_to_sigma(D, 6)))
      expect_equal(res$sum_weights, bf, tolerance = 1e-4)
})


test_that("reported env_dist is in sigma units and knn ordering is unchanged", {
      d <- sigma_test_data(6)
      args <- list(d$focal, d$pool, select = "knn_env", k = 5, stat = "none",
                   coord_type = "projected")
      dist <- do.call(analog_search, c(args, list(env = kernel())))
      sig <- do.call(analog_search, c(args, list(env = kernel(units = "sigma"))))
      expect_identical(sig$analog_index, dist$analog_index)
      expect_equal(sig$env_dist, .dist_to_sigma(dist$env_dist, 6))
})


test_that("sigma units work with a prebuilt index", {
      d <- sigma_test_data(3)
      env <- kernel("gaussian", theta = 1, max = 2.5, units = "sigma")
      raw <- analog_search(d$focal, d$pool, stat = c("count", "sum_weights"),
                           env = env, coord_type = "projected")
      idx <- build_analog_index(d$pool, coord_type = "projected")
      pre <- analog_search(d$focal, idx, stat = c("count", "sum_weights"),
                           env = env)
      expect_equal(pre$count, raw$count)
      expect_equal(pre$sum_weights, raw$sum_weights)
})


test_that("sigma units apply to focal-specific (x_cov) Mahalanobis distances", {
      d <- sigma_test_data(2)
      n_focal <- nrow(d$focal)
      v1 <- runif(n_focal, 0.5, 2)
      v2 <- runif(n_focal, 0.5, 2)
      c12 <- 0.3 * sqrt(v1 * v2)
      x_cov <- cbind(v1, v2, c12)

      res <- analog_search(d$focal, d$pool, x_cov = x_cov,
                           stat = c("count", "sum_weights"),
                           env = kernel("gaussian", theta = 1, max = 2,
                                        units = "sigma"),
                           coord_type = "projected")

      bf <- t(vapply(seq_len(n_focal), function(i) {
            S_i <- matrix(c(v1[i], c12[i], c12[i], v2[i]), 2)
            D <- sqrt(stats::mahalanobis(d$pool[, 3:4], d$focal[i, 3:4], S_i))
            s <- sigma_by_hand(D, 2)
            c(sum(s <= 2), sum(exp(-s^2 / 2) * (s <= 2)))
      }, numeric(2)))
      expect_equal(res$count, bf[, 1])
      expect_equal(res$sum_weights, bf[, 2], tolerance = 1e-5)
})


test_that("sigma units work with the FFT method", {
      d <- sigma_test_data(2, n_pool = 3000, n_focal = 300)
      args <- list(d$focal, d$pool, stat = "sum_weights",
                   env = kernel("gaussian", theta = 0.3, max = 1,
                                units = "sigma"),
                   coord_type = "projected")
      ex <- do.call(analog_search, c(args, method = "exact"))
      ff <- do.call(analog_search, c(args, method = list(fft_method(bin = 0.1))))
      ok <- ex$sum_weights > stats::quantile(ex$sum_weights, 0.1)
      rel <- stats::quantile(abs(ff$sum_weights[ok] - ex$sum_weights[ok]), 0.9) /
            mean(ex$sum_weights[ok])
      expect_lt(unname(rel), 0.05)
})


test_that("sigma units pass through tiled_analog_search() unchanged", {
      set.seed(11)
      n <- 2000
      pool <- data.frame(x = runif(n, 0, 1000), y = runif(n, 0, 600),
                         e1 = rnorm(n), e2 = rnorm(n), e3 = rnorm(n))
      focal <- pool[sample(n, 400), ]
      focal[, 3:5] <- focal[, 3:5] + rnorm(400 * 3, sd = 0.3)
      y <- pool$e1 + rnorm(n)
      args <- list(x = focal, pool = pool, y = y, coord_type = "projected",
                   env = kernel("gaussian", theta = 0.5, max = 2, units = "sigma"),
                   geog = kernel(max = 80),
                   stat = c("weighted_mean", "sum_weights"))
      untiled <- do.call(analog_impact, args)
      tiled <- do.call(tiled_analog_search,
                       c(args, list(n_tiles = 9, fun = analog_impact,
                                    progress = FALSE)))
      expect_equal(tiled$sum_weights, untiled$sum_weights)
      expect_equal(tiled$weighted_mean, untiled$weighted_mean)
      expect_true(any(untiled$sum_weights > 0))
})


test_that("sigma units pass through analog_cv()", {
      d <- sigma_test_data(3, n_pool = 400)
      y <- d$pool[, 3] + rnorm(nrow(d$pool))
      cv <- function(env) {
            analog_cv(fun = analog_impact, pool = d$pool, y = y, env = env,
                      geog = kernel("gaussian", theta = 20, max = 60),
                      coord_type = "projected", cv_method = "loo")
      }
      sig <- cv(kernel(max = 1.5, units = "sigma"))
      dist <- cv(kernel(max = .sigma_to_dist(1.5, 3)))
      expect_equal(sig$weighted_mean, dist$weighted_mean)
      expect_equal(sig$residual, dist$residual)
      expect_true(sum(!is.na(sig$weighted_mean)) > 100)
})


test_that("kernel_params(d = 1) calibrates sigma-unit kernels for any k", {
      # Under kernel_params' "mvn" model distances are chi_k; a d = 1 theta
      # should then capture `fraction` of the weight with sigma(D) as input
      p <- kernel_params(fraction = 0.05, d = 1)
      for (k in c(2, 6)) {
            chi_k <- function(r) r^(k - 1) * exp(-r^2 / 2) / (2^(k / 2 - 1) * gamma(k / 2))
            w <- function(r) exp(-.dist_to_sigma(r, k)^2 / (2 * p$theta^2))
            captured <- integrate(function(r) chi_k(r) * w(r), 0, Inf)$value
            expect_equal(captured, 0.05, tolerance = 1e-5)
      }
})


test_that("sigma units are validated", {
      expect_error(kernel(max = c(1, 2), units = "sigma"), "per-variable")
      expect_error(kernel(units = "sd"), "should be one of")
      d <- sigma_test_data(2)
      expect_error(analog_search(d$focal, d$pool, stat = "count",
                                 geog = kernel(max = 10, units = "sigma"),
                                 coord_type = "projected"),
                   "environmental kernel")
      expect_identical(kernel()$units, "distance")
})
