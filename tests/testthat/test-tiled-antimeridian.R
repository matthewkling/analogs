# Global lon/lat data: tiles near the antimeridian and the poles must see the
# same pool as an untiled query.

global_fixture <- function(res = 2) {
      set.seed(42)
      r <- terra::rast(nrows = 180 / res, ncols = 360 / res, nlyrs = 2,
                       xmin = -180, xmax = 180, ymin = -90, ymax = 90,
                       crs = "EPSG:4326")
      xy <- terra::xyFromCell(r, seq_len(terra::ncell(r)))
      lon <- xy[, 1] * pi / 180
      # Smooth and periodic in longitude, so there is no climate seam at the
      # antimeridian either
      e1 <- xy[, 2] / 30 + 0.5 * sin(lon) + stats::rnorm(nrow(xy), sd = 0.1)
      e2 <- 0.5 * cos(2 * lon) + stats::rnorm(nrow(xy), sd = 0.1)
      land <- stats::runif(nrow(xy)) < 0.6
      e1[!land] <- NA
      e2[!land] <- NA
      terra::values(r) <- cbind(e1, e2)
      names(r) <- c("e1", "e2")

      # Focal points on both sides of the antimeridian (Fiji, Chukotka /
      # Alaska), near both poles, and elsewhere
      focal <- data.frame(
            x = c(179.5, -179.5, 178, -178, 177, -176, 179.9, -179.9,
                  10, -60, 135, -100, 0, 170, -170, 45, 30, -150),
            y = c(-17, -17, 66, 65, 60, -40, 0, 0,
                  87, 88.5, -86, -89, 50, 72, 70, -20, 10, 80))
      focal$e1 <- focal$y / 30 + 0.5 * sin(focal$x * pi / 180)
      focal$e2 <- 0.5 * cos(2 * focal$x * pi / 180)

      y <- r[["e1"]] * 2 + 1
      names(y) <- "v"
      list(pool = r, focal = focal, y = y)
}

test_that("tiled density wraps across the antimeridian and reaches the poles", {
      d <- global_fixture()
      args <- list(env = kernel("gaussian", theta = 0.3, max = 1),
                   geog = kernel("gaussian", theta = 400, max = 1000),
                   coord_type = "lonlat")
      untiled <- do.call(analog_density, c(list(x = d$focal, pool = d$pool), args))
      for (n in c(6, 16)) {
            tiled <- do.call(tiled_analog_search,
                             c(list(x = d$focal, pool = d$pool, n_tiles = n,
                                    fun = analog_density, progress = FALSE), args))
            cols <- setdiff(names(untiled), c("x", "y"))
            expect_equal(tiled[cols], untiled[cols], ignore_attr = TRUE)
      }
      # The dateline focals see pool cells across it: the density at lon
      # 179.9 matches its mirror at -179.9 closely (same climate structure)
      expect_gt(min(untiled$sum_weights[7:8]), 0)
})

test_that("wrapped tiles carry y and weight rasters along", {
      d <- global_fixture()
      w <- terra::init(d$pool[[1]], "y")
      w <- abs(w) + 1
      args <- list(env = kernel(max = 1),
                   geog = kernel("gaussian", theta = 400, max = 800),
                   stat = c("weighted_mean", "sum_weights"), coord_type = "lonlat")
      untiled <- do.call(analog_impact, c(list(x = d$focal, pool = d$pool, y = d$y,
                                               weight = w), args))
      tiled <- do.call(tiled_analog_search,
                       c(list(x = d$focal, pool = d$pool, y = d$y, weight = w,
                              n_tiles = 9, fun = analog_impact, progress = FALSE), args))
      cols <- setdiff(names(untiled), c("x", "y"))
      expect_equal(tiled[cols], untiled[cols], ignore_attr = TRUE)
})

test_that("raster focals on a global grid match the untiled result", {
      d <- global_fixture(res = 4)
      args <- list(env = kernel("gaussian", theta = 0.3, max = 1),
                   geog = kernel("gaussian", theta = 500, max = 1200))
      untiled <- do.call(analog_density, c(list(x = d$pool, pool = d$pool), args))
      tiled <- do.call(tiled_analog_search,
                       c(list(x = d$pool, pool = d$pool, n_tiles = 8,
                              fun = analog_density, progress = FALSE), args))
      expect_equal(terra::values(tiled), terra::values(untiled[[names(tiled)]]),
                   ignore_attr = TRUE)
      expect_true(terra::compareGeom(tiled, d$pool))
})

test_that("point pools are selected across the antimeridian", {
      d <- global_fixture()
      pool <- analogs:::.format_data(d$pool)
      attributes(pool) <- attributes(pool)[c("dim", "dimnames")]
      args <- list(env = kernel(max = 1), geog = kernel(max = 900), coord_type = "lonlat")
      untiled <- do.call(analog_density, c(list(x = d$focal, pool = pool), args))
      tiled <- do.call(tiled_analog_search,
                       c(list(x = d$focal, pool = pool, n_tiles = 9,
                              fun = analog_density, progress = FALSE), args))
      expect_equal(tiled$count, untiled$count)
})

test_that("halos are compact near the antimeridian and never repeat a cell", {
      d <- global_fixture()
      seen <- list()
      spy <- function(x, pool, ...) {
            # Every pool row handed to a tile is a distinct location
            xy <- if (inherits(pool, "SpatRaster")) {
                  analogs:::.format_data(pool)[, 1:2]
            } else {
                  as.matrix(pool[, 1:2])
            }
            seen[[length(seen) + 1L]] <<- list(focal = x, xy = xy)
            analog_density(x, pool, ...)
      }
      # Focals just west of the dateline, in one tile
      tiled_analog_search(d$focal[c(1, 3, 5, 7), ], d$pool, n_tiles = 1, fun = spy,
                          env = kernel(max = 1), geog = kernel(max = 500),
                          coord_type = "lonlat", progress = FALSE)
      n_land <- nrow(analogs:::.format_data(d$pool))
      for (s in seen) {
            expect_false(anyDuplicated(s$xy) > 0)
            # Far less than the whole latitude band (the halo spans ~25
            # degrees of longitude around the dateline, out of 360)
            expect_lt(nrow(s$xy), n_land / 4)
            # ...but it does include cells on both sides of the dateline
            expect_true(any(s$xy[, 1] > 170) && any(s$xy[, 1] < -170))
      }
})

test_that("the lon/lat halo covers every cell within reach", {
      halo <- analogs:::.lonlat_halo
      R <- analogs:::.earth_radius_km
      set.seed(3)
      for (k in 1:200) {
            lat <- runif(1, -85, 85)
            lon <- runif(1, -180, 170)
            b <- terra::ext(lon, lon + runif(1, 0, 10), lat, min(89.9, lat + runif(1, 0, 5)))
            dkm <- runif(1, 10, 2000)
            h <- halo(b, dkm)
            # Random points within dkm of a random point in the box
            p <- c(runif(1, b[1], b[2]), runif(1, b[3], b[4]))
            brg <- runif(50, 0, 2 * pi)
            dist <- dkm * sqrt(runif(50))
            d <- dist / R
            lat1 <- p[2] * pi / 180
            lat2 <- asin(sin(lat1) * cos(d) + cos(lat1) * sin(d) * cos(brg))
            lon2 <- p[1] + atan2(sin(brg) * sin(d) * cos(lat1),
                                 cos(d) - sin(lat1) * sin(lat2)) * 180 / pi
            pts <- cbind(lon2, lat2 * 180 / pi)
            expect_true(all(analogs:::.in_lonlat_halo(pts, h)))
      }
})

test_that("regional lon/lat rasters do not wrap", {
      r <- terra::rast(nrows = 20, ncols = 30, xmin = 150, xmax = 180, ymin = 50, ymax = 70,
                       crs = "EPSG:4326", vals = 1)
      # The halo of an edge tile reaches past 180, but nothing comes in from
      # the other side
      expect_length(analogs:::.halo_pieces(analogs:::.lonlat_halo(terra::ext(175, 180, 60, 65), 500), r),
                    1)
      set.seed(5)
      terra::values(r) <- rnorm(terra::ncell(r))
      names(r) <- "e"
      args <- list(env = kernel(max = 1), geog = kernel(max = 400))
      untiled <- do.call(analog_density, c(list(x = r, pool = r), args))
      tiled <- do.call(tiled_analog_search, c(list(x = r, pool = r, n_tiles = 4,
                                                   fun = analog_density, progress = FALSE), args))
      expect_equal(terra::values(tiled), terra::values(untiled[[names(tiled)]]),
                   ignore_attr = TRUE)
})
