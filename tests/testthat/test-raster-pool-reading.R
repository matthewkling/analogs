# Raster pools are read block by block, keeping only non-NA cells, and
# cell-area weights are computed for those cells only. Results must match
# the previous full-grid implementation, reproduced here as a reference.

ref_format <- function(r) {
      df <- terra::as.data.frame(r, xy = TRUE, na.rm = FALSE)
      m <- analogs:::.select_xy_env(df)
      keep <- stats::complete.cases(m)
      list(data = m[keep, , drop = FALSE], row_map = which(keep))
}

ref_area <- function(r) {
      a <- terra::values(terra::cellSize(r[[1]], mask = FALSE, unit = "km"))[, 1]
      list(weights = a / mean(a[is.finite(a)]), mean_physical = mean(a[is.finite(a)]))
}

# Mostly-NA raster, as for a global grid that is mostly ocean, with NA and NaN
# in single layers, an integer layer, and awkward layer names
na_raster <- function(nr = 40, nc = 70, crs = "EPSG:4326",
                      ext = c(-180, 180, -90, 90)) {
      set.seed(7)
      r <- terra::rast(nrows = nr, ncols = nc, nlyrs = 3, xmin = ext[1], xmax = ext[2],
                       ymin = ext[3], ymax = ext[4], crs = crs)
      n <- nr * nc
      v <- cbind(stats::rnorm(n), stats::rnorm(n), round(stats::runif(n) * 100))
      v[stats::runif(n) > 0.25, ] <- NA
      v[sample(n, 20), 1] <- NA
      v[sample(n, 20), 2] <- NaN
      terra::values(r) <- v
      names(r) <- c("bio 1", "x", "3")
      r
}

# Read in bands of a few rows, to exercise block boundaries
tiny_blocks <- function(r, row1 = 1, row2 = terra::nrow(r)) {
      start <- seq(row1, row2, by = 3)
      list(row = start, nrows = pmin(3, row2 - start + 1))
}

test_that(".format_data reads only non-NA raster cells, matching the full-grid read", {
      r <- na_raster()
      ref <- ref_format(r)
      check <- function() {
            got <- analogs:::.format_data(r)
            expect_identical(attr(got, "row_map"), ref$row_map)
            tmpl <- attr(got, "template")
            attributes(got) <- attributes(got)[c("dim", "dimnames")]
            expect_identical(got, ref$data)
            expect_true(terra::compareGeom(tmpl, r))
            expect_false(terra::hasValues(tmpl))
            expect_identical(names(tmpl), "raster")
      }
      check()
      local_mocked_bindings(.raster_row_blocks = tiny_blocks)
      check()
})

test_that(".raster_df returns as.data.frame rows for the requested cells", {
      local_mocked_bindings(.raster_row_blocks = tiny_blocks)
      r <- na_raster()
      cells <- ref_format(r)$row_map
      ref <- terra::as.data.frame(r, na.rm = FALSE)[cells, , drop = FALSE]
      rownames(ref) <- NULL
      expect_identical(analogs:::.raster_df(r, cells), ref)
      expect_identical(nrow(analogs:::.raster_df(r, integer(0))), 0L)

      # Categorical layers keep their labels and level order
      cr <- terra::rast(nrows = 20, ncols = 20, vals = sample(c(1, 2, 5, NA), 400, TRUE))
      levels(cr) <- data.frame(id = c(5, 1, 2), lab = c("e", "a", "b"))
      cells <- sort(sample(400, 150))
      ref <- terra::as.data.frame(cr, na.rm = FALSE)[cells, , drop = FALSE]
      rownames(ref) <- NULL
      expect_identical(analogs:::.raster_df(cr, cells), ref)
})

test_that("cell-area weights for kept cells match the full-grid computation", {
      # lon/lat (areas by row) and projected (areas per cell)
      for (r in list(na_raster(), na_raster(nr = 33, nc = 41, ext = c(-123.4, -100.1, 30.01, 49.77)),
                     na_raster(crs = "EPSG:32611", ext = c(3e5, 6e5, 4e6, 4.3e6)))) {
            cells <- ref_format(r)$row_map
            ref <- ref_area(r)
            got <- analogs:::.compute_cell_area_weights(r, cells = cells)
            expect_equal(got$weights, ref$weights[cells], tolerance = 1e-14)
            # The normalizing mean is over every cell of the grid, NA cells
            # included, not just the kept ones
            info <- analogs:::.cell_area_info(r)
            expect_equal(info$mean_physical, ref$mean_physical, tolerance = 1e-14)
            expect_false(isTRUE(all.equal(info$mean_physical,
                                          mean(info$area_at(cells)))))
      }
})

test_that("raster pools with many NA cells give the same results as before", {
      r <- na_raster(nr = 30, nc = 50, ext = c(-20, 30, 30, 60))
      r <- r[[1:2]]
      y <- r[[1]] * 3 + 1
      names(y) <- "v"
      w <- terra::init(r[[1]], "x")
      w <- abs(w) + 1
      focal <- ref_format(r)$data[seq(1, 300, by = 7), ]

      # The previous code path, spelled out: the full grid as a point table
      # (NA rows included), with full-grid area weights and their mean
      full <- analogs:::.select_xy_env(terra::as.data.frame(r, xy = TRUE, na.rm = FALSE))
      area <- ref_area(r)
      args <- list(env = kernel("gaussian", theta = 0.5, max = 1.5),
                   geog = kernel("gaussian", theta = 300, max = 800),
                   stat = c("weighted_mean", "sum_weights"))
      new <- do.call(analog_impact, c(list(x = focal, pool = r, y = y, weight = w), args))
      old <- do.call(analog_impact, c(list(x = focal, pool = full,
                                           y = terra::values(y)[, 1], weight = terra::values(w)[, 1],
                                           coord_type = "lonlat",
                                           cell_area_weight = area$weights,
                                           mean_cell_area = area$mean_physical), args))
      expect_equal(new, old, ignore_attr = TRUE, tolerance = 1e-12)

      dens <- list(env = kernel("gaussian", theta = 0.5, max = 1.5),
                   geog = kernel("gaussian", theta = 300, max = 800), normalize = TRUE)
      new <- do.call(analog_density, c(list(x = focal, pool = r), dens))
      old <- do.call(analog_density, c(list(x = focal, pool = full, coord_type = "lonlat",
                                            cell_area_weight = area$weights,
                                            mean_cell_area = area$mean_physical), dens))
      expect_equal(new, old, ignore_attr = TRUE, tolerance = 1e-12)
})

test_that("build_analog_index on a raster pool stores weights for kept cells only", {
      r <- na_raster()
      idx <- build_analog_index(r)
      ref <- ref_format(r)
      expect_identical(idx$pool_row_map, ref$row_map)
      expect_identical(idx$n_pool, terra::ncell(r))
      expect_length(idx$cell_area_weight, length(ref$row_map))
      expect_equal(idx$mean_cell_area, ref_area(r)$mean_physical, tolerance = 1e-14)
})
