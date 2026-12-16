# dev/raster_pool_memory.R
#
# Developer-only comparison of the memory and time needed to prepare a
# mostly-NA raster pool (what build_analog_index() does before the C++ index
# build: format the pool and compute its cell-area weights), between the
# previous full-grid implementation and the current block-wise one. NOT part
# of the built package (see .Rbuildignore).
#
# Each variant runs in a fresh Rscript process on a GeoTIFF written to a
# temporary file (as a pool would normally be read from disk). Reported:
#   r_heap_mb  peak R heap (gc() "max used"; excludes terra's C++ memory)
#   peak_rss_mb  peak resident memory of the whole process (Linux only)
#   seconds    elapsed time
#
# Usage (from the package root, with analogs installed):
#
#   source("dev/raster_pool_memory.R")
#   pool_memory_bench()                          # 5' global grid, 27% land
#   pool_memory_bench(nrow = 4320, ncol = 8640)  # 2.5' global grid


pool_memory_bench <- function(nrow = 2160, ncol = 4320, nlyr = 2, land = 0.27,
                              seed = 1) {
      f <- tempfile(fileext = ".tif")
      on.exit(unlink(f), add = TRUE)
      set.seed(seed)
      r <- terra::rast(nrows = nrow, ncols = ncol, nlyrs = nlyr,
                       xmin = -180, xmax = 180, ymin = -90, ymax = 90,
                       crs = "EPSG:4326")
      # Blocky land mask, so NA runs look like coastlines rather than noise
      mask <- terra::rast(nrows = nrow %/% 20, ncols = ncol %/% 20,
                          ext = terra::ext(r), crs = "EPSG:4326",
                          vals = stats::runif(nrow * ncol / 400) < land)
      mask <- terra::disagg(mask, 20)
      terra::values(r) <- matrix(stats::rnorm(nrow * ncol * nlyr), ncol = nlyr)
      r <- terra::mask(r, mask, maskvalues = 0)
      terra::writeRaster(r, f, datatype = "FLT8S")
      rm(r, mask)

      cat(sprintf("Grid %d x %d x %d layers (%.2e cells, %.0f%% non-NA)\n",
                  nrow, ncol, nlyr, nrow * ncol, 100 * land))
      res <- rbind(old = .run_variant("old", f), new = .run_variant("new", f))
      print(res)
      cat(sprintf("Peak R heap: %.1fx smaller; peak RSS: %.1fx smaller\n",
                  res["old", "r_heap_mb"] / res["new", "r_heap_mb"],
                  res["old", "peak_rss_mb"] / res["new", "peak_rss_mb"]))
      invisible(res)
}

.run_variant <- function(variant, file) {
      script <- tempfile(fileext = ".R")
      out <- tempfile(fileext = ".rds")
      on.exit(unlink(c(script, out)), add = TRUE)
      writeLines(c(
            "suppressMessages(library(terra))",
            sprintf("r <- rast('%s')", file),
            "invisible(gc(reset = TRUE))",
            "t0 <- proc.time()[['elapsed']]",
            if (variant == "old") c(
                  # Previous implementation (.format_data + .compute_cell_area_weights)
                  "df <- terra::as.data.frame(r, xy = TRUE, na.rm = FALSE)",
                  "df <- analogs:::.select_xy_env(df)",
                  "tmpl <- terra::setValues(r[[1]], NA)",
                  "keep <- stats::complete.cases(df)",
                  "row_map <- which(keep); df <- df[keep, , drop = FALSE]",
                  "area <- as.numeric(terra::values(terra::cellSize(r, mask = FALSE, unit = 'km')))",
                  "w <- (area / mean(area[is.finite(area)]))[row_map]"
            ) else c(
                  "df <- analogs:::.format_data(r)",
                  "w <- analogs:::.compute_cell_area_weights(r, cells = attr(df, 'row_map'))$weights"
            ),
            "secs <- proc.time()[['elapsed']] - t0",
            "heap <- sum(gc()[, ncol(gc())])  # max used (Mb)",
            "rss <- NA_real_",
            "if (file.exists('/proc/self/status')) {",
            "  s <- readLines('/proc/self/status')",
            "  rss <- as.numeric(gsub('[^0-9]', '', grep('^VmHWM', s, value = TRUE))) / 1024",
            "}",
            sprintf("saveRDS(c(n_kept = nrow(df), r_heap_mb = heap, peak_rss_mb = rss, seconds = secs), '%s')", out)
      ), script)
      system2(file.path(R.home("bin"), "Rscript"), script)
      # A variant killed for lack of memory leaves no result
      if (!file.exists(out)) {
            return(c(n_kept = NA, r_heap_mb = NA, peak_rss_mb = NA, seconds = NA))
      }
      readRDS(out)
}
