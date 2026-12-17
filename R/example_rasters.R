#' Example spatiotemporal climate rasters
#'
#' Load example climate data rasters covering a portion of western North America
#' at ~5 km resolution. The data are for two time
#' periods (recent decades and future: year 2041-2070, scenario SSP585, model gfdl-esm4).
#' For each period, the data has a raster containing two scaled climate variables
#' (climatic water deficit (CWD) and actual evapotranspiration (AET)), which
#' were derived using raw data from CHELSA v2 (Karger et al. 2017).
#'
#' @param aggregate Positive integer aggregation factor. Values greater than 1
#'   coarsen both rasters by averaging blocks of `aggregate` x `aggregate`
#'   cells (via `terra::aggregate()`), which is useful for fast examples. The
#'   default, 1, returns the data at full resolution.
#'
#' @return a list of two SpatRasters, `historic` and `future`, each with two
#'   layers (CWD, AET).
#'
#' @examples
#' clim <- example_rasters()
#' clim$historic
#'
#' # Coarsened 4x, as used in other examples to keep run times short
#' clim <- example_rasters(aggregate = 4)
#' terra::plot(clim$historic)
#'
#' @export
example_rasters <- function(aggregate = 1){
      if(!is.numeric(aggregate) || length(aggregate) != 1 || !is.finite(aggregate) ||
         aggregate < 1 || aggregate != round(aggregate)){
            stop("`aggregate` must be a single positive integer.", call. = FALSE)
      }

      out <- list(historic = terra::rast(system.file("extdata/historic_climate.tif", package = "analogs")),
                  future = terra::rast(system.file("extdata/future_climate.tif", package = "analogs")))
      if(aggregate > 1){
            out <- lapply(out, terra::aggregate, fact = aggregate, fun = "mean", na.rm = TRUE)
      }
      out
}
