# Example spatiotemporal climate rasters

Load example climate data rasters covering a portion of western North
America at ~5 km resolution. The data are for two time periods (recent
decades and future: year 2041-2070, scenario SSP585, model gfdl-esm4).
For each period, the data has a raster containing two scaled climate
variables (climatic water deficit (CWD) and actual evapotranspiration
(AET)), which were derived using raw data from CHELSA v2 (Karger et al.
2017).

## Usage

``` r
example_rasters(aggregate = 1)
```

## Arguments

- aggregate:

  Positive integer aggregation factor. Values greater than 1 coarsen
  both rasters by averaging blocks of `aggregate` x `aggregate` cells
  (via
  [`terra::aggregate()`](https://rspatial.github.io/terra/reference/aggregate.html)),
  which is useful for fast examples. The default, 1, returns the data at
  full resolution.

## Value

a list of two SpatRasters, `historic` and `future`, each with two layers
(CWD, AET).

## Examples

``` r
clim <- example_rasters()
clim$historic
#> class       : SpatRaster
#> size        : 480, 480, 2  (nrow, ncol, nlyr)
#> resolution  : 0.04166667, 0.04166667  (x, y)
#> extent      : -115.0001, -95.00014, 29.99986, 49.99986  (xmin, xmax, ymin, ymax)
#> coord. ref. : lon/lat WGS 84 (EPSG:4326)
#> source      : historic_climate.tif
#> names       :   CWD,   AET
#> min values  : -0.01, -0.01
#> max values  :  0.03,  0.03

# Coarsened 4x, as used in other examples to keep run times short
clim <- example_rasters(aggregate = 4)
terra::plot(clim$historic)

```
