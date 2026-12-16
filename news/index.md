# Changelog

## analogs (development version)

- Raster pools are now read block by block, keeping only non-NA cells,
  and cell-area weights are computed only for those cells. Peak memory
  for
  [`build_analog_index()`](https://matthewkling.github.io/analogs/reference/build_analog_index.md)
  and raster-pool queries now scales with the usable (e.g. land) cells
  rather than the full grid, so global 30-arc-second pools fit in
  memory. `y`, `covariates`, `weight` and `x_cov` rasters are likewise
  read only at the cells in use. Results are unchanged; cell-area
  weights are still normalized to mean 1 over the full grid, NA cells
  included.

- [`tiled_analog_search()`](https://matthewkling.github.io/analogs/reference/tiled_analog_search.md)
  now wraps across the antimeridian for lon/lat raster pools that span
  360 degrees of longitude: a tile near the edge takes pool cells from
  both sides, instead of a halo spanning every longitude. Lon/lat halos
  are computed on the distance engine’s sphere and include every
  longitude when a pole is within the search radius. Point-table pools
  are matched by longitude modulo 360.
