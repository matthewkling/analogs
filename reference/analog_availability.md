# Analog availability: count of all analogs within environmental/geographic limits

Computes, for each focal location, how many reference locations satisfy
the supplied environmental and geographic constraints. This is useful
for mapping analog "availability" or environmental similarity density.

## Usage

``` r
analog_availability(
  x,
  pool,
  x_cov = NULL,
  weight = NULL,
  coord_type = "auto",
  env = NULL,
  geog = NULL,
  env_res_adj = "auto",
  geog_res_adj = "auto",
  cell_area_weight = "auto",
  method = "exact",
  n_threads = NULL,
  downsample = 1,
  seed = NULL,
  progress = FALSE
)
```

## Arguments

- x:

  Focal locations for which analogs will be found. Should be a
  matrix/data.frame with columns x, y, and environmental variables, or a
  SpatRaster with environmental variable layers.

- pool:

  The reference dataset to search for analogs. Either:

  - Matrix/data.frame with columns x, y, and environmental variables, or
    SpatRaster with environmental variable layers, OR

  - An `analog_index` object created by
    [`build_analog_index()`](https://matthewkling.github.io/analogs/reference/build_analog_index.md)
    (for repeated queries).

- x_cov:

  Optional focal-specific covariance matrices for Mahalanobis distance
  calculations. Should be a matrix or data.frame with one row per focal
  location and one column per unique covariance component, or a
  SpatRaster with a layer for each component. For n environmental
  variables, there are n\*(n+1)/2 unique components, ordered as:
  variances first (diagonals), then covariances (upper triangle by row).

- weight:

  Optional pool site weights for use in aggregation. Numeric vector,
  single-column matrix/data.frame, or single-layer SpatRaster, with one
  value per row/cell of `pool`. For aggregation stats like
  `"weighted_mean"`, `"regression"`, etc., weights multiply through the
  weighted aggregation alongside any kernel weighting and cell-area
  weighting; they do not influence which analogs are selected by `knn_*`
  modes (selection remains distance-only). They are reported in pair
  mode as a `user_weight` column. Values must be non-negative; `NA` is
  allowed and treated as 0 (the point is excluded from aggregation).
  Default `NULL` means no user-supplied weights.

  If you want to exclude a static subset of pool sites entirely, masking
  `pool` (and any associated `y` / `covariates`) upfront is more
  efficient than passing `weight = 0` for those sites, since the lattice
  index will not have to scan or distance-compute against them. Use
  `weight = 0` for cases where the mask varies per query against a
  shared index, or where some sites have a continuous weight and others
  should be excluded.

- coord_type:

  Coordinate system type:

  - `"auto"` (default): Automatically detect from coordinate ranges.

  - `"lonlat"`: Unprojected lon/lat coordinates (uses great-circle
    distance; assumes geographic distances are in km).

  - `"projected"`: Projected XY coordinates (uses planar distance;
    assumes geographic distances are in projection units).

- env, geog:

  Per-family distance treatment, each a
  [`kernel()`](https://matthewkling.github.io/analogs/reference/kernel.md)
  object (or `NULL`). A kernel bundles the hard distance threshold, the
  weighting kernel shape, and the kernel's scale for one family:
  environmental (`env`) or geography (`geog`).
  `kernel(weight, theta, max, min, units)` where:

  - `max`: hard upper distance threshold — candidates beyond it (in that
    family's distance) are excluded. For `env`, `max` may be a single
    Euclidean radius or a per-variable vector of absolute-difference
    thresholds (length equal to the number of environmental variables);
    scalar environmental thresholds are in Mahalanobis units when
    `x_cov` is supplied. For `geog`, `max` is a single radius
    (kilometers when `coord_type = "lonlat"`, projected units
    otherwise).

  - `min`: hard lower distance threshold — candidates closer than it are
    excluded, so retained candidates form an annulus `min <= d <= max`.
    Supported only for `geog` (a single radius, same units as the
    geographic `max`); setting `min` on `env` is an error. Mainly used
    to impose a spatial buffer for cross-validation (see
    [`analog_cv()`](https://matthewkling.github.io/analogs/reference/analog_cv.md)).

  - `weight`: kernel shape for weighted aggregations — `"uniform"` (no
    distance weighting), `"gaussian"` (`exp(-d^2 / (2 theta^2))`), or
    `"inverse"` (`1 / (1 + d / theta)`). The overall kernel weight is
    the product of the two families' weights, so shapes may be mixed
    (e.g. an inverse environmental kernel with a Gaussian geographic
    kernel).

  - `theta`: the kernel's scale (Gaussian bandwidth, or inverse
    half-weight distance). See
    [`kernel_params()`](https://matthewkling.github.io/analogs/reference/kernel_params.md)
    for calibrated values.

  - `units`: `"distance"` (default) or, for `env` only, `"sigma"`, which
    reads `theta` and `max` as Mahony et al.'s (2017) sigma
    dissimilarity and reports `env_dist` in sigma. Requires Mahalanobis
    distances (`x_cov`, or data whitened by
    [`mahalanobis_transform()`](https://matthewkling.github.io/analogs/reference/mahalanobis_transform.md)).

  A `NULL` kernel (the default for both) applies no threshold and no
  weighting for that family. See
  [`kernel()`](https://matthewkling.github.io/analogs/reference/kernel.md)
  for details.

- env_res_adj, geog_res_adj:

  Control the lattice search-index resolution of the environmental and
  geographic families, each a multiplier on a data-dependent default
  (targeting ~50 pool points per occupied bin, split between families by
  effective dimensionality, so it scales with pool size). Each is
  either:

  - A non-negative number: `1` uses the default for that family, larger
    values are finer, smaller are coarser, and `0` deactivates it.

  - `"auto"` (the default for both): tune a single overall resolution
    scale by optimizing compute time on a subsample of focal points. If
    focal has relatively few rows, tuning is skipped. Not supported when
    `downsample < 1` (set explicit numeric values instead).

  A family that the query does not constrain (no corresponding `max_*`
  and not the knn sort key) is **automatically deactivated**, overriding
  any explicit value (with a message), since binning an unconstrained
  family only costs time. Ignored if `pool` is an `analog_index` (uses
  the index's resolution).

- cell_area_weight:

  Controls cell-area weighting when `pool` is a raster. One of `"auto"`
  (default; on for raster pools in aggregation queries, off for pair
  queries and non-raster pools), `TRUE` (force on; errors if `pool` is
  not a SpatRaster), or `FALSE` (force off). In pair queries
  (`stat = "none"`) the weights affect no result and are only reported
  as an `area_weight` column, so `"auto"` skips computing them; pass
  `TRUE` to report them. Cell-area weights correct aggregation
  statistics for non-uniform cell areas (e.g. lonlat grids near the
  poles, or projected grids on non-equal-area projections); they are
  computed via
  [`terra::cellSize()`](https://rspatial.github.io/terra/reference/cellSize.html)
  and normalized to mean 1 over the full raster grid (NA cells
  included). When `pool` is a pre-built `analog_index`, this argument
  must agree with the index's stored configuration:
  `cell_area_weight = FALSE` errors if the index was built with
  cell-area weighting on (rebuild the index instead).

- method:

  Computation method:

  - `"exact"` (default) visits every focal-analog pair, using the
    lattice search index.

  - `"fft"` (or an
    [`fft_method()`](https://matthewkling.github.io/analogs/reference/fft_method.md)
    object for custom settings) evaluates kernel-weighted sums for all
    focals at once via fast Fourier Transform (FFT, aka binned
    convolution), which can be faster for large problems at the cost of
    a typically small amount of error. The FFT method requires
    `select = "all"` and a raw (non-index) `pool`, and ignores
    `geog_res_adj` / `env_res_adj`; see
    [`fft_method()`](https://matthewkling.github.io/analogs/reference/fft_method.md)
    for its other requirements.

- n_threads:

  Optional integer number of threads to use for the computation. If
  `NULL` (default), the global RcppParallel setting is used (see
  [`RcppParallel::setThreadOptions`](https://rdrr.io/pkg/RcppParallel/man/setThreadOptions.html)).

- downsample:

  Optional downsampling rate (0-1) for the reference pool, indicating
  the proportion of points to retain. Values \< 1 reduce memory and
  improve speed at some cost to precision. Default is 1.0 (no
  downsampling). Ignored if `pool` is a pre-built index. When
  `downsample < 1`, resolution must be set explicitly via `geog_res_adj`
  / `env_res_adj` (auto-tuning is not supported in this case; see those
  parameters for details).

- seed:

  Optional random seed for reproducible downsampling. If `NULL`
  (default), uses current R random state. Ignored if `pool` is a
  pre-built index or `downsample = 1`.

- progress:

  Logical; if `TRUE`, report progress through the progressr package. The
  exact engine then processes focal rows in up to 100 sequential chunks
  and signals one step per chunk (results are identical to an unchunked
  run); the FFT method signals a single step. Inside a progressr handler
  context, such as
  [`progressr::with_progress()`](https://progressr.futureverse.org/reference/with_progress.html),
  [`progressr::withProgressShiny()`](https://progressr.futureverse.org/reference/withProgressShiny.html),
  or after `progressr::handlers(global = TRUE)`, progress goes to that
  handler. Otherwise the call sets one up itself, so progress is shown
  with the handlers configured by
  [`progressr::handlers()`](https://progressr.futureverse.org/reference/handlers.html)
  (a text progress bar by default). With `FALSE` (default), no progress
  is signalled. As with any progressr-based progress, nothing is drawn
  in non-interactive sessions unless `options(progressr.enable = TRUE)`
  is set.

## Value

A data.frame, or a SpatRaster when `x` is one. Contains `index`, `x`,
`y` plus one or more columns determined by `stat`. See
[`analog_search()`](https://matthewkling.github.io/analogs/reference/analog_search.md)
for column-naming conventions across stats and
[`metadata()`](https://matthewkling.github.io/analogs/reference/metadata.md)
for attached metadata attributes.

## Details

This function is a wrapper that calls
[`analog_search()`](https://matthewkling.github.io/analogs/reference/analog_search.md)
using `select = "all"` and `stat = "count"`.

## References

Stralberg D, Carroll C, Pedlar JH, Wilsey CB, McKenney DW, Nielsen SE
(2018). "Macrorefugia for North American trees and songbirds: Climatic
limiting factors and multi-scale topographic influences." *Global
Ecology and Biogeography*, **27**(6), 690-703.
[doi:10.1111/geb.12731](https://doi.org/10.1111/geb.12731)

Carroll C, Lawler JJ, Roberts DR, Hamann A (2015). "Biotic and climatic
velocity identify contrasting areas of vulnerability to climate change."
*PLOS ONE*, **10**(10), e0140486.
[doi:10.1371/journal.pone.0140486](https://doi.org/10.1371/journal.pone.0140486)

Parks SA, Holsinger LM, Abatzoglou JT, Littlefield CE, Zeller KA (2023).
"Protected areas not likely to serve as steppingstones for species
undergoing climate-induced range shifts." *Global Change Biology*,
**29**(10), 2681-2696.
[doi:10.1111/gcb.16629](https://doi.org/10.1111/gcb.16629)

## See also

[`analog_search()`](https://matthewkling.github.io/analogs/reference/analog_search.md)
for the underlying flexible analog search function;
[`tiled_analog_search()`](https://matthewkling.github.io/analogs/reference/tiled_analog_search.md)
for memory-safe searches on large raster datasets.

## Examples

``` r
if (FALSE) { # \dontrun{
# One-shot query
avail <- analog_availability(
  x = sites,
  pool = climate_data,
  env = kernel(max = 0.5),
  geog = kernel(max = 100)
)

# With pre-built index (for repeated queries)
index <- build_analog_index(climate_data)
a1 <- analog_availability(x = sites1, pool = index, env = kernel(max = 0.5), geog = kernel(max = 100))
a2 <- analog_availability(x = sites2, pool = index, env = kernel(max = 0.3), geog = kernel(max = 50))
} # }
```
