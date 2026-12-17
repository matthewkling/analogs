# Generalized analog search

Identifies locations in a reference dataset that are environmentally
similar and/or geographically proximal to focal locations. Analog
searches use a two-stage approach: first selecting analogs based on
specified criteria, then optionally aggregating the results.

## Usage

``` r
analog_search(
  x,
  pool,
  x_cov = NULL,
  y = NULL,
  covariates = NULL,
  weight = NULL,
  env = NULL,
  geog = NULL,
  select = "all",
  k = NULL,
  stat = NULL,
  lambda = 0,
  se = c("none", "ess", "design"),
  normalize = "auto",
  exclude_self = FALSE,
  coord_type = c("auto", "lonlat", "projected"),
  downsample = 1,
  seed = NULL,
  geog_res_adj = "auto",
  env_res_adj = "auto",
  cell_area_weight = "auto",
  mean_cell_area = NULL,
  method = "exact",
  n_threads = NULL,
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

- y:

  Optional vector, factor, matrix/data.frame, or SpatRaster giving
  values for each reference location (must have same number of
  rows/cells as `pool`). Required for stats `"sum"`, `"mean"`,
  `"weighted_sum"`, `"weighted_mean"`, `"regression"`, and `"tabulate"`.
  Numeric for continuous stats; factor or coercible-to-factor
  (character, integer, logical) for `stat = "tabulate"`. Missing (`NA`)
  values are skipped: each `y` variable's statistics use only the
  analogs that observe it, including in their denominators (for
  `"mean"`, `"weighted_mean"`, and `"regression"`). `"count"` still
  counts every analog in the neighborhood.

- covariates:

  Optional matrix/data.frame or SpatRaster giving covariate values for
  each reference location (must have same number of rows/cells as
  `pool`). Required when `stat` includes `"regression"`.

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

- select:

  Character string specifying the analog selection strategy. One of:

  - `"all"` (default): Select all analogs that satisfy the `env` and
    `geog` thresholds.

  - `"knn_env"`: For each focal, select up to `k` analogs with smallest
    environmental distance, subject to filters.

  - `"knn_geog"`: For each focal, select up to `k` analogs with smallest
    geographic distance, subject to filters.

- k:

  Number of nearest analogs to return per focal location for kNN
  selection modes. Required when `select` is `"knn_geog"` or
  `"knn_env"`; must be `NULL` for `select = "all"`.

- stat:

  Statistic(s) used to aggregate selected analogs. Either:

  - `NULL` or `"none"`: Return all selected analog pairs as a
    data.frame.

  - `"count"`: For each focal, count the number of selected analogs.

  - `"sum_weights"`: For each focal, sum the weights of selected analogs
    (see `kernel` and `theta`). When `normalize = TRUE`, the reported
    value is the normalized density `D / D_max`, on roughly `[0, 1]`;
    otherwise it is the raw kernel-weight sum.

  - `"mean_weights"`: For each focal, mean of weights of selected
    analogs (`sum_weights / count`).

  - `"sum"`: Sum of `y` values across analogs (requires `y`).

  - `"mean"`: Mean of `y` values across analogs (requires `y`).

  - `"weighted_sum"`: Sum of (`y` × kernel weight) across analogs
    (requires `y` and `kernel`).

  - `"weighted_mean"`: Weighted mean of `y` values across analogs
    (requires `y` and `kernel`).

  - `"weighted_sd"`: Weighted standard deviation of `y` values across
    analogs, `sqrt(sum(w * (y - ybar)^2) / sum(w))` with `ybar` the
    weighted mean: how much the analogs' outcomes disagree (requires
    `y`). This is the population form, with no small-sample correction,
    so it runs somewhat low where the ESS is small. For a 0/1 `y` it
    equals `sqrt(p * (1 - p))` for weighted mean `p`.

  - `"ess"`: Kish's effective sample size (ESS), computed as the squared
    sum of weights divided by the sum of squared weights: how evenly
    weight is spread across analogs. It depends only on relative
    weights, so it does not reflect how close the analogs are.

  - `"effective_weight"`: The mean kernel weight of the analogs, each
    counted by its full weight: `sum(w * k) / sum(w)`, where `k` is an
    analog's kernel weight and `w` its full weight (`k` times any
    downsampling, cell-area and user weights). Describes how closely the
    analogs that drive a prediction match the focal site, from 0 to 1
    (exact matches). Without downsampling, cell-area or user weights,
    `w = k`, so it equals `sum(w^2) / sum(w)` and
    `sum_weights = ess * effective_weight`. `NA` where there are no
    analogs.

  - `"regression"`: Weighted least squares (or ridge) regression of `y`
    on `covariates` within each analog neighborhood. Returns intercept
    and slope coefficients. Requires `y`, `covariates`, and `kernel`.
    See `lambda` for regularization.

  - `"tabulate"`: if `y` is categorical, separately sum the kernel
    weights of analogs matching each level of `y`. With a uniform kernel
    (no `env`/`geog` distance weighting) this reduces to a per-class
    vote count; with a distance-decay kernel it gives
    similarity-weighted support per class. Requires `y` (factor or
    coercible-to-factor). Output has one column per class. `"tabulate"`
    is mutually exclusive with `"sum"`, `"mean"`, `"weighted_sum"`,
    `"weighted_mean"`, `"weighted_sd"`, and `"regression"` (different
    `y` semantics); it can be combined with `"count"`, `"sum_weights"`,
    `"mean_weights"`, `"ess"`, and `"effective_weight"`.

  - A character vector combining multiple stats (e.g.,
    `c("count", "weighted_mean", "regression")`). Note: `"none"` cannot
    be combined with other stats.

- lambda:

  Ridge penalty parameter for `stat = "regression"` (default: 0, giving
  ordinary weighted least squares). Higher values shrink covariate
  coefficients toward zero, with the intercept approaching the weighted
  mean as `lambda -> Inf`. Ignored when `"regression"` is not in `stat`.

- se:

  Standard-error framing to apply to SE-supporting stats
  (`"weighted_mean"` and `"regression"`). One of:

  - `"none"` (default): no SE columns are returned.

  - `"ess"`: effective-sample-size framing. For `weighted_mean`,
    `SE = sqrt(var_w(y) / n_eff)`, where `n_eff = (Σw)² / Σw²` is Kish's
    effective sample size and `var_w(y) = Σwy²/Σw - ȳ_w²` (so
    `SE = weighted_sd / sqrt(ess)`). This treats analogs as independent
    samples, which spatially autocorrelated sites usually are not. For
    regression, `Var(β̂) = σ²_ess · (X'WX + λI)⁻¹`, with residual
    variance corrected using `n_eff - p` degrees of freedom.

  - `"design"`: design-based framing (no assumption that weights are
    precisions). For `weighted_mean`, `SE = sqrt(Σ w²(y - ȳ_w)²) / Σw`.

- normalize:

  One of `TRUE`, `FALSE`, or `"auto"` (default). Only used if `stat`
  includes `"sum_weights"` or `"tabulate"` and `pool` is a raster. When
  active, results for these stats are divided by a global scalar so that
  they represent a fraction of a theoretically "perfect" scenario where
  the full search area within the `geog` kernel's `max` is occupied
  wall-to-wall by cells whose environment exactly matches `x`. See
  details under `analog_search()` for more info.

- exclude_self:

  Logical, default `FALSE`. `TRUE` is typically used for
  cross-validation, such as via
  [`analog_cv()`](https://matthewkling.github.io/analogs/reference/analog_cv.md),
  in which case each focal excludes the pool row at the same index from
  its analog neighborhood. This requires `x` and `pool` to be the same R
  object (checked via
  [`identical()`](https://rdrr.io/r/base/identical.html)), and is
  incompatible with pre-built indices and `downsample != 1`.

- coord_type:

  Coordinate system type:

  - `"auto"` (default): Automatically detect from coordinate ranges.

  - `"lonlat"`: Unprojected lon/lat coordinates (uses great-circle
    distance; assumes geographic distances are in km).

  - `"projected"`: Projected XY coordinates (uses planar distance;
    assumes geographic distances are in projection units).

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

- mean_cell_area:

  Optional scalar mean cell area to attach to the index when one is
  built from raw `pool` data. Mainly intended for internal use by
  [`tiled_analog_search()`](https://matthewkling.github.io/analogs/reference/tiled_analog_search.md)
  to propagate a globally consistent value across per-tile index builds;
  most users should leave this `NULL` (auto-computed from the raster
  pool). See
  [`build_analog_index()`](https://matthewkling.github.io/analogs/reference/build_analog_index.md)
  for details.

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

Return type depends on input format and query mode.

Returns a data.frame, unless `x` is a SpatRaster and results have
exactly one record per input cell (aggregation mode, or pairwise with
`k = 1`), in which case returns a SpatRaster with one layer per output
variable.

Pairwise mode (`stat = NULL` or `"none"`) returns one row per
focal-analog pair, with the following variables:

- `index`, `x`, `y`: Focal location (1-based index and coordinates)
  corresponding to input `x`

- `analog_index`, `analog_x`, `analog_y`: Analog location corresponding
  to input `pool`

- `env_dist`: Environmental distance (Euclidean or Mahalanobis)

- `geog_dist`: Geographic distance (km for lonlat, projection units
  otherwise)

- Value columns (if `y` provided): one per variable

Aggregation mode (one or more `stat` values) returns one row per focal
location, with the following variables:

- `index`, `x`, `y`: Focal location

- One column per requested statistic. For `stat` with single `y`
  variable: column named by stat (e.g., `sum`, `mean`). For `stat` with
  multiple `y` variables: columns named `{stat}_{varname}` (e.g.,
  `sum_biomass`, `mean_richness`)

- For `stat = "regression"`: columns for `coef_intercept` and
  `coef_{covariate}`, or `coef_intercept_{varname}` and
  `coef_{covariate}_{varname}` with multiple `y` variables.

- For `stat = "tabulate"`: one column per level of `y`, named
  `n_{level}` for a single unnamed `y`, or `{varname}_n_{level}` when
  `y` is named or has multiple columns.

- When `se != "none"`: matching SE columns (`se_weighted_mean`,
  `se_intercept`, etc.) for each SE-supporting stat.

All results include metadata attributes (`select`, `stat`, `kernel`,
etc.). Use
[`metadata()`](https://matthewkling.github.io/analogs/reference/metadata.md)
to retrieve them as a named list, or see
[`?metadata`](https://matthewkling.github.io/analogs/reference/metadata.md)
for a full reference.

## Details

### Parameter categories

- *Data parameters* (`x`, `pool`, `x_cov`, `y`, `covariates`, `weight`,
  `coord_type`) give attributes of the data on which to operate.

- *Selection parameters* (`select`, `env`, `geog`, `k`) define which
  analogs to `select` from the `pool` for each `x`.

- *Aggregation parameters* (`stat`, `env`, `geog`, `lambda`, `se`,
  `normalize`) control how selected analogs are summarized. The `env` /
  `geog` kernels carry both the selection thresholds and the weighting
  kernels.

- *Computation parameters* (`n_threads`, `geog_res_adj`, `env_res_adj`,
  `downsample`, `seed`, `progress`) specify behavior for controlling
  compute performance.

### Distance metrics

Geographic distance can be computed for lon/lat coordinates
(great-circle distance) or projected coordinates (planar distance).

Environmental similarity is measured using Euclidean or Mahalanobis
distance in environmental space. In general, when multiple environmental
variables are used, it is recommended to use pre-whitened (scaled)
environmental data, to avoid major artifacts from environmental
variables with different units. Pre-whitening can be done using
[`scale()`](https://rdrr.io/r/base/scale.html) for dataset-wide
Euclidean distances, or
[`mahalanobis_transform()`](https://matthewkling.github.io/analogs/reference/mahalanobis_transform.md)
for dataset-wide Mahalanobis distances.

The function also supports environmental distance calculations based on
*local temporal* covariance structure at focal locations, via the
`x_cov` parameter. These local covariance values need to be
pre-calculated.

### Computational optimization

The analog search architecture is designed with compute performance in
mind:

- All internal computations are done in C++.

- Searches use a lattice-based indexing structure to efficiently search
  through large reference datasets. By default, the lattice resolution
  is tuned for optimal performance.

- Parallel processing is available via the `n_threads` parameter.

- For kernel-weighted aggregation over many focals, `method = "fft"`
  replaces pairwise distance computations with binned convolution (see
  [`fft_method()`](https://matthewkling.github.io/analogs/reference/fft_method.md)).

- You can `downsample` prohibitively large reference pool datasets to
  improve speed and memory, using a stratified sampling scheme that
  reduces loss of precision relative to random sampling.

- For large datasets, set `progress = TRUE` to report progress through
  progressr (a console bar, or a Shiny progress bar, etc.).

- For raster datasets that are too large to fit in memory,
  [`tiled_analog_search()`](https://matthewkling.github.io/analogs/reference/tiled_analog_search.md)
  offers a memory-safe option.

### Cross-validation

For honest prediction error when `x` and `pool` are the same dataset,
use
[`analog_cv()`](https://matthewkling.github.io/analogs/reference/analog_cv.md)
or set `exclude_self = TRUE` to exclude each focal's own row from its
analog neighborhood.

### Normalization

Normalization divides `D` (the density result from `sum_weights` or
`tabulate`) by the global scalar `D_max`. `D_max` (which is also
attached to the result as an attribute) is the highest `D` you could
theoretically expect given the geographic kernel's `weight`, `theta`,
and `max`, i.e. the density value you'd get if the entire geographic
search radius were filled with grid cells whose environment exactly
matches `x`. It is calculated as the analytic integral
`(1 / mean_cell_area) * integral_0^max K(0, r) * 2*pi*r dr`, which is
the kernel-weighted count an idealized focal would accumulate from a
continuous uniform pool of perfect environmental matches out to the
geographic `max`. The resulting columns are unitless availability
fractions on roughly `[0, 1]`.

Because `D_max` is a continuous-kernel idealization while `D` is a
discrete sum over a finite grid, normalized values can occasionally
exceed 1 by small amounts (typically a few percent). This is a grid
discretization artifact, not an error, and at certain `(cell_size, max)`
ratios this is more pronounced. Using a higher-resolution pool grid or
choosing a geographic `max` that isn't an integer multiple of the cell
size both reduce the effect.

`normalize = "auto"` activates normalization if every precondition is
met: raster-derived index with cell-area weighting, a kernel set (any of
the supported types), and a geographic kernel with a finite positive
`max`. Explicit `TRUE` errors on any missing precondition. `normalize`
is silently ignored when no normalizable stat is requested. For
non-raster pools, `"auto"` falls back to raw kernel-weighted sums. Pass
`normalize = TRUE` to require normalization or `normalize = FALSE` to
always return raw sums.

## References

Hamann A, Roberts DR, Barber QE, Carroll C, Nielsen SE (2015). "Velocity
of climate change algorithms for guiding conservation and management."
*Global Change Biology*, **21**(2), 997-1004.
[doi:10.1111/gcb.12736](https://doi.org/10.1111/gcb.12736)

Grenier P, Parent A-C, Huard D, Anctil F, Chaumont D (2013). "An
assessment of six dissimilarity metrics for climate analogs." *Journal
of Applied Meteorology and Climatology*, **52**(4), 733-752.
[doi:10.1175/JAMC-D-12-0170.1](https://doi.org/10.1175/JAMC-D-12-0170.1)

## See also

[`kernel_params()`](https://matthewkling.github.io/analogs/reference/kernel_params.md)
recommends parameter values calibrated to target kernel coverage.
[`tiled_analog_search()`](https://matthewkling.github.io/analogs/reference/tiled_analog_search.md)
offers memory-safe searches on large datasets. Helper functions such as
[`analog_impact()`](https://matthewkling.github.io/analogs/reference/analog_impact.md),
[`analog_velocity()`](https://matthewkling.github.io/analogs/reference/analog_velocity.md),
and
[`analog_density()`](https://matthewkling.github.io/analogs/reference/analog_density.md)
offer simpler interfaces for common search types.
[`analog_cv()`](https://matthewkling.github.io/analogs/reference/analog_cv.md)
provides cross-validation workflows.
