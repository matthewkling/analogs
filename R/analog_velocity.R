#' Climate velocity: geographically nearest climate analogs
#'
#' Finds, for each focal location, the geographic nearest neighbor(s) in a
#' reference dataset that satisfy a specified maximum environmental distance threshold.
#' Distances to these analogs, divided by time elapsed, give analog-based climate
#' velocity (Hamann et al. 2015; Dobrowski and Parks 2016).
#'
#' This function is a wrapper that calls [analog_search()] using `select = "knn_geog"`
#' and `stat = "none"`. Note that it **does not return velocity per se**---it returns
#' geographic and environmental distances to each focal site's nearest analog(s); to
#' compute velocity, you can divide these geographic distances by the length of
#' time elapsed between your `x` and `pool` datasets.
#'
#' @inheritParams analog_search
#'
#' @return A data.frame, or a SpatRaster when `x` is one and `k = 1`.
#'   Contains one row per focal-analog pair with `index`, `x`, `y`,
#'   `analog_index`, `analog_x`, `analog_y`, `env_dist`, and
#'   `geog_dist`. `env_dist` is in sigma units when `env` uses
#'   `units = "sigma"`. See [analog_search()] for full column conventions
#'   and [metadata()] for attached metadata attributes.
#'
#' @examples
#' \dontrun{
#' # One-shot query
#' v <- analog_velocity(
#'   x = clim$clim1,
#'   pool = clim$clim2,
#'   env = kernel(max = 0.5),
#'   k = 1
#' )
#'
#' # With pre-built index (for repeated queries)
#' index <- build_analog_index(clim$clim2)
#' v1 <- analog_velocity(x = sites1, pool = index, env = kernel(max = 0.5), k = 1)
#' v2 <- analog_velocity(x = sites2, pool = index, env = kernel(max = 0.3), k = 1)
#'
#' # With focal-specific covariance matrices
#' v_mahal <- analog_velocity(
#'   x = clim$clim1,
#'   pool = clim$clim2,
#'   x_cov = baseline_covariances,
#'   env = kernel(max = 2),  # In Mahalanobis distance units
#'   k = 1
#' )
#' }
#'
#' @references
#' Hamann A, Roberts DR, Barber QE, Carroll C, Nielsen SE (2015). "Velocity of
#' climate change algorithms for guiding conservation and management."
#' \emph{Global Change Biology}, \strong{21}(2), 997-1004.
#' \doi{10.1111/gcb.12736}
#'
#' Dobrowski SZ, Parks SA (2016). "Climate change velocity underestimates
#' climate change exposure in mountainous regions." \emph{Nature Communications},
#' \strong{7}, 12349. \doi{10.1038/ncomms12349}
#'
#' @seealso [analog_search()] for the underlying flexible analog search function;
#'   [tiled_analog_search()] for memory-safe searches on large raster datasets.
#'
#' @export
analog_velocity <- function(
            x,
            pool,
            x_cov = NULL,
            y = NULL,
            weight = NULL,
            coord_type = "auto",

            env,
            geog = NULL,
            k = 1,

            env_res_adj = "auto",
            geog_res_adj = "auto",
            cell_area_weight = "auto",
            n_threads = NULL,
            downsample = 1.0,
            seed = NULL,
            progress = FALSE
) {
      analog_search(
            x           = x,
            pool        = pool,
            select      = "knn_geog",
            stat        = "none",  # Returns pairs
            env         = env,
            geog        = geog,
            x_cov       = x_cov,
            y           = y,
            weight      = weight,
            k           = k,
            coord_type  = coord_type,
            env_res_adj= env_res_adj,
            geog_res_adj = geog_res_adj,
            cell_area_weight = cell_area_weight,
            n_threads   = n_threads,
            downsample  = downsample,
            seed        = seed,
            progress    = progress
      )
}
