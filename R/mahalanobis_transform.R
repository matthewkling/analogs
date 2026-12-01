#' Transform Environmental Data for Global Mahalanobis Distance
#'
#' Transforms environmental data to decorrelated, unit-variance space, enabling the
#' use of Euclidean distance as a global Mahalanobis distance. Useful for
#' climate analog analysis when you want to account for spatial correlation
#' structure and/or standardize variables with different units.
#'
#' @param x Climate data for focal/query points. Can be:
#'   \itemize{
#'     \item Matrix/data.frame with columns x, y, and environmental variables
#'     \item SpatRaster with environmental variable layers
#'   }
#'
#' @param pool Optional reference environmental data to transform jointly with \code{x}.
#'   When provided, both datasets are transformed using the same transformation
#'   (computed from their combined covariance structure). Must have the same
#'   number of environmental variables as \code{x}. Same format options as \code{x}.
#'
#' @param center Either a logical value or a numeric vector of per-variable
#'   centers, as in [base::scale()]. `TRUE` (default) centers each variable on
#'   its mean in the combined data; `FALSE` applies no centering; a numeric
#'   vector (one value per environmental variable, in original units) is used
#'   as supplied.
#'
#' @param scale Either a logical value or a numeric vector of per-variable
#'   standard deviations, as in [base::scale()]. `TRUE` (default) standardizes
#'   each variable to unit variance before whitening (correlation-based); `FALSE`
#'   whitens the raw covariance; a numeric vector (positive, one per variable,
#'   in original units) is used as supplied. Pairwise distances are the same
#'   either way; `scale` only changes the orientation of the whitened axes.
#'
#' @param cov Optional covariance matrix of the environmental variables, in
#'   their original units (`n_env` x `n_env`, symmetric positive definite).
#'   `NULL` (default) estimates it from the combined data.
#'
#' @return
#' If \code{pool = NULL}: Returns transformed version of \code{x} in the same
#' format (matrix/data.frame/SpatRaster).
#'
#' If \code{pool} is provided: Returns a list with two components:
#' \itemize{
#'   \item \code{$x}: Transformed version of \code{x}
#'   \item \code{$pool}: Transformed version of \code{pool}
#' }
#' Both use the same format as their respective inputs. Output variables
#' inherit input names with a \code{_transformed} suffix (e.g. \code{tmean}
#' becomes \code{tmean_transformed}); each transformed axis is the whitened
#' counterpart of its corresponding input variable.
#'
#' Each returned object carries an attribute `"mahalanobis"`: a list with the
#' `center`, `scale` and `cov` (original units) that defined the transform.
#' Pass these back as arguments to apply the identical transform to other
#' data, e.g. future climate or a different spatial subset.
#'
#' Rows / cells with NA values in any coordinate or environmental column are
#' excluded from the covariance estimation but preserved as NA in the
#' returned output, so the result has the same shape (row count / cell
#' count) as the input.
#'
#' @details
#' The transformation uses eigendecomposition of the covariance (or correlation)
#' matrix to decorrelate variables and scale to unit variance in all directions.
#' After transformation, Euclidean distance in the transformed space is
#' equivalent to Mahalanobis distance in the original space.
#'
#' The transformation is: X_transformed = (X - μ) %*% Σ^(-1/2), computed via
#' symmetric (ZCA / Mahalanobis) whitening: \eqn{\Sigma^{-1/2} = V D^{-1/2} V'}.
#' This is the unique whitening that keeps the transformed axes as close as
#' possible (in least-squares sense) to the original variables, so each
#' output column corresponds one-to-one with its input counterpart. PCA
#' whitening would give identical pairwise distances but reorient the axes
#' to principal components.
#'
#' When \code{pool} is provided, any estimated center, scale or covariance is
#' computed from the combined dataset so both are transformed to the same
#' space. Supplying all three fixes the transform, so separate calls (e.g.
#' historical vs. future climate) share one metric.
#'
#' If the covariance matrix is near-singular, a small regularization term
#' (1e-6 * max eigenvalue) is added to stabilize the inversion.
#'
#' @examples
#' \dontrun{
#' # Single dataset transformation
#' env_transformed <- mahalanobis_transform(climate_data)
#'
#' # Joint transformation for analog analysis
#' transformed <- mahalanobis_transform(
#'   x = baseline_climate,
#'   pool = future_climate
#' )
#'
#' # Use transformed data with Euclidean distance (= global Mahalanobis)
#' analogs <- analog_search(
#'   x = transformed$x,
#'   pool = transformed$pool,
#'   select = "knn_geog",
#'   env = kernel(max = 2),  # Now in standardized units
#'   k = 1
#' )
#'
#' # Reuse a fitted transform on other data
#' hist <- mahalanobis_transform(baseline_climate)
#' p <- attr(hist, "mahalanobis")
#' fut <- mahalanobis_transform(future_climate, center = p$center,
#'                              scale = p$scale, cov = p$cov)
#'
#' # Covariance-based transformation (preserve relative variances)
#' transformed_cov <- mahalanobis_transform(
#'   x = climate_data,
#'   scale = FALSE
#' )
#' }
#'
#' @export
mahalanobis_transform <- function(x, pool = NULL, center = TRUE, scale = TRUE,
                                  cov = NULL) {

      x_is_raster    <- inherits(x, "SpatRaster")
      pool_is_raster <- !is.null(pool) && inherits(pool, "SpatRaster")

      if (x_is_raster || pool_is_raster) {
            if (!requireNamespace("terra", quietly = TRUE)) {
                  stop("Package 'terra' is required for SpatRaster inputs",
                       call. = FALSE)
            }
      }

      # Prepare each input into a uniform internal representation:
      #   $coords_full : full-length xy coords (NAs preserved)   -- matrix/df only
      #   $env_full   : full-length environmental matrix (NAs preserved) -- matrix/df only
      #   $env_strip  : NA-stripped environmental matrix used for the math
      #   $keep        : logical vector marking kept rows
      #   $n_total     : original row / cell count
      #   $template    : single-layer NA SpatRaster (raster inputs only)
      #   $env_names  : environmental variable names (post-`.select_xy_env`)
      x_prep    <- .prep_for_mahal(x,    "x")
      pool_prep <- if (!is.null(pool))  .prep_for_mahal(pool, "pool")  else NULL

      if (!is.null(pool_prep) &&
          ncol(x_prep$env_strip) != ncol(pool_prep$env_strip)) {
            stop("x and pool must have the same number of environmental variables",
                 call. = FALSE)
      }

      n_env <- ncol(x_prep$env_strip)

      # Combine the stripped climate data for shared covariance structure.
      combined <- if (!is.null(pool_prep)) {
            rbind(x_prep$env_strip, pool_prep$env_strip)
      } else {
            x_prep$env_strip
      }

      # Centering / scaling parameters: supplied numerically, or estimated
      # from the (stripped) combined data.
      env_means <- .resolve_mahal_param(center, combined, colMeans, 0, "center")
      env_sds   <- .resolve_mahal_param(scale, combined,
                                        function(m) apply(m, 2, stats::sd),
                                        1, "scale")

      if (is.numeric(scale) && any(scale <= 0)) {
            stop("`scale` values must be positive.", call. = FALSE)
      }
      if (any(env_sds < 1e-10)) {
            stop("One or more environmental variables has zero or near-zero variance",
                 call. = FALSE)
      }

      # Covariance in original units: supplied, or estimated. All NAs have
      # been stripped, so plain cov() is fine.
      if (is.null(cov)) {
            cov <- stats::cov(combined)
      } else {
            if (!is.matrix(cov) || !is.numeric(cov) ||
                !all(dim(cov) == n_env) || any(!is.finite(cov)) ||
                !isSymmetric(unname(cov))) {
                  stop("`cov` must be a finite, symmetric numeric matrix with ",
                       "one row and column per environmental variable (",
                       n_env, ").", call. = FALSE)
            }
      }

      # Covariance of the standardized data (the correlation matrix when the
      # SDs are the data's own).
      cov_mat <- cov / outer(env_sds, env_sds)

      # Eigendecomposition; regularize if near-singular.
      eig <- eigen(cov_mat, symmetric = TRUE)
      max_eval <- max(eig$values)
      min_eval <- min(eig$values)
      if (min_eval < 1e-8 * max_eval) {
            warning("Covariance matrix is near-singular. ",
                    "Adding small regularization term.", call. = FALSE)
            eig$values <- eig$values + 1e-6 * max_eval
      }

      # Whitening matrix: V * D^(-1/2) * V'
      inv_sqrt_evals    <- 1.0 / sqrt(eig$values)
      whitening_matrix  <- eig$vectors %*%
            diag(inv_sqrt_evals, nrow = n_env) %*%
            t(eig$vectors)

      # Apply transform to each stripped input, then scatter back to full
      # length with NAs at dropped rows.
      x_full <- .apply_and_scatter(x_prep,    env_means, env_sds,
                                   whitening_matrix)
      pool_full <- if (!is.null(pool_prep)) {
            .apply_and_scatter(pool_prep, env_means, env_sds,
                               whitening_matrix)
      } else NULL

      # Reconstruct outputs in original format, each tagged with the
      # parameters that define the transform (for reuse on other data).
      env_names <- x_prep$env_names
      params <- list(center = stats::setNames(env_means, env_names),
                     scale  = stats::setNames(env_sds, env_names),
                     cov    = unname(cov))
      dimnames(params$cov) <- list(env_names, env_names)

      x_result <- .reconstruct_mahal_output(x, x_prep, x_full)
      attr(x_result, "mahalanobis") <- params

      if (!is.null(pool)) {
            pool_result <- .reconstruct_mahal_output(pool, pool_prep, pool_full)
            attr(pool_result, "mahalanobis") <- params
            return(list(x = x_result, pool = pool_result))
      }
      x_result
}


# ---- internal helpers --------------------------------------------------------

# Resolve a `center` / `scale` argument with base::scale() semantics: TRUE
# estimates from the data with `estimate`, FALSE gives `off` for every
# variable, a numeric vector is validated and used as supplied.
.resolve_mahal_param <- function(arg, data, estimate, off, label) {
      n_env <- ncol(data)
      if (isTRUE(arg))  return(unname(estimate(data)))
      if (isFALSE(arg)) return(rep(off, n_env))
      if (is.numeric(arg) && length(arg) == n_env && all(is.finite(arg))) {
            return(unname(as.numeric(arg)))
      }
      stop("`", label, "` must be TRUE, FALSE, or a finite numeric vector with ",
           "one value per environmental variable (", n_env, ").", call. = FALSE)
}

# Normalize input and produce both full-length and NA-stripped views of the
# climate data. Centralizes everything `mahalanobis_transform()` needs to know
# about a single input.
#
# `label` is just used in error messages.
#
# Reuses `.select_xy_env()` (existing helper in utils.R) so column-name
# / xy-detection rules match the rest of the package.
.prep_for_mahal <- function(obj, label) {

      is_raster <- inherits(obj, "SpatRaster")

      if (is_raster) {
            # Pull xy + climate as a full-length data.frame (NAs preserved).
            df <- terra::as.data.frame(obj, xy = TRUE, na.rm = FALSE)
            normalized <- .select_xy_env(df)
            template   <- stats::setNames(
                  terra::setValues(obj[[1]], NA), "raster"
            )
      } else if (is.matrix(obj) || is.data.frame(obj)) {
            normalized <- .select_xy_env(obj)
            template   <- NULL
      } else {
            stop("`", label, "` must be a data.frame, matrix, or SpatRaster.",
                 call. = FALSE)
      }

      coords_full <- normalized[, 1:2, drop = FALSE]
      env_full   <- normalized[, -(1:2), drop = FALSE]

      keep       <- stats::complete.cases(normalized)
      env_strip <- env_full[keep, , drop = FALSE]

      if (nrow(env_strip) == 0L) {
            stop("`", label, "` has no rows with complete (non-NA) values.",
                 call. = FALSE)
      }

      # `.select_xy_env()` doesn't synthesize column names when the input
      # lacks them (e.g., bare unnamed matrix), so fall back to clim1, clim2…
      env_names <- colnames(env_full)
      if (is.null(env_names) || length(env_names) != ncol(env_full)) {
            env_names <- paste0("env", seq_len(ncol(env_full)))
      }

      list(
            coords_full = coords_full,
            env_full   = env_full,
            env_strip  = env_strip,
            keep        = keep,
            n_total     = nrow(normalized),
            template    = template,
            env_names  = env_names,
            is_raster   = is_raster
      )
}


# Apply (center / scale / whiten) to the stripped climate matrix and scatter
# the result back into a full-length matrix with NA at dropped rows.
.apply_and_scatter <- function(prep, env_means, env_sds, whitening_matrix) {

      strip <- sweep(prep$env_strip,  2, env_means, FUN = "-")
      strip <- sweep(strip,            2, env_sds,   FUN = "/")
      strip <- strip %*% whitening_matrix

      out <- matrix(NA_real_,
                    nrow = prep$n_total,
                    ncol = ncol(strip))
      out[prep$keep, ] <- strip

      # Preserve column names from the stripped (i.e. post-`.select_xy_env`)
      # ordering so they line up with the original climate columns.
      colnames(out) <- paste0(prep$env_names, "_transformed")
      out
}


# Build the final output in the same format as the original input. `env_full`
# is the full-length, NA-padded transformed climate matrix produced by
# `.apply_and_scatter()`.
.reconstruct_mahal_output <- function(original, prep, env_full) {

      out_names <- colnames(env_full)
      n_env    <- ncol(env_full)

      if (prep$is_raster) {
            # Build one layer per climate variable using the package's standard
            # template-based rasterization pattern (cf. `.cv_to_raster()`).
            template <- prep$template
            layers <- lapply(seq_len(n_env), function(j) {
                  stats::setNames(
                        terra::setValues(template, env_full[, j]),
                        out_names[j]
                  )
            })
            out_rast <- do.call(c, layers)
            terra::varnames(out_rast) <- out_names
            return(out_rast)
      }

      # matrix / data.frame branch: rebuild xy + transformed climate at full
      # length, preserving the input's class.
      coord_names <- colnames(prep$coords_full)
      if (is.null(coord_names)) coord_names <- c("x", "y")

      combined <- cbind(prep$coords_full, env_full)
      colnames(combined) <- c(coord_names, out_names)

      if (is.data.frame(original)) {
            return(as.data.frame(combined))
      }
      combined
}
