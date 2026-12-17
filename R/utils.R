# Internal helper functions

# Validation helpers ------------------------------------------------

# Soft/hard caps on the number of distinct classes per y variable when
# stat = "tabulate". These thresholds gate misuse (e.g., passing a continuous
# variable as a categorical), since tabulate's output width grows linearly
# in K.
.tabulate_K_warn  <- 100L
.tabulate_K_error <- 1000L

# Validate and normalize query parameters
#
# Validates select/stat/k/kernel/theta/x_cov/y/covariates/lambda/se
# combinations and normalizes values. Returns a list with normalized parameters.
.validate_query_params <- function(focal = NULL, ref = NULL,
                                   x_cov = NULL, y = NULL,
                                   covariates = NULL,
                                   max_env, max_geog,
                                   select, k,
                                   stat,
                                   min_geog = NULL,
                                   kernel_env, kernel_geog,
                                   theta_env, theta_geog,
                                   lambda = 0,
                                   se = "none",
                                   pool_row_map = NULL,
                                   n_pool_original = NULL,
                                   focal_row_map = NULL,
                                   n_focal_original = NULL) {

      # `ref` (post-NA-strip pool) and `n_pool_original` (user's original pool
      # size) differ when the pool contained NA rows. Likewise, `focal`
      # (post-NA-strip focal) and `n_focal_original` differ when the focal
      # contained NA rows. User-supplied per-pool arguments (y, covariates)
      # are keyed to the original pool; per-focal arguments (x_cov) are keyed
      # to the original focal. Downstream validators apply the appropriate
      # row_map (when non-NULL) to align inputs with the stripped data.

      # Validate select
      select <- match.arg(select, c("all", "knn_env", "knn_geog"))

      # Validate max_env, max_geog
      if(!is.null(max_env)){
            if(!is.numeric(max_env) ||
               min(max_env) <= 0 ||
               !length(max_env) %in% c(1, ncol(focal)-2)) {
                  stop("The `env` kernel's `max` must be positive, with length 1 or ",
                       "length matching the number of environmental variables.")
            }
      }
      if(!is.null(max_geog)){
            if(!is.numeric(max_geog) ||
               min(max_geog) <= 0 ||
               length(max_geog) != 1) {
                  stop("The `geog` kernel's `max` must be a single positive number.")
            }
      }

      # min_geog: geographic annulus inner radius. A single positive finite
      # scalar, or NULL. When both are set, min_geog must be < max_geog, else
      # the annulus is empty and every candidate is filtered out (almost
      # certainly a user error, so we stop rather than silently return nothing).
      if(!is.null(min_geog)){
            if(!is.numeric(min_geog) ||
               length(min_geog) != 1 ||
               !is.finite(min_geog) ||
               min_geog <= 0) {
                  stop("The `geog` kernel's `min` must be a single positive finite numeric value.")
            }
            if(!is.null(max_geog) && min_geog >= max_geog){
                  stop("The `geog` kernel's `min` (", min_geog, ") must be less than its `max` (",
                       max_geog, "); otherwise the geographic annulus is empty.")
            }
      }

      # Normalize stat (NULL becomes "none")
      if (is.null(stat)) {
            stat <- "none"
      } else if (is.character(stat)) {
            # Validate each stat value
            valid_stats <- c("none", "count", "sum_weights", "mean_weights",
                             "sum", "mean", "weighted_sum", "weighted_mean",
                             "weighted_sd", "ess", "effective_weight",
                             "regression", "tabulate")
            invalid <- setdiff(stat, valid_stats)
            if (length(invalid) > 0) {
                  stop("Invalid stat value(s): ", paste(invalid, collapse = ", "),
                       ". Must be one of: ", paste(valid_stats, collapse = ", "))
            }

            # Check that "none" is not combined with others
            if ("none" %in% stat && length(stat) > 1) {
                  stop('stat = "none" cannot be combined with other aggregations')
            }

            # tabulate is mutually exclusive with continuous-y stats and
            # regression (different y semantics). It can be combined with
            # regular non-y stats (count, sum_weights, mean_weights, ess,
            # effective_weight).
            if ("tabulate" %in% stat) {
                  incompatible <- intersect(stat,
                                            c("sum", "mean", "weighted_sum",
                                              "weighted_mean", "weighted_sd",
                                              "regression"))
                  if (length(incompatible) > 0L) {
                        stop("stat = 'tabulate' cannot be combined with ",
                             paste(sprintf("'%s'", incompatible), collapse = ", "),
                             ". 'tabulate' treats `y` as categorical, while ",
                             "the other listed stats treat `y` as continuous. ",
                             "Run separate queries if you need both.",
                             call. = FALSE)
                  }
            }
      } else {
            stop("stat must be NULL or a character vector")
      }

      # Validate and normalize per-family kernels. Each family's shape is one
      # of uniform/gaussian/inverse; NULL is treated as uniform (no weighting).
      valid_family_kernels <- c("uniform", "gaussian", "inverse")
      if (is.null(kernel_env)) kernel_env <- "uniform"
      if (is.null(kernel_geog)) kernel_geog <- "uniform"
      kernel_env <- match.arg(kernel_env, valid_family_kernels)
      kernel_geog <- match.arg(kernel_geog, valid_family_kernels)
      # A kernel is "active" (weighting applied) if either family is non-uniform.
      kernel_active <- !(identical(kernel_env, "uniform") &&
                               identical(kernel_geog, "uniform"))

      # Validate select/k combination
      if (select %in% c("knn_env", "knn_geog")) {
            # kNN selection modes require k
            if (is.null(k)) k <- 1L
            k <- as.integer(k)
            if (length(k) != 1L || k <= 0L) {
                  stop("For select = '", select, "', k must be a positive integer.")
            }
      } else {
            # select = "all" doesn't use k
            if (!is.null(k)) {
                  stop("For select = '", select, "', k must be NULL.")
            }
      }

      # Check for value-based stats
      value_stats <- c("sum", "mean", "weighted_sum", "weighted_mean", "weighted_sd")
      has_value_stat <- any(stat %in% value_stats)

      # If y value stats requested, y must be provided
      if (has_value_stat && is.null(y)) {
            requested_value_stats <- intersect(stat, value_stats)
            stop("stat includes ", paste(requested_value_stats, collapse = ", "),
                 " but 'y' parameter is NULL. ",
                 "These stats require 'y' to be provided.")
      }

      # tabulate also requires y
      if ("tabulate" %in% stat && is.null(y)) {
            stop("stat includes 'tabulate' but 'y' parameter is NULL. ",
                 "Tabulate requires 'y' to be provided.",
                 call. = FALSE)
      }

      # Validate regression stat requirements
      if ("regression" %in% stat) {
            if (is.null(y)) {
                  stop("stat includes 'regression' but 'y' parameter is NULL. ",
                       "Regression requires 'y' to be provided.")
            }
            if (is.null(covariates)) {
                  stop("stat includes 'regression' but 'covariates' parameter is NULL. ",
                       "Regression requires 'covariates' to be provided.")
            }
            # No kernel requirement: uniform weights yield ordinary (unweighted)
            # regression, which is valid. A non-uniform clim/geog kernel simply
            # makes it kernel-weighted regression.
      }

      # Validate lambda
      if (!is.numeric(lambda) || length(lambda) != 1L || lambda < 0) {
            stop("lambda must be a single non-negative numeric value.")
      }

      # Validate se
      # Accept a single string; normalize to one of "none"/"ess"/"design".
      se <- match.arg(se, c("none", "ess", "design"))

      # If se != "none" but no requested stat supports SE, warn.
      # SE-supporting stats: weighted_mean, regression.
      if (!identical(se, "none")) {
            se_stats <- c("weighted_mean", "regression")
            if (!any(stat %in% se_stats)) {
                  warning("`se = \"", se, "\"` was requested but no requested stat supports SE ",
                          "(SE is currently defined for: ",
                          paste(se_stats, collapse = ", "), "). ",
                          "No SE columns will be produced.")
            }
      }

      # Validate stat/kernel/theta combinations.
      # tabulate sums per-class WEIGHTS, so it's a weighted aggregation.
      has_weighted_stat <- any(stat %in% c("sum_weights", "mean_weights",
                                           "weighted_sum", "weighted_mean",
                                           "weighted_sd", "ess", "effective_weight",
                                           "regression", "tabulate"))

      # Per-family theta validation helper: NULL ok (C++ default), else a
      # single positive number. uniform families must not carry a theta.
      .check_family_theta <- function(kern, th, fam) {
            if (identical(kern, "uniform")) {
                  if (!is.null(th)) {
                        stop("For ", fam, " weight = \"uniform\", theta must be NULL.",
                             call. = FALSE)
                  }
            } else if (!is.null(th)) {
                  if (!is.numeric(th) || length(th) != 1L || !is.finite(th) || th <= 0) {
                        stop("For ", fam, " weight = \"", kern, "\", theta must be a ",
                             "single positive number, or NULL.", call. = FALSE)
                  }
            }
      }

      if (has_weighted_stat) {
            # Weighted aggregation modes accept ANY kernel configuration,
            # including both families uniform. With uniform weights each stat
            # simply reduces to its unweighted form: sum_weights/mean_weights
            # sum/average the (area or sample) weights, weighted_mean becomes a
            # plain mean (weighted_sd a plain SD), ess becomes n,
            # effective_weight the (area or sample) weight, regression becomes
            # ordinary regression,
            # and tabulate counts per class. So no non-uniform kernel is
            # required; we only validate per-family theta coherence.
            .check_family_theta(kernel_env, theta_env, "env")
            .check_family_theta(kernel_geog, theta_geog, "geog")

      } else {
            # Non-weighted aggregations (none, count, sum, mean) take no kernel.
            if (kernel_active) {
                  stop("For stat = ", paste(stat, collapse = ", "),
                       ", no kernel weighting may be set (both families must be ",
                       "uniform / NULL).", call. = FALSE)
            }
            if (!is.null(theta_env) || !is.null(theta_geog)) {
                  stop("For stat = ", paste(stat, collapse = ", "),
                       ", theta must be NULL.", call. = FALSE)
            }
      }

      # Validate and format x_cov if provided
      x_cov_mat <- NULL
      if (!is.null(x_cov)) {
            if (is.null(focal)) {
                  stop("Internal error: focal required for x_cov validation")
            }
            x_cov_mat <- .validate_and_format_x_cov(
                  x_cov, focal,
                  focal_row_map = focal_row_map,
                  n_focal_original = n_focal_original
            )
      }

      # Validate and format y values if provided.
      # Branch on whether tabulate was requested: tabulate factors each y
      # column/layer and passes 1-based integer codes through the same
      # numeric-matrix path used by continuous stats. The factor levels are
      # captured per variable for downstream column naming.
      values_mat <- NULL
      values_names <- NULL
      values_levels <- NULL   # list of character vectors, one per y column;
      # NULL when y is continuous
      if (!is.null(y)) {
            if (is.null(ref)) {
                  stop("Internal error: ref required for y validation")
            }

            if ("tabulate" %in% stat) {
                  result <- .validate_and_format_y_categorical(
                        y, ref,
                        pool_row_map = pool_row_map,
                        n_pool_original = n_pool_original
                  )
                  values_mat    <- result$matrix
                  values_names  <- result$names
                  values_levels <- result$levels
            } else {
                  # Existing continuous path. If y is a factor here, we error
                  # with a hint pointing the user at stat = "tabulate".
                  result <- .validate_and_format_values(
                        y, ref,
                        pool_row_map = pool_row_map,
                        n_pool_original = n_pool_original
                  )
                  values_mat   <- result$matrix
                  values_names <- result$names
            }
      }

      # Validate and format covariates if provided
      covariates_mat <- NULL
      covariates_names <- NULL
      if (!is.null(covariates)) {
            if (is.null(ref)) {
                  stop("Internal error: ref required for covariates validation")
            }

            result <- .validate_and_format_covariates(
                  covariates, ref,
                  pool_row_map = pool_row_map,
                  n_pool_original = n_pool_original
            )
            covariates_mat <- result$matrix
            covariates_names <- result$names
      }

      # Return normalized parameters
      list(
            select = select,
            stat = stat,
            k = k,
            kernel_env = kernel_env,
            kernel_geog = kernel_geog,
            theta_env = theta_env,
            theta_geog = theta_geog,
            kernel_active = kernel_active,
            lambda = lambda,
            se = se,
            x_cov = x_cov_mat,
            y = values_mat,
            values_names = values_names,
            values_levels = values_levels,
            covariates = covariates_mat,
            covariates_names = covariates_names
      )
}


# Validate and format covariates parameter
.validate_and_format_covariates <- function(covariates, ref,
                                            pool_row_map = NULL,
                                            n_pool_original = NULL) {

      # User input is keyed to the original pool; ref is the post-NA-strip
      # version. When pool_row_map is non-NULL, validate against original
      # size and translate; otherwise the two are equivalent.
      n_ref <- nrow(ref)
      n_user <- if (is.null(pool_row_map)) n_ref else n_pool_original

      # Handle SpatRaster input
      if (inherits(covariates, "SpatRaster")) {
            if (!requireNamespace("terra", quietly = TRUE)) {
                  stop("Package 'terra' is required for SpatRaster covariates", call. = FALSE)
            }

            if (terra::ncell(covariates) != n_user) {
                  stop(sprintf(
                        "covariates SpatRaster has %d cells but pool has %d rows. They must match.",
                        terra::ncell(covariates), n_user
                  ))
            }

            # Read only the pool's kept cells (already in ref ordering).
            df <- .raster_df(covariates, pool_row_map)
            pool_row_map <- NULL
            cov_names <- names(df)
            mat <- as.matrix(df)

      } else if (is.data.frame(covariates)) {
            if (nrow(covariates) != n_user) {
                  stop(sprintf(
                        "covariates has %d rows but pool has %d rows. They must match.",
                        nrow(covariates), n_user
                  ))
            }

            # Check all columns are numeric
            non_numeric <- names(covariates)[!vapply(covariates, is.numeric, logical(1))]
            if (length(non_numeric) > 0) {
                  stop("All covariates columns must be numeric. Non-numeric: ",
                       paste(non_numeric, collapse = ", "))
            }

            cov_names <- names(covariates)
            mat <- as.matrix(covariates)

      } else if (is.matrix(covariates)) {
            if (nrow(covariates) != n_user) {
                  stop(sprintf(
                        "covariates has %d rows but pool has %d rows. They must match.",
                        nrow(covariates), n_user
                  ))
            }
            if (!is.numeric(covariates)) {
                  stop("covariates matrix must be numeric.")
            }

            cov_names <- colnames(covariates)
            mat <- covariates

      } else if (is.numeric(covariates) && is.null(dim(covariates))) {
            # Numeric vector — single covariate
            if (length(covariates) != n_user) {
                  stop(sprintf(
                        "covariates has length %d but pool has %d rows. They must match.",
                        length(covariates), n_user
                  ))
            }

            cov_names <- "covariate"
            mat <- matrix(covariates, ncol = 1)
      } else {
            stop("covariates must be a numeric vector, matrix, data.frame, or SpatRaster.")
      }

      # Translate to ref (post-strip) ordering if applicable.
      if (!is.null(pool_row_map)) {
            mat <- mat[pool_row_map, , drop = FALSE]
      }

      # Ensure names exist
      if (is.null(cov_names)) {
            cov_names <- paste0("cov", seq_len(ncol(mat)))
      }

      list(matrix = mat, names = cov_names)
}

# Validate and format y parameter (continuous path)
.validate_and_format_values <- function(y, ref,
                                        pool_row_map = NULL,
                                        n_pool_original = NULL) {

      n_ref <- nrow(ref)
      n_user <- if (is.null(pool_row_map)) n_ref else n_pool_original

      # Catch factor input early with a clear hint.
      if (is.factor(y) ||
          (is.data.frame(y) && any(vapply(y, is.factor, logical(1))))) {
            stop("`y` is a factor, but the requested stat is not 'tabulate'. ",
                 "Pass `stat = \"tabulate\"` for categorical aggregation, ",
                 "or convert `y` to numeric for continuous stats.",
                 call. = FALSE)
      }

      # Handle SpatRaster input
      if (inherits(y, "SpatRaster")) {
            if (!requireNamespace("terra", quietly = TRUE)) {
                  stop("Package 'terra' is required for SpatRaster 'y'", call. = FALSE)
            }

            # Check dimensions match user-supplied pool size
            if (terra::ncell(y) != n_user) {
                  stop(sprintf(
                        "y SpatRaster has %d cells but pool has %d rows. They must match.",
                        terra::ncell(y), n_user
                  ))
            }

            # Read only the pool's kept cells (already in ref ordering).
            df <- .raster_df(y, pool_row_map)
            pool_row_map <- NULL
            n_user <- nrow(df)
            values_names <- names(df)
            y <- as.matrix(df)

      } else if (is.vector(y)) {
            # Convert vector to single-column matrix
            y <- matrix(y, ncol = 1)
            values_names <- "value_1"

      } else if (is.data.frame(y)) {
            values_names <- colnames(y)
            # Check the columns, not the matrix: as.matrix() of a zero-row
            # data frame is logical whatever its column types (e.g. a
            # tiled_analog_search() tile with no pool points in its halo)
            if (!all(vapply(y, is.numeric, logical(1)))) {
                  stop("'y' must be numeric")
            }
            y <- as.matrix(y)
            storage.mode(y) <- "double"

      } else if (is.matrix(y)) {
            values_names <- colnames(y)

      } else {
            stop("'y' must be a vector, matrix, data.frame, or SpatRaster")
      }

      # Validate dimensions against original pool size
      if (nrow(y) != n_user) {
            stop(sprintf(
                  "'y' must have same number of rows as pool (%d), but has %d rows",
                  n_user, nrow(y)
            ))
      }

      # Check for numeric
      if (!is.numeric(y)) {
            stop("'y' must be numeric")
      }

      # Translate to ref (post-strip) ordering if applicable.
      if (!is.null(pool_row_map)) {
            y <- y[pool_row_map, , drop = FALSE]
      }

      # Generate names if missing
      if (is.null(values_names)) {
            n_vars <- ncol(y)
            values_names <- if (n_vars == 1) {
                  "y1"
            } else {
                  paste0("y", seq_len(n_vars))
            }
      }

      # Ensure storage mode is double
      storage.mode(y) <- "double"

      list(
            matrix = y,
            names = values_names
      )
}

# Validate and format y parameter (categorical path, for stat = "tabulate")
#
# Accepts vector / matrix / data.frame / SpatRaster shapes (same as the
# continuous path). Each column / layer is independently coerced to a factor;
# the resulting 1-based integer codes are written into a numeric matrix to be
# passed verbatim through the existing values_sexp pathway. NA stays NA.
#
# Returns:
#   matrix  - n_ref x n_vars numeric matrix of 1-based codes (NA = missing)
#   names   - character vector of variable names
#   levels  - list (length n_vars) of character vectors giving each variable's
#             factor levels (i.e., the column/layer names per output bin)
.validate_and_format_y_categorical <- function(y, ref,
                                               pool_row_map = NULL,
                                               n_pool_original = NULL) {

      n_ref <- nrow(ref)
      n_user <- if (is.null(pool_row_map)) n_ref else n_pool_original

      # First, normalize y into a list of per-variable vectors plus a names
      # vector, so we can factor each column independently regardless of the
      # original container type.
      cols <- NULL
      values_names <- NULL

      if (inherits(y, "SpatRaster")) {
            if (!requireNamespace("terra", quietly = TRUE)) {
                  stop("Package 'terra' is required for SpatRaster 'y'", call. = FALSE)
            }
            if (terra::ncell(y) != n_user) {
                  stop(sprintf(
                        "y SpatRaster has %d cells but pool has %d rows. They must match.",
                        terra::ncell(y), n_user
                  ))
            }
            # Read only the pool's kept cells (already in ref ordering).
            df <- .raster_df(y, pool_row_map)
            pool_row_map <- NULL
            values_names <- names(df)
            cols <- as.list(df)

      } else if (is.factor(y)) {
            # Bare factor vector
            if (length(y) != n_user) {
                  stop(sprintf(
                        "'y' length is %d but pool has %d rows. They must match.",
                        length(y), n_user
                  ))
            }
            cols <- list(y)
            values_names <- "y1"

      } else if (is.data.frame(y)) {
            if (nrow(y) != n_user) {
                  stop(sprintf(
                        "'y' has %d rows but pool has %d rows. They must match.",
                        nrow(y), n_user
                  ))
            }
            values_names <- names(y)
            cols <- as.list(y)

      } else if (is.matrix(y)) {
            if (nrow(y) != n_user) {
                  stop(sprintf(
                        "'y' has %d rows but pool has %d rows. They must match.",
                        nrow(y), n_user
                  ))
            }
            values_names <- colnames(y)
            cols <- lapply(seq_len(ncol(y)), function(j) y[, j])

      } else if (is.atomic(y) && is.null(dim(y))) {
            # Plain vector (numeric, integer, character, logical)
            if (length(y) != n_user) {
                  stop(sprintf(
                        "'y' length is %d but pool has %d rows. They must match.",
                        length(y), n_user
                  ))
            }
            cols <- list(y)
            values_names <- "y1"

      } else {
            stop("'y' must be a vector, factor, matrix, data.frame, or SpatRaster",
                 call. = FALSE)
      }

      # Translate each column to ref (post-strip) ordering if applicable.
      # We strip BEFORE factoring so dropped (NA-pool) rows don't influence
      # the factor levels selected by droplevels(). This matters when an
      # NA-pool row happened to be the only carrier of a level that was
      # otherwise absent in valid pool rows.
      if (!is.null(pool_row_map)) {
            cols <- lapply(cols, function(col) col[pool_row_map])
      }

      n_vars <- length(cols)

      # Generate variable names if missing
      if (is.null(values_names) || any(!nzchar(values_names))) {
            values_names <- if (n_vars == 1L) "y1" else paste0("y", seq_len(n_vars))
      }

      # Factor each column, capture levels, build code matrix.
      # Always factor in R (per design): the user's stat = "tabulate"
      # declaration is what determines categorical behavior; we don't
      # second-guess input type. Sparse integer inputs are densely re-coded
      # by factor() so the C++ accumulator allocates only what's needed.
      levels_list <- vector("list", n_vars)
      code_mat <- matrix(NA_real_, nrow = n_ref, ncol = n_vars)

      total_K_warn  <- FALSE

      for (v in seq_len(n_vars)) {
            col <- cols[[v]]

            # Reject types that can't sensibly be factors (lists, dates with
            # tz semantics, raw, complex, etc.). Allow logical (factored as
            # FALSE/TRUE).
            if (is.list(col) ||
                inherits(col, "POSIXt") ||
                inherits(col, "Date") ||
                is.complex(col) ||
                is.raw(col)) {
                  stop("`y` column ", values_names[v],
                       " has type that cannot be coerced to a factor for ",
                       "stat = 'tabulate' (got class ",
                       paste(class(col), collapse = "/"), "). Convert to a ",
                       "character or factor first.", call. = FALSE)
            }

            f <- if (is.factor(col)) {
                  # Drop unused levels: even if the user pre-factored with a
                  # broader levels set, we only allocate for levels that
                  # actually appear (matches the "factor in R, dense in C++"
                  # contract).
                  droplevels(col)
            } else {
                  factor(col)
            }

            lev <- levels(f)
            K_v <- length(lev)

            if (K_v == 0L) {
                  stop("`y` column ", values_names[v],
                       " has no non-NA values. Cannot tabulate an all-NA ",
                       "variable.", call. = FALSE)
            }

            if (K_v > .tabulate_K_error) {
                  stop("`y` column ", values_names[v], " has ", K_v,
                       " distinct levels, exceeding the limit of ",
                       .tabulate_K_error, ". Tabulate is intended for ",
                       "categorical variables; this looks more like a ",
                       "continuous variable. If you really need this many ",
                       "levels, raise `analogs:::.tabulate_K_error`.",
                       call. = FALSE)
            }
            if (K_v > .tabulate_K_warn) {
                  total_K_warn <- TRUE
            }

            levels_list[[v]] <- lev
            # Integer codes (1-based, NA for missing) -> double for the
            # existing values_sexp matrix pathway. Round-trip is exact.
            code_mat[, v] <- as.numeric(as.integer(f))
      }

      if (isTRUE(total_K_warn)) {
            warning("At least one `y` column has more than ", .tabulate_K_warn,
                    " distinct levels. Output width grows linearly in the ",
                    "number of classes; ensure `y` is meant to be categorical.",
                    call. = FALSE)
      }

      list(
            matrix = code_mat,
            names  = values_names,
            levels = levels_list
      )
}

# Validate and format x_cov parameter
.validate_and_format_x_cov <- function(x_cov, focal,
                                       focal_row_map = NULL,
                                       n_focal_original = NULL) {

      # focal is already formatted matrix (post NA-strip) with coords + climate
      n_focal <- nrow(focal)
      n_env <- ncol(focal) - 2
      # User input is keyed to the original focal size; focal is post-strip.
      # When focal_row_map is non-NULL, validate against original size and
      # translate; otherwise the two are equivalent.
      n_user <- if (is.null(focal_row_map)) n_focal else n_focal_original

      # Expected number of covariance components
      n_cov_components <- n_env * (n_env + 1) / 2

      # Convert to matrix if needed
      if (inherits(x_cov, "SpatRaster")) {
            if (!requireNamespace("terra", quietly = TRUE)) {
                  stop("Package 'terra' is required for SpatRaster x_cov", call. = FALSE)
            }
            if (terra::ncell(x_cov) != n_user) {
                  stop(sprintf(
                        "x_cov must have same number of rows as focal data (%d), but has %d rows",
                        n_user, terra::ncell(x_cov)
                  ))
            }
            # Read only the focal's kept cells (already in focal ordering).
            x_cov <- as.matrix(.raster_df(x_cov, focal_row_map))
            focal_row_map <- NULL
            n_user <- nrow(x_cov)
      } else if (is.data.frame(x_cov)) {
            x_cov <- as.matrix(x_cov)
      } else if (!is.matrix(x_cov)) {
            stop("x_cov must be a matrix, data.frame, or SpatRaster")
      }

      # Validate dimensions against the user's original focal size
      if (nrow(x_cov) != n_user) {
            stop(sprintf(
                  "x_cov must have same number of rows as focal data (%d), but has %d rows",
                  n_user, nrow(x_cov)
            ))
      }

      if (ncol(x_cov) != n_cov_components) {
            stop(sprintf(
                  "For %d environmental variables, x_cov must have %d columns (n*(n+1)/2), but has %d",
                  n_env, n_cov_components, ncol(x_cov)
            ))
      }

      # Strip to align with the post-NA-strip focal BEFORE the finite-value
      # check, so NA values at stripped focal positions (e.g. ocean cells)
      # don't trigger an error. The kept rows are the ones that will actually
      # be processed by C++ workers and must have finite covariance entries.
      if (!is.null(focal_row_map)) {
            x_cov <- x_cov[focal_row_map, , drop = FALSE]
      }

      # Check for non-finite values on the rows we'll actually use
      if (any(!is.finite(x_cov))) {
            stop("x_cov contains non-finite values")
      }

      # Basic positive-definiteness check on first focal's covariance matrix
      # (full check is expensive, just do sanity check)
      test_cov <- .reconstruct_cov_matrix(x_cov[1, ], n_env)
      test_eig <- eigen(test_cov, symmetric = TRUE, only.values = TRUE)$values

      if (any(test_eig <= 0)) {
            warning("First focal's covariance matrix is not positive definite. ",
                    "This may cause issues. Check your covariance matrices.")
      }

      # Ensure storage mode is double
      storage.mode(x_cov) <- "double"

      return(x_cov)
}

# Validate exclude_self parameter and its compatibility with other args
#
# Called from analog_search (and anywhere else that surfaces exclude_self).
# Enforces identical(x, pool), disallows pre-built indices, and disallows
# downsampling.
.validate_exclude_self <- function(exclude_self, x, pool, downsample) {
      if (!is.logical(exclude_self) || length(exclude_self) != 1L || is.na(exclude_self)) {
            stop("`exclude_self` must be TRUE or FALSE.", call. = FALSE)
      }
      if (!exclude_self) return(invisible(TRUE))

      if (is_analog_index(pool)) {
            stop(
                  "`exclude_self = TRUE` is not supported when `pool` is a pre-built ",
                  "analog_index. Pass the raw pool data instead.",
                  call. = FALSE
            )
      }

      if (!identical(x, pool)) {
            stop(
                  "`exclude_self = TRUE` requires `x` and `pool` to be the same object ",
                  "(checked via identical()). See `analog_cv()` for standard ",
                  "cross-validation workflows.",
                  call. = FALSE
            )
      }

      if (!is.null(downsample) && !isTRUE(all.equal(downsample, 1.0))) {
            stop(
                  "`exclude_self = TRUE` is not compatible with `downsample != 1`. ",
                  "Self-exclusion semantics are ill-defined under downsampling.",
                  call. = FALSE
            )
      }

      invisible(TRUE)
}


# Other helpers ------------------------------------------------

# Null-coalescing operator
`%||%` <- function(x, y) {
      if (is.null(x)) y else x
}

# Reconstruct symmetric covariance matrix from lower triangle
.reconstruct_cov_matrix <- function(cov_vec, n_env) {
      cov_mat <- matrix(0, n_env, n_env)

      # Fill diagonal (variances)
      for (i in seq_len(n_env)) {
            cov_mat[i, i] <- cov_vec[i]
      }

      # Fill off-diagonals (covariances)
      if (n_env > 1) {
            idx <- n_env + 1
            for (i in seq_len(n_env - 1)) {
                  for (j in (i + 1):n_env) {
                        cov_mat[i, j] <- cov_vec[idx]
                        cov_mat[j, i] <- cov_vec[idx]  # Symmetric
                        idx <- idx + 1
                  }
            }
      }

      return(cov_mat)
}

# Extract coordinates and environmental data from input
.select_xy_env <- function(obj) {
      nm <- colnames(obj)

      # Try to find x,y columns by name
      if (!is.null(nm) && all(c("x", "y") %in% nm)) {
            xy_idx <- match(c("x", "y"), nm)
      } else {
            # Default to first two columns
            xy_idx <- 1:2
      }

      coords <- as.matrix(obj[, xy_idx, drop = FALSE])
      climate <- as.matrix(obj[,
                               setdiff(seq_len(ncol(obj)), xy_idx),
                               drop = FALSE
      ])

      storage.mode(coords) <- "double"
      storage.mode(climate) <- "double"

      if (ncol(coords) != 2L) {
            stop("Coordinate data must have exactly 2 columns (x, y)")
      }
      if (ncol(climate) < 1L) {
            stop(
                  "No environmental variable columns found after extracting coordinates"
            )
      }

      cbind(coords, climate)
}

# Block-wise raster reading ------------------------------------------
#
# Global rasters can hold ~1e9 cells, most of them NA (ocean). The readers
# below visit a raster in bands of rows, so peak memory scales with the cells
# actually kept rather than with the full grid. terra::as.data.frame() does
# not help here: even with na.rm = TRUE it materializes every cell first.

# Approximate number of values (cells x layers) read per block (~64 MB).
.raster_block_values <- 2^23

# Bands of rows covering rows row1..row2 of `r`, each holding roughly
# .raster_block_values values. Returns list(row, nrows).
.raster_row_blocks <- function(r, row1 = 1, row2 = terra::nrow(r)) {
      per <- max(1, floor(.raster_block_values /
                                (terra::ncol(r) * terra::nlyr(r))))
      start <- seq(row1, row2, by = per)
      list(row = start, nrows = pmin(per, row2 - start + 1))
}

# Values of SpatRaster `r` at the sorted cell numbers `cells`, as a
# data.frame identical to terra::as.data.frame(r, na.rm = FALSE)[cells, ]
# (same column names and types, including factor levels for categorical
# layers), read block by block. `cells = NULL` returns every cell.
.raster_df <- function(r, cells = NULL) {
      if (is.null(cells)) {
            return(terra::as.data.frame(r, xy = FALSE, na.rm = FALSE))
      }
      if (is.unsorted(cells)) {
            stop("Internal error: .raster_df() needs sorted cells.", call. = FALSE)
      }
      terra::readStart(r)
      on.exit(terra::readStop(r), add = TRUE)
      if (length(cells) == 0L) {
            v <- terra::readValues(r, row = 1, nrows = 1, dataframe = TRUE)
            return(v[0, , drop = FALSE])
      }
      nc <- terra::ncol(r)
      blocks <- .raster_row_blocks(r, (cells[1] - 1) %/% nc + 1,
                                   (cells[length(cells)] - 1) %/% nc + 1)
      parts <- vector("list", length(blocks$row))
      for (b in seq_along(blocks$row)) {
            first <- (blocks$row[b] - 1) * nc  # cells before this block
            lo <- findInterval(first, cells) + 1L
            hi <- findInterval(first + blocks$nrows[b] * nc, cells)
            if (hi < lo) next
            v <- terra::readValues(r, row = blocks$row[b],
                                   nrows = blocks$nrows[b], dataframe = TRUE)
            parts[[b]] <- v[cells[lo:hi] - first, , drop = FALSE]
      }
      out <- do.call(rbind, parts[!vapply(parts, is.null, logical(1))])
      rownames(out) <- NULL
      out
}

# Data at cells of SpatRaster `r`, read block by block: the standard
# coordinate + environment matrix built by .format_data(), keeping only
# cells whose layers are all non-NA. `window` optionally restricts reading to
# rows window[1]:window[2] and columns window[3]:window[4]. Returns the
# matrix with the kept cell numbers (in r) as attr(, "cells").
.read_complete_cells <- function(r, window = NULL) {
      nc <- terra::ncol(r)
      if (is.null(window)) window <- c(1, terra::nrow(r), 1, nc)
      ncols <- window[4] - window[3] + 1
      blocks <- .raster_row_blocks(r, window[1], window[2])
      terra::readStart(r)
      on.exit(terra::readStop(r), add = TRUE)
      parts <- vector("list", length(blocks$row))
      cell_parts <- vector("list", length(blocks$row))
      for (b in seq_along(blocks$row)) {
            v <- terra::readValues(r, row = blocks$row[b], nrows = blocks$nrows[b],
                                   col = window[3], ncols = ncols, dataframe = TRUE)
            # Same coercion as .select_xy_env() applies to environment columns
            env <- as.matrix(v)
            storage.mode(env) <- "double"
            keep <- which(stats::complete.cases(env))
            cells <- (blocks$row[b] - 1 + (keep - 1) %/% ncols) * nc +
                  window[3] + (keep - 1) %% ncols
            cell_parts[[b]] <- cells
            parts[[b]] <- cbind(terra::xyFromCell(r, cells),
                                env[keep, , drop = FALSE])
      }
      out <- do.call(rbind, parts)
      cells <- unlist(cell_parts)
      if (terra::ncell(r) <= .Machine$integer.max) cells <- as.integer(cells)
      attr(out, "cells") <- cells
      out
}


# Normalize input to standard format and strip rows containing any NA.
#
# Both pool and focal data flow through this function with identical
# treatment: NA-containing rows (in coords or climate) are removed, since
# they cannot participate meaningfully in distance computations. When any
# rows are stripped, a `row_map` attribute records the original-row index
# of each kept row, so downstream code can translate stripped-space indices
# back to user-space. For a SpatRaster the "original row" is the cell number,
# and only non-NA cells are ever read (block by block), so memory scales
# with the usable cells rather than the full grid.
#
# - For pool data, downstream code uses row_map to (a) translate
#   analog_index in pairs-mode results back to the user's pool indexing,
#   and (b) align user-supplied per-pool data (y, covariates, weight,
#   cell_area_weight) to the stripped pool.
#
# - For focal data, downstream code uses row_map to (a) translate the
#   `index` column in pairs-mode results back to the user's focal indexing
#   (and rasterize correctly when applicable), (b) reconstruct full-length
#   aggregation-mode output with NA at stripped positions, and (c) align
#   x_cov to the stripped focal.
#
# When no rows are stripped, row_map is NULL (signaling identity mapping,
# no remap needed downstream).
#
# A `template` attribute is also attached for SpatRaster inputs; it is
# consumed by .format_output() for rasterization of focal results. It holds
# geometry only (no cell values).
.format_data <- function(r) {
      if (inherits(r, "SpatRaster")) {
            if (!requireNamespace("terra", quietly = TRUE)) {
                  stop("Package 'terra' is required for SpatRaster inputs")
            }
            df <- .read_complete_cells(r)
            cells <- attr(df, "cells")
            attr(df, "cells") <- NULL
            attr(df, "template") <- stats::setNames(terra::rast(r, nlyrs = 1), "raster")
            attr(df, "row_map") <- if (length(cells) < terra::ncell(r)) cells else NULL
            return(df)
      } else if (is.matrix(r) || is.data.frame(r)) {
            df <- .select_xy_env(r)
            attr(df, "template") <- NULL
      } else {
            stop("Input must be a data.frame, matrix, or SpatRaster")
      }

      # Strip NA-containing rows. Build a row_map only when any rows are
      # actually dropped, so the common no-NA case incurs no extra
      # allocation and downstream code can short-circuit on NULL.
      keep <- stats::complete.cases(df)
      if (sum(keep) < length(keep)) {
            template <- attr(df, "template")
            row_map  <- which(keep)            # original-row indices of kept rows
            df       <- df[keep, , drop = FALSE]
            attr(df, "template") <- template
            attr(df, "row_map")  <- row_map
      } else {
            attr(df, "row_map")  <- NULL       # identity mapping
      }

      df
}

# Cell areas of a SpatRaster, without a full-grid area raster where
# avoidable. Returns a list with:
#   area_at(cells)  physical geodesic km^2 of the given cells, exactly the
#                   values of terra::cellSize(r, mask = FALSE, unit = "km")
#   mean_physical   mean of those areas over every cell of the grid with a
#                   finite area. With mask = FALSE that is every cell,
#                   NA (e.g. ocean) cells included, so the mean does not
#                   depend on the NA mask.
#   mean_area       the scalar used for D_max normalization, in units
#                   matching max_geog: mean_physical (km^2) when `lonlat`,
#                   else planar prod(res(r)). See .compute_cell_area_weights().
#
# For lon/lat rasters a cell's area depends only on its row, so areas come
# from a one-column raster with the same rows (terra computes them the same
# way internally); memory is O(nrow). Other CRSs need per-cell areas, so the
# full cellSize raster is computed (in memory or on disk, as terra decides)
# and read block by block.
.cell_area_info <- function(r, lonlat = isTRUE(suppressWarnings(terra::is.lonlat(r)))) {
      if (!requireNamespace("terra", quietly = TRUE)) {
            stop("Package 'terra' is required to compute cell-area weights",
                 call. = FALSE)
      }
      if (!inherits(r, "SpatRaster")) {
            stop("Internal error: .cell_area_info requires a SpatRaster",
                 call. = FALSE)
      }
      r <- r[[1]]
      nc <- terra::ncol(r)

      if (isTRUE(suppressWarnings(terra::is.lonlat(r))) && nc > 1) {
            onecol <- terra::rast(nrows = terra::nrow(r), ncols = 1,
                                  xmin = terra::xmin(r),
                                  xmax = terra::xmin(r) + terra::xres(r),
                                  ymin = terra::ymin(r), ymax = terra::ymax(r),
                                  crs = terra::crs(r))
            a <- terra::values(terra::cellSize(onecol, mask = FALSE, unit = "km"),
                               mat = FALSE)
            area_at <- function(cells) a[(cells - 1) %/% nc + 1]
            # Every row holds nc equal values, so the grid mean is the row mean.
            finite <- is.finite(a)
            mean_physical <- if (any(finite)) mean(a[finite]) else NA_real_
      } else {
            ar <- terra::cellSize(r, mask = FALSE, unit = "km")
            area_at <- function(cells) .raster_df(ar, cells)[[1]]
            s <- 0
            n <- 0
            blocks <- .raster_row_blocks(ar)
            terra::readStart(ar)
            for (b in seq_along(blocks$row)) {
                  v <- terra::readValues(ar, row = blocks$row[b], nrows = blocks$nrows[b])
                  v <- v[is.finite(v)]
                  s <- s + sum(v)
                  n <- n + length(v)
            }
            terra::readStop(ar)
            mean_physical <- if (n > 0) s / n else NA_real_
      }

      if (!is.finite(mean_physical)) {
            stop("Internal error: cellSize returned no finite values.",
                 call. = FALSE)
      }
      if (mean_physical <= 0) {
            stop("Internal error: non-positive mean cell area.", call. = FALSE)
      }

      # mean_area for D_max needs to match max_geog's units. C++ workers
      # compute distances in:
      #   - lonlat:    km (Haversine)        -> mean_area in km^2 (physical)
      #   - projected: projection units      -> mean_area in projection-units^2
      #                (planar). For non-equal-area projections this differs
      #                from the physical km^2 mean by a CRS-dependent
      #                distortion factor; we use planar units here so the
      #                D_max integral is unit-consistent with max_geog and
      #                with the planar distances the C++ kernel sees.
      #                The planar cell size is uniform across the grid.
      mean_area <- if (isTRUE(lonlat)) {
            mean_physical
      } else {
            res <- terra::res(r)
            as.numeric(res[1]) * as.numeric(res[2])
      }

      list(area_at = area_at, mean_physical = mean_physical, mean_area = mean_area)
}

# Compute cell-area weights for a SpatRaster pool.
#
# `cells` selects the cells to return weights for (cell numbers of
# `pool_raster`, typically a pool's row_map); NULL means every cell. `info`
# is a .cell_area_info() result, passed in when weights are needed for
# several cell sets of the same raster (e.g. per tile).
#
# Returns a list with:
#   weights        - numeric vector (one per requested cell) of
#                    physical-area-based weights, normalized so the mean
#                    over all finite cellSize values of the full grid is
#                    1.0. Always derived from
#                    terra::cellSize(unit = "km"), which returns physical
#                    geodesic km^2 regardless of CRS. The mean-1
#                    normalization makes them dimensionless ratios.
#   mean_area      - the scalar mean cell area used for downstream density
#                    normalization, *in units that match max_geog for the
#                    given coord_type*:
#                      - lonlat:    km^2 (physical, geodesic), matching
#                                   max_geog in km. Computed as the mean of
#                                   cellSize(unit = "km").
#                      - projected: projection-units^2 (planar), matching
#                                   max_geog in the CRS's linear units.
#                                   Computed as prod(res(pool_raster)).
#                    Stored on the index for use by
#                    `analog_density(normalize = TRUE)`. The value is
#                    intentionally NOT the same scale as `weights`'s
#                    normalization (which is physical-area-based for both
#                    coord types); these serve different purposes and need
#                    different units.
#
# The NA mask is *not* applied to the normalizing mean: NA cells (e.g.
# ocean) count toward it like any other cell, so the weight unit is "the
# average cell of the full grid", independent of the mask. Only the
# requested cells' weights are materialized.
#
# Used by build_analog_index() and analog_cv() when cell_area_weight is
# "auto" (and pool is a raster) or TRUE, and per tile by
# tiled_analog_search().
.compute_cell_area_weights <- function(pool_raster, cells = NULL,
                                       info = .cell_area_info(pool_raster)) {
      if (is.null(cells)) cells <- seq_len(terra::ncell(pool_raster))
      list(
            weights   = info$area_at(cells) / info$mean_physical,
            mean_area = info$mean_area
      )
}

# Validate and format the user-supplied per-pool-point `weight` argument.
#
# Accepts numeric vector, single-column matrix/data.frame, or single-layer
# SpatRaster (mirroring the `y` and `covariates` input patterns). Returns a
# length-n_ref numeric vector with NAs converted to 0 (NA pool points are
# excluded from any aggregation).
#
# Returns NULL if `weight` is NULL.
.validate_and_format_weight <- function(weight, ref, pool_row_map = NULL,
                                        n_pool_original = NULL) {
      if (is.null(weight)) return(NULL)

      # Two row-count conventions to reconcile:
      # - User-supplied weights (vector, matrix, data.frame, SpatRaster) are
      #   keyed to the *original* pool the user passed to build_analog_index().
      # - The C++ side and `ref` are keyed to the post-NA-strip pool.
      # When pool_row_map is non-NULL, validate user input against the
      # original pool size, then translate to ref ordering. When NULL
      # (no NA stripping happened), the two are equivalent.
      n_ref <- nrow(ref)
      n_user <- if (is.null(pool_row_map)) n_ref else n_pool_original

      if (inherits(weight, "SpatRaster")) {
            if (!requireNamespace("terra", quietly = TRUE)) {
                  stop("Package 'terra' is required for SpatRaster weight",
                       call. = FALSE)
            }
            if (terra::nlyr(weight) != 1L) {
                  stop("`weight` SpatRaster must have exactly one layer.",
                       call. = FALSE)
            }
            if (terra::ncell(weight) != n_user) {
                  stop(sprintf(
                        "weight SpatRaster has %d cells but pool has %d rows. They must match.",
                        terra::ncell(weight), n_user
                  ), call. = FALSE)
            }
            # Read only the pool's kept cells (already in ref ordering).
            w <- as.numeric(.raster_df(weight, pool_row_map)[[1L]])
            pool_row_map <- NULL

      } else if (is.data.frame(weight)) {
            if (ncol(weight) != 1L) {
                  stop("`weight` data.frame must have exactly one column.",
                       call. = FALSE)
            }
            if (nrow(weight) != n_user) {
                  stop(sprintf(
                        "weight has %d rows but pool has %d rows. They must match.",
                        nrow(weight), n_user
                  ), call. = FALSE)
            }
            w <- as.numeric(weight[[1L]])

      } else if (is.matrix(weight)) {
            if (ncol(weight) != 1L) {
                  stop("`weight` matrix must have exactly one column.",
                       call. = FALSE)
            }
            if (nrow(weight) != n_user) {
                  stop(sprintf(
                        "weight has %d rows but pool has %d rows. They must match.",
                        nrow(weight), n_user
                  ), call. = FALSE)
            }
            w <- as.numeric(weight[, 1L])

      } else if (is.numeric(weight) && is.null(dim(weight))) {
            if (length(weight) != n_user) {
                  stop(sprintf(
                        "weight has length %d but pool has %d rows. They must match.",
                        length(weight), n_user
                  ), call. = FALSE)
            }
            w <- as.numeric(weight)

      } else {
            stop("`weight` must be a numeric vector, single-column matrix or ",
                 "data.frame, or single-layer SpatRaster.", call. = FALSE)
      }

      # Translate to ref (post-strip) ordering if applicable.
      if (!is.null(pool_row_map)) {
            w <- w[pool_row_map]
      }

      # Validate values: NAs allowed (converted to 0), other non-finite or
      # negative values are errors.
      bad <- !is.na(w) & (!is.finite(w) | w < 0)
      if (any(bad)) {
            stop("`weight` must contain only non-negative finite values (NAs allowed).",
                 call. = FALSE)
      }
      w[is.na(w)] <- 0

      w
}

.format_output <- function(out, x, stat, select, k,
                           kernel_env, kernel_geog, theta_env, theta_geog,
                           x_cov_mat,
                           lambda, se, exclude_self, downsample_actual,
                           max_env = NULL, max_geog = NULL, min_geog = NULL,
                           units_env = "distance",
                           cell_area_weight_applied = FALSE,
                           weight_provided = FALSE){

      if(! requireNamespace("terra", quietly = TRUE) || # terra not available
         is.null(attr(x, "template")) || # x wasn't a raster
         (any(stat == "none") && (k != 1 || select == "all")) || # query not compatible
         nrow(out) != terra::ncell(attr(x, "template")) # data not compatible (e.g. called from tune_index_res)
      ){
            # raster not relevant -- return data.frame as is

      } else {
            # rasterize with template
            att <- attributes(out) # capture cpp attributes
            vars <- setdiff(names(out), c("x", "y", "index"))
            out <- terra::rast(
                  lapply(vars, function(v){
                        stats::setNames(terra::setValues(attr(x, "template"), out[[v]]), v)
                  })
            )
            terra::varnames(out) <- vars  # set varnames to match layer names

            # add attributes
            attributes(out) <- append(attributes(out), att[setdiff(names(att), names(attributes(out)))])
      }

      attr(out, "select")            <- select
      attr(out, "stat")               <- stat
      attr(out, "k")                  <- k
      attr(out, "kernel_env")        <- kernel_env
      attr(out, "kernel_geog")        <- kernel_geog
      attr(out, "theta_env")         <- theta_env
      attr(out, "theta_geog")         <- theta_geog
      attr(out, "max_env")           <- max_env
      attr(out, "units_env")         <- units_env
      attr(out, "max_geog")           <- max_geog
      attr(out, "min_geog")           <- min_geog
      attr(out, "lambda")             <- lambda
      attr(out, "se")                 <- se
      attr(out, "exclude_self")       <- exclude_self
      attr(out, "x_cov_provided")     <- !is.null(x_cov_mat)
      attr(out, "downsample_actual")  <- downsample_actual
      attr(out, "cell_area_weight")   <- cell_area_weight_applied
      attr(out, "weight_provided")    <- weight_provided

      return(out)
}

#' Predict from regression coefficients
#'
#' Shared helper that evaluates fitted values from an `analog_regression()` /
#' `analog_search(stat = "regression")` output by multiplying coefficient
#' columns with a matrix of covariate values (one row per focal).
#'
#' Handles both single-y and multi-y coefficient layouts and returns a
#' matrix of predictions with n_focal rows and n_y columns.
#'
#' This helper exists so that residual computation in `analog_cv()` and any
#' future user-facing prediction helper share the same arithmetic.
#'
#' @param coefs_df A data.frame with `coef_intercept` and `coef_{covname}`
#'   columns (single-y case), or `coef_intercept_{yname}` and
#'   `coef_{covname}_{yname}` (multi-y case).
#' @param covariates_matrix Matrix with one row per focal and one column per
#'   covariate. Column order must match `cov_names`.
#' @param y_names Character vector of y variable names.
#' @param cov_names Character vector of covariate names, matching the order
#'   of columns in `covariates_matrix`.
#'
#' @return A numeric matrix with `nrow(covariates_matrix)` rows and
#'   `length(y_names)` columns, named by `y_names`.
#'
#' @keywords internal
.predict_from_coefs <- function(coefs_df, covariates_matrix, y_names, cov_names) {
      n_focal <- nrow(covariates_matrix)
      n_y <- length(y_names)
      n_cov <- length(cov_names)

      # Add a leading 1 column for the intercept
      design <- cbind(1.0, covariates_matrix)
      colnames(design) <- c("intercept", cov_names)

      out <- matrix(NA_real_, nrow = n_focal, ncol = n_y)
      colnames(out) <- y_names

      # Detect single-y vs multi-y layout by looking for the unsuffixed
      # `coef_intercept` column.
      single_y <- ("coef_intercept" %in% names(coefs_df)) && (n_y == 1L)

      for (j in seq_len(n_y)) {
            yn <- y_names[j]

            if (single_y) {
                  col_intercept <- "coef_intercept"
                  col_slopes <- paste0("coef_", cov_names)
            } else {
                  col_intercept <- paste0("coef_intercept_", yn)
                  col_slopes <- paste0("coef_", cov_names, "_", yn)
            }

            missing_cols <- setdiff(c(col_intercept, col_slopes), names(coefs_df))
            if (length(missing_cols) > 0) {
                  stop(
                        "Missing expected coefficient columns: ",
                        paste(missing_cols, collapse = ", "),
                        call. = FALSE
                  )
            }

            coef_mat <- cbind(
                  coefs_df[[col_intercept]],
                  do.call(cbind, lapply(col_slopes, function(cn) coefs_df[[cn]]))
            )
            if (is.null(dim(coef_mat))) {
                  coef_mat <- matrix(coef_mat, ncol = 1L)
            }

            out[, j] <- rowSums(design * coef_mat)
      }

      out
}


# ---- Shared per-family kernel weight functions ---------------------------
# Single source of truth for the kernel weight as a function of distance,
# used by both .compute_global_dmax() (density_normalization.R) and
# kernel_params(). The reparameterized inverse kernel 1/(1 + d/theta) is
# defined here in exactly one place. These must match the C++ implementation
# in weights.h (per_family_weight): UNIFORM -> 1, GAUSSIAN ->
# exp(-d^2/(2 theta^2)), INVERSE -> 1/(1 + d/theta).
#
# `kernel` is one of "uniform", "gaussian", "inverse". `theta` is the kernel
# scale (Gaussian bandwidth, or inverse half-weight distance); it is ignored
# for "uniform" and defaults to 1 when NULL/NA for the shape kernels.
# Returns a vectorized function of distance r.
.kernel_weight_fn <- function(kernel, theta = NULL) {
      th <- if (is.null(theta) || (length(theta) == 1L && is.na(theta))) {
            1.0
      } else {
            as.numeric(theta)
      }
      if (kernel != "uniform" && (!is.finite(th) || th <= 0)) {
            stop("Internal error: invalid theta (", th, ") for kernel '",
                 kernel, "'.", call. = FALSE)
      }

      switch(
            kernel,
            "uniform"  = function(r) rep(1.0, length(r)),
            "gaussian" = function(r) exp(-(r * r) / (2 * th * th)),
            "inverse"  = function(r) 1 / (1 + r / th),
            stop("Internal error: unknown kernel '", kernel, "'.", call. = FALSE)
      )
}

# Integral of a geographic kernel's weight over a planar disk of radius G:
#   \int_0^G w(r) * 2*pi*r dr
# Used for the geographic factor of the normalization constant D_max. Closed
# forms are used where available, with numerical integration as a fallback.
.kernel_disk_integral <- function(kernel, theta, G) {
      if (!is.finite(G) || G <= 0) {
            stop("Internal error: .kernel_disk_integral needs G > 0.", call. = FALSE)
      }
      twopi <- 2 * pi

      if (identical(kernel, "uniform")) {
            # \int_0^G 1 * 2*pi*r dr = pi G^2
            return(pi * G * G)
      }

      th <- if (is.null(theta) || (length(theta) == 1L && is.na(theta))) {
            1.0
      } else {
            as.numeric(theta)
      }
      if (!is.finite(th) || th <= 0) {
            stop("Internal error: invalid theta for '", kernel,
                 "' disk integral.", call. = FALSE)
      }

      if (identical(kernel, "gaussian")) {
            # \int_0^G exp(-r^2/(2 th^2)) * 2*pi*r dr = 2*pi*th^2 (1 - exp(-G^2/(2 th^2)))
            return(twopi * th * th * (1 - exp(-G * G / (2 * th * th))))
      }

      if (identical(kernel, "inverse")) {
            # w(r) = 1/(1 + r/th) = th/(th + r)
            # \int_0^G th/(th + r) * 2*pi*r dr
            #   = 2*pi*th \int_0^G r/(th + r) dr
            #   = 2*pi*th [ G - th * ln((th + G)/th) ]
            return(twopi * th * (G - th * log((th + G) / th)))
      }

      stop("Internal error: unknown kernel '", kernel,
           "' in .kernel_disk_integral.", call. = FALSE)
}
