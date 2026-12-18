#' Developing a function for 3-dimensional data that calculates mean along-shore
#' and cross-shelf velocity (m/s) simultaneously
#' @author Megan L. Feddern

transport_3d_alt <- function(u_dataset, v_dataset, long_dataset, coast_ds, filter_dict, stage, precond, print_counts = TRUE) {
  start_time <- Sys.time()
  cat("--- Calculating 3D Coastal Mean Velocity (Alongshore & Cross-shelf, m/s) ---\n")
  
  # Fetch native Python built-ins for slicing syntax
  py <- import_builtins()
  np <- import("numpy")
  xr <- import("xarray")
  
  # =========================================================================
  # 1. SLICING TO THE DATA WE WANT
  # =========================================================================
  
  # 1a. Temporal slicing of months
  month_list <- seq(filter_dict[[stage]][["min_month"]], filter_dict[[stage]][["max_month"]])
  
  u_selected <- u_dataset[["uo_rotate"]]$sel(time = u_dataset$time$dt$month$isin(month_list))
  v_selected <- v_dataset[["vo_rotate"]]$sel(time = v_dataset$time$dt$month$isin(month_list))
  
  py_years <- u_selected$time$dt$year$values
  r_years <- py_to_r(py_years)
  
  # 1b. Latitudinal bounds
  min_lat <- as.numeric(filter_dict[[stage]][["min_lat"]])
  max_lat <- as.numeric(filter_dict[[stage]][["max_lat"]])
  
  cat("Slicing spatial boundaries for U and V components...\n")
  u_selected <- u_selected$sel(lat = py$slice(min_lat, max_lat))
  v_selected <- v_selected$sel(lat = py$slice(min_lat, max_lat))
  
  # 1c. Depth bounds (padded slightly so linear interpolation works cleanly at the edges)
  depth_name <- "z_l"
  min_depth <- as.numeric(filter_dict[[stage]][["min_depth"]])
  max_depth <- as.numeric(filter_dict[[stage]][["max_depth"]])
  
  padded_min <- max(0, min_depth - 50)
  padded_max <- max_depth + 100
  depth_slice <- unname(list(py$slice(padded_min, padded_max))) |> setNames(depth_name)
  
  u_selected <- u_selected$sel(depth_slice)
  v_selected <- v_selected$sel(depth_slice)
  
  # =========================================================================
  # 2. ALIGNING COAST ANGLE DATA WITH U AND V
  # =========================================================================
  u_array_aligned <- u_selected
  v_array_aligned <- v_selected
  
  # 2a. Align the bathymetry dataset for masking
  mask_sliced <- long_dataset[["deptho"]]$interp_like(u_array_aligned, method = "nearest")
  
  # 2b. Slice coast_ds to the target latitude window using xarray (or find its lat variable)
  coast_vars <- py_to_r(py$list(coast_ds$variables))
  lat_var_name <- intersect(c("lat", "latitude", "lat_rho", "lat_psi"), coast_vars)[1]
  
  if (is.na(lat_var_name)) {
    stop(paste("Could not find a latitude variable in coast_ds. Available variables:", paste(coast_vars, collapse = ", ")))
  }
  
  coast_lats <- as.numeric(py_to_r(coast_ds[[lat_var_name]]$values))
  raw_angles_deg <- as.numeric(py_to_r(coast_ds[["coast_angle"]]$values))
  
  # Find indices matching your target latitudes (plus 1 extra point if on an N+1 staggered grid)
  target_lats <- as.numeric(py_to_r(u_array_aligned$lat$values))
  target_len <- length(target_lats)
  
  # Match the start index where coast_lats aligns with target_lats[1]
  start_idx <- which.min(abs(coast_lats - target_lats[1]))
  
  # Check if coast_ds is on the N+1 staggered grid (like MATLAB) or already on the N grid
  if (length(raw_angles_deg) >= start_idx + target_len) {
    # Slice N+1 points and take adjacent average (matches MATLAB)
    sub_angles <- raw_angles_deg[start_idx:(start_idx + target_len)]
    adj_angles_deg <- (sub_angles[2:(target_len + 1)] + sub_angles[1:target_len]) / 2
  } else {
    # Fallback if at the very northern boundary with no N+1 point
    adj_angles_deg <- raw_angles_deg[start_idx:(start_idx + target_len - 1)]
  }
  
  # 2c. Convert degrees to radians and attach to u_array_aligned's lat coordinate
  angles_rad <- adj_angles_deg * (pi / 180)
  
  cangle_sliced <- xr$DataArray(
    data = angles_rad,
    dims = list("lat"),
    coords = list(lat = u_array_aligned$lat)
  )
  
  # 2d. Convert degrees to radians and attach directly to u_array_aligned's lat coordinate
  angles_rad <- adj_angles_deg * (pi / 180)
  
  cangle_sliced <- xr$DataArray(
    data = angles_rad,
    dims = list("lat"),
    coords = list(lat = u_array_aligned$lat)
  )
  
  
  # =========================================================================
  # 3. MASK GENERATION FOR LONGITUDINAL EXTENT
  # =========================================================================
  py_mask <- (mask_sliced$lat >= min_lat) & (mask_sliced$lat <= max_lat) & 
    (mask_sliced >= filter_dict[[stage]][["min_iso"]]) & 
    (mask_sliced <= filter_dict[[stage]][["max_iso"]]) & 
    (!mask_sliced$isnull())
  
  # =========================================================================
  # 4. VECTOR ROTATION & VERTICAL INTERPOLATION TO UNIFORM DEPTH LEVELS
  # =========================================================================
  cat("Rotating vectors and interpolating vertically...\n")
  
  # 4a. Calculate alongshore and cross-shore velocity (m/s)
  ua_array <- (v_array_aligned * np$sin(cangle_sliced)) - (u_array_aligned * np$cos(cangle_sliced))
  uc_array <- (v_array_aligned * np$cos(cangle_sliced)) + (u_array_aligned * np$sin(cangle_sliced))
  
  # 4b. Apply horizontal mask (lat bounds & isobath bounds)
  ua_masked <- ua_array$where(py_mask)
  uc_masked <- uc_array$where(py_mask)
  
  # 4c. Interpolate onto 10 evenly spaced depths (matching MATLAB's linspace(..., 10))
  # Cells shallower than max_depth return NaN below the seafloor and are excluded by skipna = TRUE
  z_int <- np$linspace(min_depth, max_depth, 10L)
  interp_coords <- unname(list(z_int)) |> setNames(depth_name)
  
  ua_interp <- ua_masked$interp(interp_coords, method = "linear")
  uc_interp <- uc_masked$interp(interp_coords, method = "linear")
  
  # =========================================================================
  # 5. DEPTH-AVERAGED & REGION-AVERAGED VELOCITY (m/s)
  # =========================================================================
  cat("Computing depth-averaged and region-averaged velocity (m/s)...\n")
  
  # 5a. Average vertically at each grid cell first (matches MATLAB's ua_tmp(kk) = mean(ua_int))
  ua_depth_mean <- ua_interp$mean(dim = depth_name, skipna = TRUE)
  uc_depth_mean <- uc_interp$mean(dim = depth_name, skipna = TRUE)
  
  # 5b. Average spatially across all valid grid cells (matches MATLAB's nanmean(ua_tmp))
  horizontal_dims <- py_to_r(py$list(ua_depth_mean$dims))
  spatial_dims_to_drop <- horizontal_dims[horizontal_dims != "time"]
  
  ua_total_ms <- ua_depth_mean$mean(dim = spatial_dims_to_drop, skipna = TRUE)
  uc_total_ms <- uc_depth_mean$mean(dim = spatial_dims_to_drop, skipna = TRUE)
  
  # =========================================================================
  # 6. PARSING DATA INTO R DATA FRAMES (m/s)
  # =========================================================================
  cat("Extracting values in m/s...\n")
  raw_ua_ms <- py_to_r(ua_total_ms$values)
  raw_uc_ms <- py_to_r(uc_total_ms$values)
  
  temp_df <- data.frame(
    year = r_years,
    u_along = raw_ua_ms,
    u_cross = raw_uc_ms
  )
  
  # =========================================================================    
  # 7. MONTHLY MEANS AND TEMPORAL LAGS
  # =========================================================================
  cat("Aggregating annual timeline numbers in R...\n")
  
  ds_df_along <- aggregate(u_along ~ year, data = temp_df, FUN = mean, na.rm = TRUE)
  ds_df_cross <- aggregate(u_cross ~ year, data = temp_df, FUN = mean, na.rm = TRUE)
  ds_df <- merge(ds_df_along, ds_df_cross, by = "year")
  
  if (precond == TRUE) {
    cat("Applying 1-year environmental precondition lag (Years + 1)...\n")
    ds_df$year <- ds_df$year + 1
  }
  
  rownames(ds_df) <- ds_df$year
  ds_df$year <- NULL
  
  ast_name <- paste0("AST", stage)
  cst_name <- paste0("CST", stage)
  colnames(ds_df) <- c(ast_name, cst_name)
  
  rm(temp_df, raw_ua_ms, raw_uc_ms, r_years)
  gc()
  
  end_time <- Sys.time()
  runtime_minutes <- as.numeric(difftime(end_time, start_time, units = "mins"))
  cat(paste0("Runtime: ", round(runtime_minutes, 2), " minutes\n"))
  
  return(ds_df)
}

