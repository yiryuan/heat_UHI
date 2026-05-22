madis_data_cqcp_for_ghsl <- function(madis_ghsl_and_buffers, madis_near_water, ghsl_id) {
  relevant_stations <- madis_ghsl_and_buffers |>
    filter(GHSL_ID == ghsl_id) |>
    distinct(station_ID) |>
    rename(p_id = station_ID)

  relevant_data <- lapply(relevant_stations$p_id, load_station_data) |>
    do.call(bind_rows, args = _) |>
    # Remove rows with bad temperatures
    filter(!is.na(ta) & ta < 1e3) |>
    # Filter to one row per hour
    # Pick the first one with the highest temp_qc
    mutate(time = floor_date(time, "hour")) |>
    group_by(p_id, time) |>
    slice_max(temp_qc) |>
    slice_head(n = 1) |>
    ungroup() |>
    # cqcp needs data tables
    as.data.table()

  if (nrow(relevant_data) > 0) {
    # cqcp_padding() is imperfect at rectangularizing the data, so do it
    # by hand.
    rectangle <- expand_grid(
      p_id = unique(relevant_data$p_id),
      date = seq(
        relevant_data$time |> min() |> floor_date("day"),
        relevant_data$time |> max() |> floor_date("day"),
        60 * 60 * 24 # by day
      ),
      hour = 0:23
    ) |>
      mutate(time = date + hours(hour)) |>
      select(p_id, time)

    rectangular_data <- relevant_data |>
      full_join(rectangle, by = join_by(p_id, time))

    relevant_data <- rectangular_data |>
      # CrowdQC+ does missing value imputation,
      # and standardizes lat, lon, and z
      cqcp_padding()

    # Ensure CrowdQCPlus thinks the data is OK
    # Note that this performs cross-station checks, so it needs to be done
    # on all of the relevant data at once.
    stopifnot(
      cqcp_check_input(relevant_data, print = FALSE)
    )

    # Perform QC checks on the relevant data
    cqcp_qcCWS(
      relevant_data,
      # m1_cutOff = 1, # at most 1 station per lat/lon
      # m2_low = 0.01, # %ile for low-temp outliers
      m2_high = 0.99, # %ile for high-temp outliers
      # m3_cutoff = 0.2, # fraction of invalid temps allowed
      # m4_cutoff = 0.9, # minimum correlation coefficient with other stations
      m5_radius = 5000, # spatial buddy check; meters
      m5_keep_isolated = TRUE, # keep stations with too few buddies
      # m5_alpha = 0.1, # significance for outlier detection
      o1_fun = cqcp_interpol, # impute missing values using interpolation
      o2_cutOff = 0.7, # minimum per-day non-nulls; 16 hours
      # o3_cutOff = 0.8, # minimum monthly non-nulls
      quiet = TRUE # don't warn when all stations are isolated
    ) |>
      # Add QC check w1 - near water
      left_join(
        madis_near_water |>
          mutate(w1 = !near_water) |>
          select(p_id = station_ID, w1),
        by = join_by(p_id)
      ) |>
      mutate(
        GHSL_ID = ghsl_id,
        # Checks are cumulative, so o2 implies all checks < o2
        # Since we are aggregating across many stations over time,
        # omit check o3, minimum monthly non-nulls.
        qc_pass = o2 & w1
      )
  }
}
