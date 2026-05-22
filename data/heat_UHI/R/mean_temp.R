mean_temp <- function(madis_ghsl_and_buffers, madis_data_cqcp, ghsl_id, median_elevation) {
  lapse_rate <- -0.0065 # Kelvin per meter

  # per_station_temp is daily min/avg/max temp for each station,
  # using only those values that pass QC
  per_station_temp <- madis_data_cqcp |>
    filter(qc_pass) |>
    mutate(ta_int = ta_int - (z - median_elevation) * lapse_rate) |>
    # Note that a station can pass and fail on the same day, but
    # CQCP check o2 will fail a station for an entire day if
    # it fails for more than a threshold fraction of the day.
    # The following depends on o2 being set reasonably.
    mutate(date = as_date(time)) |>
    group_by(p_id, date) |>
    summarize(
      min_temp = min(ta_int),
      avg_temp = mean(ta_int),
      max_temp = max(ta_int),
      .groups = "drop"
    ) |>
    rename(station_ID = p_id)

  # Join the per-station data onto the stations and aggregate
  madis_ghsl_and_buffers |>
    filter(GHSL_ID == ghsl_id) |>
    left_join(
      per_station_temp,
      by = join_by(station_ID),
      relationship = "many-to-many"
    ) |>
    # remove rows that didn't pass QC
    filter(!is.na(date)) |>
    group_by(buffer, date) |>
    summarize(
      max_temp = mean(max_temp),
      avg_temp = mean(avg_temp),
      min_temp = mean(min_temp),
      num_stations = n(),
      .groups = "drop"
    ) |>
    mutate(
      GHSL_ID = ghsl_id
    )
}
