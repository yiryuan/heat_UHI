ghsl_elevation <- function(madis_ghsl, madis_data_cqcp, ghsl_id) {
  # CQCP standardizes elevation
  madis_data_cqcp |>
    filter(qc_pass) |>
    semi_join(
      madis_ghsl |>
        filter(GHSL_ID == ghsl_id) |>
        select(p_id = station_ID),
      by = join_by(p_id)
    ) |>
    # One elevation per station
    group_by(p_id) |>
    slice_head(n = 1) |>
    ungroup() |>
    summarize(
      median_elevation = median(z)
    ) |>
    pull(median_elevation)
}
