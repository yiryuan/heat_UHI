load_station_data <- function(station) {
  prefix <- substr(station, 1, 2)
  years <- list.dirs(
    path = "data/stations",
    full.names = FALSE,
    recursive = FALSE
  )
  station_data <- lapply(years, \(year) {
    station_file <- file.path(
      "data/stations", year, prefix,
      paste0(station, ".csv")
    )
    if (file.exists(station_file)) {
      read_csv(
        station_file, 
        col_types = cols(
          p_id = col_character(), 
          station_name = col_character(),
          time = col_datetime(format = "%FT%TZ"), 
          ta = col_number(),
          lon = col_number(), 
          lat = col_number(),
          z = col_number(), 
          temp_qc = col_factor(
            ordered = TRUE,
            levels = c("X", "Q", "Z", "C", "S", "V")
          )
        )
      )
    }
  }) |>
    do.call(
      bind_rows,
      args = _
    ) |>
    # cqcp needs data tables
    as.data.table()

  if (nrow(station_data) > 0) {
    return(station_data)
  } else {
    return(
      # cqcp needs data tables
      data.table(
        p_id = character(),
        station_name = character(),
        time = POSIXct(),
        ta = numeric(),
        lon = numeric(),
        lat = numeric(),
        z = numeric(),
        temp_qc = ordered(
          character(),
          levels = c("X", "Q", "Z", "C", "S", "V")
        )
      )
    )
  }
}
