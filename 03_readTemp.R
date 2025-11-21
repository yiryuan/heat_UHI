# ---- Read temperature data (urban vs reference) ----------------------------

temp_raw <- readxl::read_excel("ghsl_uhii_1015.xlsx")

stopifnot(all(c("City","urban_mean_temp","reference_mean_temp","date") %in% names(temp_raw)))

head(temp_raw)

# filter to 2023
temp_raw <- temp_raw %>% 
  filter(substr(temp_raw$date, 1, 4) == '2023',
         Country == 'United States',
         urban_mean_temp != 'NA')

#
temp_df <- temp_raw %>%
  mutate(
    urban_mean_temp     = as.numeric(urban_mean_temp),
    reference_mean_temp = as.numeric(reference_mean_temp),
    date                = to_date_safe(date)
  ) %>%
  rename(
    city        = City,
    tmean_obs   = urban_mean_temp,
    tmean_noUHI = reference_mean_temp
  ) %>%
  mutate(
    city_key = vapply(city, unify_key, FUN.VALUE = character(1))
  )


