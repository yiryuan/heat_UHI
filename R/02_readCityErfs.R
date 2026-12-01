#' ============================================================================
#' ////////////////////////////////////////////////////////////////////////////
#' Read in cities and erfs
#' ////////////////////////////////////////////////////////////////////////////
#' ============================================================================

# ---- Small helpers ----------------------------------------------------------

# FIPS padding
pad5 <- function(x) stringr::str_pad(as.character(x), width = 5, pad = "0")

# Try to turn whatever Excel throws at us into a Date
to_date_safe <- function(x) {
  if (inherits(x, "Date")) return(x)
  if (is.numeric(x)) return(as.Date(x, origin = "1899-12-30"))
  d <- (lubridate::ymd(x))
  d[is.na(d)] <- (as.Date(x[is.na(d)]))
  d
}

# Simple key to match city names across files
unify_key <- function(x) {
  x %>%
    stringr::str_trim() %>%
    stringr::str_to_lower() %>%
    stringr::str_replace_all("\\s+", " ") %>%      # squash multiple spaces
    stringr::str_replace_all("[[:punct:]]", "") %>%# drop punctuation
    stringr::str_trim()
}

# ---- City list + FIPS + region ---------------------------------------------
# manually adjusted minneapolis to remove [st paul]

city2fips <- tribble(
  ~state,          ~city,                        ~StCoFIPS, ~region,
  "Texas",         "Arlington",                  "48439",   "SGP",
  "Georgia",       "Atlanta",                    "13121",   "SE",
  "Texas",         "Austin",                     "48453",   "SGP",
  "Maryland",      "Baltimore",                  "24510",   "NE",
  "Massachusetts", "Boston",                     "25025",   "NE",
  "Colorado",      "Boulder",                    "08013",   "SW",
  "Illinois",      "Chicago",                    "17031",   "MW",
  "Ohio",          "Cleveland",                  "39035",   "MW",
  "Colorado",      "Colorado Springs",           "08041",   "SW",
  "California",    "Concord",                    "06013",   "SW",
  "Texas",         "Dallas",                     "48113",   "SGP",
  "Colorado",      "Denver",                     "08031",   "SW",
  "Michigan",      "Detroit",                    "26163",   "MW",
  "California",    "Escondido",                  "06073",   "SW",
  "California",    "Hemet",                      "06065",   "SW",
  "Texas",         "Houston",                    "48201",   "SGP",
  "Nevada",        "Las Vegas",                  "32003",   "SW",
  "Colorado",      "Longmont",                   "08013",   "SW",
  "California",    "Los Angeles",                "06037",   "SW",
  "Kentucky",      "Louisville",                 "21111",   "SE",
  "Arizona",       "Mesa",                       "04013",   "SW",
  "Florida",       "Miami",                      "12086",   "SE",
  "Wisconsin",     "Milwaukee",                  "55079",   "MW",
  "Minnesota",     "Minneapolis",                "27053",   "MW",
  "New York",      "New York City",              "36061",   "NE",
  "Virginia",      "Norfolk",                    "51710",   "SE",
  "Florida",       "Orlando",                    "12095",   "SE",
  "Pennsylvania",  "Philadelphia",               "42101",   "NE",
  "Arizona",       "Phoenix",                    "04013",   "SW",
  "Pennsylvania",  "Pittsburgh",                 "42003",   "NE",
  "Oregon",        "Portland",                   "41051",   "NW",
  "California",    "Poway",                      "06073",   "SW",
  "California",    "Riverside",                  "06065",   "SW",
  "California",    "Sacramento",                 "06067",   "SW",
  "Utah",          "Salt Lake City",             "49035",   "SW",
  "Texas",         "San Antonio",                "48029",   "SGP",
  "California",    "San Diego",                  "06073",   "SW",
  "California",    "San Francisco",              "06075",   "SW",
  "California",    "Santa Barbara",              "06083",   "SW",
  "Washington",    "Seattle",                    "53033",   "NW",
  "California",    "Simi Valley",                "06111",   "SW",
  "Washington",    "Spokane",                    "53063",   "NW",
  "Missouri",      "St. Louis",                  "29510",   "MW",
  "Florida",       "Tampa",                      "12057",   "SE",
  "Texas",         "The Woodlands",              "48339",   "SGP",
  "California",    "Thousand Oaks",              "06111",   "SW",
  "Arizona",       "Tucson",                     "04019",   "SW",
  "Oklahoma",      "Tulsa",                      "40143",   "SGP",
  "District of Columbia", "Washington",          "11001",   "NE"
) %>%
  mutate(
    city_key = vapply(city, unify_key, FUN.VALUE = character(1)),
    fips5    = pad5(StCoFIPS)
  ) %>%
  distinct(city_key, .keep_all = TRUE) %>%
  select(city, city_key, fips5, state, region)

city2fips

# ---- ERF donor mapping (13 cities borrow another city's ERF) ---------------

erf_donors <- tribble(
  ~city,               ~erf_city,
  "Boulder",           "Denver",
  "Colorado Springs",  "Denver",
  "Hemet",             "Denver",
  "Longmont",          "Denver",
  "Concord",           "San Francisco",
  "Escondido",         "San Diego",
  "Poway",             "San Diego",
  "Mesa",              "Phoenix",
  "Norfolk",           "Virginia Beach",
  "Santa Barbara",     "Los Angeles",
  "Simi Valley",       "Los Angeles",
  "Thousand Oaks",     "Los Angeles",
  "The Woodlands",     "Houston",
  "New York City",     "New York"
) %>%
  mutate(city_key = vapply(city, unify_key, FUN.VALUE = character(1)))


# Attach which ERF file each analysis city should use
city_info <- city2fips %>%
  left_join(erf_donors %>% select(city_key, erf_city),
            by = "city_key") %>%
  mutate(
    # If a city is not in the donor table, it uses its own ERF
    erf_city = if_else(is.na(erf_city), city, erf_city)
  )

print(city_info %>% arrange(state), n = 50)

# ---- MMT lookup table (for ERF base cities) -------------------------------

# mmt_df <- readr::read_csv("mmt.csv", show_col_types = FALSE) %>%
#   dplyr::mutate(
#     city     = stringr::str_trim(city),
#     city_key = vapply(city, unify_key, FUN.VALUE = character(1))
#   )

mmt_df <- read_csv("data/mmt.csv")
mmt_df$city_key <- unify_key(mmt_df$city)

print(mmt_df,n = 50)

# helper: first non‑NA value
# first_non_na <- function(x) {
#   x <- x[!is.na(x)]
#   if (length(x) == 0) return(NA_real_)
#   x[1]
# }


# ---- Read ERF files (one CSV per city, recentered to MMT) ------------------

erf_dir <- "Python/out/final"


read_erf_for_city <- function(erf_city_name, city_label, city_key) {
  
  # ***********
  # i = 24
  # row <- city_info[i, ]
  # erf_city_name = row$erf_city
  # city_label    = row$city
  # city_key      = row$city_key
  # **********
  
  cat(erf_city_name, '\t')
  
  file_path <- file.path(paste0(erf_dir, "/erf_recentered_study_cities.csv"))
  
  erf_raw <- readr::read_csv(file_path, show_col_types = FALSE)
  head(erf_raw)
  
  # fix MNM
  rr <- which(erf_raw$city == 'Minneapolis St. Paul')
  erf_raw$city[rr] <- 'Minneapolis'
  
  # subset
  erf_raw <- subset(erf_raw, city == erf_city_name)
  head(erf_raw)
  
  if (nrow(erf_raw) == 0) {
    print(erf_city_name)
    stop("ERF file not found: ", file_path)
  }
  
  # slightly adjusted the cleaning
  erf_raw$temp <- round(erf_raw$temp, 3)
  
  unique(erf_raw$city)
  
  erf_clean <- erf_raw %>%
    group_by(city, temp) %>%
    summarize(
      .groups = 'keep',
      rr_lo = mean(lo, na.rm = T),
      rr_hi = mean(hi, na.rm = T),
      rr = mean(c(rr_blue, rr_red), na.rm = T)
    )
  
  stopifnot(!any(is.na(erf_clean)))
  
  head(erf_clean)
  
  ## now find which MMT to use? or which ERF
  ## so sea
  rr <- which(city_info$city == city_label)
  stopifnot(rr > 0)
  
  this_city <- city_info[rr, ]
  this_city_erf_city <- unify_key(this_city$erf_city)
  this_city_erf_city
  
  # Look up that base city's MMT in mmt.csv
  this_mmt <- mmt_df %>%
    dplyr::filter(city_key == this_city_erf_city) %>%
    dplyr::pull(mmt)
  
  this_mmt
  
  if (length(this_mmt) != 1 || is.na(this_mmt)) {
    stop("No MMT in mmt.csv for base city '", base_city,
         "' (used by analysis city ", city_label, ")")
  }

  
  # Clean up ERF:
  #   - two rows per temp (one with lo/hi, one with rr_blue/rr_red)
  #   - lo  = lower curve, hi = upper curve
  #   - rr_blue and rr_red are mean curves (we average if both exist)
  # erf_clean <- erf_raw %>%
  #   dplyr::mutate(
  #     temp    = as.numeric(temp),
  #     lo      = (as.numeric(lo)),
  #     hi      = (as.numeric(hi)),
  #     rr_blue = (as.numeric(rr_blue)),
  #     rr_red  = (as.numeric(rr_red))
  #   ) %>%
  #   dplyr::group_by(temp) %>%
  #   dplyr::summarise(
  #     rr = {
  #       x <- c(rr_blue, rr_red)
  #       x <- x[!is.na(x)]
  #       if (length(x) == 0) NA_real_ else mean(x)
  #     },
  #     rr_lo = first_non_na(lo),
  #     rr_hi = first_non_na(hi),
  #     .groups = "drop"
  #   ) %>%
  #   dplyr::arrange(temp)
  
  # Standardised ERF table we use later
  oo <- tibble::tibble(
    city      = city_label,    # analysis city (Arlington, Boulder, etc.)
    city_key  = city_key,
    # erf_city  = base_city,     # base city whose ERF/MMT we borrowed
    temp      = erf_clean$temp,
    rr        = erf_clean$rr,
    rr_lo     = erf_clean$rr_lo,
    rr_hi     = erf_clean$rr_hi,
    mmt       = this_mmt
  )
  
  stopifnot(!any(is.na(oo)))
  
  return(oo)
}


# Read ERFs for all 49 cities (with borrowing)
erfs_list <- purrr::map(seq_len(nrow(city_info)), function(i) {
  row <- city_info[i, ]
  read_erf_for_city(
    erf_city_name = row$erf_city,
    city_label    = row$city,
    city_key      = row$city_key
  )
})

erfs <- bind_rows(erfs_list)
head(erfs)
