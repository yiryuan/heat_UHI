# ---- Read weekly mortality and clean ---------------------------------------

weekly_mortality <- readxl::read_excel("data/weekly_mortality_23.xlsx")
stopifnot(all(c("StCoFIPS","X_week","year") %in% names(weekly_mortality)))

data.frame(head(weekly_mortality))

# subset to what we want
unique(city_info$fips5)
weekly_mortality$StCoFIPS <- sprintf("%05i", weekly_mortality$StCoFIPS)
head(weekly_mortality$StCoFIPS)
weekly_mortality <- weekly_mortality %>% filter(StCoFIPS %in% city_info$fips5)

weekly_mortality_clean <- weekly_mortality %>%
  mutate(
    StCoFIPS = pad5(StCoFIPS),
    year     = as.numeric(year),
    X_week   = as.numeric(X_week),
    week_end = to_date_safe(coalesce(.data$X_week_end_date, NA))) 

deaths_chr <- weekly_mortality_clean$deaths
deaths_chr[deaths_chr == 'Suppressed'] <- NA
deaths_num <- as.numeric(deaths_chr)
weekly_mortality_clean$deaths_num <- deaths_num

weekly_mortality_clean <- weekly_mortality_clean %>%
  select(StCoFIPS, year, X_week, deaths_num, week_end) %>%
  arrange(StCoFIPS, year, X_week)

head(weekly_mortality_clean)

mort_l <- split(weekly_mortality_clean, f = weekly_mortality_clean$StCoFIPS)
n_cities <- length(mort_l)
n_cities

mort_clean_l <- vector("list", n_cities)

for(i in 1:n_cities) {
  
  x1 <- mort_l[[i]] %>% arrange(week_end)
  x1$deaths_num <- zoo::na.approx(x1$deaths_num, na.rm = FALSE)
  stopifnot(!any(is.na(x1)))
  mort_clean_l[[i]] <- x1  
}

weekly_mortality_clean <- do.call(rbind, mort_clean_l)
any(is.na(weekly_mortality_clean))




