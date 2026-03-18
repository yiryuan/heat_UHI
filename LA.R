library(tidyverse)
library(lubridate)
library(ggpubr)
library(dlnm)
library(readxl)
library(zoo)
library(patchwork)
library(stringr)
# ---- Read temperature data (urban vs reference) ----------------------------

temp_raw <- readxl::read_excel("ghsl_uhii_1015.xlsx")

req_cols <- c("City","urban_mean_temp","reference_mean_temp","date")
stopifnot(all(req_cols %in% names(temp_raw)))

head(temp_raw)

#
temp_raw <- temp_raw %>% filter(City == 'Los Angeles')

temp_raw$dt <- as_date(temp_raw$date)
temp_raw$month <- month(temp_raw$dt)
temp_raw$yr <- year(temp_raw$dt)

temp_raw$uhii_mean = as.numeric(temp_raw$uhii_mean)

ggplot(temp_raw) + 
  geom_boxplot(aes(x = factor(month), y = uhii_mean)) + 
  facet_grid(~yr) + 
  geom_hline(yintercept = 0)



# filter to 2023
temp_raw <- temp_raw %>% 
  filter(substr(temp_raw$date, 1, 4) == '2023',
         Country == 'United States',
         urban_mean_temp != 'NA')

# 
temp_raw$City[which(temp_raw$City == 'Minneapolis [Saint Paul]')] <- 'Minneapolis'

# get just the cities we want
all_cities <- sort(unique(temp_raw$City))

stopifnot(all(city_info$city_key %in% unify_key(all_cities)))

temp_raw$city_key <- unify_key(temp_raw$City)

temp_raw <- temp_raw %>% filter(city_key %in% city_info$city_key)

# split to list
temp_raw_l <- split(temp_raw, f = temp_raw$City)
n_cities <- length(temp_raw_l)
n_cities

temp_l <- vector("list", n_cities)

for(i in 1:n_cities) {
  
  x1 <- temp_raw_l[[i]] %>%
    mutate(
      urban_mean_temp     = as.numeric(urban_mean_temp),
      reference_mean_temp = as.numeric(reference_mean_temp),
      date                = to_date_safe(date)
    ) %>%
    rename(
      city        = City,
      tmean_obs   = urban_mean_temp,
      tmean_noUHI = reference_mean_temp
    ) %>% arrange(date)
  
  # add some special cleaning for portland, which has 2 
  if(x1$city[1] == 'Portland') {
    x1 <- x1 %>% filter(GHSL_ID == 4941)
  }
  head(x1)
  
  # clean if there are more than one
  chk <- x1 %>%
    group_by(date) %>% tally()
  
  stopifnot(!any(chk$n > 1))
  
  temp_l[[i]] <- x1
  
}
#
temp_df <- do.call(rbind, temp_l)
stopifnot(!any(is.na(temp_df)))


