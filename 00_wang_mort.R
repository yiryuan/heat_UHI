
library(sf)

# https://www.nature.com/articles/s41558-025-02303-3
# 

#' ============================================================================
#' WANG
#' ============================================================================

xx <- read.csv("wang/urban_heat_mortality.csv")
yy <- read.csv("wang/city_dataset.csv")[, c('CityID', 'Country_Name')]
xx <- xx %>% left_join(yy)

RUSSIA_cities <- subset(xx, Country_Name == "Russia")
RUSSIA_cities_sf <- st_as_sf(RUSSIA_cities, coords = c("X", "Y"), crs = 4326)


US_cities <- subset(xx, Country_Name == "United States")

# 684 cities in WANG
# but they are not labeled
# and some places have multiple points ... why
dim(US_cities)
US_cities_sf <- st_as_sf(US_cities, coords = c("X", "Y"), crs = 4326)

US_cities_sf <- US_cities_sf %>%
  mutate(fx = heat_UHI / annual_UHI * 100)

summary(US_cities_sf$fx)

library(ggplot2)
ggplot(US_cities_sf) + 
  geom_sf(aes(color = cut(fx, breaks = c(-10000,-40, -20, 0, 20, 10000)))) + 
  scale_fill_brewer(type = 'div')

US_cities_sf

ggplot(RUSSIA_cities_sf) + geom_sf()

#' ============================================================================
#' GHSL
#' ============================================================================

# compare to ghsl 
ghsl <- read_sf("ghsl/ghsl_boundaries/ghsl_boundaries.shp")
ghsl <- ghsl[, c('GC_UCN_MAI', 'GC_CNT_GAD', 'fid', 'ID_UC_G0')]

Russia_ghsl <- subset(ghsl, GC_CNT_GAD == "Russia")
Russia_ghsl <- st_make_valid(Russia_ghsl) 

US_ghsl <- subset(ghsl, GC_CNT_GAD == "United States")
US_ghsl <- st_make_valid(US_ghsl)
rr <- which(US_ghsl$GC_UCN_MAI == "Minneapolis [Saint Paul]")
US_ghsl$GC_UCN_MAI[rr] <- "Minneapolis"

#' ============================================================================
#' NIK cities - n = 49
#' ============================================================================

ll <- read.table("city_names.txt", sep = ",", header = T)
names(ll) <- 'GC_UCN_MAI'

NIK_ghsl <- subset(US_ghsl, GC_UCN_MAI %in% ll$GC_UCN_MAI)
dim(NIK_ghsl) 

ggplot(NIK_ghsl) + geom_sf()

city_names <- ll$GC_UCN_MAI
write.table(sort(city_names), "city_names.txt", quote = F, row.names = F)

#' ============================================================================
#' GUB
#' ============================================================================



#' ============================================================================
#' COMPARE
#' ============================================================================

# intersection. it
library(terra)

##
sf_local_int <- st_intersection(US_cities_sf, US_ghsl)
dim(sf_local_int)
# n = 153

sf_local_int[, 1:30]

t(subset(sf_local_int, GC_UCN_MAI == "Seattle"))


#' ============================================================================
#' TRY AND FIND MOSCOW
#' ============================================================================

# intersection. it
library(terra)

##
sf_local_int <- st_intersection(US_cities_sf, US_ghsl)
dim(sf_local_int)
# n = 153

sf_local_int[, 1:30]

t(subset(sf_local_int, GC_UCN_MAI == "Seattle"))

##
sf_local_int2 <- st_intersection(RUSSIA_cities_sf, Russia_ghsl)
t(subset(sf_local_int2, GC_UCN_MAI == "Moscow"))

xx <- read.csv("wang/city_dataset.csv")
t(subset(xx, CityID == 2036))
