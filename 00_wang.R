library(sf)

#' ============================================================================
#' WANG
#' ============================================================================

xx <- read.csv("wang/city_dataset.csv")
head(xx)
unique(xx$Country_Name)
US_cities <- subset(xx, Country_Name == "United States")

# 684 cities in WANG
dim(US_cities)
US_cities_sf <- st_as_sf(US_cities, coords = c("X_1", "Y_1"), crs = 4326)

library(ggplot2)
ggplot(US_cities_sf) + geom_sf()


#' ============================================================================
#' GHSL
#' ============================================================================

# compare to ghsl 
ghsl <- read_sf("ghsl/ghsl_boundaries/ghsl_boundaries.shp")
US_ghsl <- subset(ghsl, GC_CNT_GAD == "United States")
US_ghsl <- st_make_valid(US_ghsl)

# intersection. it
local_int <- st_intersection(US_cities_sf, US_ghsl)
dim(local_int)
dim(US_cities_sf)
dim(US_ghsl)

sort(local_int$GC_UCN_MAI)

which(local_int$GC_UCN_MAI == "Atlanta")

city_names <- read.table("city_names.txt", sep = ",", header = T)$x
city_names

rr <- which(local_int$GC_UCN_MAI %in% city_names)

xzy <- local_int[rr, c('CityID', 'fid', 'ID_UC_G0', 'urbanArea', 
                 'GC_UCN_MAI' ,   'GC_CNT_GAD',
                 'UHI_intensity_heat', 'UHI_intensity_cold')]

xzy <- xzy %>% st_drop_geometry()
dim(xzy)

ll <- read.table("city_names.txt", sep = ",", header = T)
names(ll) <- 'GC_UCN_MAI'

library(tidyverse)
ll <- ll %>% left_join(xzy)
dim(ll)

ll <- ll %>% 
  group_by(GC_UCN_MAI) %>%
  summarize(
    UHI_intensity_heat = mean(UHI_intensity_heat),
    UHI_intensity_cold = mean(UHI_intensity_cold)
  )

yy <- read.table("city_names.txt", sep = ",", header = T)
names(yy) <- 'GC_UCN_MAI'

yy <- yy %>% left_join(ll)
names(yy)[2:3] <- c('Summer', 'Winter')
yy$paper = 'Wang'
yy_long <- pivot_longer(yy, cols = c('Summer', 'Winter'))
names(yy_long)[4] <- 'wang_value'
names(yy_long)[1] <- 'city'
names(yy_long)[3] <- 'season'

xx_season$paper = NULL

head(xx_season)
head(yy_long)

jj <- xx_season %>% left_join(yy_long) %>% filter(season != 'OTHER')

head(jj)

jj$med_str <- as.numeric(jj$med_str)

jj <- jj  %>%
  group_by(city, season) %>%
  mutate(
    rat = ifelse(wang_value < 0, 0.01, wang_value) /
      ifelse(med_str < 0, 0.01, med_str),
    maxv = max(wang_value, med_str)
  )

jj

# ggplot(jj) + 
#   geom_segment(aes(x = med_str, xend = wang_value, 
#                    y = reorder(city, -rat), yend = reorder(city, -rat))) +
#   # geom_label(aes(x = med_str, y = city, label = med_str), size = 2) +
#   # geom_label(aes(x = wang_value, y = city, 
#   #                label = sprintf("%1.2f", wang_value)),
#   #            size = 2) +
#   geom_point(aes(x = med_str, y = reorder(city, -rat)), 
#              size = 2, shape = 21, fill = 'white',
#              show.legend = T) +
#   geom_point(aes(x = wang_value,
#                  y = reorder(city, -rat)), 
#              shape = 22, fill = 'white',
#              size = 2, show.legend = T) +
#   geom_text(aes(x = maxv + 0.7, y = reorder(city, -rat), 
#                  label = sprintf("%1.0fx", rat)),
#              size = 2, color = 'red') +
#   facet_grid(region ~ season, scales = "free_y", space = 'free',
#              switch = 'y')

ggplot(jj) + 
  geom_segment(aes(x = med_str, xend = wang_value, 
                   y = reorder(city, -rat), yend = reorder(city, -rat))) +
  
  geom_point(aes(x = med_str, 
                 y = reorder(city, -rat),
                 shape = "Current estimate"),   # <-- fake label
             size = 2, fill = 'white') +
  
  geom_point(aes(x = wang_value,
                 y = reorder(city, -rat),
                 shape = "Wang et. al"), # <-- fake label
             size = 2, fill = 'white') +
  
  geom_text(aes(x = maxv + 0.7, y = reorder(city, -rat), 
                label = sprintf("%1.0fx", rat)),
            size = 2, color = 'red') +
  
  facet_grid(region ~ season, scales = "free_y", space = 'free',
             switch = 'y') +
  
  scale_shape_manual(
    name = "Legend",   # title
    values = c("Current estimate" = 21,
               "Wang et. al" = 22)
  )

ggsave(paste0('uhi_comp', ".png"),
       width  = 7,
       height = 5.5,
       dpi    = 600, scale = 1.2)

# write.table(yy, "wang.txt", sep = "|", quote = F, row.names = F)
# 
# keep <- lengths(local_idx) > 0
# local_madis_ghsl <- madis[keep, , drop = FALSE]
# 
# yy <- read.csv("wang/urban_heat_mortality.csv")
# head(yy)
# 
# 
# x1 <- read_sf("wang/nogithub/urban-heat-main/city_boundary_shapefiles/GUB2018_3280.shp")
# x2 <- read_sf("wang/nogithub/urban-heat-main/city_boundary_shapefiles-1/GUB2018_3280.shp")
# x3 <- read_sf("wang/nogithub/urban-heat-main/city_boundary_shapefiles-2/GUB2018_3280.shp")
# 
# head(x1)
# 
# # why is cityID not named ...
