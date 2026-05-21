library(sf)

#' ============================================================================
#' WANG
#' ============================================================================

xx <- read.csv("data/wang/city_dataset.csv")
US_cities <- subset(xx, Country_Name == "United States")

# 684 cities in WANG
# but they are not labeled
# and some places have multiple points ... why
dim(US_cities)
US_cities_sf <- st_as_sf(US_cities, coords = c("X_1", "Y_1"), crs = 4326)

library(ggplot2)
ggplot(US_cities_sf) + geom_sf()
US_cities_sf


#' ============================================================================
#' GHSL
#' ============================================================================

# compare to ghsl 
ghsl <- read_sf("data/ghsl/ghsl_boundaries/ghsl_boundaries.shp")
US_ghsl <- subset(ghsl, GC_CNT_GAD == "United States")
US_ghsl <- st_make_valid(US_ghsl)
rr <- which(US_ghsl$GC_UCN_MAI == "Minneapolis [Saint Paul]")
US_ghsl$GC_UCN_MAI[rr] <- "Minneapolis"

#' ============================================================================
#' NIK cities - n = 49
#' ============================================================================

ll <- read.table("data/city_names.txt", sep = ",", header = T)
names(ll) <- 'GC_UCN_MAI'

NIK_ghsl <- subset(US_ghsl, GC_UCN_MAI %in% ll$GC_UCN_MAI)
dim(NIK_ghsl) 

ggplot(NIK_ghsl) + geom_sf()

city_names <- ll$GC_UCN_MAI
write.table(sort(city_names), "data/city_names.txt", quote = F, row.names = F)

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

##
x <- terra::vect(US_cities_sf)
y <- terra::vect(US_ghsl)
terra_local_int <- terra::intersect(x, y)
dim(terra_local_int)
# n = 153

sort(unique(terra_local_int$GC_UCN_MAI))

## These are the ones that are missing
rr <- which(!city_names %in% terra_local_int$GC_UCN_MAI)
city_names[rr]

## subset to the ones that exist
rr <- which(sf_local_int$GC_UCN_MAI %in% city_names)
rr
##

xzy <- sf_local_int[rr, c('CityID', 'fid', 'ID_UC_G0', 'urbanArea', 
                 'GC_UCN_MAI' ,   'GC_CNT_GAD',
                 'UHI_intensity_heat', 'UHI_intensity_cold')]

xzy <- xzy %>% st_drop_geometry()
dim(xzy)
subset(xzy, GC_UCN_MAI == 'New York City')

library(tidyverse)
ll <- ll %>% left_join(xzy)
ll
dim(ll)

ll <- ll %>% 
  group_by(GC_UCN_MAI) %>%
  summarize(
    UHI_intensity_heat = mean(UHI_intensity_heat),
    UHI_intensity_cold = mean(UHI_intensity_cold)
  )

yy <- read.table("data/city_names.txt", sep = ",", header = T)
names(yy) <- 'GC_UCN_MAI'

yy <- yy %>% left_join(ll)
names(yy)[2:3] <- c('Summer', 'Winter')
yy$paper = 'Wang'
yy_long <- pivot_longer(yy, cols = c('Summer', 'Winter'))
names(yy_long)[4] <- 'wang_value'
names(yy_long)[1] <- 'city'
names(yy_long)[3] <- 'season'

#
load("outputs/session.RData")

# range of medians
plot_df_x <- temp_df %>% left_join(city2fips)

plot_df_x_agg_season <- plot_df_x %>%
  mutate(month = month(date),
         season = ifelse(month %in% c(12,1,2), "Winter", 
                         ifelse(month %in% c(6:8), "Summer", "OTHER"))) %>%
  group_by(city_key, region, city, season) %>%
  summarize(
    .groups = 'keep',
    med = median(tmean_obs - tmean_noUHI),
    q25 = quantile(tmean_obs - tmean_noUHI, 0.25),
    q75 = quantile(tmean_obs - tmean_noUHI, 0.75),
    tt = wilcox.test(tmean_obs - tmean_noUHI)$p.value,
    pstar = ifelse(tt < 0.05, "*", "")
  )

xx_season <- plot_df_x_agg_season %>% 
  mutate(range_str = paste0("(", sprintf(q25, fmt = "%1.2f"), ", ", 
                            sprintf(q75, fmt = "%1.2f"), ")"),
         med_str = sprintf("%1.2f", med)) %>%
  ungroup() %>%
  select(
    season, region, city, med) %>%
  arrange(region, city)

head(xx_season)
head(yy_long)

jj <- xx_season %>% left_join(yy_long) %>% filter(season != 'OTHER')

head(jj)


jj <- jj  %>%
  group_by(city, season) %>%
  mutate(
    rat = ifelse(wang_value < 0, 0.01, wang_value) /
      ifelse(med < 0, 0.01, med),
    rat = ifelse(rat < 10, "", ifelse(rat > 100, ">100x", ">10x")),
    maxv = max(wang_value, med)
  ) 

jj

## city factor
jj_sort <- jj %>% filter(season == 'Summer') %>% 
  mutate(maxv = ifelse(is.na(maxv), 0, maxv)) %>%
  arrange(-maxv)
jj$city_fct = factor(jj$city, levels = jj_sort$city,
                     ordered = T)
head(jj)

## plot
ggplot(jj) + 
  geom_vline(xintercept = 0, linewidth = 0.5, linetype = '11') +
  geom_segment(aes(x = med, xend = wang_value, 
                   y = city_fct, 
                   yend = city_fct), 
               linetype = 'solid', linewidth = 0.5) +
  
  geom_point(aes(x = med, 
                 y = city_fct,
                 shape = "Current estimate"),   # <-- fake label
             size = 2, fill = 'grey50') +
  
  geom_point(aes(x = wang_value,
                 y = city_fct,
                 shape = "Wang et. al (2025)"), # <-- fake label
             size = 2, fill = 'white') +
  
  geom_text(aes(x = maxv + 1, y = city_fct, 
                label = sprintf("%1.0fx", rat)),
            size = 2, color = 'red') +
  
  facet_grid(region ~ season, scales = "free_y", space = 'free',
             switch = 'y') +
  
  scale_shape_manual(
    name = "Source",   # title
    values = c("Current estimate" = 21,
               "Wang et. al (2025)" = 22)
  ) +
  labs(x = "Daily UHI Intensity (°C)\n[City - Reference]",
       y = "City (Region)") + 
  theme(strip.background = element_blank(),
        strip.text = element_text(face = 'bold'),
        strip.placement = 'outside',
        legend.position = 'bottom')

ggsave(paste0('outputs/fig3', ".png"),
       width  = 4,
       height = 6,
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
