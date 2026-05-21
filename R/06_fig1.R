library(ggplot2)
library(tidyverse)

load("outputs/session.RData")

# geocode cities
library(tidyverse)
library(maps)
library(tidygeocoder)

city_geo <- city2fips %>%
  mutate(full_address = paste(city, state, "USA")) %>%
  geocode(full_address, method = "osm", lat = latitude, long = longitude)

# get a simple US map
us_map <- map_data("state")

library(ggrepel)

# plot
p2 <- ggplot() +
  geom_polygon(
    data = us_map,
    aes(x = long, y = lat, group = group),
    fill = "grey90", color = "white"
  ) +
  geom_point(
    data = city_geo,
    aes(x = longitude, y = latitude, color = region),
    size = 3, alpha = 0.8
  ) +
  geom_text_repel(
    data = city_geo, max.overlaps = 15,
    aes(x = longitude, y = latitude, color = region,
        label = city)
  ) +
  theme_minimal() +
  labs(
       x = NULL, y = NULL) +
  coord_fixed(1.2)

p2

ggsave("outputs/fig1.png")




