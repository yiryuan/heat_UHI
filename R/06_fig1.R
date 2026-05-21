library(ggplot2)
library(tidyverse)

load("outputs/session.RData")

# annotate_df1 <- data.frame(
#   x = c(2.3),
#   y = 'Detroit',
#   txt = c('City is\nwarmer\nthan reference'),
#   region = 'MW'
# )
# 
# annotate_df2 <- data.frame(
#   x = c(-5),
#   y = 'Detroit',
#   txt = c('City is\ncooler\nthan reference'),
#   region = 'MW'
# )
# 
# # range of medians
# ss <- temp_df %>%
#   group_by(city) %>%
#   summarize(
#     med_obs = median(tmean_obs),
#     med_noUHI = median(tmean_noUHI),
#     med_diff = median(tmean_obs - tmean_noUHI)
#   )
# 
# range(ss$med_diff)
# 
# plot_df_x <- temp_df %>% left_join(city2fips)
# 
# plot_df_x_agg <- plot_df_x %>%
#   group_by(city_key) %>%
#   summarize(
#     .groups = 'keep',
#     med = median(tmean_obs - tmean_noUHI)
#   )
# 
# plot_df_x <- plot_df_x %>% left_join(plot_df_x_agg)
# 
# p1 <- ggplot(plot_df_x) + 
#   annotate(geom = 'rect', xmin = Inf,xmax = 0,
#            ymin = -Inf, ymax = Inf, fill = 'grey85') +
#   geom_vline(xintercept = 0, color = 'black') +
#   geom_vline(xintercept = c(-5, -2.5), linetype = '44', color = 'grey',
#              alpha = 0.5, linewidth = 0.3) +
#   geom_vline(xintercept = c(5, 2.5), linetype = '44', color = 'white',
#              alpha = 0.5, linewidth = 0.3) +
#   geom_boxplot(aes(y = reorder(city, tmean_obs - tmean_noUHI),
#                    x = tmean_obs - tmean_noUHI,
#                    fill = med > 0), 
#                show.legend = F,
#                outlier.fill = NA,
#                outlier.shape = 21, linewidth = 0.3,
#                outlier.stroke = 0.2, outlier.size= 0.5)  +
#   scale_fill_manual(values = c(scales::muted('blue', l = 80, c= 100), 
#                                scales::muted('red', l = 80, c= 100))) +
#   facet_grid(region ~ ., scales = "free_y", space = 'free',
#              switch = 'y') +  
#   theme_classic() +
#   coord_cartesian(xlim = c(-5, 5)) +
#   labs(x = "Daily UHI Effect (°C)\n[City Temperature - Reference Temperature]",
#        y = "City (Region)") +
#   geom_label(data = annotate_df1, color = 'red',
#             aes(x = x, y = y, label = txt), size = 2,
#              hjust = 0, vjust = 1) +
#   geom_label(data = annotate_df2, color= 'blue',
#             aes(x = x, y = y, label = txt), size = 2,
#              hjust = 0, vjust = 1) +
# 
#   theme(axis.text.y = element_text(size = 6),
#         strip.background = element_blank(),
#         strip.text = element_text(face = 'bold'),
#         strip.placement = 'outside')
# 
# p1
# 
# dev.size()
# 
# ggsave(paste0('uhi', ".png"),
#        width  = 3.7,
#        height = 3.7,
#        dpi    = 600, scale = 1.2)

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

# library(patchwork)
# 
# layout <- c(
#   area(t = 1, l = 1, b = 3, r = 1),  # tall left plot
#   area(t = 1, l = 2, b = 1, r = 2),  # spacer above map
#   area(t = 2, l = 2, b = 2, r = 2),  # map centered vertically
#   area(t = 3, l = 2, b = 3, r = 2)   # spacer below map
# )
# 
# p1 + ggtitle("a.") +
#   plot_spacer() + 
#   p2 + 
#   plot_spacer() +
#   plot_layout(design = layout, widths = c(0.45, 0.6))


