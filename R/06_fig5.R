library(tidyverse)
library(patchwork)
# ---- Bar chart: net UHI‑attributable deaths with 95% CI --------------------
load("outputs/session.RData")
city_totals_all <- read_csv("outputs/UHI_49cities_AN_with_95CI.csv")

plot_df <- city_totals_all %>%
  filter(label == 'diff') %>%
  mutate(city = reorder(city, -AN_med/(-1*total_deaths)),
         sig = AN_ub < 0 | AN_lb > 0)

dim(plot_df)

#
annotate_df <- data.frame(
  x = c(0.5, -0.5)/100,
  y = 'Minneapolis',
  txt = c('Additional\ndeaths', 'Avoided\ndeaths'),
  region = 'MW'
)

p_bar1 <- ggplot(plot_df,aes(y = city, x = -AN_med/total_deaths)) +
  annotate(geom = 'rect', xmin = Inf,xmax = 0,
           ymin = -Inf, ymax = Inf, fill = 'grey85') +
  geom_vline(xintercept = 0, linetype = '11') +
  geom_vline(xintercept = c(-7.5, -5, -2.5)/1000, linetype = '44', color = 'grey',
             alpha = 0.5, linewidth = 0.2) +
  geom_vline(xintercept = c(2.5, 5, 7.5, 10)/1000, linetype = '44', color = 'white',
             alpha = 0.5, linewidth = 0.4) +
  geom_errorbar(aes(xmin = -AN_lb/total_deaths, xmax = -AN_ub/total_deaths), 
                width = 0.3,
                linewidth = 0.25) +
  geom_point(shape = 23, size =1.5, color = 'black',
             aes(fill = sig), show.legend = F) +
  scale_fill_manual(values = c('white', 'purple')) +
  # mean as a dot
  # geom_point(aes(y = net_total_mean),
  #            colour = "black",
  #            size   = 1.8) +
  facet_grid(region ~ ., scales = "free_y", space = 'free',
             switch = 'y') +  # <-- facet by region (one column, many rows)
  scale_x_continuous(labels = scales::percent) +
  theme_classic() +
  labs(
    y    = NULL,
    x    = "% Change in annual deaths following\nremoval of Urban Heat Island"
  ) +
  geom_label(data = annotate_df,
             aes(x = x, y = y, label = txt), size = 3,
             color = 'grey20', hjust = 0.1, vjust = 1) +
  theme(axis.text.y = element_text(size = 6),
        strip.background = element_blank(),
        strip.text = element_text(face = 'bold'),
        strip.placement = 'outside')

print(p_bar1)

# ---- Bar chart: net UHI‑attributable deaths with 95% CI --------------------

dim(plot_df)

#
annotate_df <- data.frame(
  x = c(-50, 80),
  y = 'St. Louis',
  txt = c('Avoided\ndeaths', 'Additional\ndeaths'),
  region = 'MW'
)

p_bar2 <- ggplot(plot_df,aes(y = city, x = -AN_med)) +
  geom_vline(xintercept = 0, linetype = '11') +
  geom_vline(xintercept = c(-5, 5, 10)/1000, linetype = '44', color = 'grey',
             alpha = 0.5) +
  geom_errorbar(aes(xmin = -AN_lb, xmax = -AN_ub), 
                width = 0.3,
                linewidth = 0.25) +
  geom_point(shape = 23, size =1.5, color = 'black',
             aes(fill = sig), show.legend = F) +
  scale_fill_manual(values = c('white', 'purple')) +
  # mean as a dot
  # geom_point(aes(y = net_total_mean),
  #            colour = "black",
  #            size   = 1.8) +
  facet_grid(region ~ ., scales = "free_y", space = 'free',
             switch = 'y') +  # <-- facet by region (one column, many rows)
  #scale_x_continuous(breaks = c(-600, -300, 0, 300, 600)) +
  theme_classic() +
  labs(
    y    = NULL,
    x    = "Change in annual deaths following\nremoval of Urban Heat Island"
  ) +
  #coord_cartesian(xlim = c(-50, 150)) +
  geom_text(data = annotate_df,
            aes(x = x, y = y, label = txt), size = 3,
            color = 'grey', hjust = 0.1, vjust = 1) +
  theme(axis.text.y = element_text(size = 6),
        strip.background = element_blank(),
        strip.text = element_text(face = 'bold'),
        strip.placement = 'outside')

print(p_bar2)

# ---- Bar chart: net UHI‑attributable deaths with 95% CI --------------------

# so you need a new denom
total_temp_deaths <- city_totals_all %>%
  filter(label == 'base') %>%
  select(fips5, city_key, AN_med) %>%
  rename(total_temp_deaths = AN_med)

total_temp_deaths

dim(total_temp_deaths)
unique(total_temp_deaths$fips5)
unique(plot_df$fips5)
total_temp_deaths$fips5 == plot_df$fips5

head(plot_df)

plot_df2 <- dplyr::left_join(plot_df, total_temp_deaths)

plot_df2$total_temp_deaths

dim(plot_df)
dim(plot_df2)

head(plot_df2)

total_temp_deaths

dim(plot_df2)

annotate_df <- data.frame(
  x = c(10, -15)/100,
  y = 'Minneapolis',
  txt = c('Additional\ndeaths', 'Avoided\ndeaths'),
  region = 'MW'
)

head(plot_df)

-plot_df2$AN_med/plot_df2$total_temp_deaths

# ggplot(plot_df2, aes(y = city, x = -AN_med/total_temp_deaths)) +
#   geom_vline(xintercept = 0, linetype = '11') +
#   geom_errorbar(aes(xmin = -AN_lb/total_temp_deaths, xmax = -AN_ub/total_temp_deaths), 
#                 width = 0.3,
#                 linewidth = 0.25) + 
#   geom_point(shape = 23, size =1.5, color = 'black',
#              aes(fill = sig), show.legend = F) +
#   scale_fill_manual(values = c('white', 'purple'))


p_bar3 <- ggplot(plot_df2,aes(y = city, x = -AN_med/total_temp_deaths)) +
  annotate(geom = 'rect', xmin = Inf,xmax = 0,
           ymin = -Inf, ymax = Inf, fill = 'grey85') +
  geom_vline(xintercept = 0, linetype = '11') +
  geom_vline(xintercept = c(-15, -10, -5)/100, linetype = '44', color = 'grey',
             alpha = 0.5, linewidth = 0.2) +
  geom_vline(xintercept = c(5, 10, 15, 20, 25, 30)/100, linetype = '44', color = 'white',
             alpha = 0.5, linewidth = 0.4) +
  geom_errorbar(aes(xmin = -AN_lb/total_temp_deaths, xmax = -AN_ub/total_temp_deaths), 
                width = 0.3,
                linewidth = 0.25) +
  geom_point(shape = 23, size =1.5, color = 'black',
             aes(fill = sig), show.legend = F) +
  scale_fill_manual(values = c('white', 'purple')) +
  # mean as a dot
  # geom_point(aes(y = net_total_mean),
  #            colour = "black",
  #            size   = 1.8) +
  facet_grid(region ~ ., scales = "free_y", space = 'free',
             switch = 'y') +  # <-- facet by region (one column, many rows)
  scale_x_continuous(labels = scales::percent) +
  theme_classic() +
  labs(
    y    = NULL,
    x    = "% Change in annual deaths following\nremoval of Urban Heat Island"
  ) +
  geom_label(data = annotate_df,
             aes(x = x, y = y, label = txt), size = 3,
             color = 'grey20', hjust = 0.1, vjust = 1) +
  theme(axis.text.y = element_text(size = 6),
        strip.background = element_blank(),
        strip.text = element_text(face = 'bold'),
        strip.placement = 'outside')

print(p_bar3)





# 
library(patchwork)
# 
# p_bar1 + p_bar2

# ggsave("UHI_49cities.png",
#        plot   = p_bar3 + p_bar1 + p_bar2,
#        width  = 10,
#        height = 5.5,
#        dpi    = 600)

# ggsave("UHI_49cities_a.png",
#        plot   = p_bar3 + 
#          xlab("% Change in AN following\nremoval of UHI as a function of\ntemperature-attributable mortality") +
#          theme(axis.title.x = element_text(size = 10)),
#        width  = 10 / 3,
#        height = 5.5,
#        dpi    = 600)
# 
# ggsave("UHI_49cities_b.png",
#        plot   = p_bar1 + 
#          xlab("% Change in AN following\nremoval of UHI as a function of\ntotal mortality") +
#          theme(axis.title.x = element_text(size = 10)),
#        width  = 10 / 3,
#        height = 5.5,
#        dpi    = 600)


x1 <- p_bar3 + 
  xlab("% Change in AN following\nremoval of UHI as a function of\ntemperature-attributable mortality") +
  theme(axis.title.x = element_text(size = 10)) + 
  ggtitle("a.")

x2 <- p_bar1 + 
  xlab("% Change in AN following\nremoval of UHI as a function of\ntotal mortality") +
  theme(axis.title.x = element_text(size = 10)) + 
  ggtitle("b.")


x1 + x2

ggsave("outputs/fig5.png",
       plot   = x1 + x2,
       width  = 10 / 3 * 2,
       height = 5.5,
       dpi    = 600)


## ----------------------------------------------------------------------------

##
# AN_df <- city_totals_all %>%
#   filter(label == 'diff') %>%
#   select(-AN_med, -AN_lb, -AN_ub, 
#          -cold_AN_ub, -cold_AN_med, -cold_AN_lb) %>%
#   mutate(city = reorder(city, -hot_AN_ub/(-1*total_deaths)),
#          sig = hot_AN_ub < 0 | hot_AN_lb > 0)
# 
# 
# ggplot(AN_df,aes(y = city, x = -hot_AN_med)) +
#   geom_vline(xintercept = 0, linetype = '11') +
#   geom_vline(xintercept = c(-25, -50, -75), linetype = '14') +
#   geom_errorbar(aes(xmin = -hot_AN_lb, xmax = -hot_AN_ub), 
#                 width = 0.3,
#                 linewidth = 0.25) +
#   geom_point(shape = 23, size =1.5, color = 'black',
#              aes(fill = sig), show.legend = F) +
#   scale_fill_manual(values = c('white', 'purple')) +
#   facet_grid(region ~ ., scales = "free_y", space = 'free',
#              switch = 'y') +  
#   theme_classic() +
#   labs(
#     y    = NULL,
#     x    = "Change in annual *heat-related* deaths following\nremoval of Urban Heat Island"
#   ) +
#   theme(axis.text.y = element_text(size = 6),
#         strip.background = element_blank(),
#         strip.text = element_text(face = 'bold'),
#         strip.placement = 'outside')
# 
# ggsave("UHI_49cities_hot.png",
#        width  = 5,
#        height = 5.5,
#        dpi    = 600)
