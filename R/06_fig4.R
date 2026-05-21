load('outputs/session.RData')
library(tidyverse)

total_mort <- lapply(results_list, \(x) x$city_totals)
total_mort <- do.call(rbind, total_mort)

plot_df <- city_totals_all %>%
  filter(label == 'base') %>%
  mutate(city = reorder(city, -AN_med/(-1*total_deaths)),
         sig = AN_ub < 0 | AN_lb > 0) %>%
  select(city, region, city_key, hot_AN_med, cold_AN_med, total_deaths) %>%
  pivot_longer(cols = c(hot_AN_med, cold_AN_med))

dim(plot_df)
head(plot_df)

#
annotate_df <- data.frame(
  x = c(0.5, -0.5)/100,
  y = 'Minneapolis',
  txt = c('Additional\ndeaths', 'Avoided\ndeaths'),
  region = 'MW'
)

p1 <- ggplot(plot_df, aes(y = city, x = value, fill = name)) +
  geom_col(color = 'black') +
  facet_grid(region ~ ., scales = "free_y", space = 'free',
             switch = 'y') +  # <-- facet by region (one column, many rows)
  # scale_x_continuous(labels = scales::percent) +
  scale_fill_manual(name = 'Impact', values = c('lightblue', 'brown'),
                    labels = c('Cold AN', 'Heat AN')) +
  theme_classic() +
  labs(
    y    = NULL,
    x    = "Annual temperature-\nattributable deaths\n",
    title = 'a.'
  ) +
  theme(axis.text.y = element_text(size = 6),
        strip.background = element_blank(),
        strip.text = element_text(face = 'bold'),
        strip.placement = 'outside')

p2 <- ggplot(plot_df, aes(y = city, x = value/total_deaths, fill = name)) +
  geom_col(color = 'black') +
  facet_grid(region ~ ., scales = "free_y", space = 'free',
             switch = 'y') +  # <-- facet by region (one column, many rows)
  scale_x_continuous(labels = scales::percent) +
  scale_fill_manual(name = 'Impact', values = c('lightblue', 'brown'),
                    labels = c('Cold AN', 'Heat AN')) +
  theme_classic() +
  labs(
    y    = NULL,
    x    = "Annual temperature-\nattributable deaths\n(% of total mortality)",
    title = 'b.'
  ) +
  theme(axis.text.y = element_text(size = 6),
        strip.background = element_blank(),
        strip.text = element_text(face = 'bold'),
        strip.placement = 'outside')

library(patchwork)
# 
# p_bar1 + p_bar2

# ggsave("UHI_49cities.png",
#        plot   = p_bar3 + p_bar1 + p_bar2,
#        width  = 10,
#        height = 5.5,
#        dpi    = 600)

ggsave("outputs/fig4.png",
       plot   = p1 + p2 + plot_layout(guides = 'collect'),
       width  = 10 / 3 * 2,
       height = 5.5,
       dpi    = 600)
