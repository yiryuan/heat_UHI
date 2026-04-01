library(ggplot2)
library(tidyverse)

load("session.RData")

annotate_df1 <- data.frame(
  y = c(5),
  x = 'St. Louis',
  txt = c('City is\nwarmer\nthan reference'),
  region = 'MW'
)

annotate_df2 <- data.frame(
  y = c(-1.75),
  x = 'St. Louis',
  txt = c('City is\ncooler\nthan reference'),
  region = 'MW'
)

# range of medians
ss <- temp_df %>%
  group_by(city) %>%
  summarize(
    med_obs = median(tmean_obs),
    med_noUHI = median(tmean_noUHI),
    med_diff = median(tmean_obs - tmean_noUHI)
  )

range(ss$med_diff)

plot_df_x <- temp_df %>% left_join(city2fips)

plot_df_x_agg <- plot_df_x %>%
  group_by(city_key, region, city) %>%
  summarize(
    .groups = 'keep',
    med = median(tmean_obs - tmean_noUHI),
    q25 = quantile(tmean_obs - tmean_noUHI, 0.25),
    q75 = quantile(tmean_obs - tmean_noUHI, 0.75),
    tt = wilcox.test(tmean_obs - tmean_noUHI)$p.value,
    pstar = ifelse(tt < 0.05, "*", "")
  )

# plot_df_x_agg
# 
# plot_df_x <- plot_df_x %>% left_join(plot_df_x_agg)
# 
# p1 <- ggplot(plot_df_x) + 
#   annotate(geom = 'rect', ymin = Inf, ymax = 0,
#            xmin = -Inf, xmax = Inf, fill = 'grey85') +
#   geom_hline(yintercept = 0, color = 'black') +
#   geom_hline(yintercept = c(-5, -2.5), linetype = '44', color = 'grey',
#              alpha = 0.5, linewidth = 0.3) +
#   geom_hline(yintercept = c(5, 2.5), linetype = '44', color = 'white',
#              alpha = 0.5, linewidth = 0.3) +
#   geom_boxplot(aes(x = reorder(city, tmean_obs - tmean_noUHI),
#                    y = tmean_obs - tmean_noUHI,
#                    fill = med > 0), 
#                show.legend = F,
#                outlier.fill = NA,
#                outlier.shape = 21, linewidth = 0.3,
#                outlier.stroke = 0.2, outlier.size= 0.5)  +
#   geom_text(aes(x = reorder(city, tmean_obs - tmean_noUHI),
#                    y = med + 2, 
#                  label = ifelse(tt < 0.05, "*", "")))  +
#   scale_fill_manual(values = c(scales::muted('blue', l = 80, c= 100), 
#                                scales::muted('red', l = 80, c= 100))) +
#   facet_grid(~ region, scales = "free_x", space = 'free',
#              switch = 'x') +  
#   theme_classic() +
#   coord_cartesian(ylim = c(-5, 5)) +
#   labs(y = "Daily UHI Effect (°C)\n[City - Reference]",
#        x = "City (Region)") +
#   geom_label(data = annotate_df1, color = 'red',
#              aes(x = x, y = y, label = txt), size = 2,
#              hjust = 0, vjust = 1) +
#   geom_label(data = annotate_df2, color= 'blue',
#              aes(x = x, y = y, label = txt), size = 2,
#              hjust = 0, vjust = 1) +
#   theme(axis.text.x = element_text(size = 6, angle = 90),
#         axis.title.y = element_text(angle = 0, vjust = 0.5),
#         strip.background = element_blank(),
#         strip.text = element_text(face = 'bold'),
#         strip.placement = 'outside')
# 
# p1
# 
# ggsave(paste0('uhi', ".png"),
#        width  = 7,
#        height = 3,
#        dpi    = 600, scale = 1.2)


# Table

xx <- plot_df_x_agg %>% 
  mutate(range_str = paste0("(", sprintf(q25, fmt = "%1.2f"), ", ", 
                            sprintf(q75, fmt = "%1.2f"), ")"),
         med_str = sprintf("%1.2f", med)) %>%
  ungroup() %>%
  select(
  region, city, med_str, range_str, pstar) %>%
  arrange(region, city)

write.table(xx, "tb1.csv", sep = "|", quote = F, row.names = F)

#################################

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
    season, region, city, med_str, range_str, pstar) %>%
  arrange(region, city)

write.table(xx_season, "tb1_season.csv", sep = "|", quote = F, row.names = F)
