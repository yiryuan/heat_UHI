library(tidyverse)
library(ggpubr)

# =============================================================================
# /////////////////////////////////////////////////////////////////////////////
# =============================================================================

temp_df <- read_csv('daily_2022.csv')

head(temp_df)

ggplot(temp_df %>% pivot_longer(cols = c('tmean_obs', 'tmean_noUHI'))) +
  theme_classic2() +
  geom_histogram(aes(x = value, fill = name), 
                 position = position_dodge2(preserve = 'single')) + 
  facet_wrap(~city) + 
  theme(strip.background = element_blank())

# =============================================================================
# /////////////////////////////////////////////////////////////////////////////
# =============================================================================

erfs <- read_csv("erfs.csv")

ggplot(erfs) + theme_classic2() +
  coord_cartesian(ylim = c(0.8, 2.0)) +
  geom_hline(yintercept = 1, linetype = '41', color = 'grey') +
  geom_line(aes(x = temp, y = rr), color = 'blue') + 
  scale_y_continuous(transform = 'log2', breaks = seq(0.8, 2.0, 0.4)) +
  facet_wrap(~city) + 
  theme(strip.background = element_blank())


