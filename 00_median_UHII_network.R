network_size_df <- read.csv("median_uhii_by_buffer.csv", header = T)

head(network_size_df)

lab_df <- subset(network_size_df, buffer == 50)
head(lab_df)

library(tidyverse)
library(ggpubr)
library(ggrepel)

ggplot(network_size_df) + theme_classic2() +
  geom_hline(yintercept = 0, linetype = 'dotted') +
  geom_line(aes(x = factor(buffer), y = uhii, group = GHSL_ID)) + 
  geom_point(aes(x = factor(buffer), y = uhii, group = GHSL_ID),
             shape = 21, color = 'black', fill = 'white') + 
  geom_text_repel(data = lab_df, 
                  mapping = aes(x = 3, y = uhii, label = City),max.overlaps = 3, 
                  size = 2,nudge_x = 1, color = 'red') + 
  scale_x_discrete(name = 'Buffer size (km)', labels = c(10, 30, 50)) +
  facet_wrap(~Region) +
  theme(strip.text= element_text(face = 'bold'),
        strip.background = element_blank()) + 
  ylab("Median Daily UHI Intensity (°C)")

ggsave("figs2.png", width = 7, height = 5.7, dpi = 400)
