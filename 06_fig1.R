library(patchwork)
library(readr)
library(tidyverse)
library(ggpubr)

load("session.RData")

city_totals_all <- read_csv("UHI_49cities_AN_with_95CI.csv")
head(city_totals_all)
all_city_keys <- unique(city_info$city_key)

kk = all_city_keys[1]

this_city_key = kk
cat(this_city_key, '\t')

this_info <- city_info %>% filter(city_key == this_city_key)
this_info

## *********************************
## *********************************

p0 <- ggplot(weekly_mortality_clean %>% 
               filter(StCoFIPS == this_info$fips5) %>%
               mutate(month = lubridate::month(week_end, 
                                               label = T)) %>%
               group_by(month) %>% 
               summarize(month_deaths = sum(deaths_num))) +
  theme_classic() +
  geom_col(aes(x = month, y = month_deaths), fill = 'lightgrey') + 
  geom_text(aes(x = month, y = month_deaths,
                 label = round(month_deaths*0.9)),
            size = 1.5) +
  xlab("") + 
  ylab('N') + 
  scale_x_discrete(labels = c("Jan", "", "Mar", "", "May", "", 
                            "July", "", "Sept", "", "Nov", "")) +
  #ggtitle('a. Deaths') +
  theme(axis.title = element_text(size = 10),
        title = element_text(size = 12))

ggsave(p0, filename = "img_fig1/deaths.png", 
       height = 1.71, width = 4, scale= 0.8, dpi = 600)

## *********************************
## *********************************

x1 <- erfs %>% filter(city_key == this_info$city_key) %>%
  mutate(AN_type = temp < mmt)
x1  

plot_df_test <- new_erfs_all %>% filter(city_key == this_info$city_key) %>%
  select(x, RR, RRlow, RRhigh, model)

plot_df_true = data.frame(
  x = x1$temp,
  RR = x1$rr,
  RRlow = x1$rr_lo,
  RRhigh = x1$rr_hi,
  model = 'original'
)

plot_df <- rbind(plot_df_true, plot_df_test)
cen <- plot_df_true$x[which.min(plot_df_true$RR)]

p2 <- ggplot(plot_df_true %>%
               mutate(linecol = x >= cen),
             aes(x = x, y = RR, 
                 ymin = RRlow, ymax = RRhigh)) +
  geom_hline(yintercept = 1, linetype = '11') +
  theme_classic() +
  geom_ribbon(aes(fill = linecol), 
              alpha = 0.15, show.legend = F) +
  
  geom_line(aes(color = linecol), show.legend = F) +
  scale_fill_manual(name = NULL, values = c('blue', 'red')) +
  scale_color_manual(name = NULL, values = c('blue', 'red')) +
  xlab(expression(Daily~Mean~Temperature~(degree*C))) + 
  # ggtitle('b. Exposure-response') +
  theme(legend.position = c(0.8, 0.8),
        axis.title = element_text(size = 10),
        axis.title.y = element_text(angle = 0, vjust = 0.5),
        title = element_text(size = 12))
p2

ggsave(p2, filename = "img_fig1/RR.png", 
       height = 3, width = 4, scale= 0.8, dpi = 600)
# facet_wrap(~model, ncol = 2)

## *********************************
## *********************************

temp_ts <- temp_df %>% 
  filter(city_key == this_info$city_key) %>% 
  select(date, tmean_obs, tmean_noUHI) %>%
  pivot_longer(cols = c('tmean_noUHI', 'tmean_obs')) %>%
  mutate(month = month(date),
         adj = ifelse(name == 'tmean_noUHI', -5.5, 0)) %>%
  mutate(name = factor(name, levels = c( 'tmean_obs', 'tmean_noUHI'),
                       ordered = T))

head(temp_ts)

p3 <- ggplot(temp_ts) +
  theme_classic2() +
  geom_line(aes(x = date, y = value + adj, 
                color = name),
            linewidth = 0.35) +
  scale_color_discrete(labels = c('tmean_noUHI'='Without UHI', 
                                  'tmean_obs'='Observed'),
                       name = NULL) +
  ylab(expression(Daily~Mean~Temperature~(degree*C))) +
  xlab("") +
  scale_x_date(date_labels = '%b') +
  theme(legend.position = c(0.5, 0.2),
        axis.title = element_text(size = 10),
        title = element_text(size = 12))

p3

ggsave(p3, filename = "img_fig1/ts.png", 
       height = 3, width = 4, scale= 0.8, dpi = 600)

p3 <- ggplot(temp_ts) +
  theme_classic2() +
  geom_density(aes(x = value, fill = name), 
               color = 'black',
               alpha = 0.5,
               position = 'identity') + 
  scale_fill_manual(values = c('pink', 'grey'),
                    name = NULL,
                    labels = c('no UHI', 'obs')) +
  xlab(expression(Daily~Mean~Temperature~(degree*C))) + 
  ggtitle('c. Temp. distribution') +
  theme(legend.position = c(0.5, 0.3),
        axis.title = element_text(size = 10),
        title = element_text(size = 12))

p3


## *********************************
## *********************************

##
AN_df <- city_totals_all %>%
  filter(city_key == this_info$city_key)

tot_deaths <- AN_df$total_deaths[1]
tot_temp_deaths <- AN_df$AN_med[1]

an_plot_df <- data.frame(t(AN_df))
names(an_plot_df) <- an_plot_df[1, ]
an_plot_df$var1 <- row.names(an_plot_df)

an_plot_df_piv <- an_plot_df %>%
  pivot_longer(cols = c(base, noUHI, diff))

# *********************************
# *********************************

xx <- an_plot_df_piv %>%
  rename(varX = var1) %>%
  filter(name %in% c('base', 'noUHI'),
         varX  %in% c('AN_med', 'AN_lb', 'AN_ub',
                      'hot_AN_med','hot_AN_lb', 'hot_AN_ub',
                      'cold_AN_med', 'cold_AN_lb', 'cold_AN_ub')) %>%
  mutate(value = as.numeric(value),
         var1 = gsub("_ub", "_med", gsub("_lb", "_med", varX)))

bounds <- xx %>% filter(!grepl("_med", varX)) %>%
  mutate(bound_type = ifelse(grepl("_lb", varX), 'lb', 'ub')) %>%
  select(-varX) %>%
  pivot_wider(names_from = bound_type,
              values_from = value)

AN_plot_1 <- ggplot(xx %>% filter(!grepl("_lb", varX),
                                  !grepl("_ub", varX))) + 
  theme_classic() +
  geom_hline(yintercept = 0) +
  geom_col(aes(x = varX, y = value / tot_deaths, fill = name),
           position = position_dodge2(0.3)) +
  geom_point(aes(x = varX, y = value / tot_deaths, group = name, fill = name),
             position = position_dodge2(0.9), shape = 15) +
  geom_errorbar(data = bounds,
                aes(x = var1, group = name,
                    ymin = lb / tot_deaths, ymax = ub / tot_deaths), 
                position = position_dodge2(0.3, padding = 0.5),
                linewidth = 0.25) +
  scale_fill_discrete(name = NULL, 
                      labels = c('Observed','Without UHI')) +
  scale_y_continuous(labels = scales::percent) + 
  scale_x_discrete(labels = c('Total', 
                              'Cold-related', 
                              'Heat-related')) + 
  xlab(NULL) + ylab("% of total mortality")+ 
  # ggtitle('d. Temp. attrib. mortality') +
  theme(legend.position = c(0.8, 0.9),
        axis.text = element_text(size = 9),
        title = element_text(size = 11.5))

AN_plot_1

ggsave(AN_plot_1, filename = "img_fig1/AN1.png", 
       height = 3, width = 4, scale= 0.8, dpi = 600)

# *********************************
# *********************************
xx <- an_plot_df_piv %>%
  rename(varX = var1) %>%
  filter(name %in% c('diff'),
         varX  %in% c('AN_med', 'AN_lb', 'AN_ub',
                      'hot_AN_med','hot_AN_lb', 'hot_AN_ub',
                      'cold_AN_med', 'cold_AN_lb', 'cold_AN_ub')) %>%
  mutate(value = as.numeric(value),
         var1 = gsub("_ub", "_med", gsub("_lb", "_med", varX)))

bounds <- xx %>% filter(!grepl("_med", varX)) %>%
  mutate(bound_type = ifelse(grepl("_lb", varX), 'lb', 'ub')) %>%
  select(-varX) %>%
  pivot_wider(names_from = bound_type,
              values_from = value)

AN_plot_2 <- ggplot(xx %>% filter(!grepl("_lb", varX),
                                  !grepl("_ub", varX))) + 
  theme_classic() +
  geom_hline(yintercept = 0) +
  geom_col(aes(x = varX, y = -value / tot_deaths, fill = name),
           position = position_dodge2(0.3)) +
  geom_point(aes(x = varX, y = -value / tot_deaths, group = name, fill = name),
             position = position_dodge2(0.9), shape = 15) +
  scale_fill_manual(name = NULL, 
                    labels = c('Difference\n(Without UHI - Observed)'),
                    values = 'lightgreen') +
  geom_errorbar(data = bounds,
                aes(x = var1, group = name,
                    ymin = -lb / tot_deaths, ymax = -ub / tot_deaths), 
                position = position_dodge2(0.3, padding = 0.5), width = 0.4,
                linewidth = 0.25) +
  scale_y_continuous(labels = scales::percent) + 
  scale_x_discrete(labels = c('Total', 'Cold-related', 'Heat-related')) +
  xlab(NULL) + ylab("%")+ 
  # ggtitle('e. no UHI & ΔTotal mortality') +
  theme(
        legend.position = c(0.6, 0.9),
        axis.title = element_text(size = 10),
        title = element_text(size = 11))

AN_plot_2

ggsave(AN_plot_2, filename = "img_fig1/AN2.png", 
       height = 2.2, width = 4, scale= 0.8, dpi = 600)


# *********************************
# *********************************
xx <- an_plot_df_piv %>%
  rename(varX = var1) %>%
  filter(name %in% c('diff'),
         varX  %in% c('AN_med', 'AN_lb', 'AN_ub',
                      'hot_AN_med','hot_AN_lb', 'hot_AN_ub',
                      'cold_AN_med', 'cold_AN_lb', 'cold_AN_ub')) %>%
  mutate(value = as.numeric(value),
         var1 = gsub("_ub", "_med", gsub("_lb", "_med", varX)))

bounds <- xx %>% filter(!grepl("_med", varX)) %>%
  mutate(bound_type = ifelse(grepl("_lb", varX), 'lb', 'ub')) %>%
  select(-varX) %>%
  pivot_wider(names_from = bound_type,
              values_from = value)

AN_plot_3 <- ggplot(xx %>% filter(!grepl("_lb", varX),
                                  !grepl("_ub", varX))) + 
  theme_classic() +
  geom_hline(yintercept = 0) +
  geom_col(aes(x = varX, y = -value / tot_temp_deaths, fill = name),
           position = position_dodge2(0.3)) +
  geom_point(aes(x = varX, y = -value / tot_temp_deaths, group = name, fill = name),
             position = position_dodge2(0.9), shape = 15) +
  scale_fill_manual(name = NULL, labels = c('Difference\n(Without UHI - Observed)'),
                    values = 'lavender') +
  geom_errorbar(data = bounds,
                aes(x = var1, group = name,
                    ymin = -lb / tot_temp_deaths, ymax = -ub / tot_temp_deaths), 
                position = position_dodge2(0.3, padding = 0.5), width = 0.4, 
                linewidth = 0.25) +
  scale_y_continuous(labels = scales::percent) + 
  scale_x_discrete(labels = c('Total', 'Cold-related', 'Heat-related')) +
  xlab(NULL) + ylab("%") + 
  # ggtitle('f. no UHI & ΔTemp. attrib. mortality') +
  theme(
    legend.position = c(0.6, 0.9),
    axis.title = element_text(size = 10),
    title = element_text(size = 11))

AN_plot_3

ggsave(AN_plot_3, filename = "img_fig1/AN3.png", 
       height = 2.2, width = 4, scale= 0.8, dpi = 600)

# *********************************
# *********************************

p0 + plot_spacer() + 
  p2 + plot_spacer() + 
  p3 + plot_spacer() +
  plot_spacer() + plot_spacer() + plot_spacer() +
  plot_spacer() + plot_spacer() + plot_spacer() +
  AN_plot_1 + plot_spacer() +
  AN_plot_2 + plot_spacer() + 
  AN_plot_3 + plot_spacer() +
  plot_layout(ncol = 6, nrow = 3, heights = c(0.45, 0.01, 0.45),
              widths = c(0.33, 0.05, 0.33, 0.05, 0.33, 0.03)) +
  plot_annotation(title = this_info$city)
  

  



# install.packages("magick")   # uncomment if needed
library(magick)

# settings
img_dir <- "img/"
out_pdf <- "combined_images.pdf"
dpi     <- 300                 # choose 300–600 for print quality

# collect PNGs (natural-ish order)
pngs <- list.files(img_dir, pattern = ".png", full.names = TRUE)
stopifnot(length(pngs) > 0)

# read, fix transparency, set density, and join into a single object
imgs <- image_read(pngs)
# imgs <- image_background(imgs, "white", flatten = TRUE)   # avoid black/transparent backgrounds
#imgs <- image_density(imgs, paste0(dpi, "x", dpi))        # set target print density

# write: one PDF page per image (page sizes derived from pixels & density)
image_write(image_join(imgs), path = out_pdf, format = "pdf")
