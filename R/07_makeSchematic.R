library(patchwork)
library(readr)
library(tidyverse)
library(ggpubr)

load("outputs/session.RData")

city_totals_all <- read_csv("outputs/UHI_49cities_AN_with_95CI.csv")
head(city_totals_all)
all_city_keys <- unique(city_info$city_key)

# Choose Atlanta
kk = all_city_keys[2]
  
this_city_key = kk
cat(this_city_key, '\t')

this_info <- city_info %>% filter(city_key == this_city_key)
this_info

## *********************************
## *********************************

p3 <- ggplot(temp_df %>% 
               filter(city_key == this_info$city_key,
                      month(date) %in% c(5, 6, 7, 8, 9)) %>% 
               pivot_longer(cols = c('urban_max_temp', 'reference_max_temp'))) +
  geom_line(aes(x = date, y = value, color = name)) +
  theme_classic() +
  scale_color_discrete(name = NULL,
                    labels = c('No UHI', 'Observed')) +
  ylab(expression(Daily~Max~Temperature~(degree*C))) +
  xlab(NULL) +
  theme(legend.position = c(0.55, 0.3),
        legend.background = element_blank(),
        text = element_text(size = 8))

ggsave(plot = p3, 
       filename = paste0("outputs/schematic/","A", ".png"),
       width = 3, height = 2)

## *********************************
## *********************************

p0 <- ggplot(weekly_mortality_clean %>% 
               filter(StCoFIPS == this_info$fips5) %>%
               mutate(month = lubridate::month(week_end)) %>%
               group_by(month) %>% 
               summarize(month_deaths = sum(deaths_num))) +
  theme_classic() +
  geom_col(aes(x = factor(month), y = month_deaths), fill = 'lightgrey') + 
  # geom_text(aes(x = factor(month), y = month_deaths, 
  #                label = round(month_deaths*0.9)), 
  #           size = 1.5) + 
  xlab('Month') + ylab('N Monthly deaths') +
  theme(        text = element_text(size = 8))

ggsave(plot = p0, 
       filename = paste0("outputs/schematic/","B", ".png"),
       width = 3, height = 2)

## *********************************
## *********************************

x1 <- erfs %>% filter(city_key == this_info$city_key) %>%
  mutate(AN_type = temp < mmt)
x1  

plot_df_test <- new_erfs_all %>% 
  filter(city_key == this_info$city_key) %>%
  select(x, RR, RRlow, RRhigh, model)

plot_df_true = data.frame(
  x = x1$temp,
  RR = x1$rr,
  RRlow = x1$rr_lo,
  RRhigh = x1$rr_hi,
  model = 'original'
)

plot_df <- rbind(plot_df_true, plot_df_test)

p2 <- ggplot(plot_df,
             aes(x = x, y = RR, ymin = RRlow, ymax = RRhigh)) +
  geom_hline(yintercept = 1, linetype = '11') +
  theme_classic() +
  geom_ribbon(aes(fill = model), alpha = 0.2, show.legend = T) +
  
  geom_line(aes(color = model), show.legend = F) +
  scale_fill_discrete(name = NULL) +
  scale_color_discrete(name = NULL) +
  xlab(expression(Daily~Mean~Temperature~(degree*C))) + 
  theme(legend.position = c(0.8, 0.8),
        text = element_text(size = 8))

ggsave(plot = p2, 
       filename = paste0("outputs/schematic/","C", ".png"),
       width = 3, height = 2)


# facet_wrap(~model, ncol = 2)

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
  scale_fill_discrete(name = NULL, labels = c('obs','no UHI')) +
  scale_y_continuous(labels = scales::percent) + 
  scale_x_discrete(labels = c('Total', 'Cold-related', 'Heat-related')) + 
  xlab(NULL) + ylab("% of total mortality")+ 
  theme(legend.position = 'bottom',
        text = element_text(size = 8))

ggsave(plot = AN_plot_1, 
       filename = paste0("outputs/schematic/","D", ".png"),
       width = 3, height = 2)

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
  scale_fill_manual(name = NULL, labels = c('difference\n(no UHI - obs)'),
                    values = 'lightgreen') +
  geom_errorbar(data = bounds,
                aes(x = var1, group = name,
                    ymin = -lb / tot_deaths, ymax = -ub / tot_deaths), 
                position = position_dodge2(0.3, padding = 0.5), width = 0.4,
                linewidth = 0.25) +
  scale_y_continuous(labels = scales::percent) + 
  scale_x_discrete(labels = c('Total', 'Cold-related', 'Heat-related')) +
  xlab(NULL) + ylab("% of total mortality")+
  theme(legend.position = 'bottom',
        text = element_text(size = 8))

ggsave(plot = AN_plot_2, 
       filename = paste0("outputs/schematic/","E", ".png"),
       width = 3, height = 2)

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
  scale_fill_manual(name = NULL, labels = c('difference\n(no UHI - obs)'),
                    values = 'lavender') +
  geom_errorbar(data = bounds,
                aes(x = var1, group = name,
                    ymin = -lb / tot_temp_deaths, ymax = -ub / tot_temp_deaths), 
                position = position_dodge2(0.3, padding = 0.5), width = 0.4, 
                linewidth = 0.25) +
  scale_y_continuous(labels = scales::percent) + 
  scale_x_discrete(labels = c('Total', 'Cold-related', 'Heat-related')) +
  xlab(NULL) + ylab("% of temp. attrib. mortality") +
  theme(legend.position = 'bottom',
        text = element_text(size = 8))

ggsave(plot = AN_plot_3, 
       filename = paste0("outputs/schematic/","F", ".png"),
       width = 3, height = 2)


  
