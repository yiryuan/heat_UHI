this_city_key = 'los angeles'

this_info <- city_info %>% filter(city_key == this_city_key)
this_info

get_p0 <- function() {
  ggplot(weekly_mortality_clean %>% 
           filter(StCoFIPS == this_info$fips5) %>%
           mutate(month = lubridate::month(week_end)) %>%
           group_by(month) %>% 
           summarize(month_deaths = sum(deaths_num))) +
    theme_classic() +
    geom_col(aes(x = factor(month), y = month_deaths), fill = 'lightgrey') + 
    geom_text(aes(x = factor(month), y = month_deaths, label = round(month_deaths*0.9)), 
              size = 2) + 
    xlab('Month') + ylab('N Monthly deaths') + 
    theme(strip.background = element_blank())
}

##
get_p0()

##
get_p2 <- function() {
  ggplot(erfs %>% filter(city_key == this_info$city_key) %>%
                 mutate(AN_type = temp < mmt)) + 
    theme_classic2() +
    coord_cartesian(ylim = c(0.8, 2.0)) +
    geom_hline(yintercept = 1, linetype = '41', color = 'grey') +
    geom_ribbon(aes(x = temp, ymin = rr_lo, ymax = rr_hi),
                fill = 'grey75', color = NA, alpha = 0.5) +
    geom_line(aes(x = temp, y = rr, color = AN_type), show.legend = F) + 
    scale_color_manual(values = c('red', 'blue')) +
    #geom_point(aes(x = temp, y = rr, color = AN_type), size = 0.25) + 
    geom_point(aes(x = mmt, y = 1), color = 'grey', size = .5, shape = 21,
               fill = 'black') + 
    scale_y_continuous(transform = 'log2', breaks = seq(0.8, 2.0, 0.4)) +
    theme(strip.background = element_blank()) +
    ylab("Relative Risk") + 
    xlab("Daily Mean Temperature (degC)")
}

get_p2()

##
get_p3 <- function() {
  ggplot(temp_df %>% 
               filter(city_key == this_info$city_key) %>% 
               pivot_longer(cols = c('tmean_obs', 'tmean_noUHI'))) +
  theme_classic2() +
  geom_density(aes(x = value, fill = name), 
                 color = 'black',
                 alpha = 0.5,
                 position = 'identity') + 
 
  theme(strip.background = element_blank()) +
  scale_fill_manual(values = c('pink', 'grey'),
                    name = 'Model type') +
  xlab("Daily Mean Temperature (degC)") 
}
get_p3()

##
AN_df <- city_totals_all %>%
  filter(city_key == this_info$city_key)

an_plot_df <- data.frame(t(AN_df))
names(an_plot_df) <- an_plot_df[1, ]
an_plot_df$var1 <- row.names(an_plot_df)
an_plot_df_piv <- an_plot_df %>%
  pivot_longer(cols = c(base, noUHI, diff))
an_plot_df_piv

# hot
xx <- an_plot_df_piv %>%
  rename(varX = var1) %>%
  filter(name %in% c('base', 'noUHI'),
         varX  %in% c('AN_med', 'AN_lb', 'AN_ub',
                      'hot_AN_med','hot_AN_lb', 'hot_AN_ub',
                      'cold_AN_med', 'cold_AN_lb', 'cold_AN_ub')) %>%
  mutate(value = as.numeric(value),
         var1 = gsub("_ub", "_med", gsub("_lb", "_med", varX)))

xx  

p1a <- ggplot(xx) +
  theme_classic2() +
  geom_col(aes(x = var1, y = value,
               group = name,
               alpha = name,
               fill = var1),
           position = 'dodge',
           color = 'white',
           show.legend = T) +
  geom_errorbar(aes(x = var1, ymin = value,
               group = name,
               alpha = name),
           position = 'dodge',
           color = 'grey',
           show.legend = F) +
  scale_fill_manual(values = c('grey', 'blue', 'red')) +
  scale_x_discrete(labels = c(
    'AN_med' = 'AN full year',
    'cold_AN_med' = 'AN Cold-related',
    'hot_AN_med' = 'AN Hot-related'
  )) +
  xlab(NULL) + ylab("Annual AN") +
  scale_alpha_manual(values = c(0.25, 0.75)) 

p1a
  

p1 <- ggplot(full_AN_df) +
  theme_classic2() +
  geom_col(aes(x = paste0(type,"\n",obs_type) , y = AN, fill = obs_type)) + 
  geom_text(aes(x = paste0(type,"\n",obs_type) , y = abs(AN * 0.9), 
                label = round(AN)), size = 3) +
  facet_wrap(~city, scales = 'free_y') + xlab(NULL) + 
  ylab('N attributable\nannual deaths') + 
  theme(strip.background = element_blank())

p0 / p3 / p2 / p1