library(patchwork)

all_city_keys <- unique(city_info$city_key)

for(kk in all_city_keys) {
  this_city_key = kk
  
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
  p0 <-get_p0()
  
  ##
  get_p2 <- function() {
    x1 <- erfs %>% filter(city_key == this_info$city_key) %>%
                   mutate(AN_type = temp < mmt)
    x1  
    
    plot_df_test <- new_erfs_all %>% filter(city_key == this_info$city_key) %>%
      select(x, RR, RRlow, RRhigh, model)
    
    # theme_classic2() +
      # coord_cartesian(ylim = c(0.8, 2.0)) +
      # geom_hline(yintercept = 1, linetype = '41', color = 'grey') +
      # geom_ribbon(aes(x = temp, ymin = rr_lo, ymax = rr_hi),
      #             fill = 'grey75', color = NA, alpha = 0.5) +
      # geom_line(aes(x = temp, y = rr, color = AN_type), show.legend = F) + 
      # scale_color_manual(values = c('red', 'blue')) +
      # #geom_point(aes(x = temp, y = rr, color = AN_type), size = 0.25) + 
      # geom_point(aes(x = mmt, y = 1), color = 'grey', size = 3, shape = 21,
      #            fill = 'black') + 
      # scale_y_continuous(transform = 'log2', breaks = seq(0.8, 2.0, 0.4)) +
      # theme(strip.background = element_blank()) +
      # ylab("Relative Risk") + 
      # xlab("Daily Mean Temperature (degC)")
    
    plot_df_true = data.frame(
      x = x1$temp,
      RR = x1$rr,
      RRlow = x1$rr_lo,
      RRhigh = x1$rr_hi,
      model = 'original'
    )
  
  
  
    plot_df <- rbind(plot_df_true, plot_df_test)
  
    p1 <- ggplot(plot_df,
                 aes(x = x, y = RR, ymin = RRlow, ymax = RRhigh)) +
      geom_hline(yintercept = 1, linetype = '11') +
      theme_classic() +
      geom_ribbon(aes(fill = model), alpha = 0.2, show.legend = T) +
      geom_line(aes(color = model), show.legend = F)
      # facet_wrap(~model, ncol = 2)
    
    p1
    
  }
  
  p2 <- get_p2()
  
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
  p3 <- get_p3()
  
  ##
  AN_df <- city_totals_all %>%
    filter(city_key == this_info$city_key)
  
  tot_deaths <- AN_df$total_deaths[1]
  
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
    scale_y_continuous(labels = scales::percent)
  
  ##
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
    geom_errorbar(data = bounds,
                  aes(x = var1, group = name,
                      ymin = -lb / tot_deaths, ymax = -ub / tot_deaths), 
                  position = position_dodge2(0.3, padding = 0.5),
                  linewidth = 0.25) +
    scale_y_continuous(labels = scales::percent)
  
  
  (p0 + p2 +  p3) /
    (AN_plot_1 + AN_plot_2) + plot_annotation(title = this_info$city)
  
  ggsave(paste0("img/", kk, ".png"),
         width = 10.8, height = 6.35)

}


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
