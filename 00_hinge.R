# validation script
library(tidyverse)
library(patchwork)
library(dlnm)
library(splines)


# first use percentiles:
x_ecdf <- ecdf(chicagoNMMAPS$temp)
chicagoNMMAPS$pct <- x_ecdf(chicagoNMMAPS$temp)
summary(chicagoNMMAPS$pct)
# now, why are some of these not 0

# cb1.temp <- crossbasis(chicagoNMMAPS$temp, lag=3, 
#                        argvar=list(df=3, knots = c(-10, 10, 25)),
#                        arglag=list(fun="ns"))



cb <- crossbasis(chicagoNMMAPS$pct, lag=3, 
                       argvar=list(df=3, knots = c(10, 50, 90)/100),
                       arglag=list(fun="ns"))

cb_mat <- as.data.frame(as.matrix(cb))

names(cb_mat) <- paste0("cb",names(cb_mat))

chicagoNMMAPS_base <- cbind(chicagoNMMAPS, cb_mat)

formula_str = paste('death ~  ns(time, 7*14) + dow +',
                    paste(names(cb_mat), collapse = " + "))

f1 <- as.formula(formula_str)
f1

model1 <- glm(f1, family = quasipoisson(), data = chicagoNMMAPS_base) 

# lets look at the timeseries
ci.level = 0.95
z <- qnorm(1 - (1 - ci.level)/2)

pred_base <- predict(object = model1, 
                     newdata = chicagoNMMAPS_base, 
                     se.fit = T)

base_est <- exp(pred_base$fit)
base_ub <- exp(pred_base$fit + z * pred_base$se.fit)
base_lb <- exp(pred_base$fit - z * pred_base$se.fit)
base_df <- data.frame(base_est, base_ub, base_lb)

head(base_df)

##
cp <- crosspred(cb, model1, by = 0.01)

xcen <- cp$predvar[which.min(cp$allRRfit)]
xcen

cp <- crosspred(cb, model1, cen = xcen, by = 0.01)

plot(cp, 'overall')

df <- data.frame(
  RR = cp$allRRfit,
  RRlb = cp$allRRlow,
  RRub = cp$allRRhigh,
  mmt = xcen,
  temp = cp$predvar,
  pct = x_ecdf(cp$predvar)
)

head(df)
tail(df)

##
cr <- crossreduce(cb, model1, cen = xcen, by = 0.01)

x_values = chicagoNMMAPS$temp
x_values = x_ecdf(chicagoNMMAPS$temp)
range(x_values)

x_fun = 'ns'

x_knots = c(-10, 10, 25)

x_knots = c(10, 50, 90)/100
x_df = 3

orig_range = range(x_values)
orig_range

# get a recentered basis
origbasis <- onebasis(x = x_values, fun = x_fun, 
                      knots = x_knots,
                      df = x_df, intercept = FALSE,
                      Boundary.knots = orig_range)

basiscen <- onebasis(x = xcen, fun = x_fun, 
                     knots = x_knots,
                     df = x_df, intercept = FALSE,
                     Boundary.knots = orig_range)

newbasis <- scale(origbasis, center = basiscen, scale = FALSE)

## check that all AF are positive so you know its been recentered
newcoef <- cr$coefficients
newcoef
af_test <- (1 - exp(-newbasis %*% newcoef))
summary(af_test)

## ok now apply that af timeseries you passed in
an <- af_test * chicagoNMMAPS$death

## ok now summarize the deaths at specific temperature bins
chicagoNMMAPS$an <- an

chicagoNMMAPS$death_non_an <- chicagoNMMAPS$death - chicagoNMMAPS$an

range(chicagoNMMAPS$temp)

##
chicagoNMMAPS$temp_fct <- cut(chicagoNMMAPS$temp, breaks = seq(-28, 34, by = 2))

##
chicagoNMMAPS$temp_fct <- cut(x_ecdf(chicagoNMMAPS$temp), breaks = (0:10)/10,
                              include.lowest = T)
chicagoNMMAPS$temp_fct 

##
chicagoNMMAPS$temp_fct_lbl <- as.numeric(as.character(cut(chicagoNMMAPS$temp, 
                                                          breaks = seq(-28, 34, by = 2),
                              labels = seq(-27, 33, by = 2))))

chicagoNMMAPS$temp_fct_lbl <- as.numeric(as.character(cut(x_ecdf(chicagoNMMAPS$temp), 
                                                          breaks = (0:10)/10,
                                                          labels = seq(5, 95, by = 10)/100,
                                                          include.lowest = T)))

levels(chicagoNMMAPS$temp_fct)

summary_tab <- chicagoNMMAPS %>%
  group_by(temp_fct, temp_fct_lbl) %>%
  summarize(
    .groups = 'keep',
    n_temp_days = n(),
    n_deaths = sum(death),
    n_an = sum(an)
  )

summary_tab

library(ggpubr)
library(patchwork)

p1  <- ggplot(df) + theme_classic2() +
  coord_cartesian(xlim = range(x_values)) +
  geom_hline(yintercept = 1, linetype = '11') +
  geom_ribbon(aes(x = temp, ymax = RRub, ymin = RRlb), fill = 'grey75',
              alpha = 0.5) + 
  geom_line(aes(x = temp, y = RR)) + 
  scale_x_continuous() +
  geom_vline(xintercept = xcen, color = 'red', linetype = 'dashed') +
  labs(x = 'Temperature', y = 'Relative Risk', title = 'a.') +
  theme(axis.title.y = element_text(angle = 0, vjust = 0.5))

# p2 <- ggplot(chicagoNMMAPS) + theme_classic2() +
#   geom_histogram(aes(x = temp), binwidth = 2, 
#                  fill = 'grey75', color = 'black')

p2b <- ggplot(summary_tab) + theme_classic2() +
  coord_cartesian(xlim = range(x_values)) +
  geom_col(aes(x = temp_fct_lbl, y = n_temp_days), 
                 fill = 'grey75', color = 'black')+
  geom_vline(xintercept = xcen, color = 'red', linetype = 'dashed')+ 
  labs(x = 'Temperature', y = 'N Days', title = 'b.') +
  theme(axis.title.y = element_text(angle = 0, vjust = 0.5))

p3 <- ggplot(summary_tab) + theme_classic2() +
  coord_cartesian(xlim = range(x_values)) +
  geom_col(aes(x = temp_fct_lbl, y = n_an), 
           fill = 'lightblue', color = 'black')+
  geom_vline(xintercept = xcen, color = 'red', linetype = 'dashed') + 
  labs(x = 'Temperature', y = 'Attributable\nNumber', title = 'c.') +
  theme(axis.title.y = element_text(angle = 0, vjust = 0.5))

p1 / p2b / p3

# ========================================================================
# Now if we assume that the temperature and AN relationship stays the same
# and just re-arrange the days
#
# hm no. apply the model to the time-series the same way you did in the
# future paper
# ========================================================================

# ok now shift the temperature down 1degree uniformly
UHI_effect = 5
chicagoNMMAPS$temp_new <- chicagoNMMAPS$temp - UHI_effect
rr <- which.min(chicagoNMMAPS$temp_new)
chicagoNMMAPS$temp_new[rr] <- min(chicagoNMMAPS$temp)

sort(unique(round(chicagoNMMAPS$temp)))
sort(unique(round(chicagoNMMAPS$temp_new)))

# get the new temp series in existing percentiles
chicagoNMMAPS$pct_new <- x_ecdf(chicagoNMMAPS$temp_new)
rr <- which.min(chicagoNMMAPS$pct_new)
chicagoNMMAPS$pct_new[rr] <- min(chicagoNMMAPS$pct)

# ok now use crossbasis_local
source("crossbasis_local.R")

# ********
# x = x_for_basis
# x_to_match = obs$tmean
# round_by = 1
# lag =  maxlag
# argvar = argvar
# arglag = arglag
# group = NULL
# *********

maxlag=3
argvar=list(df=3, knots = c(10, 50, 90)/100)

# argvar=list(df=3, knots = quantile(chicagoNMMAPS$temp, 
#                                    probs = c(10, 50, 90)/100))
arglag=list(fun="ns")

cb_noUHI <- crossbasis_local(from_x =  0,
                           to_x = 1,
                           by_x = 0.01,
                           x_to_match = chicagoNMMAPS$pct_new, 
                           round_by = 2,
                           lag =  maxlag, 
                           argvar = argvar, 
                           arglag = arglag) 

cb_noUHI_mat <- as.data.frame(as.matrix(cb_noUHI))

names(cb_noUHI_mat) <- paste0("cb",names(cb_noUHI_mat))

chicagoNMMAPS3 <- cbind(chicagoNMMAPS, cb_noUHI_mat)

# lets look at the timeseries
ci.level = 0.95
z <- qnorm(1 - (1 - ci.level)/2)

## **** VERY IMPORTANTT TO USE NEWDATA
pred_m2 <- predict(object = model1, 
                   newdata = chicagoNMMAPS3, 
                   se.fit = T)
## *****
exp_est <- exp(pred_m2$fit)
exp_ub <- exp(pred_m2$fit + z * pred_m2$se.fit)
exp_lb <- exp(pred_m2$fit - z * pred_m2$se.fit)

# get one instance
set.seed(123)
x1 <- vector("numeric", length(exp_est))
for(i in 1:length(x1)) {
  # x1[i] = round(exp(rnorm(1, mean = pred_m2$fit[i], sd = pred_m2$se.fit[i])))
  x1[i] = rpois(n = 1, lambda = exp(pred_m2$fit[i]))
}

exp_pull <- x1

fit_df <- data.frame(exp_est, exp_ub, exp_lb, exp_pull)
dim(fit_df)

head(fit_df)
head(base_df)

obs_comb <- cbind(chicagoNMMAPS3, fit_df, base_df)
head(obs_comb)

s1 <- ggplot() +
  theme_pubr() + 
  xlab(NULL) + ylab("Deaths") +
  # geom_ribbon(aes(x = date, ymin = exp_lb, ymax = exp_ub), alpha = 0.5,
  #             data = obs_comb %>% filter(year == 1996, month %in% 6:8)) +
  geom_line(aes(x = date, y = exp_est),  
            data = obs_comb %>% filter(year == 1996, month %in% 6:8),
            linetype = '11') +
  # geom_ribbon(aes(x = date, ymin = base_lb, ymax = base_ub), alpha = 0.5,
  #             fill = 'lightblue',
  #             data = obs_comb %>% filter(year == 1996, month %in% 6:8)) +
  geom_line(aes(x = date, y = base_est),  color= 'blue',
            data = obs_comb %>% filter(year == 1996, month %in% 6:8))

s1

w1 <- ggplot() +
  theme_pubr() + 
  xlab(NULL) + ylab("Deaths") +
  # geom_ribbon(aes(x = date, ymin = exp_lb, ymax = exp_ub), alpha = 0.5,
  #             data = obs_comb %>% filter(year == 1996, month %in% 6:8)) +
  geom_line(aes(x = date, y = exp_est),  
            data = obs_comb %>% filter(year == 1996, month %in% c(1, 2)),
            linetype = '11') +
  # geom_ribbon(aes(x = date, ymin = base_lb, ymax = base_ub), alpha = 0.5,
  #             fill = 'lightblue',
  #             data = obs_comb %>% filter(year == 1996, month %in% 6:8)) +
  geom_line(aes(x = date, y = base_est),  color= 'blue',
            data = obs_comb %>% filter(year == 1996, month %in% c(1, 2)))
  
w1


# ok so now
# no you need to adjust the deaths here
dim(obs_comb)
head(obs_comb)
names(as.matrix(cb_noUHI))

formula_str = paste('exp_pull ~  ns(time, 7*14) + dow +',
                    'cbv1.l1  + 
                    cbv1.l2   +   cbv2.l1   +   cbv2.l2 +',     
                    'cbv3.l1  +   cbv3.l2   +   
                    cbv4.l1   +   cbv4.l2')
formula_str

f2 <- as.formula(formula_str)
f2

model2 <- glm(f2, family = quasipoisson(), data = obs_comb) 
length(coef(model1))
length(coef(model2))
dim(vcov(model2))

head(cb_noUHI)

# have to rename the cb so crosspred works since its name based
cb = cb_noUHI
cp2 <- crosspred(cb, model2, by = 0.01)

xcen2 <- cp2$predvar[which.min(cp2$allRRfit)]
xcen2

cp2 <- crosspred(cb, model2, cen = xcen2, by = 0.01)

plot(cp2, 'overall')
plot(cp, 'overall')

df2 <- data.frame(
  RR = cp2$allRRfit,
  RRlb = cp2$allRRlow,
  RRub = cp2$allRRhigh,
  mmt = xcen2,
  temp = cp2$predvar,
  pct = x_ecdf(cp2$predvar)
)

df$type = 'UHI'
df2$type = 'No UHI'

plot_df_both <- rbind(df, df2)
#plot_df_both$type <- ifelse(plot_df_both$mmt == 0.72, "No UHI", "UHI")

p_main <- ggplot(plot_df_both) + theme_classic2() +
  coord_cartesian(xlim = range(x_values)) +
  geom_hline(yintercept = 1, linetype = '11') +
  geom_ribbon(aes(x = temp, ymax = RRub, ymin = RRlb, fill = type),
              alpha = 0.25) + 
  geom_line(aes(x = temp, y = RR, color= type)) + 
  scale_x_continuous() +
  geom_vline(xintercept = xcen, color = 'blue', linetype = 'dashed') +
  geom_vline(xintercept = xcen2, color = 'red', linetype = 'dashed') +
  labs(x = 'Percentile', y = 'Relative Risk', title = 'b.') +
  theme(axis.title.y = element_text(angle = 0, vjust = 0.5)) +
  annotate(geom = 'rect', xmin = 0.7, xmax = 0.76, ymin = 1, ymax = 1.01, 
           fill = NA, color = 'black')

p_inset <- ggplot(plot_df_both) + 
  theme_classic2(base_size = 8) +
  coord_cartesian(xlim = c(0.7, 0.76), ylim = c(1, 1.01)) +
  geom_hline(yintercept = 1, linetype = '11') +
  geom_ribbon(aes(x = temp, ymax = RRub, ymin = RRlb, fill = type),
              alpha = 0.25) + 
  geom_line(aes(x = temp, y = RR, color= type)) + 
  geom_vline(xintercept = xcen, color = 'blue', linetype = 'dashed') +
  geom_vline(xintercept = xcen2, color = 'red', linetype = 'dashed') +
  theme(
    legend.position = "none",
    axis.title = element_blank()
  )

library(cowplot)

p3 <- ggdraw() +
  draw_plot(p_main) +
  draw_plot(
    p_inset,
    x = 0.2,   # horizontal position (0–1)
    y = 0.55,   # vertical position (0–1)
    width = 0.2,
    height = 0.35
  )

p3

ggsave("fig6b.png", plot = p3, width = 4.5, height = 2, 
       dpi = 600, scale = 1.8)


ggplot(chicagoNMMAPS3) + 
  geom_density(aes(x = temp)) + 
  geom_density(aes(x = temp_new), color = 'red') +
  geom_vline(xintercept = 18.61, color = 'red', linetype = '11') + 
  geom_vline(xintercept = 19.5, color = 'black', linetype = '11')


xcen2
xcen

x_ecdf(19.5)


# which.min(chicagoNMMAPS$temp)
# chicagoNMMAPS[2575, ]
# 
# # there should be some that are NA right
# any(is.na(chicagoNMMAPS$pct_new))
# 
# # now find the basis rows that correspond
# # this has to be in the cross-reduce
# pct_new_round <- data.frame(pct = round(chicagoNMMAPS$pct_new, 2))
# cr_match <- data.frame(pct = round(cr$predvar, 2), id = 1:100)
# 
# pct_new_round <- pct_new_round %>% left_join(cr_match)
# head(pct_new_round)
# 
# xbasis <- cr$basis[pct_new_round$id, ]
# 
# # cb1.temp + ns(time, 7*14) + dow
# ns_vec <- ns(chicagoNMMAPS$time, 7*14)
# dow_vec <- fastDummies::dummy_cols(chicagoNMMAPS$dow, 
#                                    remove_first_dummy = T)[, 2:7]
# 
# 
# 
# # ok now shift the temperature down 1degree unformly
# UHI_effect = 0.05
# 
# chicagoNMMAPS$temp_lbl_new <- chicagoNMMAPS$temp_fct_lbl - UHI_effect
# 
# summary_tab_new <- chicagoNMMAPS %>%
#   group_by(temp_lbl_new) %>%
#   summarize(
#     .groups = 'keep',
#     n_temp_days = n(),
#     n_deaths = sum(death),
#     n_an = sum(an)
#   )
# 
# p2b2 <- ggplot(summary_tab_new) + theme_classic2() +
#   coord_cartesian(xlim = range(x_values)) +
#   geom_col(aes(x = temp_lbl_new, y = n_temp_days), 
#            fill = 'grey75', color = 'black')+
#   geom_vline(xintercept = xcen, color = 'red', linetype = 'dashed')+ 
#   labs(x = 'Temperature', y = 'N Days', title = 'e.') +
#   theme(axis.title.y = element_text(angle = 0, vjust = 0.5))
# 
# pc2 <- ggplot(summary_tab_new) + theme_classic2() +
#   coord_cartesian(xlim = range(x_values)) +
#   geom_col(aes(x = temp_lbl_new, y = n_an), 
#            fill = 'lightblue', color = 'black')+
#   geom_vline(xintercept = xcen, color = 'red', linetype = 'dashed') + 
#   labs(x = 'Temperature', y = 'Attributable\nNumber', title = 'f.') +
#   theme(axis.title.y = element_text(angle = 0, vjust = 0.5))
# 
# (p1 / p2b / p3) | (plot_spacer() / p2b2 / pc2)
# 
# #now what temperature does that correspond to
# # just overwrite the single minimum value
# x_values = chicagoNMMAPS$temp_noUHI
# rr <- which(x_values < min(chicagoNMMAPS$temp))
# x_values[rr] = min(chicagoNMMAPS$temp)
# 
# x_fun = 'ns'
# x_knots = c(-10, 10, 25)
# x_df = 3
# 
# origbasis <- onebasis(x = x_values, fun = x_fun, knots = x_knots,
#                       df = x_df, intercept = FALSE,
#                       Boundary.knots = orig_range)
# 
# basiscen <- onebasis(x = xcen, fun = x_fun, knots = x_knots,
#                      df = x_df, intercept = FALSE,
#                      Boundary.knots = orig_range)
# 
# newbasis <- scale(origbasis, center = basiscen, scale = FALSE)
# 
# ## check that all AF are positive so you know its been recentered
# newcoef <- cr$coefficients
# af_test <- (1-exp(-newbasis%*%newcoef))
# summary(af_test)
# 
# ## ok now apply that af timeseries you passed in
# an_new <- af_test * chicagoNMMAPS$death
# 
# 
# write.table(x = df, file = "val1.txt", sep = "|", quote = F, row.names = F)