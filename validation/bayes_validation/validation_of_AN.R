# =============================================================================
# /////////////////////////////////////////////////////////////////////////////
# Reverse engineer the coef and vcov equations
# /////////////////////////////////////////////////////////////////////////////
# =============================================================================
library(dlnm)
library(splines)
library(MASS)
library(ggpubr)
library(ggplot2)
library(patchwork)

# =============================================================================
# /////////////////////////////////////////////////////////////////////////////
# Make simulated data
# /////////////////////////////////////////////////////////////////////////////
# =============================================================================

data(chicagoNMMAPS)

argfun    <- 'bs'
degree    <- 2
lagfun    <- 'poly'
varpct    <- c(10,50,90)/100
argknots  <- quantile(chicagoNMMAPS$temp, probs = varpct)
maxlag    <- 10
nlogknots <- 3

cb1.temp <- crossbasis(chicagoNMMAPS$temp, 
                 lag=maxlag, 
                 argvar=list(fun = argfun, 
                             knots = argknots, 
                             degree = degree),
                 arglag=list(fun=lagfun))

model1 <- glm(death ~ cb1.temp + ns(time, 7*14) + dow,
              family=quasipoisson(), chicagoNMMAPS)

cp  <- crosspred(cb1.temp, model1, by = 0.01, cen = 10)
mmt <- cp$predvar[which.min(cp$allRRfit)]
cp  <- crosspred(cb1.temp, model1, cen = mmt, by = 0.01)
plot(cp, 'overall')

## cross reduce
cr <- crossreduce(cb1.temp, model1, cen= mmt, by = 0.01)


## these are the parameters we want to estimate

## (1) the coefficients
coef(cr)

## (2) the variance-covariance matrix
vcov(cr)

# =============================================================================
# /////////////////////////////////////////////////////////////////////////////
# Describe inputs
# /////////////////////////////////////////////////////////////////////////////
# =============================================================================

## using what we know we can get out the 
## now get the attributable number

# this you have from the text
x_fun       <- argfun
x_degree    <- degree
x_knots     <- argknots
x_intercept <- FALSE

# this you have from the graph
x_min       <- min(cr$predvar)
x_max       <- max(cr$predvar)
x_values    <- seq(x_min, x_max, by = 0.01) # `by =` has to match above
x_Boundary  <- c(x_min, x_max)
x_cen       <- mmt
RRfit       <- cr$RRfit
RRhi        <- cr$RRhigh

# =============================================================================
# /////////////////////////////////////////////////////////////////////////////
# Get the COEF using only inputs
# /////////////////////////////////////////////////////////////////////////////
# =============================================================================
  
### Get the centered and scaled basis
newbasis <- onebasis(x = x_values, 
                     ## same otherwise
                     fun = x_fun,
                     knots = x_knots, 
                     degree = x_degree,
                     intercept = x_intercept, 
                     Boundary.knots = x_Boundary)

basiscen <- onebasis(x = x_cen, 
                     ## same otherwise
                     fun = x_fun, 
                     knots = x_knots,
                     degree = x_degree,
                     intercept = x_intercept, 
                     Boundary.knots = x_Boundary)

newbasis <- scale(newbasis, center = basiscen, scale = FALSE)

# get logRR fit
log_RRfit <- log(RRfit)

# get a recentered basis
origbasis <- onebasis(x = x_values, fun = x_fun, knots = x_knots,
                      degree = x_degree, intercept = x_intercept,
                      Boundary.knots = x_Boundary)

basiscen <- onebasis(x = x_cen, fun = x_fun, knots = x_knots,
                     degree = x_degree, intercept = x_intercept,
                     Boundary.knots = x_Boundary)

newbasis <- scale(origbasis, center = basiscen, scale = FALSE)

# get coefficients
newcoef <- MASS::ginv(newbasis) %*% log_RRfit

fit <- as.vector(newbasis %*% newcoef)

# does a pretty good job of re-createing the centerline
head(cbind(fit, log_RRfit))

if(! cor(fit, log_RRfit)^2 > 0.99) {
  warning(paste0("cor is:", cor(fit, log_RRfit)^2))
}

# try a few options for getting vcov

# test_vcov_psd <- get_vcov_fisher(newbasis, newcoef)
# 
# test_vcov_psd <- get_vcov_ridge(RRhigh = RRhi, RRlow = RRlo, newbasis)
# 
# test_vcov_psd <- get_vcov_nloptr(RRfit = RRfit, RRhigh = RRhi, RRlow = RRlo,
#                                  newbasis = newbasis)
# 
# test_vcov_psd <- get_vcov_nloptr(RRfit = RRfit, RRhigh = RRhi, RRlow = RRlo,
#                                  newbasis = newbasis)



# =============================================================================
# /////////////////////////////////////////////////////////////////////////////
# Get the VCOV
# using STAN
# /////////////////////////////////////////////////////////////////////////////
# =============================================================================

# Set path to model
library(rstan)
library(cmdstanr)
library(shinystan)
library(tidyr)

stan_model <- cmdstan_model("stan/find_se.stan")

source("R/00_functions.R")

## sometimes this fails because of unstable draw
## just repeat a few times until it passes, future versions
## will get this to be more stable
test_vcov <- get_vcov_stan(newcoef = newcoef, 
                               newbasis = newbasis, 
                               RRhigh = RRhi, 
                               log_RRfit = log_RRfit,
                               max_treedepth = 12, 
                               refresh = 0)

# confirm that its psd
p <- ncol(newbasis)
eig <- eigen(test_vcov, symmetric = TRUE)
lambda <- eig$values
lambda[lambda < 1e-10] <- 1e-10  # small floor
test_vcov_psd <- eig$vectors %*% diag(lambda, p) %*% t(eig$vectors)
test_vcov_psd

# compare to actual, seems pretty close !
test_vcov_psd
vcov(cr)

# =============================================================================
# /////////////////////////////////////////////////////////////////////////////
# PLOT
# /////////////////////////////////////////////////////////////////////////////
# =============================================================================

cp.test = crosspred(
  basis = newbasis,
  coef = newcoef,
  vcov = test_vcov,
  by = 0.01,
  model.link = 'log',
  cen = mmt
)

plot_df_true = data.frame(
  x = cr$predvar,
  RR = cr$RRfit,
  RRlow = cr$RRlow,
  RRhigh = cr$RRhigh,
  model = 'original'
)

plot_df_test = data.frame(
  x = cp.test$predvar,
  RR = cp.test$allRRfit,
  RRlow = cp.test$allRRlow,
  RRhigh = cp.test$allRRhigh,
  model = 'reconstructed'
)

plot_df <- rbind(plot_df_true, plot_df_test)

p1 <- ggplot(plot_df,
       aes(x = x, y = RR, ymin = RRlow, ymax = RRhigh)) + 
  geom_hline(yintercept = 1, linetype = '11') +
  theme_classic() + 
  geom_ribbon(aes(fill = model), alpha = 0.2, show.legend = T) + 
  geom_line(aes(color = model), show.legend = T)

p1

# =============================================================================
# /////////////////////////////////////////////////////////////////////////////
# Calculate AN
# /////////////////////////////////////////////////////////////////////////////
# =============================================================================

newbasis2 <- onebasis(x = chicagoNMMAPS$temp, 
                     ## same otherwise
                     fun = x_fun,
                     knots = x_knots, 
                     degree = x_degree,
                     intercept = x_intercept)

newbasis2 <- scale(newbasis2, center = basiscen, scale = FALSE)

### -------------------------

calc_AN_point <- function(xbasis, deaths, xcoef, xvcov, nsim = 1000) {
  
  coefsim <- MASS::mvrnorm(nsim, xcoef, xvcov)
  
  AN_SIM <- vector("list", nsim)
  
  for(s in seq(nsim)) {
    
    # COMPUTE THE DAILY CONTRIBUTIONS OF ATTRIBUTABLE DEATHS
    AN_SIM[[s]] <- (1-exp(-xbasis %*% coefsim[s,])) * deaths
  }
  
  AN_SIM_mat <- do.call(cbind, AN_SIM)
  
  return(AN_SIM_mat)
}

x1 <- calc_AN_point(newbasis2, chicagoNMMAPS$death, coef(cr), vcov(cr))

x2 <- calc_AN_point(newbasis2, chicagoNMMAPS$death, newcoef, test_vcov_psd)

plot_df_x1 <- data.frame(
  AN = apply(x1, 1, median),
  model = 'true'
)

plot_df_x2 <- data.frame(
  AN = apply(x2, 1, median),
  model = 'reconstructed'
)

plot_df <- data.frame(cbind(plot_df_x1, plot_df_x2))

library(Metrics)
rmse_lab <- Metrics::rmse(plot_df_x1$AN, plot_df_x2$AN)

p2 <- ggplot(plot_df) + theme_classic2() +
  geom_abline(slope = 1, intercept = 0,
              color = 'grey', linetype = 'dashed') +
  geom_point(aes(x = AN, y = AN.1), shape = 21, size = 3) +
  xlab("Attributable Number (true)") +
  ylab("Attributable Number (reconstructed)") + 
  annotate("text", x = 25, y = 100, label = paste0("RMSE = ", round(rmse_lab, 2)))

# ggsave("test2.png", width = 4, height = 4, scale = 1.3)

library(patchwork)
p1 + theme(legend.position = 'inside') + p2

ggsave("validation/bayes_validation/AN_RSME.png", width = 7.5, height = 4, 
       scale = 1.3, dpi = 600)
