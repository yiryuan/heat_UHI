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
RRlow       <- cr$RRlow
RRhigh      <- cr$RRhigh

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

# For RR, change back to log space
log_RRfit <- log(RRfit)

# next, reverse this
# fit <- as.vector(newbasis %*% newcoef)
## how good this is is a function of the resolution of X
newcoef <- ginv(newbasis) %*% log_RRfit
cbind(newcoef, coef(cr))
cor(newcoef, coef(cr))^2

# confirm that you get out something that looks like logfit when you do this
fit <- as.vector(newbasis %*% newcoef)
head(cbind(fit, log_RRfit))
cor(fit, log_RRfit)^2


# =============================================================================
# /////////////////////////////////////////////////////////////////////////////
# Get the VCOV
# this you get by reversing the fisher information matrix
# which you know because this is a quasiPoisson model
# /////////////////////////////////////////////////////////////////////////////
# =============================================================================

##
beta_x <- newbasis %*% newcoef
exp_beta_x <- exp(beta_x)

mu_X <- matrix(NA, ncol = ncol(newbasis), nrow = nrow(newbasis))
for(i in 1:nrow(newbasis)) {
  mu_X[i, ] = exp_beta_x[i] * newbasis[i, ]
}

## MINVERSE(MMULT(TRANSPOSE(AH8:AV130),R8:AF130))
test_vcov <- ginv(t(mu_X) %*% newbasis)

# compare to actual, seems pretty close !
test_vcov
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
  geom_ribbon(aes(fill = model), alpha = 0.2, show.legend = F) + 
  geom_line(aes(color = model), show.legend = F) +
  facet_wrap(~model, ncol = 2)
p1

p2 <- ggplot(plot_df,
             aes(x = x, y = RR, ymin = RRlow, ymax = RRhigh)) + 
  geom_hline(yintercept = 1, linetype = '11') +
  theme_classic() + 
  geom_ribbon(aes(fill = model), alpha = 0.2) + 
  geom_line(aes(color = model))

#Any old plot

#A viewport taking up a fraction of the plot area
library(grid)
vp <- viewport(width = 0.5, height = 0.4, x = 0.4, y = 0.7)

#Just draw the plot twice
png("test.png", width = 6, height = 3, units = 'in', res = 300)
print(p2)
print(p1 + ylab(NULL) + 
        theme(strip.background = element_blank(),
              strip.text = element_blank()), vp = vp)
dev.off()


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

calc_AN_point <- function(xbasis, temp, deaths, xcoef, xvcov, nsim = 1000) {
  
  coefsim <- MASS::mvrnorm(nsim,xcoef,xvcov)
  
  AN_SIM <- vector("list", nsim)
  
  for(s in seq(nsim)) {
    
    # COMPUTE THE DAILY CONTRIBUTIONS OF ATTRIBUTABLE DEATHS
    AN_SIM[[s]] <- (1-exp(-xbasis%*%coefsim[s,]))*deaths
  }
  
  AN_SIM_mat <- do.call(cbind, AN_SIM)
  
  return(AN_SIM_mat)
}

x1 <- calc_AN_point(newbasis2, chicagoNMMAPS$temp,chicagoNMMAPS$death, coef(cr), vcov(cr))
x2 <- calc_AN_point(newbasis2, chicagoNMMAPS$temp,chicagoNMMAPS$death, newcoef, test_vcov)

dim(x1)

plot_df_x1 <- data.frame(
  AN = apply(x1, 1, median),
  model = 'true'
)

plot_df_x2 <- data.frame(
  AN = apply(x2, 1, median),
  model = 'reconstructed'
)

plot_df <- data.frame(cbind(plot_df_x1, plot_df_x2))
head(plot_df)

ggplot(plot_df) + theme_classic2() +
  geom_abline(slope = 1, intercept = 0,
              color = 'grey', linetype = 'dashed') +
  geom_point(aes(x = AN, y = AN.1), shape = 21, size = 3) +
  xlab("Attributable Number (true)") +
  ylab("Attributable Number (reconstructed)")

ggsave("test2.png", width = 4, height = 4, scale = 1.3)

