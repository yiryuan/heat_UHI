# =============================================================================
# /////////////////////////////////////////////////////////////////////////////
# Now, use STAN to find the standard errors
# So because of the lag, the xpredall isnt full rank, so 
# i cant recreate vcov directly in any case.
# 
# so, you need to do some Bayesian spline stuff.
# 
# this could look a few ways. but i think fixing it were you know 
# the mean and are just finding the standard errors is the best you can think of for now.
# 
# each is log space so its always positive.
# 
# is there a way to do bootstrapping to improve convergence?
#   
#   im not sure this leverages the fact that we know each slice 
# is a bell curve in log space. eh it does because you know z so you’re good there.
# /////////////////////////////////////////////////////////////////////////////
# =============================================================================

K = length(newcoef)

M <- matrix(0, ncol = K, nrow = K)

packSigma <- function(S) {
  S[upper.tri(S, diag = TRUE)]
}

M_vec <- packSigma(M)

ci.level = 0.95

stan_data <- list(
  z = qnorm(1 - (1 - ci.level)/2),
  N = as.integer(nrow(newbasis)),
  K = as.integer(ncol(newbasis)),
  P = as.integer(length(M_vec)),
  X = as.matrix(newbasis),
  log_RRhigh = log(RRhigh),
  allfit = log_RRfit    
)

# Set path to model
library(rstan)
library(cmdstanr)
library(shinystan)

stan_model <- cmdstan_model("find_se.stan")
stan_model <- stan_model("find_se.stan")

xout1 <- stan_model$sample(
  data = stan_data,
  chains = 2,
  parallel_chains = 2 
)

shinystan::launch_shinystan(xout1)

#' ////////////////////////////////////////////////////////////////////////////
#' ============================================================================
#' Output
#' ============================================================================
#' #' /////////////////////////////////////////////////////////////////////////

unpackSigma <- function(theta, k) {
  vcov_matrix <- matrix(0, k, k)
  
  idx = 1
  
  for(i in 1:K) {
    for(j in 1:K) {
      if(j >= i) {
        vcov_matrix[i, j] = exp(theta[idx])
        idx = idx + 1
      } 
    }
  }
  idx = 1;
  for(j in 1:K) {
    for(i in 1:K) {
      if(i >= j) {
        vcov_matrix[i, j] = exp(theta[idx])
        idx = idx + 1
      } 
    }
  }
  return(vcov_matrix)
}

## 
draws_array <- xout1$draws()

# Convert to data.frame (flattened, easier to use like extract())
draws_df <- posterior::as_draws_df(draws_array)
data.frame(head(draws_df))

#


# sick that seems to work
library(tidyverse)

head(draws_df %>% select(starts_with("vcov_matrix")))
log_vcov_vector <- apply(draws_df %>% select(starts_with("vcov_matrix")), 2, median)

log_vcov_vector
exp(log_vcov_vector)

test_vcov <- matrix(log_vcov_vector, byrow = T, ncol = 5)
test_vcov
vcov(cr)

se_var <- sqrt(pmax(0, rowSums( (newbasis %*% test_vcov) * newbasis )))
se_var
z = qnorm(1 - (1 - ci.level)/2)
test_RR = exp(fit)
test_RRlb = exp(fit - z * se_var)
test_RRub = exp(fit + z * se_var)

plot_df <- data.frame(
  x = seq(-26.6,  33.3, by = 0.1),
  y = test_RR,
  ymin = test_RRlb,
  ymax = test_RRub
)

head(plot_df)

# 
ggplot(plot_df) +
  geom_ribbon(aes(x =x, ymin = ymin, ymax = ymax),
              fill = 'lightblue') +
  geom_line(aes( x = x, y = y))
