# =============================================================================
# /////////////////////////////////////////////////////////////////////////////
# get_AF function
# /////////////////////////////////////////////////////////////////////////////
# =============================================================================

get_AF <- function(
    RRfit,
    x_values,
    x_cen,
    x_degree,
    x_fun,       
    x_knots,
    x_intercept,
    x_Boundary) {

  # this you get from the method sections and
  # temperature time-series
  # x_values    <- -26:33
  # x_cen       <- 5
  # x_fun       <- 'ns'
  # x_knots     <- c(0.2777778,  6.6666667, 14.4444444, 20.9444444)
  # x_intercept <- FALSE
  # x_Boundary  <- c(-26.66667,  33.33333)
  
  # For RR, change back to log space
  log_RRfit <- log(RRfit)
  
  # next you need newbasis, which I think is 
  # onebasis and centered and then scaled
  newbasis <- onebasis(x = x_values, fun = x_fun, knots = x_knots, 
                       degree = x_degree,
                       intercept = x_intercept, Boundary.knots = x_Boundary)
  newbasis
  
  basiscen <- onebasis(x = x_cen, fun = x_fun, knots = x_knots,
                       degree = x_degree,
                       intercept = x_intercept, Boundary.knots = x_Boundary)
  
  newbasis <- scale(newbasis, center = basiscen, scale = FALSE)
  newbasis
  
  # next, reverse this
  # fit <- as.vector(newbasis %*% newcoef)
  library(MASS)
  newcoef <- ginv(newbasis) %*% log_RRfit
  newcoef
  # nice that matches
  
  # now, from https://github.com/gasparrini/2019_vicedo-cabrera_Epidem_Rcodedata
  # get the Attributable Fraction
  
  # (5) IMPACT PROJECTIONS:
  # - COMPUTE THE DAILY CONTRIBUTIONS OF ATTRIBUTABLE DEATHS
  AF <- data.frame(AF = as.vector((1 - exp(-newbasis %*% newcoef))))
  AF$x_values = x_values
  
  # remove any duplicates
  return(AF)
  
  # note that these are for the predvar so you'll have to match 
  # by x values before calculating 
}

# =============================================================================
# /////////////////////////////////////////////////////////////////////////////
# plot ERF
# /////////////////////////////////////////////////////////////////////////////
# =============================================================================

plot_erf <- function(erf_df) {
  ggplot(erf_df) + theme_classic2() +
    coord_cartesian(ylim = c(0.8, 2.0)) +
    geom_hline(yintercept = 1, linetype = '41', color = 'grey') +
    geom_line(aes(x = temp, y = rr), color = 'blue') + 
    scale_y_continuous(transform = 'log2', breaks = seq(0.8, 2.0, 0.4)) +
    facet_wrap(~city) + 
    theme(strip.background = element_blank())
}

# =============================================================================
# /////////////////////////////////////////////////////////////////////////////
# plot temp df
# /////////////////////////////////////////////////////////////////////////////
# =============================================================================

plot_temp <- function(temp_df) {

  ggplot(temp_df %>% pivot_longer(cols = c('tmean_obs', 'tmean_noUHI'))) +
    theme_classic2() +
    geom_histogram(aes(x = value, fill = name), 
                   position = position_dodge2(preserve = 'single')) + 
    facet_wrap(~city) + 
    theme(strip.background = element_blank())
}
