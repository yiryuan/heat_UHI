get_AN_comparison <- function(
    RRfit,
    RRlo,
    RRhi,
    date_vec,
    deaths,
    MMT,
    temp_base,
    temp_noUHI,
    x_values,
    x_cen,
    x_degree,
    x_fun,
    x_knots,
    x_intercept,
    x_Boundary) {
  
  # *******
  # RRfit       = this_erf$rr
  # RRlo        = this_erf$rr_lo
  # RRhi        = this_erf$rr_hi
  # date_vec    = sub_full_df$date
  # deaths      = sub_full_df$daily_deaths
  # MMT         = unique(this_erf$mmt)
  # temp_base   = sub_full_df$tmean_obs
  # temp_noUHI  = sub_full_df$tmean_noUHI
  # x_values    = x_values
  # x_fun       = x_fun
  # x_degree    = x_degree
  # x_cen       = x_cen
  # x_knots     = x_knots
  # x_intercept = x_intercept
  # x_Boundary  = x_Boundary
  # *********
  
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
  
  head(cbind(fit, log_RRfit))
  
  if(! cor(fit, log_RRfit)^2 > 0.99) {
    warning(paste0("cor is:", cor(fit, log_RRfit)^2))
  }
  
  # use STAN to get vcov
  test_vcov_psd <- get_vcov_stan(newcoef = newcoef, 
                                 newbasis = newbasis, 
                                 RRhigh = RRhi, 
                                 log_RRfit = log_RRfit,
                                 max_treedepth = 12, 
                                 refresh = 0)
  
  ## check cr
  cp.test = crosspred(
    basis = newbasis,
    coef = newcoef,
    vcov = test_vcov_psd,
    by = 0.1,
    model.link = 'log',
    cen = MMT
  )
  # 
  plot_df_test = data.frame(
    x = cp.test$predvar,
    RR = cp.test$allRRfit,
    RRlow = cp.test$allRRlow,
    RRhigh = cp.test$allRRhigh,
    model = 'reconstructed'
  )

  
  ### -------------------------
  # Now calculate AN
  
  newbasis2 <- onebasis(x = temp_base, 
                        ## same otherwise
                        fun = x_fun,
                        knots = x_knots, 
                        degree = x_degree,
                        intercept = x_intercept,
                        Boundary.knots = x_Boundary)
  
  newbasis2 <- scale(newbasis2, center = basiscen, scale = FALSE)
  
  ##
  newbasis2_noUHI <- onebasis(x = temp_noUHI, 
                              ## same otherwise
                              fun = x_fun,
                              knots = x_knots, 
                              degree = x_degree,
                              intercept = x_intercept,
                              Boundary.knots = x_Boundary)
  
  newbasis2_noUHI <- scale(newbasis2_noUHI, 
                           center = basiscen, scale = FALSE)
  
  ## check that all AF are positive so you know its been recentered
  af_test <- (1-exp(-newbasis2%*%newcoef))
  summary(af_test)
  
  summary(af_test * deaths)
  sum(af_test *deaths)
  
  ##
  nsim = 1000
  coefsim <- MASS::mvrnorm(nsim,newcoef,test_vcov_psd)
  
  AN_SIM_base  <- vector("list", nsim)
  AN_SIM_noUHI <- vector("list", nsim)
  AN_SIM_diff  <- vector("list", nsim)
  
  for(s in seq(nsim)) {
    
    # COMPUTE THE DAILY CONTRIBUTIONS OF ATTRIBUTABLE DEATHS
    AN_SIM_base[[s]]  <- (1-exp(-newbasis2%*%coefsim[s,]))*deaths
    AN_SIM_noUHI[[s]] <- (1-exp(-newbasis2_noUHI%*%coefsim[s,]))*deaths
    AN_SIM_diff[[s]] <- AN_SIM_base[[s]] - AN_SIM_noUHI[[s]]
  }
  
  AN_SIM_mat_base  <- do.call(cbind, AN_SIM_base)
  AN_SIM_mat_noUHI <- do.call(cbind, AN_SIM_noUHI)
  AN_SIM_mat_diff  <- do.call(cbind, AN_SIM_diff)
  
  is_hot <- temp_base > MMT
  
  get_AN_metrics <- function(AN_MAT, is_hot, lab) {
    
    # first sum to annual
    AN_MAT_sum      <- matrix(apply(AN_MAT, 2, sum),nrow = 1)
    AN_MAT_hot_sum  <- matrix(apply(AN_MAT[is_hot,], 2, sum), nrow = 1)
    AN_MAT_cold_sum <- matrix(apply(AN_MAT[!is_hot,], 2, sum), nrow = 1)
    stopifnot(dim(AN_MAT_sum) == c(1, nsim))
    
    # then get stats
    # print(AN_MAT_sum)
    AN_med = apply(AN_MAT_sum, 1, median)
    AN_lb  = apply(AN_MAT_sum, 1, \(x) quantile(x, probs = 0.025))
    AN_ub  = apply(AN_MAT_sum, 1, \(x) quantile(x, probs = 0.975))
    
    hot_AN_med = apply(AN_MAT_hot_sum, 1, median)
    hot_AN_lb  = apply(AN_MAT_hot_sum, 1, \(x) quantile(x, probs = 0.025))
    hot_AN_ub  = apply(AN_MAT_hot_sum, 1, \(x) quantile(x, probs = 0.975))
    
    cold_AN_med = apply(AN_MAT_cold_sum, 1, median)
    cold_AN_lb  = apply(AN_MAT_cold_sum, 1, \(x) quantile(x, probs = 0.025))
    cold_AN_ub  = apply(AN_MAT_cold_sum, 1, \(x) quantile(x, probs = 0.975))
    
    out <- data.frame(
      label = lab,
      AN_med, AN_lb, AN_ub,
      hot_AN_med, hot_AN_lb, hot_AN_ub,
      cold_AN_med, cold_AN_lb, cold_AN_ub
    )
    
    return(out)
    
  }
  
  
  AN_base_metrics <- get_AN_metrics(AN_SIM_mat_base, is_hot, 'base')
  AN_noUHI_metrics <- get_AN_metrics(AN_SIM_mat_noUHI, is_hot, 'noUHI')
  AN_diff_metrics <- get_AN_metrics(AN_SIM_mat_diff, is_hot, 'diff')
  
  return(list(base = AN_base_metrics, 
              noUHI = AN_noUHI_metrics, 
              diff = AN_diff_metrics,
              xcoef = newcoef,
              xvcov = test_vcov_psd,
              plot_df_test = plot_df_test))
  
}

get_vcov_stan <- function(newcoef, newbasis, RRhigh, log_RRfit, ...) {
  
  # =============================================================================
  # /////////////////////////////////////////////////////////////////////////////
  # Now, use STAN to find the standard errors
  # /////////////////////////////////////////////////////////////////////////////
  # =============================================================================
  
  # *******
  # newcoef = newcoef
  # newbasis = newbasis
  # RRhigh = RRhi
  # log_RRfit = log_RRfit
  # max_treedepth = 12
  # refresh = 0
  # ******
  
  K = length(newcoef)
  
  ci.level = 0.95
  
  stan_data <- list(
    z = qnorm(1 - (1 - ci.level)/2),
    N = as.integer(nrow(newbasis)),
    K = as.integer(ncol(newbasis)),
    X = as.matrix(newbasis),
    log_RRhigh = log(RRhigh),
    allfit = log_RRfit    
  )
  
  ## SLOWER SAMPLING
  ## future versions will have the LCF decomp
  # xout1 <- stan_model$sample(
  #   data = stan_data,
  #   chains = 2,
  #   parallel_chains = 2,
  #   # show_messages = F,
  #   # show_exceptions = F,
  #   # refresh = 10,
  #   ...
  # )
  #
  
  ## FASTER !!
  ## but sometimes fails
  xout1 <- stan_model$variational(
    data = stan_data,
    refresh = 0,
    show_messages = F
  )
  ##
  
  # shinystan::launch_shinystan(xout1)
  
  #' ////////////////////////////////////////////////////////////////////////////
  #' ============================================================================
  #' Output
  #' ============================================================================
  #' #' /////////////////////////////////////////////////////////////////////////
  
  ## 
  draws_array <- xout1$draws()
  
  # Convert to data.frame (flattened, easier to use like extract())
  draws_df <- suppressWarnings(posterior::as_draws_df(draws_array))

  # seems to work
  library(tidyverse)
  
  # head(draws_df %>% select(starts_with("vcov_matrix")))
  
  log_vcov_vector <- suppressWarnings(apply(draws_df %>% 
                             select(starts_with("vcov_matrix")), 2, median))
  
  
  test_vcov <- matrix(log_vcov_vector, byrow = F, ncol = K)

  return(test_vcov)
  
}
