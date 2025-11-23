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
  
  # have to extend x_values so its 0.01
  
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
  cor(fit, log_RRfit)^2
  
  # get vcov by inverting Fisher information matrix for 
  # a quasipoisson regression
  beta_x <- newbasis %*% newcoef
  exp_beta_x <- exp(beta_x)
  exp_beta_x_mat <- matrix(exp_beta_x, ncol = ncol(newbasis),
                           nrow = nrow(newbasis),
                           byrow = F)
  head(exp_beta_x_mat)
  
  mu_X <- exp_beta_x_mat * newbasis

  head(mu_X)
  any(is.na(mu_X))
  # MINVERSE(MMULT(TRANSPOSE(AH8:AV130),R8:AF130))
  test_vcov <- MASS::ginv(t(mu_X) %*% newbasis)
  
  ## make it psd?
  test_vcov
  
  eig <- eigen(test_vcov, symmetric = TRUE)
  lambda <- eig$values
  lambda[lambda < 1e-10] <- 1e-10  # small floor
  test_vcov_psd <- eig$vectors %*% diag(lambda, ncol(test_vcov)) %*% t(eig$vectors)
  test_vcov_psd
  
  ## check cr
  cp.test = crosspred(
    basis = newbasis,
    coef = newcoef,
    vcov = test_vcov_psd,
    by = 0.1,
    model.link = 'log',
    cen = MMT
  )
  
  plot_df_true = data.frame(
    x = x_values,
    RR = RRfit,
    RRlow = RRlo,
    RRhigh = RRhi,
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
  
  newbasis2_noUHI <- scale(newbasis2_noUHI, center = basiscen, scale = FALSE)
  
  ## check that all AF are positive so you know its been recentered
  af_test <- (1-exp(-newbasis2%*%newcoef))
  summary(af_test)
  
  summary(af_test * deaths)
  sum(af_test *deaths)
  
  ##
  nsim = 1000
  coefsim <- MASS::mvrnorm(nsim,newcoef,test_vcov)
  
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
              diff = AN_diff_metrics))
  
}