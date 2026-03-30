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
  # 
  # 
  # 
  # plot_df_true = data.frame(
  #   x = x_values,
  #   RR = RRfit,
  #   RRlow = RRlo,
  #   RRhigh = RRhi,
  #   model = 'original'
  # )
  # 
  # 
  # 
  # plot_df <- rbind(plot_df_true, plot_df_test)
  # 
  # p1 <- ggplot(plot_df,
  #              aes(x = x, y = RR, ymin = RRlow, ymax = RRhigh)) + 
  #   geom_hline(yintercept = 1, linetype = '11') +
  #   theme_classic() + 
  #   geom_ribbon(aes(fill = model), alpha = 0.2, show.legend = F) + 
  #   geom_line(aes(color = model), show.legend = F) +
  #   facet_wrap(~model, ncol = 2)
  # 
  # p1
  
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
              plot_df_test = plot_df_test))
  
}

get_vcov_ridge <- function(RRhigh, RRlow, newbasis) {
  
  # X: 100 x 4 matrix
  # fit, lower, upper: length 100
  # beta_mean: length 4 (your coefficient means)
  
  alpha <- 0.05
  z <- qnorm(1 - alpha/2)  # 1.96
  
  se_fit  <- (log(RRhigh) - log(RRlow)) / (2 * z)
  v_target <- se_fit^2  # length 100
  
  
  X <- as.matrix(newbasis)
  n <- nrow(X)
  p <- ncol(X)  # should be 4
  
  # indices for lower-triangular (including diagonal) elements of Σ
  idx <- which(lower.tri(matrix(1, p, p), diag = TRUE), arr.ind = TRUE)
  m <- nrow(idx)  # p*(p+1)/2 = 10 when p=4
  
  # Build A so that v_target ≈ A %*% s
  A <- matrix(0, n, m)
  
  for (j in seq_len(m)) {
    k <- idx[j, 1]
    l <- idx[j, 2]
    if (k == l) {
      # diagonal term: x_k^2
      A[, j] <- X[, k]^2
    } else {
      # off-diagonal term appears twice: Σ_kl and Σ_lk
      A[, j] <- 2 * X[, k] * X[, l]
    }
  }
  
  # Solve least squares for s: minimize ||A s - v_target||^2
  # More stable to use lm.fit than solve(t(A)%*%A, ...)
  lambda_ridge <- 1e-6   # very small regularization
  s_hat <- solve(t(A) %*% A + diag(lambda_ridge, ncol(A)),
                 t(A) %*% v_target)
  
  # Reconstruct Σ from s_hat
  Sigma_hat <- matrix(0, p, p)
  for (j in seq_len(m)) {
    k <- idx[j, 1]
    l <- idx[j, 2]
    Sigma_hat[k, l] <- Sigma_hat[l, k] <- s_hat[j]
  }
  Sigma_hat
  
  # Project Σ to be positive semidefinite (clip any small negative eigenvalues)
  eig <- eigen(Sigma_hat, symmetric = TRUE)
  lambda <- eig$values
  lambda[lambda < 1e-10] <- 1e-10  # small floor
  Sigma_psd <- eig$vectors %*% diag(lambda, p) %*% t(eig$vectors)
  Sigma_psd
  
  # Check how well it matches your target variances
  var_fit_hat <- rowSums((X %*% Sigma_psd) * X)  # diag(X Σ X^T)
  summary(var_fit_hat - v_target)
  
  return(Sigma_psd)
}

get_vcov_fisher <- function(newbasis, newcoef) {
  ## I think this will work better if the n is larger
  if(nrow(newbasis) < 1000) warning("potentially low n")
  # get vcov by inverting Fisher information matrix for 
  # a quasipoisson regression
  beta_x <- newbasis %*% newcoef
  exp_beta_x <- exp(beta_x)
  exp_beta_x_mat <- matrix(exp_beta_x, ncol = ncol(newbasis),
                           nrow = nrow(newbasis), byrow = F)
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
}

get_vcov_nloptr <- function(RRfit, RRhigh, RRlow, newbasis) {
  
  ### Now trying to use NLOPTR to solve
  library(nloptr)
  
  ## things you know about the matrix
  ## -- its triangular, so really you just need half of them
  ## -- its all positive
  ## -- and its related to the coefficients somehow 
  ## -- wait you also know X because its newbasis
  
  set.seed(123)
  M   <- matrix(rnorm(25), ncol = 5)
  rr  <- upper.tri(M, diag = TRUE)
  for(i in 1:5) {
    for(j in 1:5) {
      if(!rr[i,j]) M[i,j] = M[j,i]
    }
  }
  M
  
  # so first you need something that just creates a matrix of these
  packSigma <- function(S) {
    S[upper.tri(S, diag = TRUE)]
  }
  M_vec <- packSigma(M)
  M_vec
  
  # unpack
  unpackSigma <- function(theta, p) {
    S <- matrix(0, p, p)
    idx <- which(upper.tri(S, diag = TRUE), arr.ind = TRUE)
    S[idx] <- theta
    S <- S + t(S) - diag(diag(S))
    S
  }
  
  identical(M, unpackSigma(M_vec, 5))
  
  
  ## 
  obj_fun <- function(theta, B, betavar, eps = 1e-6, floor_frac = 0.1) {
    p <- ncol(B)
    Sigma <- unpackSigma(theta, p)
    
    # compute predicted variances
    BSB <- rowSums((B %*% Sigma) * B)   # quadratic form row by row
    pred <- pmax(0, BSB)
    
    # L2 loss
    # sum((pred - betavar)^2)
    
    # choose a floor based on data scale
    floor_val <- floor_frac * median(betavar[betavar > 0])
    
    pred_clamped <- pmax(pred,    floor_val)
    targ_clamped <- pmax(betavar, floor_val)
    
    # log-scale L2 loss
    sum( (log(pred_clamped) - log(targ_clamped))^2 )
  }
  
  
  psd_constraint <- function(theta, B, betavar) {
    p <- ncol(B)
    Sigma <- unpackSigma(theta, p)
    eig <- eigen(Sigma, symmetric = TRUE, only.values = TRUE)$values
    # require all eigenvalues >= 0 ⇒ return < 0 if violated
    return( min(eig) )
  }
  
  
  
  library(nloptr)
  
  ci.level = 0.95
  z <- qnorm(1 - (1 - ci.level)/2)
  log_RRhigh <- log(RRhigh)
  
  se_high <- (log(RRhigh) - log(RRfit))/z
  se_low  <- (log(RRlow) - log(RRfit))/(-z)
  all((se_high - se_low) < 0.00001) # so machine precision identical
  
  betavar <- se_high^2
  
  # Data
  B <- as.matrix(newbasis)
  v <- as.numeric(betavar)
  p <- ncol(B)
  
  # Initial guess: small identity
  set.seed(125)
  n.boot <- 100
  oo <- vector("list", n.boot)
  for(i in 1:n.boot) {
    M   <- matrix(1e-2+rnorm(p^2)*1e-4, ncol = p)
    M
    theta0 <- packSigma(M)
    unpackSigma(theta0, p)
    
    # Set bounds (optional)
    lower_bounds <- rep(0, length(theta0))
    upper_bounds <- rep( Inf, length(theta0))
    
    res <- nloptr(
      x0          = theta0,
      eval_f      = function(t) obj_fun(t, B, v),
      eval_g_ineq = function(t) psd_constraint(t, B, v),
      
      opts = list(
        "maxeval"     = 1000,
        "xtol_rel"    = 1.0e-12,
        'algorithm'   = "NLOPT_LN_COBYLA"   # supports nonlinear constraints
      ),
      
      lb = lower_bounds,
      ub = upper_bounds
    )
    
    # Reconstruct final covariance matrix
    newvcov_hat <- unpackSigma(res$solution, p)
    
    oo[[i]] <- newvcov_hat
  }
  
  Sigma_hat <- Reduce(`+`, oo) / length(oo)
  
  eig <- eigen(Sigma_hat, symmetric = TRUE)
  lambda <- eig$values
  lambda[lambda < 1e-10] <- 1e-10  # small floor
  Sigma_psd <- eig$vectors %*% diag(lambda, p) %*% t(eig$vectors)
  
  return(Sigma_psd)
}

get_vcov_stan <- function(newcoef, newbasis, RRhigh, log_RRfit, ...) {
  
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
  

  # stan_model <- cmdstan_model("find_se.stan")
  
  ## SLOWER SAMPLING
  ## but probably good to do at some point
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

  #
  
  
  # sick that seems to work
  library(tidyverse)
  
  # head(draws_df %>% select(starts_with("vcov_matrix")))
  
  log_vcov_vector <- suppressWarnings(apply(draws_df %>% 
                             select(starts_with("vcov_matrix")), 2, median))
  
  
  test_vcov <- matrix(log_vcov_vector, byrow = F, ncol = K)

  return(test_vcov)
  
}
