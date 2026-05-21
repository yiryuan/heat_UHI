data {
  int<lower=1> N;        // Number of rows of data
  int<lower=1> K;        // Number of model coefficients, NO intercept
  matrix[N, K] X;        // matrix of model parameters, NO intercept
  vector[N] log_RRhigh;  // outcomes
  vector[N] allfit;      // 
  real z;
}

parameters {
  cov_matrix[K] vcov_matrix;
  real<lower=0.001> sigma;
}

model {
  
  // PRIORS
  // https://mc-stan.org/docs/2_32/stan-users-guide-2_32.pdf
  // page 36

  // Distribution
  //for(k in 1:K) {
  //  vcov_matrix[k, ] ~ gamma(2, 3);
  //}

  // Targets
  // -> take the exp so they are all positive
  // -> convert to matrix


  // vcov_matrix = get_vcov_matrix(log_vcov_vector, K);
  
  // then:
  // -> betavar = pmax(0, rowSums((newbasis %*% vcov_matrix) * newbasis))
  // newbasis is 6000 x 4 ,and vcov is 4x4 so the inner is
  // 6000 x 4, and then outside is 6000 x 4
  // -> se = sqrt(betavar)
  vector[N] betavar;
  matrix[N, K] tmp;
  vector[N] calc_log_RRhigh;

  // tmp = newbasis %*% vcov_matrix
  tmp = X * vcov_matrix;
  
  // rowSums( (newbasis %*% vcov_matrix) * newbasis )
  // pmax(0, ...)
  // once again, fmax doesn't work
  for(n in 1:N) {
    
    // rowSum
    betavar[n] = 0;
    for(k in 1:K) {
      betavar[n] = betavar[n] + tmp[n, k] * X[n, k];
    }
    
    // pmax
    if(0 > betavar[n]) {
      betavar[n] = 0;
    }
    
  }

  // -> calc_log_RRhigh <- allfit + z * se
  calc_log_RRhigh = allfit + z * sqrt(betavar);
  
    // REJECT BLOCK
   for(k in 1:1) {
      
    if (is_nan(vcov_matrix[k,1])) reject("vcov_matrix contains NaN");
    if (is_inf(vcov_matrix[k,1])) reject("vcov_matrix contains Inf");
  }
  
  for(n in 1:1) {
    if (is_nan(X[n,1])) reject("X contains NaN");
    if (is_inf(X[n,1])) reject("X contains Inf");
    if (is_nan(tmp[n,1])) reject("tmp has NaN");
    if (is_nan(betavar[n])) reject("betavar has NaN");
    if (is_nan(allfit[n])) reject("betavar has NaN");
    if (is_nan(sqrt(betavar[n]))) reject("sqrt(betavar) has NaN");
    if (is_nan(calc_log_RRhigh[n])) reject("calc_log_RRhigh has NaN");
  }
  ///
  
  log_RRhigh ~ normal(calc_log_RRhigh, sigma);
}

