functions {
  matrix get_vcov_matrix(vector log_vcov_vector, int K) {
    matrix[K, K] vcov_matrix;
    int idx;
    idx = 1;
    
    for(i in 1:K) {
      for(j in 1:K) {
        if(j >= i) {
          vcov_matrix[i, j] = exp(log_vcov_vector[idx]);
          idx = idx + 1;
        } 
      }
    }
    idx = 1;
    for(j in 1:K) {
      for(i in 1:K) {
        if(i >= j) {
          vcov_matrix[i, j] = exp(log_vcov_vector[idx]);
          idx = idx + 1;
        } 
      }
    }
    return vcov_matrix;
  }
}

data {
  int<lower=1> N;        // Number of rows of data
  int<lower=1> K;        // Number of model coefficients, NO intercept
  int<lower=1> P;        // Number of model coefficients, NO intercept
  matrix[N, K] X;        // matrix of model parameters, NO intercept
  vector[N] log_RRhigh;  // outcomes
  vector[N] allfit;      // 
  real z;
}

parameters {
  //vector[P] log_vcov_vector;
  cov_matrix[K] vcov_matrix;
  real<lower=0> sigma;
}



model {
  
  // Distribution
  // vcov_matrix ~ normal(0, 1);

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

  // -> calc_log_RRhigh <- allfit - z * se
  calc_log_RRhigh = allfit - z * sqrt(betavar);
  
  log_RRhigh ~ normal(calc_log_RRhigh, sigma);
}

