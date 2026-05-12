data {
  int<lower=1> N;        // Number of rows of data
  int<lower=1> K;        // Number of model coefficients, NO intercept
  matrix[N, K] X;        // matrix of model parameters, NO intercept
  vector[N] log_RRhigh;  // outcomes
  vector[N] allfit;      // 
  real z;
}

parameters {
  
  // vector[P] log_vcov_vector;
  // https://discourse.mc-stan.org/t/recommended-prior-for-covariance-matrix/2635/2
  // https://discourse.mc-stan.org/t/prior-for-a-covariance-matrix/16226
  
  // seems like i should do the LKJ distribution
  // we recommend using the LKJ distribution and it’s cholesky decomposition
  // https://stla.github.io/stlapblog/posts/StanLKJprior.html
  // https://yingqijing.medium.com/cholesky-factors-of-covariance-and-correlation-matrices-in-stan-37a302d11690
  // https://discourse.pymc.io/t/getting-random-variables-in-my-logp-function-while-using-pymc-extras-statespace/16323/5
  // https://people.clas.ufl.edu/jlichstein/files/Katabuchi_etal_2025_Oecologia_SI.pdf
  // https://www.statsathome.com/2017/06/01/sampling-covariance-matricies-with-fixed-total-variance/
  // https://baylor-ir.tdl.org/server/api/core/bitstreams/8c9a942a-404a-47da-80f0-bc520e43ac7f/content
  // https://utoronto.scholaris.ca/server/api/core/bitstreams/eb6c84be-e3bd-48e6-93c7-5509e7c17fef/content
  

  cholesky_factor_corr[K] Lcorr;   
  vector<lower=0>[K] tau;          

  real<lower=0> sigma;
}

transformed parameters {

  cov_matrix[K] vcov_matrix;

  // Construct covariance = diag(tau) * Lcorr * Lcorr' * diag(tau)
  // I dont think you need to do this twice
  vcov_matrix = quad_form_diag(Omega, tau);

}

model {
  
  // PRIORS
  // https://mc-stan.org/docs/2_32/stan-users-guide-2_32.pdf
  // page 36
  Lcorr ~ lkj_corr_cholesky(2);  // mild regularization. eta (n) is set as mild
  tau ~ cauchy(0, 2.5); // recommended by STAN guide https://mc-stan.org/docs/2_32/stan-users-guide-2_32.pdf pg 36
  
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

  // REJECT BLOCK
    for(k in 1:K) {
    if (is_nan(vcov_matrix[k,1])) reject("vcov_matrix contains NaN");
    if (is_inf(vcov_matrix[k,1])) reject("vcov_matrix contains Inf");
  }
  
  for(n in 1:N) {
    if (is_nan(X[n,1])) reject("X contains NaN");
    if (is_inf(X[n,1])) reject("X contains Inf");
    if (is_nan(tmp[n,1])) reject("tmp has NaN");
    if (is_nan(betavar[n])) reject("betavar has NaN");
    if (is_nan(allfit[n])) reject("betavar has NaN");
    if (is_nan(sqrt(betavar[n]))) reject("sqrt(betavar) has NaN");
    if (is_nan(calc_log_RRhigh[n])) reject("calc_log_RRhigh has NaN");
  }
  ///

  // -> calc_log_RRhigh <- allfit + z * se
  calc_log_RRhigh = allfit + z * sqrt(betavar);
  
  log_RRhigh ~ normal(calc_log_RRhigh, sigma);
}

