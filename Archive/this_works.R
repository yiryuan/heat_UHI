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