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

se_high <- (log(RRhigh) - log_RRfit)/z
se_low  <- (log(RRlow) - log_RRfit)/(-z)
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

Sigma_psd