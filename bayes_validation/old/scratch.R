
## ok so here is the order of operataions

## (1) unpack crosspred (not crossreduce) to get Xpredall so you can get the
##     full coefficinet matrix for basis and lags

at = dlnm:::mkat(at = NULL, 
                 from = NULL, 
                 to = NULL, 
                 by = 0.01, 
                 range = attr(cb1.temp, "range"), 
                 lag = attr(cb1.temp, "lag"), 
                 bylag = 1)

predlag = dlnm:::seqlag(attr(cb1.temp, "lag"), by = 1)
predvar = at

Xpred <- dlnm:::mkXpred('cb', cb1.temp, 
                        at = at, 
                        predvar = predvar, 
                        predlag = predlag, 
                        cen = mmt)
Xpredall <- 0
for (i in seq(length(predlag))) {
  ind <- seq(length(predvar)) + length(predvar) * (i - 1)
  Xpredall <- Xpredall + Xpred[ind, , drop = FALSE]
}
head(Xpredall)

qr_rank <- qr(Xpredall)$rank
p       <- ncol(Xpredall)

qr_rank
p

XtX <- crossprod(Xpredall)  # t(X) %*% X
det(XtX)

# allfit <- as.vector(Xpredall %*% coef)
allfit <- as.vector(Xpredall %*% coef(model1)[2:11])
allRRfit <- exp(allfit)
head(cbind(allRRfit, cp$allRRfit))


true_RRfit <- cp$allRRfit
log_true_RRfit <- log(true_RRfit)
xcoef <- ginv(Xpredall) %*% log_true_RRfit

allfit_test <- as.vector(Xpredall %*% xcoef)
allRRfit_test <- exp(allfit_test)
head(cbind(allRRfit_test, true_RRfit))

allfit_test <- as.vector(Xpredall %*% coef(model1)[2:11])
allRRfit_test <- exp(allfit_test)
head(cbind(allRRfit_test, true_RRfit))


beta_hat <- solve(t(Xpredall) %*% Xpredall,
                  t(Xpredall) %*% allfit)
beta_hat

beta_hat <- solve(Xpredall, allfit)

beta_hat <- qr.solve(Xpredall, log(allfit))

beta_hat <- MASS::ginv(Xpredall) %*% exp(allfit)
beta_hat
coef(cp)

dim(ginv(Xpredall))
dim(log_RRfit)
log_RRfit <- log(cp$allRRfit)
length(log_RRfit)
newcoef_full <- ginv(Xpredall) %*% as.matrix(log_RRfit)

cbind(newcoef_full, coef(cr))


## (2) then you can get the full vcov by doing what is in the dlnm spreadsheet
##     for poisson -- inverse transpose (muX *x)

## (3) then you can calculate the M matrix because you know the lags

## (4) then you can calculate the newvocv using M and vcov. 

## (5) Once you have newvcov with CR you can do MVNORM and estimate the
##     confidence interval on the attributable numbers.

## (*) you can confirm that this correct by checking against SE
##     its weird that you dont actually use RRlow and RRhigh but the truth
##     is that there would be infinite solutions for this. I suppose you could
##     try using STAN to see if one is better but there is nothing to constrain
##     them




### Get the centered and scaled basis

# For RR, change back to log space
log_RRfit <- log(RRfit)


# next, reverse this
# fit <- as.vector(newbasis %*% newcoef)
## how good this is is a function of the resolution of X
library(MASS)

cb1.temp.mat <- as.matrix(cb1.temp)[(maxlag+1):nrow(cb1.temp), ]
log_RRfit_safe <- log_RRfit[(maxlag+1):nrow(cb1.temp)]

newcoef_full <- ginv(cb1.temp.mat) %*% log_RRfit_safe
newcoef_full
coef(model1)[1:11]
cbind(newcoef_full, coef(model1)[2:11])

# =============================================================================
# /////////////////////////////////////////////////////////////////////////////
# Get the VCOV, 
# you know that the top half is the same as the lower half
# so knowing that should get you some of the way, 
# and then you can use nloptr
#
# https://web.stanford.edu/~mrosenfe/soc_meth_proj3/matrix_OLS_NYU_notes.pdf#page=8.09
# can y ou figure out some way to reduce the search space?
# you have the basis matrix and the coefficients , you should be able to 
# invert this and get what it is
#
#
# wait ... could you write some STAN code for this ...
# and that would tie in beta because each one has a standard error right?
# right its because beta is a random variable
# and the VCOV gives you back 
# i mean you'd have to know what it is
# and its not hierachical, so you'd have to either
# (1) write the GLM algorithm in 
#
# no no no, i think you can do this in OLS with newbasis
# 
# ok ok so y is logRR, and this is normally distributed
#
# **********
# no no no, 
# the target is log_RR_high, which is normal
# and the parameters are the vcov of the glm?
# and the the thing is its related right
# https://www.geeksforgeeks.org/maths/covariance-matrix/
# 
#
# Another option is you can MVNORM the curves? because you know each one is 
# a bell curve, so you could just take smoothed random draws?
# is this a Gaussian process? 
#
# /////////////////////////////////////////////////////////////////////////////
# =============================================================================


# that M matrix iin there somewhere

# i mean, why couldn't you just solve for the original matrix?
# why do you have to do the CR? the exposure response surface should be
# roughly the same

# because if you solve for the original surface
# you can then do spreadsheet thing poisson 
# and then work forwards to get all the components
# and you have the temperature time-series so 
# and sure it might not be exact if you aren't using the same years
# but it should be close


cb1.temp <- crossbasis(chicagoNMMAPS$temp, 
                       lag=maxlag, 
                       argvar=list(fun = argfun, 
                                   knots = argknots, degree = degree),
                       arglag=list(fun=lagfun))

# i mean, just try it right?
dim(newcoef)
dim(newbasis)

beta_x <-  newbasis %*% newcoef
mux <- exp(beta_x)
mux_X <- matrix(0, ncol = ncol(newbasis), nrow = nrow(newbasis))
for(i in 1:nrow(mux_X)) {
  for(j in 1:ncol(mux_X)) {
    mux_X[i,j] = mux[i] * newbasis[i,j]
  }
}
dim(mux_X)
dim(t(mux_X))
xvcovx <- ginv(t(mux_X) %*% newbasis)
xvcovx

vcov(cr)

test_betavar <- pmax(0, rowSums((newbasis %*% xvcovx) * newbasis))

true_betavar <- pmax(0, rowSums((newbasis %*% vcov(cr)) * newbasis))

head(cbind(test_betavar, true_betavar))
cor(test_betavar, true_betavar)

# seems like its 

dim(ginv(t(newbasis) %*% newbasis))

ginv(t(newbasis) %*% newbasis) 

# minverse(tranpose(X * B) %*% X)
dim(t(newbasis %*% newcoef))
dim(newbasis)
muX <- 
  ttcov <- ginv(t(newcoef * newbasis) %*% newbasis)
ttcov


ci.level = 0.95
z <- qnorm(1 - (1 - ci.level)/2)
log_RRhigh <- log(RRhigh)

se_high <- (log_RRhigh - log_RRfit)/z
se_low  <- (log_RRlow - log_RRfit)/(-z)
all((se_high - se_low) < 0.00001) # so machine precision identical

betavar <- se_high^2
length(betavar)

## OK so here's what it should be
##
# betavar = pmax(0, rowSums((newbasis %*% newvcov) * newbasis))

dim(newbasis)
dim(vcov(cr))
dim(newbasis %*% vcov(cr))



##
true_betavar <- pmax(0, rowSums((newbasis %*% vcov(cr)) * newbasis))
head(true_betavar)
head(betavar)
cor(true_betavar, betavar)^2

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
obj_fun <- function(theta, B, betavar) {
  p <- ncol(B)
  Sigma <- unpackSigma(theta, p)
  
  # compute predicted variances
  BSB <- rowSums((B %*% Sigma) * B)   # quadratic form row by row
  pred <- pmax(0, BSB)
  
  # L2 loss
  sum((pred - betavar)^2)
}


psd_constraint <- function(theta, B, betavar) {
  p <- ncol(B)
  Sigma <- unpackSigma(theta, p)
  eig <- eigen(Sigma, symmetric = TRUE, only.values = TRUE)$values
  # require all eigenvalues >= 0 ⇒ return < 0 if violated
  return( min(eig) )
}



library(nloptr)

# Data
B <- as.matrix(newbasis)
v <- as.numeric(betavar)
p <- ncol(B)

# Initial guess: small identity
set.seed(125)
n.boot <- 200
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
      "maxeval" = 300,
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

avg_matrix <- Reduce(`+`, oo) / length(oo)

avg_matrix
vcov(cr)


test_betavar <- pmax(0, rowSums((newbasis %*% avg_matrix) * newbasis))

head(cbind(test_betavar, true_betavar))

cor(test_betavar, true_betavar)
