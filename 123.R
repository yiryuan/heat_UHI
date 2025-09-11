#### ============================ ####
####     MODEL DIAGNOSTIC SCRIPT   ####
#### ============================ ####


library(car)       
library(MASS)    
library(gratia)    
library(coda)      
library(bkmrhat)  

#### ----------------------------
#### 1. LINEAR REGRESSION CHECKS
#### ----------------------------


model_lm <- single_lm_As


par(mfrow=c(2,2))
plot(model_lm)  # shows residuals vs fitted, Q-Q, scale-location, leverage


vif(model_lm)


cooksd <- cooks.distance(model_lm)
plot(cooksd, type="h", main="Cook's Distance", ylab="Cook's D")
abline(h = 4/length(cooksd), col="red", lty=2)


influential_points <- which(cooksd > (4/length(cooksd)))
print(influential_points)


influential_points <- c(10, 44, 78, 82, 110, 122, 129, 130, 214, 217, 286, 291, 294)

lm_no_infl <- update(single_lm_As, subset = -influential_points)

summary(lm_no_infl)
confint(lm_no_infl)


#### ----------------------------
#### 2. GAM DIAGNOSTICS
#### ----------------------------

# Replace with your GAM object (e.g., gam.mult)
model_gam <- gam.mult

# Summary of GAM: Check EDF (Effective Degrees of Freedom)
summary(model_gam)$s.table

# Check GAM diagnostics
gam.check(model_gam)  # Residuals, EDFs, k-index, etc.

# Plot residuals
appraise(model_gam)   # nicer residual diagnostic plots

# Draw smooths
draw(model_gam)       # visualization of spline terms

#### ----------------------------
#### 3. BKMR MCMC DIAGNOSTICS
#### ----------------------------

# For 3-chain BKMR object: replace with your object
# Required libraries (if not already loaded)
library(coda)
library(bkmr)
library(bkmrhat)

# 1. CONVERGENCE DIAGNOSTICS
# Convert to coda object (MCMC list for each chain)
fitkm_prim_3_coda <- as.mcmc.list(fitkm_cont_3_222, iterstart = 25001)

# Plot traceplots to visually assess chain mixing
dev.new()
par(mfrow=c(3,3))
traceplot(fitkm_prim_3_coda, main = "Traceplots: Individual Chains")

# Gelman-Rubin convergence diagnostic (R-hat close to 1 is ideal)
gelman_results <- gelman.diag(fitkm_prim_3_coda)
print("Gelman Diagnostics (R-hat):")
print(gelman_results)

# 2. EFFICIENCY DIAGNOSTICS
# Effective sample sizes
ess <- effectiveSize(fitkm_prim_3_coda)
print("Effective Sample Sizes:")
print(summary(ess))

# 3. AUTOCORRELATION (for combined chains)
mcmcobj_cont_all_chainsCOMBO <- as.mcmc(bigkm_222, iterstart=75001)

dev.new()
par(mfrow=c(4,4))
autocorr.plot(mcmcobj_cont_all_chainsCOMBO, main = "Autocorrelation (Combined Chains)")

# 4. CROSS-CORRELATION
dev.new()
par(mfrow=c(1,1))
crosscorr.plot(mcmcobj_cont_all_chainsCOMBO, main = "Cross-correlation (Combined Chains)")

# Optional: Density plots (can be overwhelming with many parameters)
dev.new()
par(mfrow=c(3,3))
densplot(fitkm_prim_3_coda, main = "Density Plots")

# 5. POSTERIOR PREDICTIVE CHECK (Optional, for visual model fit)
fitted_vals <- fitted(fitkm_cont_3_222)
dev.new()
plot(y, rowMeans(fitted_vals), 
     xlab = "Observed eGFR", 
     ylab = "Predicted eGFR", 
     main = "Observed vs Predicted eGFR",
     pch = 19, col = "blue")
abline(0, 1, col = "red", lwd = 2)

# 6. SUMMARY OF PIPs (Posterior Inclusion Probabilities)
print("Posterior Inclusion Probabilities:")
ExtractPIPs(bigkm_222)

#### ----------------------------
#### END OF DIAGNOSTIC SCRIPT
#### ----------------------------



