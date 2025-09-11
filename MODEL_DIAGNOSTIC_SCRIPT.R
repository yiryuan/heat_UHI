#### ============================ ####
####     MODEL DIAGNOSTIC SCRIPT   ####
#### ============================ ####

# Load required packages
library(car)        
library(MASS)      
library(gratia)    
library(coda)      
library(bkmrhat) 

#### -----------------------------------------------
#### 1. LINEAR REGRESSION DIAGNOSTICS (OLS model)
#### -----------------------------------------------

# Assign your linear model object
model_lm <- single_lm_As

# Plot default regression diagnostics:
# - Residuals vs Fitted: check linearity and homoscedasticity
# - Q-Q plot: check normality of residuals
# - Scale-Location: check spread of residuals
# - Residuals vs Leverage: detect influential points
par(mfrow = c(2,2))
plot(model_lm)

# Check multicollinearity among predictors using VIF 
vif(model_lm)

# Identify influential observations using Cook’s distance
cooksd <- cooks.distance(model_lm)
plot(cooksd, type = "h", main = "Cook's Distance", ylab = "Cook's D")
abline(h = 4/length(cooksd), col = "red", lty = 2)  # Threshold for influence

# Print observations with high Cook's D
influential_points <- which(cooksd > (4/length(cooksd)))
print(influential_points)

#Refit the model excluding these influential observations
influential_points <- c(10, 44, 78, 82, 110, 122, 129, 130, 214, 217, 286, 291, 294)
lm_no_infl <- update(single_lm_As, subset = -influential_points)

# Summarize the new model without influential points
summary(lm_no_infl)
confint(lm_no_infl)  # Confidence intervals for coefficients

#### ----------------------------
#### 2. GAM MODEL DIAGNOSTICS
#### ----------------------------

# Assign your GAM model object
model_gam <- gam.mult

# View smooth term summaries including EDF (Effective Degrees of Freedom)
summary(model_gam)$s.table

# Run default GAM diagnostic checks:
# - Residual patterns
# - EDF adequacy
# - k-index test (basis dimension)
gam.check(model_gam)

# Display a set of clean diagnostic plots for GAM model
appraise(model_gam)

# Visualize estimated smooth terms
draw(model_gam)

#### -------------------------------------
#### 3. BKMR MODEL DIAGNOSTICS (MCMC)
#### -------------------------------------

# Start diagnostics after burn-in (e.g., from iteration 25,001)
fitkm_prim_3_coda <- as.mcmc.list(fitkm_cont_3_222, iterstart = 25001)

# Traceplots: assess convergence and mixing of each chain
dev.new()
par(mfrow = c(3,3))
traceplot(fitkm_prim_3_coda, main = "Traceplots: Individual Chains")

# Gelman-Rubin diagnostic (R̂): values close to 1 suggest convergence
gelman_results <- gelman.diag(fitkm_prim_3_coda)
print("Gelman Diagnostics (R-hat):")
print(gelman_results)

# Effective Sample Size (ESS): higher values indicate better precision
ess <- effectiveSize(fitkm_prim_3_coda)
print("Effective Sample Sizes:")
print(summary(ess))

# Combine chains to evaluate joint behavior across chains
mcmcobj_cont_all_chainsCOMBO <- as.mcmc(bigkm_222, iterstart = 75001)

# Autocorrelation plot: shows lag-dependence within chains
dev.new()
par(mfrow = c(4,4))
autocorr.plot(mcmcobj_cont_all_chainsCOMBO, main = "Autocorrelation (Combined Chains)")

# Cross-correlation between parameters: high values may suggest redundancy or collinearity
dev.new()
par(mfrow = c(1,1))
crosscorr.plot(mcmcobj_cont_all_chainsCOMBO, main = "Cross-correlation (Combined Chains)")

# Density plots of posterior distributions
# Flat or irregular plots may suggest poor convergence or identifiability
dev.new()
par(mfrow = c(3,3))
densplot(fitkm_prim_3_coda, main = "Density Plots")

#  Posterior predictive check (observed vs predicted values)
# Helps assess model fit visually
fitted_vals <- fitted(fitkm_cont_3_222)
dev.new()
plot(y, rowMeans(fitted_vals), 
     xlab = "Observed eGFR", 
     ylab = "Predicted eGFR", 
     main = "Observed vs Predicted eGFR",
     pch = 19, col = "blue")
abline(0, 1, col = "red", lwd = 2)

# Posterior Inclusion Probabilities (PIPs): importance of each exposure variable
print("Posterior Inclusion Probabilities:")
ExtractPIPs(bigkm_222)

#### ----------------------------
#### END OF DIAGNOSTIC SCRIPT
#### ----------------------------
