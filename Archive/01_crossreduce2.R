# function (basis, model = NULL, type = "overall", value = NULL, 
#           coef = NULL, vcov = NULL, model.link = NULL, at = NULL, from = NULL, 
#           to = NULL, by = NULL, lag, bylag = 1, cen = NULL, ci.level = 0.95) 
# {

basis = cb1.temp
model = model1
type = 'overall'
lag = NULL
at = NULL
from = NULL
to = NULL
by = NULL
cen = NULL

  # if (all(class(basis) != "crossbasis")) {
  #   stop("the first argument must be an object of class 'crossbasis'")
  # }
  name <- "cb1.temp"
  attr <- attributes(basis)
  
  # if (ncol(basis) == 1) cond <- name
  
  
  # if (is.null(model) && (is.null(coef) || is.null(vcov))) {
  #   stop("At least 'model' or 'coef'-'vcov' must be provided")
  # }
  type <- match.arg(type, c("overall", "var", "lag"))
  value <- NULL
  
  lag <- attr$lag
  
  ci.level = 0.95
  
  cond <- if (ncol(basis) == 1L) {
    name
  } else {
    paste(name, "[[:print:]]*v[0-9]{1,2}\\.l[0-9]{1,2}", sep = "")
  }
  cond
  
  
  ##
  model.class <- class(model)
  coef <- dlnm:::getcoef(model, model.class)
  vcov <- dlnm:::getvcov(model, model.class)
  indcoef <- grep(cond, names(coef))
  indvcov <- grep(cond, rownames(vcov))
  coef <- coef[indcoef]
  vcov <- vcov[indvcov, indvcov, drop = FALSE]
  model.link <- dlnm:::getlink(model, model.class)

  
  ##
  npar <- if (type == "gam") {
    length(indcoef)
  } else {ncol(basis)}
  
  ##
  # if (length(coef) != npar || length(coef) != dim(vcov)[1] || 
  #     any(is.na(coef)) || any(is.na(vcov))) 
  #   stop("coef/vcov do not consistent with basis matrix. See help(crossreduce)")
  # 
  # if (is.matrix(at)) 
  #   stop("argument 'at' must be a vector")
  
  range <- attr$range
  at <- dlnm:::mkat(at, from, to, by, range, lag, bylag)
  cen <- dlnm:::mkcen(cen, type = "cb", basis, range)
  
  attributes(basis)$argvar$cen <- attr$argvar$cen <- NULL
  
  if (type == "overall") {
    lagbasis <- do.call("onebasis", c(list(x = dlnm:::seqlag(lag)), attr$arglag))
    M <- diag(ncol(basis)/ncol(lagbasis)) %x% (t(rep(1, diff(lag) + 1)) %*% lagbasis)
    newbasis <- do.call("onebasis", c(list(x = at), attr$argvar))
    if (!is.null(cen)) {
      basiscen <- do.call("onebasis", c(list(x = cen), attr$argvar))
      newbasis <- scale(newbasis, center = basiscen, scale = FALSE)
    }
  }
  
  
  newcoef <- as.vector(M %*% coef)
  names(newcoef) <- colnames(newbasis)
  newvcov <- M %*% vcov %*% t(M)
  
  newvcov
  

  fit <- as.vector(newbasis %*% newcoef)
  
  se <- sqrt(pmax(0, rowSums((newbasis %*% newvcov) * newbasis)))
  

  # list <- list(coefficients = newcoef, vcov = newvcov, basis = newbasis, 
  #              type = type, value = value)
  


  z <- qnorm(1 - (1 - ci.level)/2)

  RRfit <- exp(fit)
  RRlow <- exp(fit - z * se)

  RRhigh <- exp(fit + z * se)


