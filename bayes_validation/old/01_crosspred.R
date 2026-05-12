function (basis, model = NULL, coef = NULL, vcov = NULL, model.link = NULL, 
          at = NULL, from = NULL, to = NULL, by = NULL, lag, bylag = 1, 
          cen = NULL, ci.level = 0.95, cumul = FALSE) 
{
  type <- 'cb'
  name <- 'cb1.temp'
  basis <- cb1.temp
  

  
  origlag <- switch(type, cb = attr(basis, "lag"), 
                    one = c(0, 0), 
                    gam = if (is.null(basis$lag)) c(0, 0) else basis$lag)
  origlag
  
  lag <- if (missing(lag)) 
    origlag
  else mklag(lag)
  
  if (!all(lag == origlag) && cumul) 
    stop("cumulative prediction not allowed for lag sub-period")
  
  lagfun <- switch(type, cb = attr(basis, "arglag")$fun, one = NULL, 
                   gam = if (basis$dim == 1L) NULL else basis$margin[[2]]$fun)
  

  cond <- if (type == "gam") 
    with(basis, first.para:last.para)
  else if (ncol(basis) == 1L) 
    name
  else if (type == "one") 
    paste(name, "[[:print:]]*b[0-9]{1,2}", sep = "")
  else paste(name, "[[:print:]]*v[0-9]{1,2}\\.l[0-9]{1,2}", 
             sep = "")
  
  if (!is.null(model)) {
    model.class <- class(model)
    coef <- getcoef(model, model.class)
    vcov <- getvcov(model, model.class)
    indcoef <- if (type == "gam") 
      cond
    else grep(cond, names(coef))
    indvcov <- if (type == "gam") 
      cond
    else grep(cond, rownames(vcov))
    coef <- coef[indcoef]
    vcov <- vcov[indvcov, indvcov, drop = FALSE]
    model.link <- getlink(model, model.class, model.link)
  }
  else model.class <- NA
  npar <- if (type == "gam") 
    length(indcoef)
  else ncol(basis)
  
  if (length(coef) != npar || length(coef) != dim(vcov)[1] || 
      any(is.na(coef)) || any(is.na(vcov))) 
    stop("coef/vcov not consistent with basis matrix. See help(crosspred)")
  
  range <- if (type == "gam") 
    range(model$model[[basis$term[1]]])
  else attr(basis, "range")
  
  
  at <- mkat(at, from, to, by, range, lag, bylag)
  predvar <- if (is.matrix(at)) 
    rownames(at)
  else at
  predlag <- seqlag(lag, bylag)
  cen <- mkcen(cen, type, basis, range)
  if (type == "one") 
    attributes(basis)$cen <- NULL
  if (type == "cb") 
    attributes(basis)$argvar$cen <- NULL
  Xpred <- mkXpred(type, basis, at, predvar, predlag, cen)
  matfit <- matrix(Xpred %*% coef, length(predvar), length(predlag))
  matse <- matrix(sqrt(pmax(0, rowSums((Xpred %*% vcov) * Xpred))), 
                  length(predvar), length(predlag))
  rownames(matfit) <- rownames(matse) <- predvar
  colnames(matfit) <- colnames(matse) <- outer("lag", predlag, 
                                               paste, sep = "")
  predlag <- seqlag(lag)
  Xpred <- mkXpred(type, basis, at, predvar, predlag, cen)
  Xpredall <- 0
  if (cumul) {
    cumfit <- cumse <- matrix(0, length(predvar), length(predlag))
  }
  for (i in seq(length(predlag))) {
    ind <- seq(length(predvar)) + length(predvar) * (i - 
                                                       1)
    Xpredall <- Xpredall + Xpred[ind, , drop = FALSE]
    if (cumul) {
      cumfit[, i] <- Xpredall %*% coef
      cumse[, i] <- sqrt(pmax(0, rowSums((Xpredall %*% 
                                            vcov) * Xpredall)))
    }
  }
  allfit <- as.vector(Xpredall %*% coef)
  allse <- sqrt(pmax(0, rowSums((Xpredall %*% vcov) * Xpredall)))
  names(allfit) <- names(allse) <- predvar
  if (cumul) {
    rownames(cumfit) <- rownames(cumse) <- predvar
    colnames(cumfit) <- colnames(cumse) <- outer("lag", seqlag(lag), 
                                                 paste, sep = "")
  }
  list <- list(predvar = predvar)
  if (!is.null(cen)) 
    list$cen <- cen
  list <- c(list, list(lag = lag, bylag = bylag, coefficients = coef, 
                       vcov = vcov, matfit = matfit, matse = matse, allfit = allfit, 
                       allse = allse))
  if (cumul) 
    list <- c(list, list(cumfit = cumfit, cumse = cumse))
  z <- qnorm(1 - (1 - ci.level)/2)
  if (!is.null(model.link) && model.link %in% c("log", "logit")) {
    list$matRRfit <- exp(matfit)
    list$matRRlow <- exp(matfit - z * matse)
    list$matRRhigh <- exp(matfit + z * matse)
    list$allRRfit <- exp(allfit)
    list$allRRlow <- exp(allfit - z * allse)
    names(list$allRRlow) <- names(allfit)
    list$allRRhigh <- exp(allfit + z * allse)
    names(list$allRRhigh) <- names(allfit)
    if (cumul) {
      list$cumRRfit <- exp(cumfit)
      list$cumRRlow <- exp(cumfit - z * cumse)
      list$cumRRhigh <- exp(cumfit + z * cumse)
    }
  }
  else {
    list$matlow <- matfit - z * matse
    list$mathigh <- matfit + z * matse
    list$alllow <- allfit - z * allse
    names(list$alllow) <- names(allfit)
    list$allhigh <- allfit + z * allse
    names(list$allhigh) <- names(allfit)
    if (cumul) {
      list$cumlow <- cumfit - z * cumse
      list$cumhigh <- cumfit + z * cumse
    }
  }
  list$ci.level <- ci.level
  list$model.class <- model.class
  list$model.link <- model.link
  class(list) <- "crosspred"
  return(list)
}