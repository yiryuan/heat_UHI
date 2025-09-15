# =============================================================================
basis = cb1.temp
model = model1 
type = "overall" 
value = NULL 
coef = NULL 
vcov = NULL
model.link = NULL
at = NULL
from = NULL
to = NULL
by = NULL
bylag = 1
cen = NULL
ci.level = 0.95
# =============================================================================
if (all(class(basis) != "crossbasis")) {
  stop("the first argument must be an object of class 'crossbasis'")
}

name <- 'cb1.temp'

attr <- attributes(basis)

if (ncol(basis) == 1) cond <- name

if (is.null(model) && (is.null(coef) || is.null(vcov))) {
  stop("At least 'model' or 'coef'-'vcov' must be provided")
}

type <- match.arg(type, c("overall", "var", "lag"))

if (type != "overall") {
  if (is.null(value)) 
    stop("'value' must be provided for type 'var' or 'lag'")
  else if (!is.numeric(value) || length(value) > 1) {
    stop("'value' must be a numeric scalar")
  }
  if (type == "lag" && (any(value < attr$lag[1]) || any(value > 
                                                        attr$lag[2]))) {
    stop("'value' of lag-specific effects must be within the lag range")
  }
} else value <- NULL

# lag <- 
#   attr$lag
# } else {
#   mklag(lag)
# }
lag = attr$lag

if (any(lag != attr$lag) && attr$arglag$fun == "integer") 
  stop("prediction for lag sub-period not allowed for type 'integer'")

if (!is.numeric(ci.level) || ci.level >= 1 || ci.level <= 
    0) {
  stop("'ci.level' must be numeric and between 0 and 1")
}

cond <- if (ncol(basis) == 1L) {
  name
} else {
  paste(name, "[[:print:]]*v[0-9]{1,2}\\.l[0-9]{1,2}", 
           sep = "")
}

# ******
getcoef <- function (model, class) 
{
  coef <- if (any(class %in% c("glm", "gam", "coxph"))) 
    coef(model)
  else if (any(class %in% c("lme", "lmerMod", "glmerMod", "lmerModLmerTest"))) 
    fixef(model)
  else tryCatch(coef(model), error = function(w) "error")
  if (identical(coef, "error")) 
    stop("methods for coef() and vcov() must ", "exist for the class of object 'model'. If not, extract them manually and ", 
         "use the arguments 'coef' and 'vcov'")
  return(coef)
}
getvcov <- function (model, class) 
{
  vcov <- if (any(class %in% c("lm", "glm", "lme", "coxph")) && 
              !identical(class, c("gee", "glm"))) 
    vcov(model)
  else if (identical(class, c("gee", "glm"))) 
    model$robust.variance
  else if (any(class %in% c("lmerMod", "glmerMod", "lmerModLmerTest"))) 
    as.matrix(vcov(model))
  else tryCatch(vcov(model), error = function(w) "error")
  if (identical(vcov, "error")) 
    stop("methods for coef() and vcov() must ", "exist for the class of object 'model'. If not, extract them manually and ", 
         "use the arguments 'coef' and 'vcov'")
  return(vcov)
}
getlink <- function (model, class, model.link = NULL) 
{
  if (!is.null(model.link)) 
    return(model.link)
  link <- if (all(class %in% c("lm")) || all(class %in% c("lme")) || 
              any(class %in% "nlme") || any(class %in% "lmerMod")) 
    "identity"
  else if (any(class %in% c("clogit"))) 
    "logit"
  else if (any(class %in% c("coxph"))) 
    "log"
  else if (any(class %in% c("glm")) || any(class %in% c("glmmPQL"))) 
    model$family$link
  else if (any(class %in% c("glmerMod"))) 
    model@resp$family$link
  else NA
  return(link)
}
# ******

if (!is.null(model)) {
  model.class <- class(model)
  coef <- getcoef(model, model.class)
  vcov <- getvcov(model, model.class)
  indcoef <- grep(cond, names(coef))
  indvcov <- grep(cond, rownames(vcov))
  coef <- coef[indcoef]
  vcov <- vcov[indvcov, indvcov, drop = FALSE]
  model.link <- getlink(model, model.class)
} else {
  model.class <- NA
}

npar <- if (type == "gam") {
  length(indcoef)
} else {
  ncol(basis)
}

if (length(coef) != npar || length(coef) != dim(vcov)[1] || 
    any(is.na(coef)) || any(is.na(vcov))) {
  stop("coef/vcov do not consistent with basis matrix. See help(crossreduce)")
}

if (is.matrix(at)) {
  stop("argument 'at' must be a vector")
}

# ******************
mkat <- function (at, from, to, by, range, lag, bylag) 
{
  if (is.null(at)) {
    if (is.null(from)) 
      from <- range[1]
    if (is.null(to)) 
      to <- range[2]
    nobs <- ifelse(is.null(by), 50, max(1, diff(range)/by))
    pretty <- pretty(c(from, to), n = nobs)
    pretty <- pretty[pretty >= from & pretty <= to]
    at <- if (is.null(by)) 
      pretty
    else seq(from = min(pretty), to = to, by = by)
  }
  else if (is.matrix(at)) {
    if (dim(at)[2] != diff(lag) + 1L) 
      stop("matrix in 'at' must have ncol=diff(lag)+1")
    if (bylag != 1) 
      stop("'bylag!=1 not allowed with 'at' in matrix form")
    if (is.null(rownames(at))) 
      rownames(at) <- seq(nrow(at))
  }
  else at <- sort(unique(at))
  return(at)
}
mkcen <- function (cen, type, basis, range) 
{
  if (nocen <- is.null(cen)) 
    cen <- switch(type, cb = attributes(basis)$argvar$cen, 
                  one = attributes(basis)$cen, gam = NULL)
  fun <- switch(type, cb = attributes(basis)$argvar$fun, one = attributes(basis)$fun, 
                gam = basis$margin[[1]]$fun)
  if (!is.null(fun) && fun %in% c("thr", "strata", "integer", 
                                  "lin")) {
    if (is.logical(cen)) 
      cen <- NULL
  }
  else {
    if (is.null(cen) || (is.logical(cen) && cen)) 
      cen <- median(pretty(range))
    if (is.logical(cen) && !cen) 
      cen <- NULL
  }
  int <- switch(type, cb = attributes(basis)$argvar$intercept, 
                one = attributes(basis)$intercept, gam = basis$margin[[1]]$intercept)
  if (is.logical(int) && int) 
    cen <- NULL
  if (nocen && !is.null(cen)) 
    message("centering value unspecified. Automatically set to ", 
            cen)
  return(cen)
}
# ******************

  
range <- attr$range
at <- mkat(at, from, to, by, range, lag, bylag)
cen <- mkcen(cen, type = "cb", basis, range)
attributes(basis)$argvar$cen <- attr$argvar$cen <- NULL

# *************
seqlag = function (lag, by = 1) {
  seq(from = lag[1], to = lag[2], by = by)
}
# *************


# if (type == "overall") {
lagbasis <- do.call("onebasis", c(list(x = seqlag(lag)), 
                                  attr$arglag))
  
M <- diag(ncol(basis)/ncol(lagbasis)) %x% (t(rep(1, diff(lag) + 
                                                   1)) %*% lagbasis)

newbasis <- do.call("onebasis", c(list(x = at), attr$argvar))

if (!is.null(cen)) {
  
  basiscen <- do.call("onebasis", c(list(x = cen), 
                                    attr$argvar))
  
  newbasis <- scale(newbasis, center = basiscen, scale = FALSE)
}

# } else if (type == "lag") {
#   lagbasis <- do.call("onebasis", c(list(x = value), attr$arglag))
#   M <- diag(ncol(basis)/ncol(lagbasis)) %x% lagbasis
#   newbasis <- do.call("onebasis", c(list(x = at), attr$argvar))
#   if (!is.null(cen)) {
#     basiscen <- do.call("onebasis", c(list(x = cen), 
#                                       attr$argvar))
#     newbasis <- scale(newbasis, center = basiscen, scale = FALSE)
#   }
# } else if (type == "var") {
#   varbasis <- do.call("onebasis", c(list(x = value), attr$argvar))
#   if (!is.null(cen)) {
#     basiscen <- do.call("onebasis", c(list(x = cen), 
#                                       attr$argvar))
#     varbasis <- scale(varbasis, center = basiscen, scale = FALSE)
#   }
#   M <- varbasis %x% diag(ncol(basis)/ncol(varbasis))
#   newbasis <- do.call("onebasis", c(list(x = seqlag(lag, 
#                                                     bylag)), attr$arglag))
# }

dimnames(newbasis) <- list(seq(nrow(newbasis)), paste0("b", 
                                                       seq(ncol(newbasis))))
newcoef <- as.vector(M %*% coef)
names(newcoef) <- colnames(newbasis)
newvcov <- M %*% vcov %*% t(M)
dimnames(newvcov) <- list(colnames(newbasis), colnames(newbasis))
fit <- as.vector(newbasis %*% newcoef)
se <- sqrt(pmax(0, rowSums((newbasis %*% newvcov) * newbasis)))

if (type == "var") {
  names(fit) <- names(se) <- outer("lag", seqlag(lag, bylag), 
                                   paste, sep = "")
} else {
  names(fit) <- names(se) <- at
}

list <- list(coefficients = newcoef, vcov = newvcov, basis = newbasis, 
             type = type, value = value)

if (type != "var") 
  list$predvar <- at

if (!is.null(cen)) 
  list$cen <- cen

list <- c(list, list(lag = lag, bylag = bylag, fit = fit, 
                     se = se))
z <- qnorm(1 - (1 - ci.level)/2)

if (model.link %in% c("log", "logit")) {
  list$RRfit <- exp(fit)
  list$RRlow <- exp(fit - z * se)
  names(list$RRlow) <- names(fit)
  list$RRhigh <- exp(fit + z * se)
  names(list$RRhigh) <- names(fit)
} else {
  list$low <- fit - z * se
  names(list$low) <- names(fit)
  list$high <- fit + z * se
  names(list$high) <- names(fit)
}

list$ci.level <- ci.level
list$model.class <- model.class
list$model.link <- model.link
class(list) <- "crossreduce"
list
