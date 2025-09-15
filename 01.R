
library(dlnm)

cb1.pm <- crossbasis(chicagoNMMAPS$pm10, lag=15, argvar=list(fun="lin"),
                     arglag=list(fun="poly",degree=4))

cb1.temp <- crossbasis(chicagoNMMAPS$temp, lag=3, argvar=list(df=5),
                       arglag=list(fun="strata",breaks=1))

library(splines)

model1 <- glm(death ~ cb1.pm + cb1.temp + ns(time, 7*14) + dow,
              family=quasipoisson(), chicagoNMMAPS)

cb1.temp

pred1.temp <- crosspred(cb1.temp, model1, cumul=TRUE)
plot(pred1.temp, "overall", main = 'crosspred')

# essentially, we have plot, and cb1, 
# and we want to re-create model1 ** and we also know the format of model1
# I'm pretty sur we can calculate what the basis matrix is supposed to be
cr <- crossreduce(cb1.temp, model1)
plot(cr, ylab = 'RR', main = 'crossreduce')
cr$basis


xx <- cr$predvar
scale(ns(xx, df = 5))
