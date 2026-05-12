# validation script

library(dlnm)
library(splines)

cb1.temp <- crossbasis(chicagoNMMAPS$temp, lag=3, 
                       argvar=list(df=3, knots = c(-10, 10, 25)),
                       arglag=list(fun="ns"))

model1 <- glm(death ~ cb1.temp + ns(time, 7*14) + dow,
                family = quasipoisson(), chicagoNMMAPS) 


cp <- crosspred(cb1.temp, model1, by = 0.1)

xcen <- cp$predvar[which.min(cp$allRRfit)]

cp <- crosspred(cb1.temp, model1, cen = xcen, by = 0.1)

plot(cp, 'overall')

df <- data.frame(
  RR = cp$allRRfit,
  RRlb = cp$allRRlow,
  RRub = cp$allRRhigh,
  mmt = xcen
)

write.table(x = df, file = "val1.txt", sep = "|", quote = F, row.names = F)
