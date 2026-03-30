set.seed(1)

y <- runif(50)
# Do x and y come from the same distribution?
ks.test(x, y)
ks.test(x)

ks.test(x+2, "pgamma", 3, 2) # two-sided, exact

ks.test

# No really what I want is to see if the difference distribution
# has a median that is different than 0

# essentially you want a non-parametric t-test
# but this is a good starting point until you can look it up
x <- rnorm(500, mean = 0, sd = 1)
hist(x)
t1 <- t.test(x)

x <- rnorm(500, mean = 0, sd = 1)
ks.test(x, "pnorm", mean = 0, sd = 0.5, exact = T) 
# p.value is null means not different

# https://www.r-tutor.com/elementary-statistics/non-parametric-methods/mann-whitney-wilcoxon-test
x <- rnorm(500, mean = 0, sd = 1)

wilcox.test(x)$p.value
