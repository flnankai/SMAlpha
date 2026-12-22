library(SMAlpha)
d <- alpha_data()
i <- 1:80
y <- d$Y[i, ]
f <- d$F[i, ]
print(alpha_test(y, f, B=199L, seed=701L))
compare <- alpha_compare(y, f, B=39L, seed=701L)
print(compare$p.value)
roll <- rolling_alpha(d$Y, d$F, dates=d$dates, window=c(80,90,100,110),
                      B=39L, seed=703L, by=30L)
print(roll$rejection.rate)
x <- simulate_panel(law="t3", dep="SAR", s=12, seed=705L)
print(alpha_test(x$Y, x$F, B=199L))
print(theory_results())
