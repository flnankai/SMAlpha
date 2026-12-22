library(SMAlpha)
d <- alpha_data()
Y <- d$Y[1:80,]
F <- d$F[1:80,]
# Fixed sign rows shared with the reference implementation.
S <- as.matrix(read.csv("signs.csv",header=FALSE))
out <- alpha_compare(Y,F,signs=S)
ranks <- c(2,4,5,17,4,4,2,7,4,2,2,4,4,2,10,3,2,21)
stopifnot(all(round(out$p.value*40)==ranks))
ref <- c(PY=.006040898865681984,LS_L246inf=.008898812444224663,
         OB_Linf=.10795862529640077,YYX=.0016608132345264286)
orig <- alpha_compare(Y,F,calibration="original",signs=S)
stopifnot(max(abs(orig$p.value[names(ref)]-ref))<1e-8)
stopifnot(identical(names(orig$p.value), names(out$p.value)))
g <- simulation_grid()
stopifnot(nrow(g)==324,sum(g$rep)==348000)
s <- simulate_study(T=32,N=15,support=c(2,6),energy=2,methods="all",
                    null_reps=3L,reps=2L,B=9L)
stopifnot(ncol(s$power)==16L,nrow(s$power)==2L,all(s$power>=0 & s$power<=1))
