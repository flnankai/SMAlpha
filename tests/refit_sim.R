library(SMAlpha)
set.seed(512)
state <- .Random.seed
out <- tempfile("sm-refit-")
a <- refit_simulation(out, 180L, 2L, 1L, B = 2L, chunk_size = 1L, verbose = FALSE)
stopifnot(identical(a$grid$cell, c(168L, 180L)), nrow(a$critical) == 16L,
          nrow(a$power) == 1L, all(file.exists(c(a$checkpoints, a$files))),
          identical(a$size[10:15], a$common[10:15]))
# Recover the paired rejections and power independently from the RDS
# checkpoints, using fractional rejection probabilities at ties.
u <- readRDS(a$checkpoints[1L])$result
v <- readRDS(a$checkpoints[2L])$result
stopifnot(all(colMeans(u[, , "original"] <= .05) == unlist(a$size[10:25])),
          all(colMeans(u[, , "common"] <= .05) == unlist(a$common[10:25])))
first <- apply(u[, , "score"], 2L, min)
frac <- .1 / colSums(sweep(u[, , "score"], 2L, first, "=="))
obs <- v[1, , "score"]
stopifnot(all((obs < first) + (obs == first) * frac == unlist(a$power[11:26])))
b <- refit_simulation(out, 180L, 2L, 1L, B = 2L, verbose = FALSE)
stopifnot(identical(a, b), identical(.Random.seed, state))
stopifnot(inherits(try(refit_simulation(out, 168L, 2L, 1L, B = 3L),
                       silent = TRUE), "try-error"))
sm <- tempfile("sm-extend-")
fresh <- tempfile("sm-fresh-")
small <- refit_simulation(sm, 180L, 1L, 1L, B = 3L, methods = "SM", verbose = FALSE)
extended <- refit_simulation(sm, 180:181, 3L, 2L, B = 3L, methods = "SM", verbose = FALSE)
whole <- refit_simulation(fresh, 181:180, 3L, 2L, B = 3L, methods = "SM", verbose = FALSE)
stopifnot(identical(extended[1:6], whole[1:6]), identical(.Random.seed, state))
unlink(c(out, sm, fresh), recursive = TRUE)
