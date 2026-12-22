library(SMAlpha)
set.seed(238L)
old <- .Random.seed
out <- tempfile("refit-")
z <- refit_empirical(B_full = 3L, B_window = 3L, method = "all",
                     windows = 80L, by = 101L, B_tail = 99L,
                     batch_size = 23L, out_dir = out)
stopifnot(identical(old, .Random.seed),
          identical(dim(z$table3), c(18L, 2L)),
          identical(dim(z$table4), c(18L, 2L)),
          all(z$windows == 1L), nrow(z$monthly) == 2L,
          z$figure6$eval_month == as.Date("2016-03-01"),
          all(z$table3 * 4 == floor(z$table3 * 4)),
          sum(z$figure5$F3) == 100L, sum(z$figure5$F5) == 100L,
          all(z$tail$p_F3 == z$tail$rank_F3 / 100),
          all(file.size(z$files) > 0L))
# Compare Monte Carlo ranks to an independent projection of the same draws.
d <- alpha_data()
set.seed(5L)
g <- matrix(rnorm(180L * 99L), 180L)
x <- cbind(1, d$F[, 1:3])
e <- g - x %*% solve(crossprod(x), crossprod(x, g))
k <- 180 * colSums(e^4) / colSums(e^2)^2
r <- vapply(z$tail$K_F3, function(t) 1 + sum(k >= t), numeric(1L))
stopifnot(all(z$tail$rank_F3 == r))
s <- refit_empirical(B_full = 3L, B_window = 3L, method = "SM",
                     windows = 80L, by = 101L, B_tail = 99L)
stopifnot(identical(s$tail, z$tail), identical(s$figure6, z$figure6),
          identical(s$table3, z$table3[1:6, , drop = FALSE]))
unlink(out, recursive = TRUE)
