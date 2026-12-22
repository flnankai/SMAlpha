library(SMAlpha)

pars <- factor_parameters()
stopifnot(identical(pars$factor, c("MKT", "SMB", "HML", "RMW", "CMA")),
          all(pars$lower < pars$upper), pars$b[3] == -.31)
set.seed(4126)
prior <- .Random.seed
for (p in c(3L, 5L)) for (dep in c("AR", "SAR")) for (law in c("N", "t3", "Mix")) {
    x <- simulate_panel(p = p, dep = dep, law = law, seed = 3L)
    y <- simulate_panel(p = p, dep = dep, law = law, s = 9L, seed = 3L)
    stopifnot(identical(.Random.seed, prior), identical(x$F, y$F),
              identical(x$errors, y$errors), identical(x$loadings, y$loadings),
              all(x$alpha == 0), sum(y$alpha != 0) == 9L,
              identical(dim(x$F), c(80L, p)), identical(dim(x$Y), c(80L, 120L)),
              max(abs(sweep(y$Y - x$Y, 2L, y$alpha, "-"))) < 1e-12,
              max(abs(crossprod(x$F, x$h))) < 1e-11,
              abs(sum(y$h) - y$H) < 1e-11,
              abs(y$H * sum((y$alpha / y$d)^2) - y$energy * sqrt(y$N)) < 1e-10,
              all(t(y$loadings) >= pars$lower[seq_len(p)]),
              all(t(y$loadings) <= pars$upper[seq_len(p)]))
    if (law == "Mix") stopifnot(all(x$multiplier %in% c(1, 3)))
    if (law == "N") stopifnot(all(x$multiplier == 1))
}
stopifnot(simulate_panel(T = 120L, law = "t3", s = 120L)$energy == 3.7,
          simulate_panel(T = 23L, s = 2L, energy = 4)$energy == 4,
          inherits(try(simulate_panel(T = 23L, s = 2L), silent = TRUE), "try-error"))
# A direct matrix inverse independently checks the SAR recursion including
# its endpoint weights and population variance normalization.
for (n in c(2L, 7L, 120L)) {
    eye <- diag(n)
    W <- outer(seq_len(n), seq_len(n), function(i, j) abs(i - j) == 1L)
    L <- solve(eye - .25 * (W / rowSums(W)))
    stopifnot(max(abs(SMAlpha:::.sm_sar(eye) - t(L / sqrt(rowSums(L^2))))) < 1e-13)
}
r <- theory_results()
stopifnot(max(abs(r$are$ARE - c(1, 8/pi, 196/125))) < 1e-13,
          all(round(r$cutoffs$c24, 3) == c(.848, .913)),
          all(round(r$cutoffs$c46, 3) == c(1.394, 1.479)),
          alpha_are(1/10, 100) > .999999999,
          inherits(try(order_cutoffs(1, 2, 1), silent = TRUE), "try-error"))
for (k in list(c(1, 1, 1), c(11, 5, 2), c(9, 9, 4))) {
    cut <- order_cutoffs(k[1], k[2], k[3])
    u <- cut[2]^2
    ratio <- sqrt(sum(c(4050, 5400, 720) * k) / sum(c(72, 24) * k[1:2]))
    stopifnot(cut[1] < cut[2], abs((45 + 15*u + u^2)/(6 + u) - ratio) < 1e-12)
    ret <- order_cutoffs(k[1], k[2], k[3], scales = c(1, 2), H = 64, beta = .5)
    stopifnot(max(abs(ret - outer(c(.25, .50), cut))) < 1e-13)
}
