library(SMAlpha)

near <- function(x, y, tol = 1e-8) {
    stopifnot(length(x) == length(y), all(abs(x - y) <= tol * (1 + abs(y))))
}
fails <- function(expr) inherits(try(force(expr), silent = TRUE), "try-error")

# Deterministic fixture shared with replication/alpha.py. Reference values
# use Panel.score, refitted and pvalues with identical signs and no ties
# affecting the observed ranks.
i <- seq_len(31L)
j <- seq_len(43L)
Y <- sin(.39 * outer(i, j)) + cos(.071 * outer(i, j + 2)) +
     .03 * sin(outer(i, j, "+"))
F <- cbind(cos(.51 * i) + .3, sin(1.3 * i) - .15)
S <- t(sign(sin(2.33 * outer(i, i + .31) + cos(1.37 * i))))
set.seed(341)
prior <- .Random.seed
s <- alpha_test(Y, F, signs = S)
m <- alpha_test(Y, F, signs = S, method = "CM")
stopifnot(identical(prior, .Random.seed), identical(dim(s$bootstrap), c(31L, 4L)),
          identical(names(s$p.value), c("L2", "L4", "L6", "Linf", "L2inf", "L246inf")))
near(s$statistic, c(30.581081196737, 197.413895098590, 1739.04759156946, 10.140690532653))
near(m$statistic, c(30.851237620060, 201.109895526704, 1783.99220409688, 10.231073318558))
near(s$bootstrap[1L, ], c(63.163152264468, 402.166115060545, 4146.98972758367, 13.295257030001))
near(m$bootstrap[31L, ], c(45.068010326472, 220.186159193600, 1483.35481268689, 8.628394777517))
near(s$alpha[1:3], c(.168821329391, -.056371702230, -.095875580777))
near(m$alpha[1:3], c(.146496265958, -.047636077766, -.083134013179))
near(s$scales[1:3], c(1.059541534100, 1.134623559517, .987564298600))
near(s$scores[1:3], c(1.074440850670, -.275920707911, -.527611707742))
near(c(s$adjustment, m$adjustment), c(.975563313700359, .975578487693895))
near(32 * s$p.value, c(30, 12, 8, 10, 27, 24))
near(32 * m$p.value, c(30, 12, 8, 10, 27, 23))
near(crossprod(F, s$projected.weights), c(0, 0))
near(alpha_test(Y, F, signs = S, batch = 3L)$bootstrap, s$bootstrap)
near(alpha_test(Y, F, signs = S, weights = c(40, 25, 25, 10))$p.value, s$p.value)

# Independent direct refits check every signed row without a Gram matrix.
Z <- qr.resid(qr(F), Y)
for (fit in list(s, m)) {
    x <- if (fit$method == "SM") fit$h else rep(1, length(i))
    for (b in i) {
        z <- Z * S[b, ]
        a <- drop(crossprod(x, z)) / sum(x^2)
        for (it in 1:500) {
            w <- x / sqrt(rowSums(sweep(z - outer(x, a), 2L, fit$scales, "/")^2))
            a1 <- drop(crossprod(w, z)) / sum(x * w)
            if (max(abs(a1 - a)) < 1e-13) break
            a <- a1
        }
        stopifnot(it < 500)
        v <- z * qr.resid(qr(F), w)
        t2 <- colSums(v)^2 / colSums(v^2)
        near(fit$bootstrap[b, ], c(sum(t2), sum(t2^2), sum(t2^3), max(t2)), 1e-7)
    }
}
sc <- (-1)^j * (1 + j / 50)
g <- alpha_fit(sweep(Y + F %*% rbind(sin(j), cos(j)), 2L, sc, "*"), F)
near(g$scores, sign(sc) * s$scores)
near(g$alpha, sc * s$alpha)
near(alpha_fit(Y, F[, 1])$alpha, alpha_fit(Y, F[, 1, drop = FALSE])$alpha)
near(alpha_fit(Y)$scores, alpha_fit(Y, method = "CM")$scores)
near(alpha_fit(Y)$adjustment, 1)
near(pqr_scale(c(0, 1, 3, 10)), 3)
stopifnot(all(alpha_fit(outer(i, j))$scores == 0),
          all(alpha_fit(cbind(Y, 0))$scores == 0))
r <- alpha_test(Y, F, B = 17L, seed = 6L)
stopifnot(identical(r, alpha_test(Y, F, B = 17L, seed = 6L)),
          identical(prior, .Random.seed),
          fails(alpha_fit(Y, cbind(F, 1))), fails(alpha_fit(Y, F[-1L, ])),
          fails(alpha_fit(Y * NA_real_)), fails(alpha_test(Y, F, B = 0L)),
          fails(alpha_test(Y, F, signs = S * 2)),
          fails(alpha_test(Y, F, signs = S, B = 30L)),
          fails(alpha_test(Y, F, weights = c(1, -1, 1, 1))),
          fails(alpha_test(Y, F, seed = -1L)), fails(alpha_test(Y, F, maxit = 1L)),
          identical(prior, .Random.seed))
