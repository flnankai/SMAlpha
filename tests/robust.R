library(SMAlpha)

# Cross-language checks against signtest._q, signtest._split_trace and
# obes.obes_score. Both odd and even panels occur in the fixture.
compare <- function(tt, p, target) {
    i <- seq_len(tt)
    j <- seq_len(43L)
    y <- sin(.39 * outer(i, j)) + cos(.071 * outer(i, j + 2)) +
         .03 * sin(outer(i, j, "+"))
    f <- cbind(cos(.51 * i) + .3, sin(1.3 * i) - .15)[, seq_len(p), drop = FALSE]
    Q <- if (p) qr.Q(qr(f)) else matrix(0, tt, 0L)
    Z <- y - Q %*% crossprod(Q, y)
    h <- 1 - as.numeric(Q %*% colSums(Q))
    actual <- SMAlpha:::.rob_scores(Z, Q, h)
    stopifnot(is.null(names(actual)), length(actual) == 3L,
              max(abs(actual - target)) < 1e-8)
    if (tt == 31L && p == 2L) {
        # Python also used the same 100 panels of entrywise Rademacher
        # draws generated here by R's rejection sampler.
        set.seed(12L, sample.kind = "Rejection", kind = "Mersenne-Twister")
        E <- Z - tcrossprod(h, as.numeric(crossprod(h, Z)) / sum(h^2))
        est <- SMAlpha:::.lfm_bias(E, Q, h, Z)
        stopifnot(abs(est - 1.8582659827610544) < 1e-8)
    }
}
compare(31, 2, c(-7.381435262088794, 30.486176813032085, 15.359698883781075))
compare(30, 2, c(-9.112597949586108, 29.319311086108794, 17.264774008796117))
compare(31, 0, c(-11.865149305886838, 29.66230674439707, 22.468298996120236))
compare(30, 1, c(-7.762625734003782, 27.81947898019912, 18.05151090739736))
