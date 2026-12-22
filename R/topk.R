# Xia and Zhang (2024). Off-diagonal graphical-lasso penalty on the
# screened correlation matrix. Store each lasso coefficient vector as a
# column, so a single-coordinate change updates one contiguous column of W.
.xz_precision <- function(r, lam, tol = 1e-6) {
    if (!is.matrix(r) || !is.numeric(r) || nrow(r) < 2L ||
        ncol(r) != nrow(r) || any(!is.finite(r)) ||
        max(abs(r - t(r))) > 1e-8 || max(abs(diag(r) - 1)) > 1e-8 ||
        max(abs(r)) > 1 + 1e-8)
        stop("XZ requires a finite, symmetric correlation matrix.")
    if (!is.numeric(lam) || length(lam) != 1L || !is.finite(lam) || lam < 0 ||
        !is.numeric(tol) || length(tol) != 1L || !is.finite(tol) || tol <= 0)
        stop("Invalid XZ penalty or convergence tolerance.")
    n <- nrow(r)
    if (lam >= 1) return(diag(n))
    w <- (1 - lam) * r
    diag(w) <- 1
    beta <- matrix(0, n, n)
    indices <- seq_len(n)
    for (pass in seq_len(120L)) {
        change <- 0
        for (j in indices) {
            b <- beta[, j]
            v <- as.vector(w %*% b)
            rj <- r[, j]
            active <- indices[-j]
            for (iter in seq_len(5000L)) {
                delta <- 0
                for (i in active) {
                    z <- rj[i] - v[i] + b[i]
                    new <- if (z > lam) z - lam else if (z < -lam) z + lam else 0
                    db <- new - b[i]
                    if (db != 0) {
                        v <- v + db * w[, i]
                        b[i] <- new
                        delta <- max(delta, abs(db))
                    }
                }
                if (delta < .1 * tol) break
            }
            if (delta >= .1 * tol)
                stop("XZ column lasso failed to converge at column ", j, ".")
            v[j] <- 1
            change <- max(change, abs(w[, j] - v))
            w[, j] <- v
            w[j, ] <- v
            beta[, j] <- b
        }
        if (change < tol) {
            d <- 1 - colSums(w * beta)
            if (any(!is.finite(d)) || min(d) <= 0)
                stop("XZ graphical lasso has a nonpositive Schur complement.")
            prec <- (diag(n) - t(beta)) / d
            return((prec + t(prec)) / 2)
        }
    }
    stop("XZ graphical lasso failed to converge after 120 sweeps.")
}

.xz_sums <- function(E, a, h, B = 0L) {
    if (!is.matrix(E) || !is.numeric(E) || any(!is.finite(E)) ||
        ncol(E) < 10L || nrow(E) < 3L)
        stop("XZ requires a finite residual matrix with at least 10 assets and 3 rows.")
    n <- ncol(E)
    tt <- nrow(E)
    if (!is.numeric(a) || !is.numeric(h) || length(a) != n || length(h) != tt ||
        any(!is.finite(a)) || any(!is.finite(h)))
        stop("Incorrect dimensions or nonfinite XZ intercepts or design residuals.")
    if (!is.numeric(B) || length(B) != 1L || !is.finite(B) ||
        B < 0 || B >= .Machine$integer.max || B != floor(B))
        stop("B must be a nonnegative integer.")
    a <- as.numeric(a)
    H <- sum(h^2)
    if (!is.finite(H) || H <= 0) stop("XZ requires positive finite intercept information.")
    cov <- crossprod(E) / tt
    cutoff <- log(log(tt)) * sqrt(log(n))
    small <- a * (abs(a) <= cutoff * sqrt(diag(cov) / H))
    cov <- cov + tcrossprod(small)
    sd <- sqrt(diag(cov))
    if (any(!is.finite(sd)) || min(sd) <= 0)
        stop("XZ requires positive finite asset standard deviations.")
    corr <- cov / tcrossprod(sd)
    diag(corr) <- 1
    prec <- .xz_precision(corr, 1.5 * sqrt(log(n) / tt))
    transform <- sweep(prec / sd, 2L, sqrt(diag(prec)), "/")
    z <- sqrt(tt) * (a %*% transform)
    if (B > 0L) {
        multipliers <- matrix(stats::rnorm(B * as.double(tt)), B, tt, byrow = TRUE)
        z <- rbind(z, (multipliers %*% (E %*% transform)) / sqrt(H))
    }
    if (any(!is.finite(z^2))) stop("Nonfinite XZ squared statistics.")
    t(vapply(seq_len(B + 1L), function(i) {
        cumsum(sort.int(z[i, ]^2, decreasing = TRUE)[1:10])
    }, numeric(10L)))
}

.xz_adaptive <- function(x) {
    if (!is.matrix(x) || nrow(x) < 3L || ncol(x) != 10L ||
        !is.numeric(x) || any(!is.finite(x)))
        stop("Supply observed top-k sums followed by at least two bootstrap rows.")
    boot <- x[-1L, , drop = FALSE]
    center <- colMeans(boot)
    centered <- sweep(x, 2L, center, "-")
    # Population divisor B matches the original adaptive standardization.
    scale <- sqrt(colMeans(centered[-1L, , drop = FALSE]^2))
    if (any(!is.finite(scale)) || min(scale) <= 0)
        stop("Each XZ partial sum must have positive bootstrap variation.")
    apply(sweep(centered, 2L, scale, "/"), 1L, max)
}

.xz_topk_both <- function(x) {
    adaptive <- .xz_adaptive(x)
    p <- function(v) (1 + sum(v[-1L] >= v[1L])) / length(v)
    c(XZ5 = p(x[, 5L]), AT10 = p(adaptive))
}

.topk_both <- function(E, a, h, B) .xz_topk_both(.xz_sums(E, a, h, B))
