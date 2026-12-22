# Diagonal spatial-sign iteration in Liu, Feng and Ma (2023).
# Each block of T rows is one panel, with its own column scales.
.lfm_iter <- function(Z, h, start = NULL) {
    tt <- length(h)
    n <- ncol(Z)
    count <- nrow(Z) %/% tt
    if (is.null(start)) start <- colMeans(Z^2)
    if (any(start <= 0)) stop("LFM requires positive marginal scales.", call. = FALSE)
    d <- rep(as.numeric(start), count)
    if (count == 1L) {
        sq <- Z^2
        for (iter in seq_len(500L)) {
            r2 <- as.numeric(sq %*% (1 / d))
            if (any(r2 <= 0)) stop("Zero LFM radius.", call. = FALSE)
            next.d <- (n / tt) * as.numeric(crossprod(sq, 1 / r2))
            if (max(abs(next.d / d - 1)) <= 1e-7) break
            if (iter == 500L) stop("LFM scale iteration did not converge.", call. = FALSE)
            d <- next.d
        }
        v <- as.numeric(crossprod(Z, h / sqrt(r2)))
        return(list(q = n * (sum(v^2 / d) / sum(h^2) - 1), d = d))
    }

    # The wild bootstrap stops all panels within a batch at the same iterate.
    # Each consecutive group of n columns represents a single panel.
    z <- matrix(aperm(array(Z, c(tt, count, n)), c(1L, 3L, 2L)), tt, count * n)
    sq <- z^2
    block <- rep(seq_len(count), each = n)
    for (iter in seq_len(500L)) {
        inv <- t(rowsum(t(sq) / d, block, reorder = FALSE))
        if (any(inv <= 0)) stop("Zero LFM bootstrap radius.", call. = FALSE)
        inv <- 1 / inv
        next.d <- (n / tt) * colSums(sq * inv[, block, drop = FALSE])
        if (max(abs(next.d / d - 1)) <= 1e-7) break
        if (iter == 500L) stop("LFM bootstrap iteration did not converge.", call. = FALSE)
        d <- next.d
    }
    v <- colSums(z * h * sqrt(inv[, block, drop = FALSE]))
    list(q = n * (colSums(matrix(v^2 / d, n, count)) / sum(h^2) - 1), d = d)
}

# Ordered leave-two-out trace. Deletion of a pair shifts the split by
# zero or one date. Two rank-one prediction updates suffice within each cut.
.lfm_trace <- function(z, Q, h) {
    tt <- nrow(z)
    n <- ncol(z)
    m <- tt %/% 2L
    hh <- h^2
    H <- sum(hh)
    if (H <= 1 || m <= ncol(Q))
        stop("LFM requires sum(h^2) > 1 and floor(T/2) > p.", call. = FALSE)
    if (ncol(Q) == 0L) {
        w <- tcrossprod(z / sqrt(rowSums(z^2)))^2
        diag(w) <- 0
        return(as.numeric(n^2 * crossprod(hh, w %*% hh) / (H * (H - 1))))
    }
    fit <- function(rows) {
        x <- Q[rows, , drop = FALSE]
        w <- t(solve(crossprod(x), t(Q)))
        residual <- z - w %*% crossprod(x, z[rows, , drop = FALSE])
        g <- matrix(0, tt, tt)
        g[, rows] <- tcrossprod(w, x)
        # Only columns corresponding to a deleted training date are used.
        divisor <- 1 - diag(g)
        divisor[divisor <= .Machine$double.eps] <- NA_real_
        list(r = residual, p = sweep(g, 2L, divisor, "/"))
    }
    block <- function(i, j, cut, both = FALSE) {
        left <- fit(seq_len(cut))
        right <- fit(seq.int(cut + 1L, tt))
        ai <- left$r[i, , drop = FALSE]
        bj <- right$r[j, , drop = FALSE]
        aa <- tcrossprod(ai)
        bb <- tcrossprod(bj)
        ab <- tcrossprod(ai, bj)
        a2 <- diag(aa)
        b2 <- diag(bb)
        forward <- 0
        if (both) {
            forward <- as.numeric(crossprod(hh[i], (ab^2 / outer(a2, b2)) %*% hh[j]))
            # Reverse the order of the two held-out dates.
            tmp <- i
            i <- j
            j <- tmp
            aj <- ai
            bi <- bj
            ai <- left$r[i, , drop = FALSE]
            bj <- right$r[j, , drop = FALSE]
            aa <- tcrossprod(ai, aj)
            bb <- tcrossprod(bi, bj)
            ba <- t(ab)
            ab <- tcrossprod(ai, bj)
            a2j <- a2
            b2i <- b2
            a2 <- rowSums(ai^2)
            b2 <- rowSums(bj^2)
            abi <- rowSums(ai * bi)
            abj <- rowSums(aj * bj)
        } else {
            a2j <- a2
            b2i <- b2
            abi <- abj <- diag(ab)
            ba <- t(ab)
        }
        x <- left$p[i, j, drop = FALSE]
        y <- t(right$p[j, i, drop = FALSE])
        num <- ab + sweep(x, 2L, abj, "*") + y * abi + x * y * ba
        d1 <- a2 + x * (2 * aa + sweep(x, 2L, a2j, "*"))
        d2 <- sweep(y * (2 * bb + y * b2i), 2L, b2, "+")
        w <- num^2 / (d1 * d2)
        if (!both) diag(w) <- 0
        forward + as.numeric(crossprod(hh[i], w %*% hh[j]))
    }
    lo <- seq_len(m)
    hi <- seq.int(m + 1L, tt)
    value <- block(lo, lo, m + 1L) + block(hi, hi, m - 1L) +
             block(lo, hi, m, TRUE)
    if (!is.finite(value) || value <= 0)
        stop("LFM split trace is undefined for this panel.", call. = FALSE)
    n^2 * value / (H * (H - 1))
}

.lfm_bias <- function(E, Q, h, Z) {
    tt <- nrow(E)
    n <- ncol(E)
    d <- .lfm_iter(Z, h)$d
    batch <- if (tt * n > 12000) 4L else 8L
    bias <- numeric(100L)
    for (k in seq.int(1L, 100L, by = batch)) {
        index <- k:min(k + batch - 1L, 100L)
        b <- length(index)
        v <- matrix((2 * sample.int(2L, b * tt * n, replace = TRUE) - 3) *
                    rep(as.vector(E), b), tt, b * n)
        if (ncol(Q)) v <- v - Q %*% crossprod(Q, v)
        stacked <- matrix(aperm(array(v, c(tt, n, b)), c(1L, 3L, 2L)), tt * b, n)
        bias[index] <- .lfm_iter(stacked, h, d)$q
    }
    mean(bias)
}

# Joint spatial median and diagonal scatter, Zhao et al. (2026), Algorithm 1.
.ob_centered <- function(Z, h) {
    tt <- nrow(Z)
    n <- ncol(Z)
    if (n < 2L) stop("OBES requires two or more assets.", call. = FALSE)
    theta <- colMeans(Z)
    d <- colMeans(sweep(Z, 2L, theta, "-")^2)
    if (any(d <= 0)) stop("OBES requires positive marginal variances.", call. = FALSE)
    d <- d / mean(d)
    for (iter in seq_len(500L)) {
        residual <- sweep(Z, 2L, theta, "-")
        sq <- residual^2
        r2 <- as.numeric(sq %*% (1 / d))
        if (any(r2 <= 0)) stop("Zero OBES fitted radius.", call. = FALSE)
        r <- sqrt(r2)
        w <- 1 / r
        shift <- as.numeric(crossprod(residual, w)) / sum(w)
        next.d <- (n / tt) * as.numeric(crossprod(sq, 1 / r2))
        if (max(abs(shift) / sqrt(d), abs(next.d / d - 1)) < 1e-8) break
        if (iter == 500L) stop("OBES fit did not converge.", call. = FALSE)
        theta <- theta + shift
        d <- next.d / mean(next.d)
    }
    kappa <- 1 - sum(h^2) / tt
    avg <- mean(w)
    den <- 1 - 2 * kappa * avg * mean(r) + kappa * avg^2 * mean(r^2)
    if (den <= 0) stop("Nonpositive OBES normalization.", call. = FALSE)
    tt * n * avg^2 / den * max(theta^2 / d) - 2 * log(n) + log(log(n))
}

.rob_scores <- function(Z, Q, h) {
    lfm <- .lfm_iter(Z, h)
    trace <- .lfm_trace(sweep(Z, 2L, sqrt(lfm$d), "/"), Q, h)
    unname(c(lfm$q, trace, .ob_centered(Z, h)))
}
