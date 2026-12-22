# Dates in rows. The unrestricted residual scales stay fixed across sign draws.
.sm_matrix <- function(x, label, vector = FALSE, empty = FALSE) {
    if (is.data.frame(x)) x <- as.matrix(x)
    if (vector && is.null(dim(x)) && is.numeric(x)) x <- matrix(x, ncol = 1L)
    if (!is.matrix(x) || !is.numeric(x) || !nrow(x) ||
        (!empty && !ncol(x)) || any(!is.finite(x)))
        stop(label, " must be a finite numeric matrix.", call. = FALSE)
    storage.mode(x) <- "double"
    x
}

.sm_integer <- function(x, label, minimum = 1L) {
    if (!is.numeric(x) || length(x) != 1L || !is.finite(x) ||
        x != floor(x) || x < minimum || x > .Machine$integer.max)
        stop(label, " must be a single integer of at least ", minimum,
             ".", call. = FALSE)
    as.integer(x)
}

pqr_scale <- function(E) {
    E <- .sm_matrix(E, "E", vector = TRUE)
    if (nrow(E) < 2L) stop("At least two dates are required.", call. = FALSE)
    k <- ceiling(choose(nrow(E), 2) / 2)
    d <- vapply(seq_len(ncol(E)), function(j) {
        a <- as.numeric(stats::dist(E[, j], method = "manhattan"))
        sort.int(a, partial = k)[k]
    }, numeric(1L))
    names(d) <- colnames(E)
    d
}

.sm_panel <- function(Y, F, tol, maxit) {
    if (!is.numeric(tol) || length(tol) != 1L || !is.finite(tol) ||
        tol <= 0 || tol >= 1)
        stop("tol must lie strictly between zero and one.", call. = FALSE)
    maxit <- .sm_integer(maxit, "maxit")
    Y <- .sm_matrix(Y, "Y")
    tt <- nrow(Y)
    if (is.null(F)) F <- matrix(0, tt, 0L)
    F <- .sm_matrix(F, "F", vector = TRUE, empty = TRUE)
    if (nrow(F) != tt) stop("Y and F must have the same number of dates.", call. = FALSE)
    p <- ncol(F)
    if (tt <= p + 1L)
        stop("Positive residual degrees of freedom are required.", call. = FALSE)
    if (qr(cbind(1, F))$rank != p + 1L)
        stop("The factor matrix with an intercept must have full column rank.",
             call. = FALSE)
    Q <- if (p) qr.Q(qr(F)) else matrix(0, tt, 0L)
    h <- if (p) 1 - drop(Q %*% colSums(Q)) else rep(1, tt)
    Z <- if (p) Y - Q %*% crossprod(Q, Y) else Y
    initial <- as.numeric(crossprod(h, Z)) / sum(h^2)
    E <- Z - tcrossprod(h, initial)
    d <- pqr_scale(E)
    if (any(!is.finite(d))) stop("The PQR scales overflowed.", call. = FALSE)
    D <- if (all(d > 0)) sweep(Z, 2L, d, "/") else NULL
    list(Q = Q, Z = Z, h = h, d = d, D = D, initial = initial,
         tol = tol, maxit = maxit)
}

.sm_statistics <- function(scores) {
    a <- scores^2
    a2 <- a * a
    cbind(L2 = rowSums(a), L4 = rowSums(a2), L6 = rowSums(a * a2),
          Linf = apply(a, 1L, max))
}

.sm_rank <- function(a) {
    s <- svd(a, nu = 0L, nv = 0L)$d
    sum(s > s[1L] * max(dim(a)) * .Machine$double.eps)
}

# A three-dimensional linear span rules out affine collinearity for any signs.
.sm_collinear <- function(Z, x, signs) {
    rows <- which(x != 0)
    if (length(rows) <= 2L) return(rep(TRUE, nrow(signs)))
    if (ncol(Z) >= 3L &&
        .sm_rank(Z[rows[1:3], 1:3, drop = FALSE]) == 3L)
        return(rep(FALSE, nrow(signs)))
    points <- Z[rows, , drop = FALSE] / x[rows]
    if (.sm_rank(points) > 2L) return(rep(FALSE, nrow(signs)))
    vapply(seq_len(nrow(signs)), function(i) {
        z <- points * signs[i, rows]
        .sm_rank(sweep(z[-1L, , drop = FALSE], 2L, z[1L, ], "-")) < 2L
    }, logical(1L))
}

.sm_fit <- function(panel, method) {
    Z <- panel$Z
    Q <- panel$Q
    tt <- nrow(Z)
    n <- ncol(Z)
    x <- if (method == "SM") panel$h else rep(1, tt)
    out <- list(method = method, dimensions = c(T = tt, N = n, p = ncol(Q)),
                alpha = numeric(n), scores = numeric(n), scales = panel$d,
                adjustment = 1, h = panel$h, projected.weights = numeric(tt),
                iterations = 0L, status = "ok")
    names(out$alpha) <- names(out$scores) <- colnames(Z)
    class(out) <- "alpha_fit"
    if (is.null(panel$D)) {
        out$status <- "zero PQR scale"
        return(out)
    }
    if (.sm_collinear(Z, x, matrix(1, 1L, tt))) {
        out$status <- "collinear fit"
        return(out)
    }
    a <- if (method == "SM") panel$initial else colMeans(Z)
    for (i in seq_len(panel$maxit)) {
        out$iterations <- i
        r <- sqrt(rowSums((panel$D - tcrossprod(x, a / panel$d))^2))
        if (any(r == 0)) {
            out$status <- "zero residual norm"
            return(out)
        }
        w <- x / r
        updated <- as.numeric(crossprod(w, Z)) / sum(w * x)
        if (sqrt(sum(((a - updated) / panel$d)^2)) < panel$tol) break
        if (i == panel$maxit)
            stop("Observed median fit did not converge. Increase maxit.", call. = FALSE)
        a <- updated
    }
    out$alpha[] <- a
    b <- if (ncol(Q)) w - drop(Q %*% crossprod(Q, w)) else w
    out$projected.weights <- b
    V <- b * Z
    den <- sqrt(colSums(V^2))
    if (any(den == 0)) {
        out$status <- "zero score denominator"
        return(out)
    }
    if (ncol(Q)) {
        K <- (diag(tt) - tcrossprod(Q))^2
        m <- rowMeans(panel$D^2)
        v <- tryCatch(solve(K, m), error = function(e) NULL)
        if (!is.null(v) && sum(b^2 * v) > 0)
            out$adjustment <- sqrt(sum(b^2 * m) / sum(b^2 * v))
    }
    out$scores[] <- out$adjustment * colSums(V) / den
    out
}

alpha_fit <- function(Y, F = NULL, method = c("SM", "CM"),
                      tol = 1e-10, maxit = 500L) {
    method <- match.arg(method)
    .sm_fit(.sm_panel(Y, F, tol, maxit), method)
}

# Writing each signed center as A %*% D reduces residual norm updates to
# products with a shared date-by-date Gram matrix G = D %*% t(D).
.sm_refit <- function(panel, x, S, G) {
    Z <- panel$Z
    Q <- panel$Q
    ans <- matrix(0, nrow(S), 4L)
    ix <- which(!.sm_collinear(Z, x, S))
    if (!length(ix)) return(ans)
    sh <- sweep(S[ix, , drop = FALSE], 2L, x, "*")
    A <- sh / sum(x^2)
    g <- diag(G)
    xx <- x^2
    for (i in seq_len(panel$maxit)) {
        AG <- A %*% G
        r2 <- sweep(tcrossprod(rowSums(A * AG), xx) - 2 * sh * AG, 2L, g, "+")
        good <- rowSums(r2 <= 0) == 0L
        if (!all(good)) {
            ix <- ix[good]
            if (!length(ix)) return(ans)
            A <- A[good, , drop = FALSE]
            sh <- sh[good, , drop = FALSE]
            r2 <- r2[good, , drop = FALSE]
        }
        W <- sweep(1 / sqrt(r2), 2L, x, "*")
        updated <- W * S[ix, , drop = FALSE] / as.numeric(W %*% x)
        if (max(abs(updated - A)) < panel$tol) break
        if (i == panel$maxit)
            stop("A signed median fit did not converge. Increase maxit.", call. = FALSE)
        A <- updated
    }
    b <- if (ncol(Q)) W - tcrossprod(W %*% Q, Q) else W
    den <- sqrt((b^2) %*% (Z^2))
    den[rowSums(den <= 0) > 0L, ] <- Inf
    scores <- ((b * S[ix, , drop = FALSE]) %*% Z) / den
    ans[ix, ] <- .sm_statistics(scores)
    ans
}

.sm_ranks <- function(x) {
    vapply(seq_len(ncol(x)), function(j) {
        order(order(-x[, j], stats::runif(nrow(x))))
    }, integer(nrow(x)))
}

.sm_pvalues <- function(observed, draws, weights) {
    k <- nrow(draws) + 1L
    ranks <- .sm_ranks(rbind(observed, draws))
    cot <- 1 / tan(pi * ((ranks - 0.5) / k))
    a <- (cot[, 1L] + cot[, 4L]) / 2
    b <- (weights[1L] * cot[, 1L] + weights[2L] * cot[, 2L]) +
         (weights[3L] * cot[, 3L] + weights[4L] * cot[, 4L])
    joint <- .sm_ranks(cbind(a, b))
    p <- c(ranks[1L, ], joint[1L, ]) / k
    names(p) <- c("L2", "L4", "L6", "Linf", "L2inf", "L246inf")
    p
}

alpha_test <- function(Y, F = NULL, B = 199L, seed = 1L,
                       method = c("SM", "CM"), weights = c(.40, .25, .25, .10),
                       signs = NULL, tol = 1e-10, maxit = 500L, batch = 500L) {
    method <- match.arg(method)
    if (!is.numeric(weights) || length(weights) != 4L ||
        any(!is.finite(weights)) || any(weights < 0) ||
        !is.finite(sum(weights)) || sum(weights) <= 0)
        stop("Use four nonnegative finite weights with a positive finite sum.",
             call. = FALSE)
    weights <- as.numeric(weights) / sum(weights)
    names(weights) <- c("L2", "L4", "L6", "Linf")
    batch <- .sm_integer(batch, "batch")
    panel <- .sm_panel(Y, F, tol, maxit)
    tt <- nrow(panel$Z)
    if (!is.null(signs)) {
        signs <- .sm_matrix(signs, "signs")
        if (missing(B)) B <- nrow(signs)
        if (ncol(signs) != tt || any(abs(signs) != 1))
            stop("Each row of signs must have one -1 or 1 per date.", call. = FALSE)
    }
    B <- .sm_integer(B, "B")
    if (!is.null(signs) && nrow(signs) != B)
        stop("B must equal the number of rows of signs.", call. = FALSE)
    if (!is.null(seed)) {
        seed <- .sm_integer(seed, "seed", 0L)
        had.seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
        if (had.seed) prior <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
        on.exit({
            if (had.seed) assign(".Random.seed", prior, envir = .GlobalEnv)
            else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
                rm(".Random.seed", envir = .GlobalEnv)
        }, add = TRUE)
        set.seed(seed)
    }
    fit <- .sm_fit(panel, method)
    obs <- .sm_statistics(matrix(fit$scores, nrow = 1L))
    if (is.null(signs))
        signs <- matrix(2 * sample.int(2L, as.double(B) * tt, replace = TRUE) - 3, B, tt)
    draws <- matrix(0, B, 4L, dimnames = list(NULL, colnames(obs)))
    if (!is.null(panel$D)) {
        x <- if (method == "SM") panel$h else rep(1, tt)
        G <- tcrossprod(panel$D)
        for (lo in seq.int(1L, B, by = batch)) {
            rows <- lo:min(B, lo + as.double(batch) - 1)
            draws[rows, ] <- .sm_refit(panel, x, signs[rows, , drop = FALSE], G)
        }
    }
    fit$statistic <- obs[1L, ]
    fit$bootstrap <- draws
    fit$p.value <- .sm_pvalues(obs, draws, weights)
    fit$weights <- weights
    fit$B <- B
    fit["seed"] <- list(seed)
    class(fit) <- c("alpha_test", "alpha_fit")
    fit
}

print.alpha_fit <- function(x, ...) {
    cat(if (x$method == "SM") "Spatial median regression" else "Common spatial median",
        "\n", sep = "")
    print(x$dimensions)
    cat("Adjustment =", format(x$adjustment), "  Iterations =", x$iterations,
        "  Status =", x$status, "\n")
    invisible(x)
}

print.alpha_test <- function(x, ...) {
    print.alpha_fit(x)
    cat("Joint test of zero alphas with", x$B, "sign draws\n")
    print(x$p.value)
    invisible(x)
}
