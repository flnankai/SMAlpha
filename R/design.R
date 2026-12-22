# Simulation design in Table 1, in the order used in the factor matrix.
factor_parameters <- function() {
    data.frame(ell = 1:5, factor = c("MKT", "SMB", "HML", "RMW", "CMA"),
               rho = c(-.10, .20, -.20, .1733, .1492),
               omega = c(20.25, 6.33, 5.98, 5.2522, 4.2170),
               a = c(.31, .21, .10, .2183, .1679),
               b = c(.61, .70, -.31, .7370, .7893),
               lower = c(.3, -1, -.6, -1, -1), upper = c(1.8, 1, .9, 1, 1),
               stringsAsFactors = FALSE)
}

.sm_factors <- function(tt, par) {
    p <- nrow(par)
    z <- matrix(stats::rnorm((tt + 50) * p), ncol = p, byrow = TRUE)
    v <- par$omega
    e <- f <- numeric(p)
    c0 <- v * (1 - par$a - par$b)
    for (i in seq_len(nrow(z))) {
        v <- pmax(1e-8, c0 + par$a * (e * e) + par$b * v)
        e <- sqrt(v) * z[i, ]
        f <- par$rho * f + e
        z[i, ] <- f
    }
    colnames(z) <- par$factor
    z[-seq_len(50), , drop = FALSE]
}

# Solve (I - psi W) y = z for every date. W has two neighbors per
# interior row and a single neighbor at each endpoint. Tridiagonal
# elimination also gives the exact marginal variances in linear time.
.sm_sar <- function(z) {
    n <- ncol(z)
    a <- rep(0.25 / 2, n)
    a[c(1L, n)] <- .25
    # Forward recursion: v_i = (z_i + a_i v_{i-1}) / pivot_i.
    pivot <- var_v <- rep(1, n)
    for (i in 2:n) {
        pivot[i] <- 1 - a[i] * a[i-1] / pivot[i-1]
        z[, i] <- (z[, i] + a[i] * z[, i-1]) / pivot[i]
        var_v[i] <- (1 + a[i]^2 * var_v[i-1]) / pivot[i]^2
    }
    # Back substitution: y_i = v_i + r_i y_{i+1}. Here gain is the
    # coefficient of v_i in y_i after integrating over later innovations.
    var_y <- var_v
    gain <- 1
    for (i in (n-1L):1L) {
        r <- a[i] / pivot[i]
        z[, i] <- z[, i] + r * z[, i+1L]
        gain <- 1 + r * a[i+1L] * gain / pivot[i+1L]
        var_y[i] <- (2 * gain - 1) * var_v[i] + r^2 * var_y[i+1L]
    }
    sweep(z, 2L, sqrt(var_y), "/")
}

.sm_positive <- function(x) {
    is.numeric(x) && is.null(dim(x)) && length(x) > 0L &&
        all(is.finite(x)) && all(x > 0)
}

simulate_panel <- function(T = 80L, N = 120L, p = 3L, law = c("N", "t3", "Mix"),
                           dep = c("AR", "SAR"), s = 0L, energy = NULL, seed = 1L) {
    p <- .sm_integer(p, "p")
    if (!p %in% c(3L, 5L)) stop("Use three or five factors.")
    T <- .sm_integer(T, "T", p + 2L)
    N <- .sm_integer(N, "N", 2L)
    s <- .sm_integer(s, "s", 0L)
    if (s > N) stop("s must be at most N.")
    law <- match.arg(law)
    dep <- match.arg(dep)
    if (s == 0L) {
        energy <- 0
    } else if (is.null(energy)) {
        pilot <- switch(as.character(T), "80" = c(N = 2.7, t3 = 3.9, Mix = 3.3),
                        "120" = c(N = 2.7, t3 = 3.7, Mix = 3.2))
        if (is.null(pilot)) stop("Supply energy for this sample length under the alternative.")
        energy <- pilot[[law]]
    } else if (!.sm_positive(energy) || length(energy) != 1L) {
        stop("For nonzero s, energy must be a single positive finite number.")
    }
    if (!is.null(seed)) {
        seed <- .sm_integer(seed, "seed", 0L)
        had.seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
        if (had.seed) prior <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
        on.exit({
            if (had.seed) assign(".Random.seed", prior, envir = .GlobalEnv)
            else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
                rm(".Random.seed", envir = .GlobalEnv)
        })
        set.seed(seed)
    }
    par <- factor_parameters()[seq_len(p), ]
    F <- .sm_factors(T, par)
    loadings <- matrix(stats::runif(as.double(N) * p, par$lower, par$upper),
                       ncol = p, byrow = TRUE, dimnames = list(NULL, par$factor))
    z <- matrix(stats::rnorm(as.double(T) * N), ncol = N, byrow = TRUE)
    if (dep == "AR") {
        for (j in 2:N) z[, j] <- .4 * z[, j-1] + sqrt(.84) * z[, j]
    } else {
        z <- .sm_sar(z)
    }
    multiplier <- switch(law, N = rep(1, T), t3 = sqrt(3 / stats::rchisq(T, 3)),
                         Mix = 1 + 2 * (stats::runif(T) < .1))
    d <- seq(.5, 2, length.out = N)
    errors <- sweep(z * multiplier, 2L, d, "*")
    Q <- qr.Q(qr(F))
    h <- 1 - drop(Q %*% colSums(Q))
    H <- sum(h * h)
    alpha <- numeric(N)
    if (s > 0L) {
        support <- sample.int(N, s, replace = FALSE)
        signs <- 2L * sample.int(2L, s, replace = TRUE) - 3L
        alpha[support] <- signs * d[support] * sqrt(energy * sqrt(N) / (s * H))
    }
    Y <- sweep(tcrossprod(F, loadings) + errors, 2L, alpha, "+")
    list(Y = Y, F = F, alpha = alpha, H = H, h = h, d = d, loadings = loadings,
         errors = errors, multiplier = multiplier, energy = energy, seed = seed,
         T = T, N = N, p = p, law = law, dep = dep, s = s)
}

alpha_are <- function(mean_inverse_radius, mean_squared_radius) {
    if (!.sm_positive(mean_inverse_radius) || !.sm_positive(mean_squared_radius))
        stop("Both radial moments must be positive and finite.")
    if (length(mean_inverse_radius) != length(mean_squared_radius))
        stop("The two moment vectors must have equal lengths.")
    mean_inverse_radius^2 * mean_squared_radius
}

order_cutoffs <- function(kappa2, kappa4, kappa6, scales = NULL, H = NULL, beta = NULL) {
    scalar <- function(x) .sm_positive(x) && length(x) == 1L
    if (!scalar(kappa2) || !scalar(kappa4) || !scalar(kappa6) ||
        kappa2 < kappa4 || kappa4 < kappa6 || kappa6 < 1)
        stop("Use finite scalar moments satisfying kappa2 >= kappa4 >= kappa6 >= 1.")
    x <- kappa4 / kappa2
    y <- kappa6 / kappa2
    ratio <- sqrt((4050 + 5400 * x + 720 * y) / (72 + 24 * x))
    # Rationalized positive roots for the squared crossing points.
    v <- 12 * x / (sqrt(36 + 12 * x) + 6)
    z <- 6 * (4050 * x + 720 * y) / ((72 + 24 * x) * (ratio + 7.5))
    w <- 2 * z / (15 - ratio + sqrt((15 - ratio)^2 + 4 * z))
    cut <- c(c24 = unname(sqrt(v)), c46 = unname(sqrt(w)))
    if (is.null(scales) && is.null(H) && is.null(beta)) return(cut)
    if (!.sm_positive(scales) || !scalar(H) || !scalar(beta))
        stop("To use return units, supply positive scales and positive scalars H and beta.")
    outer(scales / (sqrt(H) * beta), cut)
}

theory_results <- function() {
    b <- c(1, sqrt(8 / (3 * pi)), .9 + .1 / 3)
    m2 <- c(1, 3, .9 + .1 * 9)
    are <- data.frame(law = c("N", "t3", "Mix"), mean_inverse_radius = b,
                      mean_squared_radius = m2, ARE = alpha_are(b, m2),
                      stringsAsFactors = FALSE)
    # Trace averages of even powers of the limiting correlations.
    orders <- c(2, 4, 6)
    lag <- 1:99
    v <- sqrt(1 - .25^2)
    rho <- (.25 / (1 + v))^lag * (1 + lag * v)
    k <- rbind(AR = (1 + .4^orders) / (1 - .4^orders),
               SAR = vapply(orders, function(q) 1 + 2 * sum(rho^q), numeric(1L)))
    colnames(k) <- c("kappa2", "kappa4", "kappa6")
    cut <- t(apply(k, 1L, function(u) order_cutoffs(u[1], u[2], u[3])))
    list(are = are, cutoffs = data.frame(dep = rownames(k), k, cut,
                                         row.names = NULL, stringsAsFactors = FALSE))
}
