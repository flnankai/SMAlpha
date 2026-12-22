# Gaussian reference conditional on the observed model matrices. Both
# specifications project exactly the same simulated Gaussian columns.
.refit_kurtosis <- function(panel, B, seed, batch) {
    restore <- .alpha_rng(seed)
    on.exit(restore())
    tt <- nrow(panel$Y)
    designs <- lapply(c(3L, 5L), function(p)
        qr(cbind(1, panel$F[, seq_len(p), drop = FALSE])))
    kurt <- function(design, y) {
        sq <- qr.resid(design, y)^2
        tt * colSums(sq^2) / colSums(sq)^2
    }
    sim <- matrix(0, B, 2L)
    for (lo in seq.int(1L, B, by = batch)) {
        rows <- lo:min(B, lo + as.double(batch) - 1)
        g <- matrix(stats::rnorm(tt * as.double(length(rows))), nrow = tt)
        for (j in 1:2) sim[rows, j] <- kurt(designs[[j]], g)
    }
    details <- data.frame(portfolio = colnames(panel$Y), stringsAsFactors = FALSE)
    bins <- data.frame(lower = (0:19) / 20, upper = (1:20) / 20)
    for (j in 1:2) {
        label <- c("F3", "F5")[j]
        k <- kurt(designs[[j]], panel$Y)
        # Count all simulated kurtoses greater than or equal to the observation.
        rank <- (B + 1) - findInterval(k, sort(sim[, j]), left.open = TRUE)
        prob <- rank / (B + 1)
        details[[paste0("K_", label)]] <- k
        details[[paste0("rank_", label)]] <- rank
        details[[paste0("p_", label)]] <- prob
        bins[[label]] <- tabulate(ceiling(20 * rank / (B + 1)), nbins = 20L)
    }
    list(tail = details, hist = bins)
}

refit_empirical <- function(B_full = 9999L, B_window = 1999L, seed = 1L,
                            method = c("all", "SM"), windows = c(80, 90, 100, 110),
                            out_dir = NULL, B_tail = 99999L, by = 1L,
                            batch_size = 2000L, verbose = FALSE) {
    method <- match.arg(method)
    B_full <- .sm_integer(B_full, "B_full", 2L)
    B_window <- .sm_integer(B_window, "B_window", 2L)
    seed <- .sm_integer(seed, "seed", 0L)
    B_tail <- .sm_integer(B_tail, "B_tail")
    by <- .sm_integer(by, "by")
    batch_size <- .sm_integer(batch_size, "batch_size")
    if (!is.logical(verbose) || length(verbose) != 1L || is.na(verbose))
        stop("verbose must be TRUE or FALSE.")
    panel <- alpha_data()
    n <- nrow(panel$Y)
    if (!is.numeric(windows) || !length(windows) || anyDuplicated(windows) ||
        any(!is.finite(windows) | windows < 19 | windows > n | windows != floor(windows)))
        stop("Use distinct integer window lengths between 19 and 180.")
    if (!is.null(out_dir)) {
        if (!is.character(out_dir) || length(out_dir) != 1L || is.na(out_dir) ||
            !nzchar(out_dir)) stop("out_dir must be a directory name.")
        if (!dir.exists(out_dir) && !dir.create(out_dir, recursive = TRUE))
            stop("Cannot create output directory.")
    }
    windows <- as.integer(windows)
    seed_at <- function(k) (as.double(seed) + k) %% (2^31)
    models <- c(3L, 5L)
    nm <- paste0("FF", models)
    eval_dates <- seq(panel$dates[1], by = "month", length.out = n + 1L)
    full <- vector("list", 2L)
    rolled <- vector("list", 2L * length(windows))
    counter <- 0L
    offset <- 2L
    for (m in seq_along(models)) {
        f <- panel$F[, seq_len(models[m]), drop = FALSE]
        if (verbose) message(nm[m], " full sample")
        if (method == "all") {
            full[[m]] <- alpha_compare(panel$Y, f, B = B_full, seed = seed_at(m - 1L),
                                       calibration = "common")$p.value
        } else {
            full[[m]] <- alpha_test(panel$Y, f, B = B_full, seed = seed_at(m - 1L))$p.value
            names(full[[m]]) <- paste0("SM_", names(full[[m]]))
        }
        for (w in windows) {
            counter <- counter + 1L
            ends <- seq.int(w, n, by = by)
            starts <- ends - w + 1L
            seeds <- seed_at(offset + seq_along(ends) - 1L)
            if (verbose) message(nm[m], ", T = ", w, ", ", length(ends), " windows")
            if (method == "SM") {
                pv <- rolling_alpha(panel$Y, f, window = w, dates = panel$dates,
                                    B = B_window, seed = seeds[1L], by = by)$p.value
                colnames(pv) <- paste0("SM_", colnames(pv))
            } else {
                pv <- do.call(rbind, lapply(seq_along(ends), function(i) {
                    rows <- starts[i]:ends[i]
                    alpha_compare(panel$Y[rows, , drop = FALSE], f[rows, , drop = FALSE],
                                  B = B_window, seed = seeds[i],
                                  calibration = "common")$p.value
                }))
            }
            stopifnot(identical(colnames(pv), names(full[[m]])))
            rolled[[counter]] <- data.frame(
                eval_month = eval_dates[ends + 1L], start_month = panel$dates[starts],
                end_month = panel$dates[ends], T = w, factors = models[m],
                B = B_window, seed = seeds, pv, row.names = NULL)
            offset <- offset + length(ends)
        }
    }
    tab3 <- do.call(cbind, full)
    colnames(tab3) <- nm
    methods <- rownames(tab3)
    spec <- expand.grid(T = windows, p = models)
    sizes <- vapply(rolled, nrow, integer(1L))
    names(sizes) <- paste0("FF", spec$p, "_T", spec$T)
    count <- vapply(rolled, function(d) colSums(d[methods] <= .05), numeric(length(methods)))
    dimnames(count) <- list(methods, names(sizes))
    rates <- round(sweep(100 * count, 2L, sizes, "/"), 2L)
    best <- sweep(count, 2L, apply(count, 2L, max), "==")
    monthly <- do.call(rbind, rolled)
    path <- monthly[monthly$factors == 5L & monthly$T == 80L,
                    c("eval_month", methods[1:6]), drop = FALSE]
    rownames(path) <- NULL
    if (verbose) message("Gaussian residual diagnostic")
    diag <- .refit_kurtosis(panel, B_tail, seed_at(offset), batch_size)
    files <- character()
    if (!is.null(out_dir)) {
        files <- file.path(out_dir, c("Table3.csv", "Table4.csv", "monthly_pvalues.csv",
                                      "tail_diagnostic.csv", "Figure5.pdf"))
        utils::write.csv(data.frame(method = methods, tab3), files[1L], row.names = FALSE)
        utils::write.csv(data.frame(method = methods, rates), files[2L], row.names = FALSE)
        utils::write.csv(monthly, files[3L], row.names = FALSE)
        utils::write.csv(diag$tail, files[4L], row.names = FALSE)
        .emp_plot5(diag$hist, files[5L])
        if (by == 1L && nrow(path) > 0L) {
            files <- c(files, file.path(out_dir, "Figure6.pdf"))
            .emp_plot6(path, files[6L])
        }
    }
    list(table3 = tab3, table4 = rates, rejections = count, windows = sizes,
         best = best, figure5 = diag$hist, figure6 = path, monthly = monthly,
         tail = diag$tail, files = files, method = method, seed = seed,
         B_full = B_full, B_window = B_window, B_tail = B_tail, by = by)
}
