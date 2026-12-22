# Reconstruct the monthly panel on the precision grid of the original files.
.emp_root <- function() system.file("replication", package = "SMAlpha", mustWork = TRUE)

.emp_read <- function(folder, file) {
    utils::read.csv(file.path(folder, file), check.names = FALSE, stringsAsFactors = FALSE)
}

alpha_data <- function(data_dir = NULL, panel_path = NULL) {
    if (is.null(data_dir)) data_dir <- file.path(.emp_root(), "data")
    dates <- seq(as.Date("2009-07-01"), as.Date("2024-06-01"), by = "month")
    key <- as.integer(format(dates, "%Y%m"))
    read_months <- function(file) {
        x <- .emp_read(data_dir, file)
        if (!identical(names(x)[1L], "Date") || anyDuplicated(names(x)) ||
            anyDuplicated(x$Date) || !all(key %in% x$Date))
            stop("Missing or duplicated dates or columns in ", file)
        x <- as.matrix(x[match(key, x$Date), -1L, drop = FALSE])
        if (!is.numeric(x) || any(!is.finite(x)) || any(x <= -99.99))
            stop("Missing or invalid observations in ", file)
        rownames(x) <- as.character(key)
        x
    }
    r <- read_months("100_Portfolios_10x10.csv")
    f <- read_months("F-F_Research_Data_5_Factors_2x3.csv")
    if (ncol(r) != 100L || !identical(colnames(f),
        c("Mkt-RF", "SMB", "HML", "RMW", "CMA", "RF")))
        stop("Expected the 100 size/value portfolios and five factors plus RF.")
    y <- sweep(round(r * 1e4), 1L, round(f[, "RF"] * 1e4), "-") / 1e4
    z <- y
    colnames(z) <- paste0("Excess_", gsub(" ", "_", colnames(y), fixed = TRUE))
    panel <- data.frame(Date = key, f, z, check.names = FALSE, row.names = NULL)
    if (!is.null(panel_path)) {
        if (!is.character(panel_path) || length(panel_path) != 1L ||
            is.na(panel_path) || !nzchar(panel_path))
            stop("panel_path must be a file name.")
        utils::write.csv(panel, panel_path, row.names = FALSE)
    }
    list(Y = y, F = f[, 1:5, drop = FALSE], dates = dates,
         RF = f[, "RF"], panel = panel)
}

rolling_alpha <- function(Y, F = NULL, window = 80L, dates = NULL, B = 199L,
                          seed = 1L, method = c("SM", "CM", "all"),
                          weights = c(.40, .25, .25, .10), level = .05, by = 1L) {
    method <- match.arg(method)
    Y <- as.matrix(Y)
    n <- nrow(Y)
    if (!is.numeric(Y) || any(!is.finite(Y)) || !ncol(Y))
        stop("Y must be a finite numeric matrix.")
    if (!is.null(F)) {
        F <- as.matrix(F)
        if (nrow(F) != n || !is.numeric(F) || any(!is.finite(F)))
            stop("F must be numeric with one complete row per row of Y.")
    }
    if (is.null(dates)) dates <- seq_len(n)
    if (length(dates) != n || !is.null(dim(dates)) || anyNA(dates) ||
        is.unsorted(dates, strictly = TRUE))
        stop("Supply one strictly increasing date or index per observation.")
    integers <- function(x) is.numeric(x) && length(x) > 0L &&
        all(is.finite(x) & x == floor(x) & x >= 1 & x <= .Machine$integer.max)
    if (!integers(window) || anyDuplicated(window) || any(window > n))
        stop("Supply distinct positive window lengths up to nrow(Y).")
    if (!integers(by) || length(by) != 1L)
        stop("by must be a positive integer.")
    if (!integers(B) || length(B) != 1L)
        stop("B must be a positive integer.")
    if (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed) ||
        seed != floor(seed) || seed < 0 || seed > .Machine$integer.max)
        stop("seed must be a nonnegative integer in the R integer range.")
    if (!is.numeric(level) || length(level) != 1L || !is.finite(level) ||
        level <= 0 || level >= 1)
        stop("level must be a number between 0 and 1.")
    ends <- lapply(window, function(w) seq.int(w, n, by = by))
    width <- rep(window, lengths(ends))
    last <- unlist(ends, use.names = FALSE)
    first <- last - width + 1L
    seeds <- (as.double(seed) + seq_along(first) - 1) %% (2^31)
    fits <- lapply(seq_along(first), function(j) {
        i <- first[j]:last[j]
        f <- if (!is.null(F)) F[i, , drop = FALSE] else NULL
        if (method == "all")
            return(alpha_compare(Y[i, , drop = FALSE], f, B = B, seed = seeds[j],
                                 calibration = "common")$p.value)
        alpha_test(Y[i, , drop = FALSE], f, B = B, seed = seeds[j],
                   method = method, weights = weights)$p.value
    })
    pv <- do.call(rbind, fits)
    rate <- do.call(rbind, lapply(window, function(w)
        colMeans(pv[width == w, , drop = FALSE] <= level)))
    rownames(rate) <- as.character(window)
    list(p.value = pv, rejection.rate = rate,
         windows = data.frame(window = width, start = dates[first],
                              end = dates[last], seed = seeds),
         level = level, method = method, B = B)
}

# Refit observed regressions, then reuse the archived Gaussian tail ranks.
.emp_kurtosis <- function(panel, root) {
    d <- .emp_read(root, "tail_diagnostic.csv")
    if (!identical(d$portfolio, colnames(panel$Y)))
        stop("Portfolio order differs from the tail diagnostic.")
    h <- data.frame(lower = (0:19) / 20, upper = (1:20) / 20)
    for (p in c(3L, 5L)) {
        res <- qr.resid(qr(cbind(1, panel$F[, seq_len(p)])), panel$Y)
        k <- nrow(res) * colSums(res^4) / colSums(res^2)^2
        r <- d[[paste0("rank_F", p)]]
        if (max(abs(d[[paste0("K_F", p)]] - k)) > 1e-8 ||
            any(!is.finite(r) | r < 1 | r > 100000 | r != floor(r)) ||
            any(r / 100000 != d[[paste0("p_F", p)]]))
            stop("Residual kurtosis or stored Gaussian ranks disagree.")
        h[[paste0("F", p)]] <- tabulate((r - 1L) %/% 5000L + 1L, nbins = 20L)
    }
    h
}

.emp_plot5 <- function(h, path) {
    grDevices::pdf(path, width = 10.5, height = 3.8, useDingbats = FALSE,
                   title = "Figure 5. Residual kurtosis")
    on.exit(grDevices::dev.off())
    ink <- "#182736"
    graphics::par(mfrow = c(1, 2), mar = c(3.6, 4.1, 2.5, 0.9),
                  mgp = c(2.25, .55, 0), tcl = -.22, las = 1,
                  col.axis = ink, col.lab = ink, col.main = ink)
    maxh <- max(h$F3, h$F5)
    for (p in c(3L, 5L)) {
        y <- h[[paste0("F", p)]]
        graphics::plot(0, 0, type = "n", xlim = c(0, 1), ylim = c(0, 1.13 * maxh),
                       xaxs = "i", yaxs = "i", axes = FALSE,
                       xlab = expression(italic(p)*"-value"),
                       ylab = if (p == 3) "Number of portfolios" else "",
                       main = if (p == 3) "Three-factor model" else "Five-factor model")
        ticks <- pretty(c(0, maxh), n = 5)
        graphics::abline(h = ticks, col = "#D6DFE7")
        graphics::rect(h$lower + .001, 0, h$upper - .001, y, border = NA,
                       col = c("#00795A", rep("#1163AE", 19)))
        graphics::axis(1, at = seq(0, 1, .2), col = "#7B91A1")
        graphics::axis(2, at = ticks, col = "#7B91A1")
        graphics::text(.065, y[1], sprintf("%d portfolios (%d%%)", y[1], y[1]),
                       adj = c(0, 0), col = "#005F49")
    }
}

.emp_plot6 <- function(pathdata, path) {
    grDevices::pdf(path, width = 11.7, height = 8.8, useDingbats = FALSE,
                   title = "Figure 6. Five-factor model, 80-month windows")
    on.exit(grDevices::dev.off())
    colors <- c("#1163AE", "#CB4A0A", "#00795A", "#A03E88", "#B66D00", "#202E49")
    labs <- expression(L[2]^plain(SM), L[4]^plain(SM), L[6]^plain(SM),
                       L[infinity]^plain(SM), L[list(2,infinity)]^plain(SM),
                       L[list(2,4,6,infinity)]^plain(SM))
    graphics::par(mfrow = c(3, 2), mar = c(1.9, 3.8, 2.5, .8), oma = c(1.5, 0, .1, 0),
                  mgp = c(2.45, .55, 0), xaxs = "i", yaxs = "i", las = 1, tcl = -.25,
                  col.axis = "#182736", col.lab = "#182736", cex = 1)
    x <- seq_len(nrow(pathdata))
    jan <- which(format(pathdata$eval_month, "%m") == "01")
    xx <- c(.5, length(x) + .5)
    yy <- if (max(pathdata[, -1L]) <= .80) .80 else 1
    ticks <- seq(0, yy, .2)
    for (j in seq_len(6L)) {
        pv <- pathdata[[j + 1L]]
        graphics::plot.new()
        graphics::plot.window(xlim = xx, ylim = c(0, yy))
        graphics::abline(v = jan, h = ticks, col = "#D6DFE7")
        graphics::abline(h = .05, col = "#364552", lty = 2, lwd = 1.25)
        graphics::lines(x, pv, col = colors[j], lwd = 1.6)
        graphics::box(col = "#97A6B4")
        graphics::axis(2, ticks, tick = FALSE, line = -.35)
        if (j %% 2L == 1L)
            graphics::mtext(expression(italic(p)*"-value"), side = 2, line = 2.15, las = 0)
        graphics::rect(xx[1], yy, xx[2], 1.172 * yy, xpd = NA,
                       col = "#EAF0F5", border = NA)
        graphics::text(mean(xx), 1.087 * yy, labs[j], xpd = NA, cex = 1.18)
        graphics::rect(x - .5, -.077 * yy, x + .5, -.035 * yy,
                       col = ifelse(pv <= .05, colors[j], "#E8EDF2"),
                       border = NA, xpd = NA)
        if (j >= 5L) graphics::axis(1, jan, labels = format(pathdata$eval_month[jan], "%Y"),
                                   tick = FALSE, line = .33, cex.axis = .92)
    }
    graphics::mtext("Evaluation month", side = 1, line = .05, outer = TRUE, cex = .97)
}

# Compute each empirical table from the counts. The published tables enter
# only as cross-checks after all estimates have been formed.
empirical_results <- function(out_dir = NULL, source_dir = NULL) {
    root <- if (is.null(source_dir)) .emp_root() else source_dir
    read <- function(file) .emp_read(root, file)
    methods <- c("SM_L2", "SM_L4", "SM_L6", "SM_Linf", "SM_L2inf", "SM_L246inf",
                 "PY", "FLLM", "LS_L246inf", "XZ5", "AT10", "FLY", "YYX", "LFM",
                 "OB_Linf", "OB_L2inf", "SM_L2inf_80_20", "CM_Linf")
    grid <- read("window_ranks.csv")
    panel <- alpha_data(file.path(root, "data"))
    months <- panel$panel$Date
    nr <- nrow(grid)
    nums <- as.matrix(grid[methods])
    K <- grid$B + 1L
    i <- match(grid$start, months)
    j <- match(grid$end, months)
    lengths <- c(60L, 80L, 90L, 100L, 110L, 120L, 180L)
    if (nr != 2L * sum(181L - lengths) || anyNA(i) || anyNA(j) ||
        !all(grid$p %in% c(3L, 5L)) || !all(grid$T %in% lengths) ||
        anyDuplicated(grid[c("T", "start", "p")]) ||
        any(j - i + 1L != grid$T) || any(!K %in% c(2000L, 10000L)) ||
        !is.numeric(nums) || any(!is.finite(nums)) ||
        any(nums < 1 | nums > K | nums != floor(nums)))
        stop("The saved window grid or upper-tail counts are invalid.")
    pv <- nums / K
    tab3 <- t(pv[match(c(3L, 5L), ifelse(grid$T == 180L, grid$p, 0)), , drop = FALSE])
    colnames(tab3) <- c("FF3", "FF5")
    spec <- expand.grid(window = c(80L, 90L, 100L, 110L), factors = c(3L, 5L))
    nwin <- 181L - spec$window
    names(nwin) <- paste0("FF", spec$factors, "_T", spec$window)
    counts <- vapply(seq_along(nwin), function(k) {
        use <- grid$T == spec$window[k] & grid$p == spec$factors[k]
        colSums(20 * nums[use, , drop = FALSE] <= K[use])
    }, numeric(length(methods)))
    dimnames(counts) <- list(methods, names(nwin))
    rates <- sweep(100 * counts, 2L, nwin, "/")
    best <- sweep(counts, 2L, apply(counts, 2L, max), "==")
    fig5 <- .emp_kurtosis(panel, root)
    ix <- which(grid$T == 80L & grid$p == 5L)
    ix <- ix[order(j[ix])]
    evals <- seq(panel$dates[1L], by = "month", length.out = 181L)[j[ix] + 1L]
    fig6 <- data.frame(eval_month = evals, pv[ix, 1:6, drop = FALSE], row.names = NULL)
    # Compare the complete rank grid and the two published tables independently.
    saved <- read("window_pvalues.csv")
    m <- match(paste(grid$T, grid$start, grid$p), paste(saved$T, saved$start, saved$p))
    fixed <- read("Empirical_pvalues_v50.csv")
    allrates <- read("Rolling_rejections_v50.csv")
    rate.rows <- match(paste(rep(spec$window, each = length(methods)),
                             rep(spec$factors, each = length(methods)), methods),
                       paste(allrates$months, allrates$factors, allrates$method))
    ref4 <- allrates[rate.rows, ]
    ref6 <- read("monthly_plot_data.csv")
    ref6 <- ref6[ref6$T == 80L & ref6$factors == 5L, ]
    same <- function(x, y, tol = 1e-12) {
        identical(dim(as.matrix(x)), dim(as.matrix(y))) &&
            isTRUE(all(abs(as.matrix(x) - as.matrix(y)) <= tol))
    }
    rawref <- read("data/Alpha_monthly_panel_200907_202406.csv")
    checks <- c(
        panel = identical(names(rawref), names(panel$panel)) && same(panel$panel, rawref),
        p.values = nrow(saved) == nr && !anyNA(m) &&
            same(grid[1:5], saved[m, 1:5]) && same(pv, saved[m, methods]),
        table3 = identical(fixed$method, methods) &&
            same(tab3, fixed[c("200907-202406_F3", "200907-202406_F5")]),
        table4 = !anyNA(rate.rows) && same(as.vector(counts), ref4$rejections) &&
            same(rep(unname(nwin), each = length(methods)), ref4$windows) &&
            same(as.vector(rates), ref4$rate_percent, 1e-8),
        figure5 = same(fig5, read("tail_histogram.csv")),
        figure6 = identical(format(evals, "%Y-%m"), ref6$eval_month) &&
            same(fig6[, -1L], ref6[methods[1:6]])
    )
    if (!all(checks))
        stop("Empirical checks failed for ", paste(names(checks)[!checks], collapse = ", "))
    files <- character()
    if (!is.null(out_dir)) {
        if (!is.character(out_dir) || length(out_dir) != 1L ||
            is.na(out_dir) || !nzchar(out_dir))
            stop("out_dir must be a directory name.")
        if (!dir.exists(out_dir) && !dir.create(out_dir, recursive = TRUE))
            stop("Cannot create output directory.")
        files <- file.path(out_dir, c("Table3.csv", "Table4.csv", "Figure5.pdf", "Figure6.pdf"))
        write_table <- function(x, fmt, path) {
            x[] <- sprintf(fmt, x)
            utils::write.csv(data.frame(method = methods, x, row.names = NULL), path,
                             row.names = FALSE, quote = FALSE)
        }
        write_table(tab3, "%.4f", files[1L])
        write_table(rates, "%.2f", files[2L])
        .emp_plot5(fig5, files[3L])
        .emp_plot6(fig6, files[4L])
    }
    list(table3 = tab3, table4 = round(rates, 2L), rejections = counts,
         windows = nwin, best = best, figure5 = fig5, figure6 = fig6,
         monthly = data.frame(grid[1:5], pv, check.names = FALSE),
         checks = checks, files = files)
}
