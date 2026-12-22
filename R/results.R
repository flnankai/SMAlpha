# The archives contain C-order NPY v1 matrices. Validate their headers
# before decoding scores (little-endian doubles) or decisions (bytes).
.sm_cell <- function(path, id, nr, nc, binary = FALSE) {
    key <- sprintf("cell%02d.npy", id)
    con <- unz(path, key, open = "rb")
    on.exit(close(con))
    pre <- as.integer(readBin(con, "raw", 10L))
    if (!identical(pre[1:8], c(147L, 78L, 85L, 77L, 80L, 89L, 1L, 0L)))
        stop("Invalid NPY signature for ", key)
    header <- rawToChar(readBin(con, "raw", pre[9L] + 256L * pre[10L]))
    dtype <- if (binary) "|u1" else "<f8"
    fields <- c(sprintf("'descr': '%s'", dtype), "'fortran_order': False",
                sprintf("'shape': (%d, %d)", nr, nc))
    if (!all(vapply(fields, grepl, logical(1L), x = header, fixed = TRUE)))
        stop("Unexpected NPY format for ", key)
    x <- if (binary) {
        as.integer(readBin(con, "raw", nr * nc))
    } else {
        readBin(con, "double", nr * nc, size = 8L, endian = "little")
    }
    if (length(x) != nr * nc || !all(is.finite(x)) ||
        length(readBin(con, "raw", 1L)) != 0L)
        stop("Invalid simulation data in ", key)
    matrix(x, nr, nc, byrow = TRUE)
}

# In each sample-size block all null designs precede alternative designs.
.sm_grid <- function() {
    block <- function(tt, nn) {
        s <- c(1, 2, 3, 4, 6, 9, 12, 18, 24, 40, 60, 120, 240)
        part <- function(ss) {
            expand.grid(s = ss, law = c("N", "t3", "Mix"), dep = c("AR", "SAR"),
                        p = c(3, 5), KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
        }
        g <- rbind(part(0), part(s[s <= nn]))
        data.frame(T = tt, N = nn, law = g$law, dep = g$dep, s = g$s,
                   p = g$p, rep = ifelse(g$s == 0, 2000L, 1000L))
    }
    rbind(block(120, 240), block(80, 120))
}

.sm_boundary <- function(x) {
    target <- 0.05 * nrow(x)
    i <- ceiling(target)
    c0 <- apply(x, 2L, function(v) sort.int(v, partial = i)[i])
    below <- colSums(sweep(x, 2L, c0, "<"))
    equal <- colSums(sweep(x, 2L, c0, "=="))
    rho <- (target - below) / equal
    stopifnot(all(rho >= 0 & rho <= 1))
    data.frame(method = colnames(x), boundary = c0, tie_probability = rho,
               below = below, equal = equal, rep = nrow(x), row.names = NULL)
}

.sm_rejection <- function(x, cutoff) {
    lt <- colMeans(sweep(x, 2L, cutoff$boundary, "<"))
    eq <- colMeans(sweep(x, 2L, cutoff$boundary, "=="))
    lt + eq * cutoff$tie_probability
}

.sm_print_table <- function(cmp, tests, variable) {
    panels <- lapply(c(80, 120), function(tt) {
        d <- cmp[cmp$T == tt & cmp$method %in% tests, ]
        key <- paste0("p", d$factors, "_", d$dep, "_", d$law)
        values <- vapply(unique(key), function(k) {
            a <- d[key == k, ]
            a[[variable]][match(tests, a$method)]
        }, numeric(length(tests)))
        data.frame(panel = if (tt == 80) "A" else "B", T = tt, N = d$N[1],
                   method = tests, round(values, 2L), row.names = NULL)
    })
    do.call(rbind, panels)
}

simulation_results <- function(out_dir = NULL, source_dir = NULL) {
    if (is.null(source_dir))
        source_dir <- system.file("replication", package = "SMAlpha", mustWork = TRUE)
    if (!is.character(source_dir) || length(source_dir) != 1L ||
        is.na(source_dir) || !dir.exists(source_dir)) stop("Invalid source_dir.")
    scores <- file.path(source_dir, "main_scores.npz")
    decisions <- file.path(source_dir, "common_null_decisions.npz")
    for (path in c(scores, decisions)) if (!file.exists(path)) stop("Missing ", path)
    methods <- .sm_methods()
    printed <- .sm_methods(TRUE)
    grid <- .sm_grid()
    null <- which(grid$s == 0)
    alt <- which(grid$s > 0)
    design <- c("T", "N", "law", "dep", "p")
    key <- do.call(paste, grid[design])
    parent <- match(key, key[null])
    critical <- comparison <- vector("list", length(null))
    rates <- matrix(NA_real_, nrow(grid), length(methods),
                    dimnames = list(NULL, methods))
    energy <- list("80" = c(N = 2.7, t3 = 3.9, Mix = 3.3),
                   "120" = c(N = 2.7, t3 = 3.7, Mix = 3.2))
    for (j in seq_len(nrow(grid))) {
        spec <- grid[j, ]
        id <- j - 1L
        k <- parent[j]
        z <- .sm_cell(scores, id, spec$rep, length(methods))
        colnames(z) <- methods
        if (spec$s == 0) {
            cutoff <- .sm_boundary(z)
            stopifnot(all(abs(.sm_rejection(z, cutoff) - 0.05) < 1e-13))
            critical[[k]] <- data.frame(spec[rep(1L, ncol(z)), design], cutoff,
                                        row.names = NULL)
            # Two columns store monotone scores to avoid underflow.
            # Restore the original p-values for the size comparisons.
            z <- .sm_restore_p(z)
            reject <- z <= 0.05
            rates[j, ] <- colMeans(reject)
            old <- reject[, printed]
            b <- .sm_cell(decisions, id, spec$rep, 11L, binary = TRUE)
            # The last field records the number of rows used for top-k.
            stopifnot(all(b[, 1:10] <= 1L), all(b[, 11] >= 11L & b[, 11] <= 200L),
                      all(b[b[, 11] < 200L, 4:5, drop = FALSE] == 0L))
            new <- cbind(old[, 1:6], b[, 1:10] == 1L)
            comparison[[k]] <- data.frame(
                cell = id, T = spec$T, N = spec$N, factors = spec$p,
                dep = spec$dep, law = spec$law, method = printed,
                replications = nrow(z), sign_draws = 199L,
                published_rejections = colSums(old), bootstrap_rejections = colSums(new),
                published_only = colSums(old & !new), bootstrap_only = colSums(!old & new),
                published_pct = 100 * colMeans(old), bootstrap_pct = 100 * colMeans(new),
                change_pp = 100 * (colMeans(new) - colMeans(old)), row.names = NULL)
        } else {
            rates[j, ] <- .sm_rejection(z, critical[[k]])
        }
    }
    paired <- do.call(rbind, comparison)
    amp <- vapply(alt, function(j) energy[[as.character(grid$T[j])]][[grid$law[j]]],
                  numeric(1L), USE.NAMES = FALSE)
    result <- list(
        table2 = .sm_print_table(paired, printed, "published_pct"),
        tableA1 = .sm_print_table(paired, printed[7:16], "bootstrap_pct"),
        power = data.frame(grid[alt, ], energy = amp, rates[alt, ], row.names = NULL),
        critical = do.call(rbind, critical),
        size = data.frame(grid[null, ], rates[null, ], row.names = NULL),
        comparison = paired, files = character())
    if (!is.null(out_dir)) {
        if (!is.character(out_dir) || length(out_dir) != 1L ||
            is.na(out_dir) || !nzchar(out_dir)) stop("Specify a single output directory.")
        if (!dir.exists(out_dir) && !dir.create(out_dir, recursive = TRUE))
            stop("Cannot create ", out_dir)
        tables <- c("Table2", "TableA1", "power_corrected", "critical", "size",
                    "Size_comparison")
        files <- file.path(out_dir, c(paste0(tables, ".csv"), paste0("Figure", 1:4, ".pdf")))
        for (j in seq_along(tables))
            utils::write.csv(result[[j]], files[j], row.names = FALSE)
        for (i in 1:4)
            .sm_power_plot(result$power, i, files[6 + i])
        result$files <- files
    }
    result
}

# Lay out the 4 x 3 panels in page coordinates. The same support
# transformation and 0--100 percent limits apply throughout a figure.
.sm_power_plot <- function(power, i, path) {
    tt <- c(80, 120, 80, 120)[i]
    combined <- i >= 3L
    d <- power[power$T == tt, ]
    n <- unique(d$N)
    tags <- c("SM_L2", "SM_L4", "SM_L6", "SM_Linf",
              "SM_L246inf", "SM_L2inf", "OB_L2inf", "OB_Linf", "LFM",
              "LS_L246inf", "PY", "FLLM", "XZ5", "AT10", "FLY", "YYX")
    label <- expression(L[2]^"SM", L[4]^"SM", L[6]^"SM", L[infinity]^"SM",
                        L["2,4,6,"*infinity]^"SM", L["2,"*infinity]^"SM",
                        L["2,"*infinity]^"OB", L[infinity]^"OB", "LFM",
                        L["2,4,6,"*infinity]^"LS", "PY", L[infinity]^"FLLM",
                        "XZ(5)", "AT(10)", "FLY", "YYX")
    color <- c("#0069bc", "#d65300", "#007a54", "#bb278a",
               "#112b4d", "#d07500", "#c62450", "#9953b3", "#00734c",
               "#008a8d", "#a74828", "#ad398a", "#516590", "#789632",
               "#867047", "#675a89")
    if (combined) {
        order <- c(8L, 10:16, 1L, 9L, 5:7)
        legend_rows <- list(c(5:8, 1, 9), 10:16)
        marker <- c(rep(NA_integer_, 6), 22, 21, 16, 22, NA, 24, 23, 25, 4, 3)
        offset <- c(rep(0L, 6), 2, 1, 0, 1, 0, 0, 2, 1, 2, 1)
        wd <- c(1.52, rep(1, 3), 2, 1.58, 1.2, 1, 1.18, rep(1, 7))
    } else {
        order <- 1:4
        legend_rows <- list(order)
        marker <- c(21, 22, 24, 23)
        offset <- rep(0L, 4)
        wd <- rep(1.7, 4)
    }
    lt <- c("solid", "solid", "52", "solid", "solid", "52", "3212", "12",
            "42", "solid", "5212", "33", "solid", "5212", "72", "12")
    ink <- "#192f46"
    title <- sprintf("Size-corrected power, T = %d, N = %d", tt, n)
    grDevices::pdf(path, width = 7, height = 9.7, title = title, useDingbats = FALSE,
                   pointsize = 10L)
    on.exit(grDevices::dev.off())
    graphics::par(mar = rep(0, 4), xaxs = "i", yaxs = "i", col = ink)
    graphics::plot.new()
    graphics::plot.window(c(0, 7), c(0, 9.7))
    top <- 9.34
    bottom <- if (combined) 1.34 else 1.04
    dy <- 0.145
    dx <- 0.145
    w <- (7 - 0.93 - 2 * dx) / 3
    h <- (top - bottom - 3 * dy) / 4
    x <- 0.85 + (0:2) * (w + dx)
    y <- top - (1:4) * h - (0:3) * dy
    law <- c("N", "t3", "Mix")
    dep <- rep(c("AR", "SAR"), 2)
    p <- rep(c(3, 5), each = 2)
    xt <- c(1, 2, 4, 9, 24, 60, n)
    yt <- seq(0, 100, 25)
    xloc <- function(s) (log(s) - log(0.86)) / log(1.23 * n / 0.86) * w
    yloc <- function(pct) (pct + 2.2) * h / 104.4
    graphics::rect(x, top + .05, x + w, top + .33, col = "#e7eef6", border = NA)
    graphics::text(x + w/2, top + .19,
                   expression(bold("Gaussian"), bolditalic(t)[3], bold("Normal mixture")),
                   cex = 1.15)
    graphics::rect(.015, y, .30, y + h, col = "#e7eef6", border = NA)
    graphics::text(.16, y + h/2, paste0("p = ", p, "    ", dep), srt = 90, font = 2)
    draw <- function(m, xx, yy, legend = FALSE) {
        graphics::lines(xx, yy, lty = lt[m], col = color[m], lwd = wd[m])
        if (!is.na(marker[m])) {
            idx <- if (legend) 2L else if (combined) seq.int(1 + offset[m], length(xx), 3L) else seq_along(xx)
            graphics::points(xx[idx], yy[idx], pch = marker[m], col = color[m],
                             bg = "white", cex = if (combined) .51 else .62, lwd = 1)
        }
    }
    for (a in 1:4) {
        yy <- y[a] + yloc(yt)
        graphics::text(.785, yy, paste0(yt, "%"), adj = c(1, .5), cex = .86)
        for (b in 1:3) {
            z <- d[d$p == p[a] & d$dep == dep[a] & d$law == law[b], ]
            xx <- x[b] + xloc(xt)
            graphics::segments(xx, y[a], xx, y[a] + h, col = "#dee7f1", lwd = .55)
            graphics::segments(x[b], yy, x[b] + w, yy, col = "#c9d7e6", lwd = .62)
            graphics::rect(x[b], y[a], x[b] + w, y[a] + h, border = "#95a9c3", lwd = .72)
            if (a == 4) graphics::text(xx, y[a] - .12, xt, cex = .86)
            for (m in order) {
                draw(m, x[b] + xloc(z$s), y[a] + yloc(100 * z[[tags[m]]]))
            }
        }
    }
    graphics::text(3.875, bottom - .40,
                   expression("Number of nonzero alphas, " * italic(s) * " (log scale)"), cex = 1.10)
    for (r in seq_along(legend_rows)) {
        idx <- legend_rows[[r]]
        len <- if (combined) .295 else .46
        cex <- if (combined) 1.03 else 1.15
        gap <- if (combined) .17 else .38
        widths <- graphics::strwidth(label[idx], cex = cex) + len + .075
        left <- (7 - sum(widths) - (length(idx) - 1) * gap) / 2
        yy <- if (combined) .525 - .345 * (r - 1) else .245
        for (j in seq_along(idx)) {
            draw(idx[j], left + len * c(0, .5, 1), rep(yy, 3L), TRUE)
            graphics::text(left + len + .075, yy, label[idx[j]], adj = c(0, .5), cex = cex)
            left <- left + widths[j] + gap
        }
    }
    invisible(path)
}

.sm_methods <- function(printed_order = FALSE) {
    methods <- c("SM_L2", "SM_L4", "SM_L6", "SM_Linf", "SM_L2inf", "SM_L246inf",
                 "PY", "LS_L246inf", "OB_Linf", "FLLM", "XZ5", "AT10",
                 "FLY", "YYX", "LFM", "OB_L2inf")
    if (printed_order) methods[c(1:7, 10, 8, 11:15, 9, 16)] else methods
}

.sm_restore_p <- function(z) {
    z[, "FLY"] <- stats::pnorm(z[, "FLY"])
    z[, "YYX"] <- stats::pgamma(-z[, "YYX"], shape = 2, lower.tail = FALSE)
    stopifnot(all(z >= 0 & z <= 1))
    z
}

simulation_draws <- function(cell, source_dir = NULL) {
    id <- .sm_integer(cell, "cell", 0L)
    grid <- simulation_grid()
    if (id >= nrow(grid)) stop("Unknown cell. See simulation_grid().")
    row <- grid[id + 1L, ]
    if (is.null(source_dir)) source_dir <- replication_files()
    z <- .sm_cell(file.path(source_dir, "main_scores.npz"), id, row$rep, 16L)
    colnames(z) <- .sm_methods()
    z <- z[, .sm_methods(TRUE)]
    pv <- .sm_restore_p(z)
    common <- NULL
    if (row$s == 0L) {
        b <- .sm_cell(file.path(source_dir, "common_null_decisions.npz"),
                      id, row$rep, 11L, binary = TRUE)
        stopifnot(all(b[, 1:10] <= 1L), all(b[, 11] >= 11L & b[, 11] <= 200L))
        common <- cbind(pv[, 1:6] <= .05, b[, 1:10] == 1L)
        colnames(common) <- colnames(pv)
    }
    list(design = row, p.value = pv, calibration.score = z, common.reject = common)
}
