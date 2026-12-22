# Replication-specific seeds allow a cell to be rerun on its own or extended.
# The same test seed gives both calibrations identical sign matrices.
.refit_panel <- function(row, i, B, seed, methods) {
    offset <- 2 * (row$cell + 324 * (as.double(i) - 1))
    sample_seed <- (seed + offset) %% 2^31
    test_seed <- (sample_seed + 1) %% 2^31
    panel <- simulate_panel(row$T, row$N, row$p, row$law, row$dep,
                            row$s, seed = sample_seed)
    if (methods == "SM") {
        pv <- alpha_test(panel$Y, panel$F, B, seed = test_seed)$p.value
        names(pv) <- paste0("SM_", names(pv))
        score <- common <- pv
    } else {
        fit <- alpha_compare(panel$Y, panel$F, B, test_seed, calibration = "original")
        pv <- fit$p.value[1:16]
        score <- fit$calibration.score[1:16]
        if (row$s == 0L) {
            common <- alpha_compare(panel$Y, panel$F, B, test_seed,
                                    calibration = "common")$p.value[1:16]
            stopifnot(identical(pv[1:6], common[1:6]))
        }
    }
    if (row$s == 0L) {
        cbind(score = score, original = pv, common = common)
    } else {
        cbind(score = score, energy = panel$energy)
    }
}

.refit_write <- function(data, path) {
    tmp <- tempfile(tmpdir = dirname(path))
    on.exit(unlink(tmp))
    saveRDS(data, tmp, compress = FALSE)
    if (!file.rename(tmp, path)) stop("Cannot save checkpoint ", path)
}

.refit_cell <- function(row, B, seed, methods, chunk_size, verbose, path) {
    id <- row$cell
    meta <- list(version = 1L, cell = id, B = B, seed = seed,
                 methods = methods, rng = RNGkind())
    nr <- row$rep
    result <- NULL
    done <- 0L
    if (file.exists(path)) {
        old <- readRDS(path)
        if (!identical(old$meta, meta))
            stop("Incompatible checkpoint. Choose a new output directory for this run.")
        result <- old$result
        done <- dim(result)[1L]
    }
    if (verbose) message("Cell ", id, "   ", min(done, nr), "/", nr, " stored")
    while (done < nr) {
        end <- min(nr, done + as.double(chunk_size))
        for (i in seq.int(done + 1, end)) {
            obs <- .refit_panel(row, i, B, seed, methods)
            if (is.null(result) || dim(result)[1L] < nr) {
                next_result <- array(NA_real_, c(nr, dim(obs)),
                                     dimnames = c(list(NULL), dimnames(obs)))
                if (done > 0L) next_result[seq_len(done), , ] <- result
                result <- next_result
            }
            result[i, , ] <- obs
        }
        .refit_write(list(meta = meta, result = result[seq_len(end), , , drop = FALSE]),
                     path)
        done <- end
        if (verbose) message("Cell ", id, "   ", done, "/", nr)
    }
    result[seq_len(nr), , , drop = FALSE]
}

refit_simulation <- function(out_dir, cells = NULL, null_reps = 2000L, reps = 1000L,
                             B = 199L, seed = 1L, methods = c("all", "SM"),
                             chunk_size = 10L, verbose = interactive()) {
    methods <- match.arg(methods)
    null_reps <- .sm_integer(null_reps, "null_reps")
    reps <- .sm_integer(reps, "reps")
    if (max(null_reps, reps) * 648 > 2^31) stop("Too many replications for distinct seeds.")
    B <- .sm_integer(B, "B", if (methods == "all") 2L else 1L)
    seed <- .sm_integer(seed, "seed", 0L)
    chunk_size <- .sm_integer(chunk_size, "chunk_size")
    if (!is.logical(verbose) || length(verbose) != 1L || is.na(verbose))
        stop("verbose must be TRUE or FALSE.")
    if (!is.character(out_dir) || length(out_dir) != 1L || is.na(out_dir) ||
        !nzchar(out_dir)) stop("Provide one output directory.")
    full <- simulation_grid()
    if (is.null(cells)) cells <- full$cell
    if (!is.numeric(cells) || !length(cells) || any(!cells %in% full$cell))
        stop("Use zero-based integer cell IDs from simulation_grid().")
    cols <- c("T", "N", "law", "dep", "p")
    keys <- do.call(paste, full[cols])
    null <- which(full$s == 0L)
    ref <- null[match(keys, keys[null])]
    use <- sort(unique(c(as.integer(cells) + 1L, ref[cells + 1L])))
    grid <- full[use, ]
    grid$rep <- ifelse(grid$s == 0L, null_reps, reps)
    grid$null_cell <- ref[use] - 1L
    cache <- file.path(out_dir, "checkpoints")
    if (!dir.exists(cache) && !dir.create(cache, recursive = TRUE))
        stop("Failed to create ", cache)
    paths <- file.path(cache, sprintf("cell%03d.rds", grid$cell))
    null_rows <- which(grid$s == 0L)
    alt_rows <- which(grid$s > 0L)
    nnull <- length(null_rows)
    cutoff <- paired <- vector("list", nnull)
    rates <- common <- NULL
    energy <- numeric(nrow(grid))
    for (j in seq_len(nrow(grid))) {
        row <- grid[j, ]
        a <- .refit_cell(row, B, seed, methods, chunk_size, verbose, paths[j])
        get_matrix <- function(nm)
            matrix(a[, , nm], nrow = row$rep, dimnames = dimnames(a)[1:2])
        z <- get_matrix("score")
        if (is.null(rates)) {
            rates <- matrix(NA_real_, nrow(grid), ncol(z),
                            dimnames = list(NULL, colnames(z)))
            common <- rates[null_rows, , drop = FALSE]
        }
        k <- match(row$null_cell, grid$cell[null_rows])
        if (row$s == 0L) {
            old <- get_matrix("original") <= 0.05
            new <- get_matrix("common") <= 0.05
            rates[j, ] <- colMeans(old)
            common[k, ] <- colMeans(new)
            c0 <- .sm_boundary(z)
            stopifnot(all(abs(.sm_rejection(z, c0) - .05) < 1e-12))
            cutoff[[k]] <- data.frame(row[rep(1L, ncol(z)), c("cell", cols)],
                                      c0, row.names = NULL)
            paired[[k]] <- data.frame(
                cell = row$cell, T = row$T, N = row$N, factors = row$p,
                dep = row$dep, law = row$law, method = colnames(z),
                replications = row$rep, sign_draws = B,
                published_rejections = colSums(old), bootstrap_rejections = colSums(new),
                published_only = colSums(old & !new), bootstrap_only = colSums(!old & new),
                published_pct = 100 * colMeans(old), bootstrap_pct = 100 * colMeans(new),
                change_pp = 100 * (colMeans(new) - colMeans(old)), row.names = NULL)
        } else {
            rates[j, ] <- .sm_rejection(z, cutoff[[k]])
            energy[j] <- a[1, 1, "energy"]
        }
    }
    res <- list(grid = grid, size = data.frame(grid[null_rows, ], rates[null_rows, , drop = FALSE],
                                               row.names = NULL),
                common = data.frame(grid[null_rows, ], common, row.names = NULL),
                critical = do.call(rbind, cutoff), comparison = do.call(rbind, paired),
                power = data.frame(grid[alt_rows, ], energy = energy[alt_rows],
                                   rates[alt_rows, , drop = FALSE], row.names = NULL))
    if (nnull == length(null)) {
        res$table2 <- .sm_print_table(res$comparison, colnames(rates), "published_pct")
        if (methods == "all")
            res$tableA1 <- .sm_print_table(res$comparison, colnames(rates)[7:16], "bootstrap_pct")
    }
    files <- file.path(out_dir, paste0("refit_", names(res), ".csv"))
    for (j in seq_along(res)) utils::write.csv(res[[j]], files[j], row.names = FALSE)
    for (i in if (methods == "all") 1:4 else 1:2) {
        needed <- full$cell[full$T == c(80, 120, 80, 120)[i] & full$s > 0L]
        if (all(needed %in% grid$cell)) {
            path <- file.path(out_dir, sprintf("refit_Figure%d.pdf", i))
            .sm_power_plot(res$power, i, path)
            files <- c(files, path)
        }
    }
    res$files <- files
    res$checkpoints <- paths
    res
}
