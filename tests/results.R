library(SMAlpha)

root <- system.file("replication", package = "SMAlpha", mustWork = TRUE)
dest <- tempfile("smalpha-results-")
ans <- simulation_results(dest)
stopifnot(length(ans$files) == 10L, all(file.info(ans$files)$size > 0L))
for (file in ans$files[7:10])
    stopifnot(identical(readBin(file, "raw", 5L), charToRaw("%PDF-")))
stopifnot(nrow(ans$table2) == 32L, nrow(ans$tableA1) == 20L,
          nrow(ans$power) == 300L, nrow(ans$critical) == 384L)
# Check each design key and each numerical value against the independent
# archived summaries. Power is recorded to 12 significant digits.
archives <- c(size = "size.csv", power = "power_corrected.csv",
              critical = "critical.csv", comparison = "Size_comparison_v50.csv")
for (key in names(archives)) {
    truth <- read.csv(file.path(root, archives[[key]]), stringsAsFactors = FALSE)
    x <- ans[[key]]
    stopifnot(identical(names(truth), names(x)), nrow(truth) == nrow(x))
    for (nm in names(truth)) {
        if (is.numeric(truth[[nm]])) {
            stopifnot(all(abs(truth[[nm]] - x[[nm]]) < 1e-11))
        } else {
            stopifnot(identical(truth[[nm]], x[[nm]]))
        }
    }
}
for (tab in c("table2", "tableA1")) {
    x <- ans[[tab]]
    v <- if (tab == "table2") "published_pct" else "bootstrap_pct"
    stopifnot(ncol(x) == 16L, isTRUE(all.equal(read.csv(ans$files[if (tab == "table2") 1 else 2],
                                              stringsAsFactors = FALSE), x, tolerance = 1e-11)))
    for (j in seq_len(nrow(x))) {
        a <- ans$comparison
        a <- a[a$T == x$T[j] & a$method == x$method[j], ]
        keys <- paste0("p", a$factors, "_", a$dep, "_", a$law)
        stopifnot(identical(keys, names(x)[5:16]),
                  all(abs(unlist(x[j, keys]) - a[[v]]) < 1e-11))
    }
}
stopifnot(all(abs(with(ans$critical, below + equal * tie_probability) - 100) < 1e-12))
unlink(dest, recursive = TRUE)
for (id in c(0L, 168L, 179L)) {
    d <- simulation_draws(id)
    check <- ans$comparison[ans$comparison$cell == id, ]
    stopifnot(identical(colnames(d$p.value), check$method),
              all(colSums(d$p.value <= .05) == check$published_rejections),
              all(colSums(d$common.reject) == check$bootstrap_rejections))
}
stopifnot(is.null(simulation_draws(180)$common.reject))
