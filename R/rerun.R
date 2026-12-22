# Reuse the original RNG streams in a separate, writable project.
rerun_study <- function(out_dir, task=c("check","simulation","appendix","empirical","all"),
                        workers=1L, python=Sys.getenv("SMALPHA_PYTHON","python3")) {
    task <- match.arg(task)
    workers <- .sm_integer(workers,"workers")
    if (!is.character(python) || length(python)!=1L || is.na(python) || !nzchar(python))
        stop("Specify the Python executable.")
    exe <- if (file.exists(python)) normalizePath(python) else unname(Sys.which(python))
    if (!nzchar(exe)) stop("Set SMALPHA_PYTHON to the Python executable.")
    if (!is.character(out_dir) || length(out_dir)!=1L || is.na(out_dir) || !nzchar(out_dir))
        stop("Specify one work directory.")
    if (!dir.exists(out_dir) && !dir.create(out_dir,recursive=TRUE)) stop("Cannot create work directory.")
    dst <- normalizePath(out_dir)
    root <- file.path(dst,"replication")
    marker <- file.path(dst,"SMAlpha-project.txt")
    label <- paste("SMAlpha",as.character(utils::packageVersion("SMAlpha")),"v50")
    if (!length(list.files(dst,all.files=TRUE,no..=TRUE))) {
        if (!file.copy(replication_files(),dst,recursive=TRUE) || !dir.exists(root))
            stop("Could not copy the replication files.")
        dir.create(file.path(dst,"diagnostics"))
        writeLines(label,marker)
    } else if (!file.exists(marker) || !identical(readLines(marker),label) || !dir.exists(root))
        stop("Choose a new directory or a working copy from this package version.")
    old <- setwd(root)
    on.exit(setwd(old))
    run <- function(script,...) {
        message("Running ",script)
        status <- system2(exe,c(script,...))
        if (status != 0L) stop("Error in ",script,". See the console and requirements.txt.")
    }
    jobs <- c("--workers",as.character(workers))
    if (task=="check") {
        for (i in c("theory","check","check_pairscale","check_lsq","check_signtest",
                    "check_yyx","check_obes","check_bootstrap_size","check_empirical"))
            run(paste0(i,".py"))
    }
    if (task %in% c("simulation","all")) {
        run("crossed.py",jobs)
        for (i in c("report","power","grid_summary","benchmark_gaps","paired_power",
                    "contrast_table","check_obes")) run(paste0(i,".py"))
    }
    if (task %in% c("appendix","all")) {
        for (part in c("ls","sign","top"))
            run("bootstrap_size.py","--part",part,"--stop","2000",jobs)
        run("size_summary.py","--cache","runs/boot","--replications","2000")
        run("check_bootstrap_size.py")
    }
    if (task %in% c("empirical","all")) {
        run("prepare_panel.py")
        run("common_scores.py","--data","data",jobs,"--cache","runs/common")
        run("empirical.py","--cache","runs/common")
        run("tail_diagnostic.py","--data","data")
        run("plot_monthly.py")
        run("compare_windows.py")
        run("check_empirical.py","--cache","runs/common")
        run("empirical_details.py","data")
        run("exposures.py","data")
    }
    if (task=="all") reproduce_paper(file.path(dst,"results"),source_dir=root)
    invisible(root)
}
