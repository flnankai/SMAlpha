simulation_grid <- function() {
    x <- .sm_grid()
    data.frame(cell=seq_len(nrow(x))-1L,x)
}

# A fresh native R experiment at one design. Keep FLY and YYX monotone scores
# in the critical-value calculations so their far tails retain precision.
simulate_study <- function(T=80L, N=120L, p=3L, law="N", dep="AR",
                           support=unique(c(1L,min(6L,N),min(24L,N),N)), energy=NULL,
                           null_reps=100L, reps=50L, B=199L, seed=1L,
                           methods=c("SM","all")) {
    methods <- match.arg(methods)
    null_reps <- .sm_integer(null_reps,"null_reps",2L)
    reps <- .sm_integer(reps,"reps")
    if (!length(support) || anyDuplicated(support) || !is.numeric(support) ||
        any(!is.finite(support) | support<1 | support>N | floor(support)!=support))
        stop("Use distinct integer support sizes between 1 and N.")
    restore <- .alpha_rng(seed)
    on.exit(restore())
    cell <- function(s, nr) {
        z <- lapply(seq_len(nr), function(i) {
            dat <- simulate_panel(T,N,p,law,dep,s,energy,seed=NULL)
            if (methods=="all") {
                out <- alpha_compare(dat$Y,dat$F,B,seed=NULL,calibration="original")
                return(list(p=out$p.value[1:16], score=out$calibration.score[1:16]))
            }
            a <- alpha_test(dat$Y,dat$F,B,seed=NULL)$p.value
            names(a) <- paste0("SM_",names(a))
            list(p=a,score=a)
        })
        list(p=do.call(rbind,lapply(z,"[[","p")),score=do.call(rbind,lapply(z,"[[","score")))
    }
    null <- cell(0L,null_reps)
    critical <- .sm_boundary(null$score)
    alt <- lapply(support,cell,nr=reps)
    names(alt) <- as.character(support)
    power <- do.call(rbind,lapply(alt,function(x) .sm_rejection(x$score,critical)))
    list(size=colMeans(null$p<=.05),critical=critical,power=power,
         null=null,alternatives=alt,design=list(T=T,N=N,p=p,law=law,dep=dep,
         energy=energy,support=support,null_reps=null_reps,reps=reps,B=B,seed=seed))
}

replication_files <- function() {
    system.file("replication",package="SMAlpha",mustWork=TRUE)
}

reproduce_paper <- function(out_dir="SMAlpha-results", source_dir=NULL) {
    if (is.null(source_dir)) source_dir <- replication_files()
    if (!is.character(out_dir) || length(out_dir)!=1L || is.na(out_dir) || !nzchar(out_dir))
        stop("Specify one output directory.")
    if (!dir.exists(out_dir) && !dir.create(out_dir,recursive=TRUE)) stop("Cannot create output directory.")
    par <- factor_parameters()
    thy <- theory_results()
    sim <- simulation_results(out_dir, source_dir)
    emp <- empirical_results(out_dir, source_dir)
    save_csv <- function(d,name) utils::write.csv(d,file.path(out_dir,name),row.names=FALSE)
    save_csv(emp$monthly,"Empirical_all_fits.csv")
    save_csv(par,"Table1.csv")
    save_csv(thy$are,"ARE.csv")
    save_csv(thy$cutoffs,"Cutoffs.csv")
    save_csv(emp$figure5,"Figure5_data.csv")
    save_csv(emp$figure6,"Figure6_data.csv")
    save_csv(data.frame(method=rownames(emp$rejections),emp$rejections),"Rolling_counts.csv")
    archive <- c(size="size.csv",power="power_corrected.csv",critical="critical.csv",
                 comparison="Size_comparison_v50.csv")
    checks <- vapply(names(archive),function(k) {
        ref <- .emp_read(source_dir,archive[[k]])
        x <- sim[[k]]
        identical(dim(ref),dim(x)) && identical(names(ref),names(x)) &&
            all(vapply(names(x),function(nm) {
                a <- ref[[nm]]
                b <- x[[nm]]
                if (is.numeric(a)) all(abs(a-b)<1e-11) else identical(a,b)
            },logical(1)))
    },logical(1))
    checks <- c(checks,emp$checks)
    save_csv(data.frame(check=names(checks),passed=checks),"Validation.csv")
    if (!all(checks)) stop("Mismatch in ",paste(names(checks)[!checks],collapse=", "))
    message("Rebuilt Tables 1-4 and A.1 and Figures 1-6 in ",normalizePath(out_dir))
    invisible(list(parameters=par,theory=thy,simulation=sim,empirical=emp,checks=checks))
}
