# Full-sample FF3 and FF5 spatial tests and one 80-month FF5 comparison.
# Uses the original signs, without calling Python.
library(SMAlpha)
read_signs <- function(file) {
    z <- system.file("validation", paste0(file, ".txt.gz"), package="SMAlpha", mustWork=TRUE)
    stream <- gzfile(z, "rt")
    on.exit(close(stream))
    lines <- readLines(stream)
    bits <- as.integer(charToRaw(paste0(lines, collapse=""))) - 48L
    stopifnot(all(bits %in% c(0L,1L)))
    matrix(2 * bits - 1, nrow=length(lines), byrow=TRUE)
}
d <- alpha_data()
a <- empirical_results()$monthly
compare_fit <- function(label, fit, ref) {
    expected <- as.numeric(ref[1, names(fit)])
    cat(label, "\n")
    print(data.frame(method=names(fit), refit=unname(fit), archived=expected))
    stopifnot(max(abs(expected - fit)) < 1e-12)
}
for (p in c(3L, 5L)) {
    fit <- alpha_test(d$Y, d$F[,1:p], signs=read_signs(paste0("full",p)))$p.value
    names(fit) <- paste0("SM_",names(fit))
    compare_fit(paste("Full sample FF",p),fit,a[a$p==p & a$T==180,])
}
fit <- alpha_compare(d$Y[1:80,],d$F[1:80,],signs=read_signs("roll5"))$p.value
compare_fit("First 80 months FF5",fit,a[a$p==5 & a$T==80 & a$start==200907,])
