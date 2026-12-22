# Original calibration and restricted-residual sign calibration.
.alpha_rng <- function(seed) {
    if (is.null(seed)) return(function() invisible(NULL))
    seed <- .sm_integer(seed, "seed", 0L)
    old <- get0(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    set.seed(seed)
    function() {
        if (is.null(old)) rm(list = ".Random.seed", envir = .GlobalEnv)
        else assign(".Random.seed", old, envir = .GlobalEnv)
        invisible(NULL)
    }
}

.ls_panel <- function(E, a, h, df) {
    nr <- nrow(E)
    n <- ncol(E)
    gram <- crossprod(E)
    ss <- diag(gram)
    if (any(ss <= 0)) stop("All assets must have positive residual variances.")
    x <- as.numeric(a) * sqrt(sum(h^2) * nr / ss)
    z <- x^2 * df / nr
    r <- gram / sqrt(outer(ss, ss))
    diag(r) <- 1
    keep <- abs(r) > stats::qnorm(.025 / n, lower.tail = FALSE) / sqrt(df)
    diag(keep) <- TRUE
    s <- r[keep]^2
    k <- vapply(1:4, function(i) sum(s^i)/n, numeric(1L))
    py <- (sum(z) * (df-2)/df - n) / sqrt(2*n*(df-1)/(df-4)*k[1])
    m2 <- df/(df-2)
    m4 <- 3*m2*df/(df-4)
    m6 <- 5*m4*df/(df-6)
    v <- c(2*k[1], 72*k[1]+24*k[2], 4050*k[1]+5400*k[2]+720*k[3]) +
        c(10*k[1]+4*k[2], 936*k[1]+864*k[2]+192*k[3],
          101250*k[1]+202500*k[2]+114480*k[3]+12960*k[4])/df
    sums <- (c(sum(z), sum(z^2), sum(z^3)) - n*c(m2,m4,m6))/sqrt(n*v)
    screen <- sqrt(n)*sum(x[abs(x)>log(log(nr))*sqrt(log(n))]^2)
    mult <- 2
    repeat {
        tau <- mult*sqrt(log(n)/nr)
        r0 <- sign(r)*pmax(abs(r)-tau,0)
        diag(r0) <- 1
        U <- tryCatch(chol(r0), error = function(e) NULL)
        if (!is.null(U)) break
        mult <- mult + .25
    }
    w <- (sum(forwardsolve(t(U),x)^2)-n)/sqrt(2*n)
    unname(c(py, sums, max(z), w+screen, df/nr*w - (nr-df)/nr*sqrt(n/2)))
}

.external_scores <- function(Z, Q, h, B = 0L) {
    a <- as.numeric(crossprod(h,Z))/sum(h^2)
    E <- Z - tcrossprod(h,a)
    ls <- .ls_panel(E,a,h,nrow(Z)-ncol(Q)-1L)
    ordered <- .xz_sums(E,a,h,B)
    ob <- .rob_scores(Z,Q,h)
    scores <- unname(c(ls[1:5], ordered[1,], ls[6:7], ob))
    if (any(!is.finite(scores)) || scores[19L] <= 0)
        stop("Invalid benchmark score or LFM trace.")
    if (!B) return(scores)
    list(scores=scores, top=ordered, E=E)
}

.ob_combination <- function(p) {
    if (any(p <= 0)) return(0)
    atan2(1, sum(0.5/tanpi(p[p < .5]))) / pi
}

.original_tests <- function(Z, Q, h, B) {
    raw <- .external_scores(Z,Q,h,B)
    z <- raw$scores
    lograte <- -.5*(z[5]-2*log(ncol(Z))+log(log(ncol(Z)))+log(pi))
    logtail <- if (lograte < -36) lograte else log(-expm1(-exp(lograte)))
    lsp <- c(stats::pnorm(-z[2:4]), exp(logtail))
    stat <- mean(ifelse(lsp <= .5,1,-1)/tanpi(pmax(1e-300,pmin(lsp,1-lsp))))
    lfm <- stats::pnorm((.lfm_bias(raw$E,Q,h,Z)-z[18])/sqrt(2*z[19]))
    ob <- -expm1(-exp(-.5*z[20])/sqrt(pi))
    fisher <- -stats::pnorm(-z[17],log.p=TRUE)-logtail
    ans <- c(PY=stats::pnorm(-z[1]), FLLM=lsp[4], LS_L246inf=atan2(1,stat)/pi,
      .xz_topk_both(raw$top), FLY=stats::pnorm(-z[16]),
      YYX=stats::pgamma(fisher,2,lower.tail=FALSE), LFM=lfm, OB_Linf=ob,
      OB_L2inf=.ob_combination(c(lfm,ob)))
    attr(ans,"monotone") <- c(-z[16], -fisher)
    ans
}

.common_tests <- function(Z,Q,h,signs) {
    K <- nrow(signs)+1L
    raw <- matrix(NA_real_,K,20L)
    raw[1L,] <- .external_scores(Z,Q,h)
    for (b in seq_len(K-1L)) {
        y <- Z*signs[b,]
        if (ncol(Q)) y <- y - Q %*% crossprod(Q,y)
        raw[b+1L,] <- .external_scores(y,Q,h)
    }
    at <- .xz_adaptive(raw[,6:15])
    lfm <- (raw[,18L]-mean(raw[-1L,18L]))/sqrt(2*raw[,19L])
    r <- .sm_ranks(cbind(raw[,1:5],raw[,10L],at,raw[,16:17],lfm,raw[,20L]))
    u <- (r-.5)/K
    ls <- rowMeans(1/tan(pi*u[,2:5]))
    yyx <- -2*rowSums(log(u[,c(9,5)]))
    tails <- u[,10:11]
    ob <- .5*rowSums(ifelse(tails < .5,1/tan(pi*tails),0))
    joint <- .sm_ranks(cbind(ls,yyx,ob))[1,]
    c(PY=r[1,1], FLLM=r[1,5], LS_L246inf=joint[1], XZ5=r[1,6],
      AT10=r[1,7], FLY=r[1,8], YYX=joint[2], LFM=r[1,10],
      OB_Linf=r[1,11], OB_L2inf=joint[3])/K
}

alpha_compare <- function(Y, F=NULL, B=199L, seed=1L,
                          calibration=c("common", "original"), signs=NULL) {
    calibration <- match.arg(calibration)
    p <- .sm_panel(Y,F,1e-10,500L)
    tt <- nrow(Y)
    nf <- ncol(p$Q)
    if (ncol(Y)<10L || tt-nf-1L <= 12L || tt%/%2L <= nf || sum(p$h^2)<=1)
        stop("The full comparison needs N >= 10, T-p-1 > 12, floor(T/2) > p and H > 1.")
    if (!is.null(signs)) {
        signs <- .sm_matrix(signs, "signs")
        if (missing(B)) B <- nrow(signs)
        if (ncol(signs)!=tt || nrow(signs)!=B || any(abs(signs)!=1))
            stop("Use a B by T matrix of signs.")
    }
    B <- .sm_integer(B,"B",2L)
    restore <- .alpha_rng(seed)
    on.exit(restore())
    if (is.null(signs)) signs <- matrix(2*sample.int(2L,as.double(B)*tt,TRUE)-3,B,tt)
    sm <- alpha_test(Y,F,signs=signs,seed=NULL)
    alt <- .sm_pvalues(matrix(sm$statistic,1),sm$bootstrap,c(.8,0,0,.2))[6L]
    cm <- alpha_test(Y,F,signs=signs,method="CM",seed=NULL)
    others <- if (calibration=="common") .common_tests(p$Z,p$Q,p$h,signs) else
        .original_tests(p$Z,p$Q,p$h,B)
    pv <- sm$p.value
    names(pv) <- paste0("SM_",names(pv))
    pv <- c(pv, others, SM_L2inf_80_20=unname(alt), CM_Linf=unname(cm$p.value[4L]))
    stopifnot(length(pv)==18L, all(is.finite(pv)), all(pv>=0 & pv<=1))
    score <- pv
    if (calibration == "original") score[c("FLY","YYX")] <- attr(others,"monotone")
    list(p.value=pv, calibration.score=score, calibration=calibration, B=B, seed=seed,
         proposed=sm, common.median=cm)
}
