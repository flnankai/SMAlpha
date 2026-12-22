# Rscript rerun.R workspace [check|simulation|appendix|empirical|all] [workers]
args <- commandArgs(trailingOnly=TRUE)
if (!length(args)) stop("Choose a writable project directory.")
library(SMAlpha)
rerun_study(args[1], task=if(length(args)>=2) args[2] else "check",
            workers=if(length(args)>=3) as.integer(args[3]) else 1L)
