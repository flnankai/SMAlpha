# Rscript reproduce.R [output_directory]
args <- commandArgs(trailingOnly=TRUE)
destination <- if (length(args)) args[1L] else "SMAlpha-results"
library(SMAlpha)
fit <- reproduce_paper(destination)
print(fit$checks)
stopifnot(all(fit$checks))
print(fit$empirical$table3)
print(fit$empirical$table4)
