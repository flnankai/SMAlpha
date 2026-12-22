# Smoke tests with deliberately small replication counts. Use fresh output folders.
library(SMAlpha)
demo <- refit_simulation("demo-simulation", cells=180L, null_reps=3L, reps=2L,
                         B=9L, seed=2026L)
print(demo$size)
print(demo$power)
portfolio <- refit_empirical(B_full=19L, B_window=19L, B_tail=199L, by=101L,
                             windows=80L, seed=2026L, out_dir="demo-empirical")
print(portfolio$table3)
print(portfolio$table4)

# For full R experiments remove the comment signs on the next two lines.
# sim <- refit_simulation("fresh-simulation", verbose=TRUE)
# emp <- refit_empirical(out_dir="fresh-empirical", verbose=TRUE)
