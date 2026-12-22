library(SMAlpha)

out <- tempfile("empirical-")
dir.create(out)
f <- file.path(out, "panel.csv")
panel <- alpha_data(panel_path = f)
stopifnot(identical(dim(panel$Y), c(180L, 100L)),
          identical(dim(panel$F), c(180L, 5L)),
          identical(format(panel$dates[c(1L, 180L)], "%Y-%m"), c("2009-07", "2024-06")),
          identical(names(utils::read.csv(f, check.names = FALSE)), names(panel$panel)))
x <- empirical_results(out)
stopifnot(all(x$checks), length(x$files) == 4L, all(file.size(x$files) > 0L),
          identical(dim(x$table3), c(18L, 2L)),
          identical(dim(x$table4), c(18L, 8L)),
          x$table3["SM_L6", "FF3"] == .0004, x$table3["SM_L4", "FF5"] == .0008,
          x$table4["SM_L246inf", "FF3_T80"] == 51.49,
          x$table4["SM_L4", "FF5_T110"] == 85.92,
          sum(x$best[, "FF3_T90"]) == 2L,
          x$figure5$F3[1L] == 62L, x$figure5$F5[1L] == 61L,
          nrow(x$figure6) == 101L,
          x$figure6$eval_month[101L] == as.Date("2024-07-01"))
y <- panel$Y[1:45, 1:8]
fac <- panel$F[1:45, 1:3]
fit <- rolling_alpha(y, fac, window = c(40L, 45L), dates = panel$dates[1:45],
                     B = 19L, by = 5L, seed = 41L)
ref <- alpha_test(y[6:45, ], fac[6:45, ], B = 19L, seed = 42L)
stopifnot(nrow(fit$p.value) == 3L,
          all(fit$p.value[2L, ] == ref$p.value),
          all(fit$rejection.rate[1L, ] == colMeans(fit$p.value[1:2, ] <= .05)),
          fit$windows$end[1L] == panel$dates[40L],
          nrow(rolling_alpha(y, window = 45L, method = "CM", B = 19L)$p.value) == 1L,
          inherits(try(rolling_alpha(y, window = 46L), silent = TRUE), "try-error"))
unlink(out, recursive = TRUE)
