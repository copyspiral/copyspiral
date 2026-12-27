## Effect of the Cox-Reid adjustment: refits conditions 2 and 3 of script 02
## with plain marginal maximum likelihood. Usage: Rscript 04_adjustment.R outdir
suppressMessages(library(copyspiral)); library(parallel); out <- commandArgs(TRUE)[1]
sds <- c(NA, .35, .6)
res <- do.call(rbind, lapply(2:3, function(k) {
  x <- do.call(rbind, mclapply(1:200, function(r) {
    set.seed(1e5 * k + r); s <- cs_simulate(100, 30, sd_shared = sds[k])
    d <- with(s, cs_data(responses, key, class, booklet, ability))
    a <- cs_model(d, adjust = FALSE)$components; c(a$variance, a$p[2])
  }, mc.cores = detectCores()))
  y <- as.data.frame(readRDS(file.path(out, sprintf("c%02d.rds", k))))
  f <- function(u, v, p) c(var_u = mean(u), var_v = mean(v), zero = mean(v == 0), reject = mean(p < .05))
  data.frame(true = sds[k]^2, method = c("unadjusted", "adjusted"),
    rbind(f(x[, 1], x[, 2], x[, 3]), f(y$vu, y$vv, y$p_lr)))
}))
write.csv(res, file.path(out, "adjustment.csv"), row.names = FALSE); print(format(res, digits = 3))
