## Type I error and power on the PIRLS 2011 Indonesia booklet design.
## Usage: Rscript 03_pirls_design_power.R dir   (needs pirls_model.rds from script 01)
suppressMessages(library(copyspiral)); library(parallel)
dir <- commandArgs(TRUE)[1]; m <- readRDS(file.path(dir, "pirls_model.rds"))
g <- data.frame(prev = c(0, .05, .10), share = .2, reps = c(500, 40, 40))
sim <- getFromNamespace("sim_from", "copyspiral"); basis <- getFromNamespace("basis", "copyspiral")
d <- m$data; th <- rowMeans(d$ability)
m$pc <- vapply(seq_len(ncol(d$Y)), function(j) { i <- !is.na(d$right[, j])
  coef(suppressWarnings(glm.fit(basis(th[i], 1), d$right[i, j], family = binomial()))) }, numeric(2))
## fast concordance test alone, more replications
set.seed(77); print(cs_power(m, copy_prev = c(0, .05, .10, .20), reps = 500, ability_error = .3))
res <- do.call(rbind, lapply(seq_len(nrow(g)), function(k) {
  x <- do.call(rbind, mclapply(seq_len(g$reps[k]), function(r) {
    set.seed(9e5 + 1e4 * k + r); s <- sim(m, m$components$sd[1], g$prev[k], g$share[k], .3)
    a <- cs_concord(s)$table; b <- cs_model(s)$components
    c(a$estimate[2:3], a$se[3], a$p[c(1, 3)], b$variance, b$p[2]) }, mc.cores = detectCores()))
  o <- data.frame(g[k, ], shared = mean(x[, 1]), excess = mean(x[, 2]), sd = sd(x[, 2]), se = mean(x[, 3]),
    var_u = mean(x[, 6]), var_v = mean(x[, 7]), rej_naive = mean(x[, 4] < .05),
    rej_concord = mean(x[, 5] < .05), rej_model = mean(x[, 8] < .05))
  print(format(o, digits = 3), row.names = FALSE); o
}))
write.csv(res, file.path(dir, "pirls_design_power.csv"), row.names = FALSE); print(format(res, digits = 3), row.names = FALSE)
