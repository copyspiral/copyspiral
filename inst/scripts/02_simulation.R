## Type I error and power of both tests. Usage: Rscript 02_simulation.R outdir
suppressMessages(library(copyspiral)); library(parallel)
out <- commandArgs(TRUE)[1]; dir.create(out, FALSE, TRUE)
N <- function(sd, pos = 0, n = 100, dist = "normal", pr = 0, sh = 0, reps = 200)
  data.frame(sd, pos, n, dist, pr, sh, reps)
cond <- rbind(N(0), N(.35), N(.6), N(0, .6), N(.35, .6), N(.6, .6), N(.35, n = 40),
  N(.35, dist = "sparse"), N(.35, pr = .05, sh = .2, reps = 100), N(.35, pr = .1, sh = .2, reps = 100),
  N(.35, pr = .2, sh = .2, reps = 100), N(.35, pr = .1, sh = .4, reps = 100),
  N(.35, n = 40, pr = .1, sh = .4, reps = 100))
one <- function(k, r) {
  set.seed(1e5 * k + r); z <- cond[k, ]
  s <- cs_simulate(z$n, 30, sd_shared = z$sd, sd_position = z$pos, copy_prev = z$pr,
    copy_share = z$sh, shared_dist = z$dist)
  d <- with(s, cs_data(responses, key, class, booklet, ability))
  a <- cs_concord(d)$table; m <- cs_model(d); b <- m$components
  c(k = k, r = r, tot = a$estimate[1], shr = a$estimate[2], exc = a$estimate[3], se = a$se[3],
    lo = a$lower[3], up = a$upper[3], p_tot = a$p[1], p_exc = a$p[3], vu = b$variance[1],
    vv = b$variance[2], se_u = b$se[1], p_lr = b$p[2], conv = m$converged)
}
for (k in seq_len(nrow(cond))) {
  f <- file.path(out, sprintf("c%02d.rds", k)); if (file.exists(f)) next
  saveRDS(do.call(rbind, mclapply(seq_len(cond$reps[k]), one, k = k, mc.cores = detectCores())), f)
}
res <- do.call(rbind, lapply(seq_len(nrow(cond)), function(k) {
  x <- as.data.frame(readRDS(file.path(out, sprintf("c%02d.rds", k)))); g <- function(v) mean(v < .05)
  cbind(cond[k, ], tot = mean(x$tot), shared = mean(x$shr), excess = mean(x$exc), sd_exc = sd(x$exc),
    se_exc = mean(x$se), var_u = mean(x$vu), var_v = mean(x$vv), rej_naive = g(x$p_tot),
    rej_concord = g(x$p_exc), rej_model = g(x$p_lr), cover0 = mean(x$lo <= 0 & x$up >= 0), conv = mean(x$conv))
}))
write.csv(res, file.path(out, "simulation_summary.csv"), row.names = FALSE)
print(format(res, digits = 3), row.names = FALSE)
