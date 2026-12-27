## Comparison with pairwise indices: omega and GBT from aberrance (Gorney & Deng,
## 2024) and the copyfair residual (Hastuti et al., 2026).
## Usage: Rscript 06_comparison.R outdir [reps]
suppressMessages({library(copyspiral); library(aberrance); library(copyfair)})
arg <- commandArgs(TRUE); out <- arg[1]; reps <- if (length(arg) > 1) as.integer(arg[2]) else 100L
mnl <- getFromNamespace("mnl", "copyspiral"); basis <- getFromNamespace("basis", "copyspiral")
cond <- data.frame(sd = c(0, .35, .6, .35), prev = c(0, 0, 0, .1), share = c(0, 0, 0, .4))
one <- function(k, r) {
  set.seed(7e6 + 1e5 * k + r); z <- cond[k, ]
  s <- cs_simulate(100, 30, sd_shared = z$sd, copy_prev = z$prev, copy_share = z$share)
  x <- s$responses; n <- nrow(x); J <- ncol(x)
  ## nominal response model calibrated on the same ability covariate for all methods
  psi <- t(vapply(seq_len(J), function(j) { i <- !is.na(x[, j])
    b <- cbind(0, mnl(x[i, j], basis(s$ability[i], 1), 4, ridge = 1e-3)); c(b[2, ], b[1, ]) }, numeric(8)))
  colnames(psi) <- c(paste0("lambda", 1:4), paste0("zeta", 1:4))
  pairs5 <- function(i, type) { it <- which(!is.na(x[i[1], ])); q <- detect_as(c("OMG_R", "GBT_R"), psi = psi[it, ],
      xi = cbind(eta = s$ability[i]), r = x[i, it]); cb <- combn(i, 2)
    data.frame(a = cb[1, ], b = cb[2, ], type, omega = q$pval[, "OMG_R"], gbt = q$pval[, "GBT_R"], z = q$stat[, "OMG_R"]) }
  within <- do.call(rbind, lapply(split(seq_len(n), list(s$class, s$booklet)), pairs5, "class"))
  between <- do.call(rbind, lapply(1:6, function(b) { i <- which(s$booklet == b)
    g <- split(i, ave(i, s$class[i], FUN = seq_along)); do.call(rbind, lapply(g, function(v) {
      v <- sample(v); do.call(rbind, lapply(split(v, rep(seq_len(length(v) %/% 5), each = 5)), pairs5, "other")) })) }))
  key <- setNames(s$key, colnames(x)); cf <- copyfair_pairs(x, key, min_common = 16); cf <- cf[cf$denom >= 5, ]
  a <- as.integer(sub("s", "", cf$source)); b <- as.integer(sub("s", "", cf$copier)); same <- s$class[a] == s$class[b]
  p <- pnorm(cf$z, lower.tail = FALSE); q <- p.adjust(p, "BH") < .05
  tt <- function(v, cl, ref) t.test(tapply(v, cl, mean), mu = ref, alternative = "greater")$p.value
  W <- within; f <- function(v, a) mean(v <= a)
  src <- s$source; cop <- which(!is.na(src)); hit <- NA
  if (length(cop)) { id <- paste(pmin(cop, src[cop]), pmax(cop, src[cop])); wi <- paste(pmin(W$a, W$b), pmax(W$a, W$b)) %in% id
    hit <- c(mean(W$omega[wi] <= .001), mean(W$gbt[wi] <= .001),
      mean(p[same][paste(a[same], b[same]) %in% paste(src[cop], cop)] <= .001)) } else hit <- rep(NA, 3)
  d <- with(s, cs_data(responses, key, class, booklet, ability)); cc <- cs_concord(d)$table
  c(k = k, r = r, om_w = f(W$omega, .001), om_b = f(between$omega, .001), gb_w = f(W$gbt, .001), gb_b = f(between$gbt, .001),
    cf_w = f(p[same], .001), cf_b = f(p[!same], .001), om_w01 = f(W$omega, .01), om_b01 = f(between$omega, .01),
    gb_w01 = f(W$gbt, .01), gb_b01 = f(between$gbt, .01), cf_w01 = f(p[same], .01), cf_b01 = f(p[!same], .01),
    cf_bh = sum(q), cf_bh_same = sum(q & same), t_om = tt(W$z, s$class[W$a], mean(between$z)),
    t_cf = tt(cf$z[same], s$class[a[same]], mean(cf$z[!same])), hit = hit, p_cs = cc$p[3], exc = cc$estimate[3])
}
res <- NULL
for (k in seq_len(nrow(cond))) for (b in split(seq_len(reps), ceiling(seq_len(reps) / 10))) {
  f <- file.path(out, sprintf("cmp_%d_%03d.rds", k, b[1])); if (!file.exists(f)) saveRDS(do.call(rbind, lapply(b, one, k = k)), f)
  res <- rbind(res, readRDS(f)) }
res <- as.data.frame(res); m <- aggregate(. ~ k, res[setdiff(names(res), c("r", "hit1", "hit2", "hit3"))], mean)
rej <- aggregate(cbind(t_om < .05, t_cf < .05, p_cs < .05) ~ k, res, mean); names(rej)[-1] <- c("rej_omega", "rej_copyfair", "rej_copyspiral")
hit <- colMeans(res[res$k == 4, c("hit1", "hit2", "hit3")])
o <- cbind(cond, m[setdiff(names(m), c("t_om", "t_cf", "p_cs"))], rej[-1])
write.csv(o, file.path(out, "comparison.csv"), row.names = FALSE); print(t(o), digits = 3); cat("pair sensitivity at .001 (omega, GBT, copyfair):", round(hit, 3), "\n")
