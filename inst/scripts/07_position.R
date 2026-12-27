## Size of position effects and false-alarm rate of the concordance test.
## Usage: Rscript 07_position.R dir   (needs pirls_model.rds from script 01)
suppressMessages(library(copyspiral)); dir <- commandArgs(TRUE)[1]
b <- cs_concord(readRDS(file.path(dir, "pirls_model.rds"))$data)$between
cat("PIRLS between-class agreement, same minus different booklet:", format(b[[1]] - b[[2]], digits = 3), "\n")
cond <- data.frame(sd = c(.35, .35, .35, .6, .6), pos = c(.15, .3, .6, .3, .6)); res <- NULL
for (k in 1:5) { x <- t(vapply(1:500, function(r) { set.seed(3e6 + 1e4 * k + r)
  s <- cs_simulate(100, 30, sd_shared = cond$sd[k], sd_position = cond$pos[k])
  o <- cs_concord(with(s, cs_data(responses, key, class, booklet, ability)))
  c(o$between[[1]] - o$between[[2]], o$table$estimate[3], o$table$p[3]) }, numeric(3)))
 res <- rbind(res, data.frame(cond[k, ], between_diff = mean(x[, 1]), excess = mean(x[, 2]), rejection = mean(x[, 3] < .05))); print(res) }
write.csv(res, "position.csv", row.names = FALSE)
