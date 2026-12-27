## PIRLS 2011 Indonesia illustration. The IEA file asaidnr3.sav is not
## redistributed. 'pirls.csv' holds IDSCHOOL, IDCLASS, IDBOOK, PV1-PV5
## (ASRREA01-05) and the multiple-choice variables (suffix M, 1-4, else NA);
## 'key.csv' holds item name and key (1-4) read from the variable labels.
library(copyspiral)
arg <- commandArgs(TRUE); dir <- if (length(arg)) arg[1] else "."
x <- read.csv(file.path(dir, "pirls.csv")); k <- read.csv(file.path(dir, "key.csv"), header = FALSE)
x <- x[x$IDBOOK <= 12, ]                       # booklet 13 shares no items
d <- cs_data(x[k$V1], k$V2, x$IDCLASS, x$IDBOOK, ability = x[paste0("PV", 1:5)], cluster = x$IDSCHOOL)
print(d); print(cs_design(d)); cc <- cs_concord(d); print(cc, digits = 5)
cat("between-class baseline:", signif(cc$between, 3), " kappa:", signif(cc$kappa, 3), "\n")
print(system.time(m <- cs_model(d))); print(m, digits = 4); print(m$logLik, digits = 9)
for (q in c(7, 9)) print(cs_model(d, quad = q)$components)
print(cs_model(d, booklet_effects = FALSE)$components)
print(cs_concord(d, degree = 1)); print(cs_concord(d, degree = 3))
saveRDS(m, file.path(dir, "pirls_model.rds"))
