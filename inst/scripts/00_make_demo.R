library(copyspiral); set.seed(20261224)
s <- cs_simulate(n_class = 60, class_size = 30, n_blocks = 6, items_per_block = 6, sd_shared = .4, copy_prev = .25, copy_share = .4)
spiraldemo <- s[c("responses","key","class","booklet","ability")]
save(spiraldemo, file = "data/spiraldemo.rda", compress = "xz", version = 2)
