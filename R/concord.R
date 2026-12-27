## pairwise concordance of distractor choices, moment (design-based) version
concord_one <- function(data, theta, degree, ridge) {
  J <- ncol(data$Y); N <- nrow(data$Y); W <- !is.na(data$Y); B <- basis(theta, degree)
  R <- vector("list", J); m0 <- 0
  for (j in seq_len(J)) {
    i <- which(W[, j]); D <- length(data$alt[[j]]); X <- B[i, , drop = FALSE]
    P <- probs(X, mnl(data$Y[i, j], X, D, ridge))
    r <- matrix(0, N, D); r[i, ] <- outer(data$Y[i, j], seq_len(D), "==") - P
    R[[j]] <- r; m0 <- m0 + sum(P^2)
  }
  R <- do.call(cbind, R); Wn <- W * 1; bk <- as.integer(data$booklet)
  A <- t(vapply(split(seq_len(N), data$class), function(i) {
    S <- tcrossprod(R[i, , drop = FALSE]); M <- tcrossprod(Wn[i, , drop = FALSE])
    s <- outer(bk[i], bk[i], "=="); u <- upper.tri(S)
    c(sum(S[u & s]), sum(M[u & s]), sum(S[u & !s]), sum(M[u & !s]))
  }, numeric(4)))
  tot <- function(i) c(sum(colSums(R[i, , drop = FALSE])^2) - sum(R[i, , drop = FALSE]^2),
    sum(colSums(Wn[i, , drop = FALSE])^2) - sum(Wn[i, , drop = FALSE])) / 2
  all <- tot(seq_len(N)); same <- Reduce(`+`, lapply(split(seq_len(N), bk), tot))
  w <- colSums(A)
  between <- c(same = (same[1] - w[1]) / (same[2] - w[2]),
               diff = (all[1] - same[1] - w[3]) / (all[2] - same[2] - w[4]))
  rs <- w[1] / w[2]; rd <- w[3] / w[4]
  h <- cbind((A[, 1] - rs * A[, 2]) / w[2], (A[, 3] - rd * A[, 4]) / w[4])
  cu <- data$cluster[match(rownames(A), as.character(data$class))]
  h <- rowsum(h, as.character(cu)); G <- nrow(h)
  L <- rbind(same = c(1, 0), shared = c(0, 1), copying = c(1, -1))
  V <- crossprod(h) * G / (G - 1)
  est <- as.vector(L %*% c(rs - between[1], rd - between[2]))
  list(est = est, var = diag(L %*% V %*% t(L)), G = G, between = between, chance = m0 / sum(W))
}

cs_concord <- function(data, degree = 2, ridge = .05, conf_level = .95) {
  chk(data); des <- cs_design(data)
  if (!des$identified) stop(paste(des$messages, collapse = " "))
  o <- lapply(seq_len(ncol(data$ability)), function(m)
    concord_one(data, data$ability[, m], degree, ridge))
  M <- length(o); Q <- vapply(o, `[[`, numeric(3), "est"); U <- vapply(o, `[[`, numeric(3), "var")
  est <- rowMeans(Q); Ub <- rowMeans(U); Bt <- if (M > 1) apply(Q, 1, stats::var) else rep(0, 3)
  Tv <- Ub + (1 + 1 / M) * Bt; dfc <- o[[1]]$G - 1
  df <- vapply(1:3, function(k) {          # Barnard and Rubin (1999)
    lam <- (1 + 1 / M) * Bt[k] / Tv[k]
    obs <- (dfc + 1) / (dfc + 3) * dfc * (1 - lam)
    if (M == 1 || lam < 1e-12) dfc else 1 / (lam^2 / (M - 1) + 1 / obs)
  }, 1)
  se <- sqrt(Tv); tt <- est / se; q <- stats::qt(1 - (1 - conf_level) / 2, df)
  ch <- mean(vapply(o, `[[`, 1, "chance"))
  tab <- data.frame(component = c("same booklet (total)", "shared (different booklet)",
      "copying-consistent (difference)"), estimate = est, se = se, lower = est - q * se,
    upper = est + q * se, t = tt, df = df, p = stats::pt(tt, df, lower.tail = FALSE))
  structure(list(table = tab, chance = ch, kappa = est[3] / (1 - ch - est[2]),
    between = rowMeans(vapply(o, `[[`, numeric(2), "between")), clusters = o[[1]]$G,
    imputations = M, conf_level = conf_level, design = des), class = "cs_concord")
}

print.cs_concord <- function(x, digits = 4, ...) {
  cat("Excess agreement on incorrect options among classmates\n")
  y <- x$table; f <- function(v, k) formatC(v, format = "f", digits = k)
  y[2:5] <- lapply(y[2:5], f, digits); y$t <- f(y$t, 2); y$df <- f(y$df, 1)
  y$p <- format.pval(y$p, digits = 3, eps = .001)
  op <- options(width = 120); on.exit(options(op)); print(y, row.names = FALSE)
  cat(sprintf("Chance agreement %.3f; %d clusters; %d ability draw(s); one-sided p-values\n",
    x$chance, x$clusters, x$imputations))
  invisible(x)
}

plot.cs_concord <- function(x, main = "Excess agreement among classmates", ...) {
  y <- x$table; lab <- c("Same booklet\n(total)", "Different booklet\n(shared)", "Difference\n(copying-consistent)")
  op <- graphics::par(mar = c(4.5, 10, 3, 1)); on.exit(graphics::par(op))
  r <- range(0, y$lower, y$upper)
  graphics::plot(y$estimate, 3:1, xlim = r, ylim = c(.5, 3.5), yaxt = "n", ylab = "", pch = 19,
    xlab = "Excess probability of choosing the same distractor", main = main, bty = "n", ...)
  graphics::segments(y$lower, 3:1, y$upper, 3:1, lwd = 2)
  graphics::abline(v = 0, lty = 3); graphics::axis(2, 3:1, lab, las = 1, tick = FALSE)
  invisible(x)
}
