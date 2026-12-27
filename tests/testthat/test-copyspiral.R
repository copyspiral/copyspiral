ns <- asNamespace("copyspiral")
demo <- function() with(spiraldemo, cs_data(responses, key, class, booklet, ability))

test_that("compiled likelihood equals brute-force summation", {
  set.seed(4); nd <- ns$grid_nodes(3, 5); n <- 9
  eta <- cbind(0, matrix(rnorm(2 * n), n)); y <- sample(0:2, n, TRUE)
  gs <- c(0L, 3L, 5L, 8L, 9L); cs <- c(0L, 2L, 4L); sig <- c(.7, .5)
  bf <- vapply(1:2, function(c) sum(vapply(1:25, function(a) nd$w[a] * prod(vapply((cs[c] + 1):cs[c + 1],
    function(g) sum(vapply(1:25, function(b) nd$w[b] * prod(vapply((gs[g] + 1):gs[g + 1], function(i) {
      e <- exp(eta[i, ] + sig[1] * nd$S[a, ] + sig[2] * nd$S[b, ]); e[y[i] + 1] / sum(e) }, 1)), 1)), 1)), 1)), 1)
  o <- .Call(ns$C_item, eta, y, gs, cs, nd$S, nd$w, sig)
  expect_equal(o[[1]], log(bf), tolerance = 1e-12)
  f <- function(s) .Call(ns$C_item, eta, y, gs, cs, nd$S, nd$w, s)[[1]]; h <- 1e-5
  expect_equal(o[[3]][, 1], (f(sig + c(h, 0)) - f(sig - c(h, 0))) / (2 * h), tolerance = 1e-6)
  expect_equal(o[[3]][, 2], (f(sig + c(0, h)) - f(sig - c(0, h))) / (2 * h), tolerance = 1e-6)
  g <- vapply(2:3, function(k) sum((y == k - 1) - o[[2]][, k]), 1)
  num <- vapply(2:3, function(k) { e1 <- e2 <- eta; e1[, k] <- e1[, k] + h; e2[, k] <- e2[, k] - h
    (sum(.Call(ns$C_item, e1, y, gs, cs, nd$S, nd$w, sig)[[1]]) -
     sum(.Call(ns$C_item, e2, y, gs, cs, nd$S, nd$w, sig)[[1]])) / (2 * h) }, 1)
  expect_equal(g, num, tolerance = 1e-6)
})

test_that("nodes integrate a normal and shifts are contrasts", {
  g <- ns$gh(7); expect_equal(c(sum(g$w), sum(g$w * g$x^2), sum(g$w * g$x^4)), c(1, 1, 3))
  n <- ns$grid_nodes(4, 5)
  expect_equal(crossprod(n$S * sqrt(n$w)), diag(4) - .25)
})

test_that("concordance equals explicit pair counting", {
  set.seed(2); s <- cs_simulate(12, 18, n_blocks = 3, items_per_block = 4, sd_shared = .8)
  d <- with(s, cs_data(responses, key, class, booklet, ability)); o <- cs_concord(d)
  Y <- d$Y; th <- d$ability[, 1]; S <- M <- matrix(0, 2, 2)
  P <- lapply(seq_len(ncol(Y)), function(j) { i <- !is.na(Y[, j]); D <- length(d$alt[[j]])
    p <- matrix(NA, nrow(Y), D); X <- ns$basis(th[i], 2); p[i, ] <- ns$probs(X, ns$mnl(Y[i, j], X, D)); p })
  for (a in 2:nrow(Y)) for (b in 1:(a - 1)) { w <- 1 + (d$class[a] != d$class[b]); q <- 1 + (d$booklet[a] != d$booklet[b])
    for (j in which(!is.na(Y[a, ]) & !is.na(Y[b, ]))) { p <- P[[j]]
      S[w, q] <- S[w, q] + (Y[a, j] == Y[b, j]) - p[a, Y[b, j]] - p[b, Y[a, j]] + sum(p[a, ] * p[b, ])
      M[w, q] <- M[w, q] + 1 } }
  r <- S / M; e <- r[1, ] - r[2, ]
  expect_equal(o$table$estimate, c(e, e[1] - e[2]))
  expect_equal(unname(o$design$totals[c("same", "diff")]), M[1, ])
})

test_that("both estimators find copying in the demonstration data", {
  d <- demo(); m <- cs_model(d); cc <- cs_concord(d)
  expect_true(m$converged); expect_lt(m$components$p[2], .01); expect_lt(cc$table$p[3], .01)
  expect_equal(coef(m), coef(cs_model(d, quad = 9)), tolerance = .02)
  expect_output(print(m), "copying-consistent"); expect_output(print(cc), "clusters")
  expect_s3_class(logLik(m), "logLik")
})

test_that("results do not depend on row order or option labels", {
  s <- spiraldemo; a <- cs_concord(demo())$table; set.seed(3); i <- sample(nrow(s$responses))
  x <- matrix(LETTERS[s$responses], nrow(s$responses))[i, ]
  d <- cs_data(x, LETTERS[s$key], s$class[i], s$booklet[i], s$ability[i])
  expect_equal(cs_concord(d)$table, a, tolerance = 1e-6)
})

test_that("unidentified designs are refused", {
  s <- spiraldemo
  expect_error(with(s, cs_data(responses, key, class, rep(1, 1800), ability)), "two booklets")
  d <- with(s, cs_data(responses, key, paste(class, booklet), booklet, ability))
  expect_false(cs_design(d)$identified); expect_error(cs_model(d), "cannot be separated")
  expect_error(cs_concord(d), "cannot be separated")
})

test_that("input errors, plausible values, default ability and empty items", {
  s <- spiraldemo
  expect_error(cs_data(s$responses, s$key[-1], s$class, s$booklet), "one entry per item")
  expect_error(cs_data(s$responses, s$key, s$class, s$booklet, cluster = seq_along(s$class)), "one cluster")
  set.seed(5); pv <- s$ability + matrix(rnorm(3600, 0, .3), ncol = 2)
  r <- cs_concord(with(s, cs_data(responses, key, class, booklet, pv)))
  expect_equal(r$imputations, 2); expect_true(all(r$table$df < 59))
  x <- cbind(NA, s$responses); d <- cs_data(x, c(1, s$key), s$class, s$booklet)
  expect_equal(nrow(d$dropped), 1); expect_equal(ncol(d$Y), 36); expect_length(d$alt, 36)
  expect_match(d$ability_source, "number-correct")
})

test_that("power simulation runs on the observed design", {
  m <- cs_model(demo()); set.seed(6)
  p <- cs_power(m, copy_prev = c(0, .4), copy_share = .5, reps = 5)
  q <- cs_power(m, copy_prev = .4, copy_share = .5, reps = 2, test = "model")
  expect_equal(q$rejection, 1); expect_output(print(q), "model test")
  expect_equal(nrow(p), 2); expect_gt(p$rejection[2], .9); expect_gt(p$estimate[2], p$estimate[1])
})

test_that("working information equals a dense calculation", {
  set.seed(1); n <- 9; X <- cbind(1, rnorm(n), rnorm(n)); P <- matrix(rexp(3 * n), n); P <- P / rowSums(P)
  gs <- c(0L, 3L, 5L, 8L, 9L); cs <- c(0L, 2L, 4L); phi <- c(.4, .3)
  g <- rep(1:4, diff(gs)); cc <- c(1, 1, 2, 2)[g]; C <- diag(2) + 1
  W <- Z <- matrix(0, 2 * n, 2 * n); XX <- matrix(0, 2 * n, 6)
  for (i in 1:n) { a <- 2 * i - 1:0; w <- diag(P[i, 2:3]) - tcrossprod(P[i, 2:3])
    W[a, a] <- w + sum(phi) * w %*% C %*% w; XX[a, ] <- kronecker(diag(2), X[i, , drop = FALSE])
    for (k in 1:n) Z[a, 2 * k - 1:0] <- C * (phi[1] * (cc[i] == cc[k]) + phi[2] * (g[i] == g[k])) }
  expect_equal(.Call(ns$C_info, P, X, gs, cs, phi), t(XX) %*% solve(solve(W) + Z, XX))
})
