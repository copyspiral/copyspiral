gh <- function(q) {            # Gauss-Hermite nodes for N(0,1), Golub-Welsch
  if (q == 1) return(list(x = 0, w = 1))
  A <- matrix(0, q, q); i <- seq_len(q - 1)
  A[cbind(i, i + 1)] <- A[cbind(i + 1, i)] <- sqrt(i)
  e <- eigen(A, symmetric = TRUE)
  list(x = e$values, w = e$vectors[1, ]^2)
}

## nodes for D independent N(0,1) shifts, reduced to their D-1 contrasts
grid_nodes <- function(D, q) {
  g <- gh(q); d <- D - 1
  Z <- as.matrix(expand.grid(rep(list(g$x), d)))
  w <- apply(as.matrix(expand.grid(rep(list(g$w), d))), 1, prod)
  H <- stats::contr.helmert(D); H <- H %*% diag(1 / sqrt(colSums(H^2)), d)
  list(S = unname(Z %*% t(H)), w = w)
}

basis <- function(theta, degree) outer(theta, 0:degree, "^")

## ridge-stabilised multinomial logit for the distractors, Newton-Raphson
mnl <- function(y, X, D, ridge = .05, b = NULL) {
  p <- ncol(X); q <- D - 1
  if (is.null(b)) b <- matrix(0, p, q)
  Yi <- outer(y, 2:D, "==") * 1
  obj <- function(b) { e <- cbind(0, X %*% b); m <- apply(e, 1, max)
    sum(e[cbind(seq_along(y), y)] - m - log(rowSums(exp(e - m)))) - ridge / 2 * sum(b^2) }
  f <- obj(b)
  for (it in 1:50) {
    P <- probs(X, b)[, -1, drop = FALSE]
    g <- as.vector(crossprod(X, Yi - P)) - ridge * as.vector(b)
    H <- matrix(0, p * q, p * q)
    for (r in 1:q) for (s in 1:q)
      H[(r - 1) * p + 1:p, (s - 1) * p + 1:p] <- crossprod(X, X * (P[, r] * ((r == s) - P[, s])))
    step <- matrix(solve(H + diag(ridge, p * q), g), p, q); h <- 1
    repeat { f1 <- obj(b + h * step); if (f1 >= f - 1e-10 || h < 1e-6) break; h <- h / 2 }
    b <- b + h * step
    if (f1 - f < 1e-9) break
    f <- f1
  }
  b
}
probs <- function(X, b) { e <- cbind(0, X %*% b); e <- exp(e - apply(e, 1, max)); e / rowSums(e) }

item_setup <- function(data, theta, degree, booklet_effects) {
  cl <- as.integer(data$class); bk <- as.integer(data$booklet)
  B <- basis(theta, degree)
  lapply(seq_len(ncol(data$Y)), function(j) {
    i <- which(!is.na(data$Y[, j])); i <- i[order(cl[i], bk[i])]
    n <- length(i); X <- B[i, , drop = FALSE]
    if (booklet_effects) {
      f <- factor(bk[i])
      if (nlevels(f) > 1) X <- cbind(X, stats::model.matrix(~f)[, -1, drop = FALSE])
    }
    new_c <- c(TRUE, cl[i][-1] != cl[i][-n]); new_g <- new_c | c(TRUE, bk[i][-1] != bk[i][-n])
    gs <- which(new_g); cs <- match(which(new_c), gs)
    list(i = i, y = data$Y[i, j], X = unname(X), D = length(data$alt[[j]]),
      gs = as.integer(c(gs - 1, n)), cs = as.integer(c(cs - 1, length(gs))),
      cell = rep(seq_along(cs), diff(c(which(new_c), n + 1))), cell_class = cl[i][new_c])
  })
}

item_eval <- function(s, b, sig, nodes)
  .Call(C_item, cbind(0, s$X %*% b), s$y - 1L, s$gs, s$cs, nodes$S, nodes$w, sig)

## Cox-Reid adjustment, -1/2 log|I(beta_j; phi)| summed over items, and its gradient.
## I() refers to population-averaged coefficients, which are close to orthogonal to phi.
adj_term <- function(set, phi, ridge) {
  one <- function(ph) -.5 * sum(vapply(set, function(s) {
    I <- .Call(C_info, s$P0, s$X, s$gs, s$cs, ph)
    as.numeric(determinant((I + t(I)) / 2 + diag(ridge, nrow(I)))$modulus)
  }, 1))
  h <- 1e-5; v <- one(phi)
  list(value = v, grad = (c(one(phi + c(h, 0)), one(phi + c(0, h))) - v) / h)
}

## all items: penalised log-likelihood and BHHH pieces for (beta_j, phi_u, phi_v)
eval_all <- function(set, beta, phi, nodes, ridge, adjust, need = TRUE) {
  sig <- sqrt(phi); ll <- 0; pen <- 0
  A <- matrix(0, 2, 2); g <- c(0, 0); pr <- vector("list", length(set)); sc <- cls <- pr
  for (j in seq_along(set)) {
    s <- set[[j]]; o <- item_eval(s, beta[[j]], sig, nodes[[s$D]])
    ll <- ll + sum(o[[1]]); pen <- pen + ridge / 2 * sum(beta[[j]]^2)
    if (need) {
      q <- s$D - 1; p <- ncol(s$X)
      E <- outer(s$y, seq_len(s$D), "==") - o[[2]]
      Z <- do.call(cbind, lapply(seq_len(q), function(k) s$X * E[, k + 1]))
      U <- rowsum(Z, s$cell, reorder = TRUE)
      V <- o[[3]]
      V[, 1] <- if (sig[1] > 0) V[, 1] / (2 * sig[1]) else 0
      V[, 2] <- if (sig[2] > 0) V[, 2] / (2 * sig[2]) else 0
      Ibb <- crossprod(U) + diag(ridge, p * q)
      gb <- colSums(U) - ridge * as.vector(beta[[j]])
      Ibv <- crossprod(U, V)
      K <- solve(Ibb, cbind(gb, Ibv))
      A <- A + crossprod(V) - crossprod(Ibv, K[, 2:3])
      g <- g + colSums(V) - as.vector(crossprod(Ibv, K[, 1]))
      pr[[j]] <- K
      ## efficient (profiled) variance scores, for cluster-robust inference
      sc[[j]] <- V - U %*% K[, 2:3]; cls[[j]] <- s$cell_class
    }
  }
  ad <- if (adjust) adj_term(set, phi, ridge) else list(value = 0, grad = c(0, 0))
  list(ll = ll, obj = ll - pen + ad$value, A = A, g = g + ad$grad, pr = pr, sc = sc, cls = cls)
}

fit_core <- function(set, nodes, free, phi, beta, ridge, adjust, tol, maxit) {
  eps <- 1e-8; phi[!free] <- 0; phi[free] <- pmax(phi[free], eps)
  e <- eval_all(set, beta, phi, nodes, ridge, adjust); conv <- FALSE
  for (it in seq_len(maxit)) {
    act <- free & !(phi <= eps * 1.01 & e$g <= 0)
    d <- c(0, 0)
    if (any(act)) d[act] <- solve(e$A[act, act, drop = FALSE], e$g[act])
    h <- 1; ok <- FALSE
    while (h > 1e-5) {
      ph <- ifelse(free, pmax(phi + h * d, eps), 0)
      dd <- (ph - phi)
      b1 <- lapply(seq_along(set), function(j)
        beta[[j]] + matrix(h * e$pr[[j]][, 1] - e$pr[[j]][, 2:3] %*% dd, nrow(beta[[j]])))
      n <- eval_all(set, b1, ph, nodes, ridge, adjust)
      if (is.finite(n$obj) && n$obj >= e$obj - 1e-9) { ok <- TRUE; break }
      h <- h / 2
    }
    if (!ok) { conv <- max(abs(d)) < 1e-3; break }
    gain <- n$obj - e$obj; beta <- b1; phi <- ph; e <- n
    if (gain < tol) { conv <- TRUE; break }
  }
  phi[free & phi <= eps * 1.01] <- 0
  list(phi = phi, beta = beta, ll = e$ll, obj = e$obj, e = e, iter = it, converged = conv)
}

cs_model <- function(data, degree = 2, booklet_effects = TRUE, quad = 5,
                     adjust = TRUE, ridge = .05, tol = 1e-4, maxit = 100) {
  chk(data); des <- cs_design(data)
  if (!des$identified) stop(paste(des$messages, collapse = " "))
  if (quad < 3) stop("'quad' must be at least 3.")
  theta <- rowMeans(data$ability)
  set <- item_setup(data, theta, degree, booklet_effects)
  Ds <- sort(unique(vapply(set, `[[`, 1L, "D")))
  nodes <- vector("list", max(Ds)); for (D in Ds) nodes[[D]] <- grid_nodes(D, quad)
  b0 <- lapply(set, function(s) mnl(s$y, s$X, s$D, ridge))
  set <- Map(function(s, b) { s$P0 <- probs(s$X, b); s }, set, b0)
  m1 <- fit_core(set, nodes, c(TRUE, FALSE), c(.1, 0), b0, ridge, adjust, tol, maxit)
  ## the booklet component is zero if its score at the boundary is not positive
  e0 <- eval_all(set, m1$beta, c(m1$phi[1], 1e-8), nodes, ridge, adjust)
  if (e0$g[2] <= 0) { m2 <- m1; m2$iter <- 0L } else {
    m2 <- fit_core(set, nodes, c(TRUE, TRUE), c(max(m1$phi[1], .01), .03), m1$beta, ridge, adjust, tol, maxit)
    if (m2$obj < m1$obj) { conv <- m2$converged; m2 <- m1; m2$converged <- conv }
  }
  m0 <- eval_all(set, b0, c(0, 0), nodes, ridge, adjust, need = FALSE)
  phi <- m2$phi; se <- c(NA_real_, NA_real_); a <- phi > 0
  if (any(a)) {
    S <- do.call(rbind, m2$e$sc)[, a, drop = FALSE]
    cu <- as.integer(data$cluster)[match(unlist(m2$e$cls), as.integer(data$class))]
    G <- rowsum(S, cu); n <- nrow(G); Ai <- solve(m2$e$A[a, a, drop = FALSE])
    se[a] <- sqrt(diag(Ai %*% (crossprod(G) * n / (n - 1)) %*% Ai))
  }
  LR <- max(0, 2 * (m2$obj - m1$obj)); LRu <- max(0, 2 * (m1$obj - m0$obj))
  bp <- function(x) if (x <= 0) 1 else .5 * stats::pchisq(x, 1, lower.tail = FALSE)
  structure(list(
    components = data.frame(component = c("shared", "booklet"), variance = phi, se = se,
      sd = sqrt(phi), LR = c(LRu, LR), p = c(bp(LRu), bp(LR))),
    logLik = c(none = m0$ll, shared = m1$ll, both = m2$ll),
    objective = c(none = m0$obj, shared = m1$obj, both = m2$obj), adjust = adjust,
    beta = m2$beta, converged = m1$converged && m2$converged,
    iterations = c(m1$iter, m2$iter), quad = quad, degree = degree, ridge = ridge,
    booklet_effects = booklet_effects, data = data, set = set, nodes = nodes),
    class = "cs_model")
}

print.cs_model <- function(x, digits = 3, ...) {
  cat("Two-component distractor model (marginal maximum likelihood",
    if (x$adjust) ", Cox-Reid adjusted", ")\n", sep = "")
  y <- x$components
  y$component <- c("shared (class)", "copying-consistent (class x booklet)")
  y$p <- format.pval(y$p, digits = 3, eps = .001)
  print(format(y, digits = digits), row.names = FALSE)
  cat("p: boundary likelihood-ratio tests (50:50 mixture of chi-square 0 and 1)\n")
  if (!x$converged) cat("! estimation did not converge\n")
  invisible(x)
}
logLik.cs_model <- function(object, ...) {
  k <- sum(vapply(object$beta, length, 1L)) + 2L
  structure(object$logLik[["both"]], df = k, nobs = sum(!is.na(object$data$Y)), class = "logLik")
}
coef.cs_model <- function(object, ...)
  stats::setNames(object$components$variance, object$components$component)
