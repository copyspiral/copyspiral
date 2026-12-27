copy_step <- function(x, class, booklet, prev, share) {
  y <- x; J <- ncol(x); src <- rep(NA_integer_, nrow(x))
  if (prev > 0 && share > 0) for (i in split(seq_len(nrow(x)), class)) for (a in i)
    if (stats::runif(1) < prev) {
      o <- i[booklet[i] == booklet[a] & i != a]
      if (length(o)) {
        s <- o[sample.int(length(o), 1)]; src[a] <- s
        m <- stats::runif(J) < share & !is.na(x[a, ]) & !is.na(x[s, ])
        y[a, m] <- x[s, m]
      }
    }
  list(x = y, source = src)
}
draw <- function(P) 1L + as.integer(rowSums(stats::runif(nrow(P)) > t(apply(P, 1, cumsum))[, -ncol(P), drop = FALSE]))

cs_simulate <- function(n_class = 100, class_size = 30, n_blocks = 6, items_per_block = 8,
                        n_options = 4, sd_shared = .35, sd_position = 0, copy_prev = 0,
                        copy_share = 0, ability_error = .4, sd_class = .4,
                        shared_dist = c("normal", "sparse")) {
  shared_dist <- match.arg(shared_dist)
  if (n_blocks < 3) stop("'n_blocks' must be at least 3.")
  if (n_options < 3) stop("'n_options' must be at least 3.")
  if (any(c(copy_prev, copy_share) < 0 | c(copy_prev, copy_share) > 1))
    stop("'copy_prev' and 'copy_share' must lie between 0 and 1.")
  N <- n_class * class_size; J <- n_blocks * items_per_block; D <- n_options - 1
  class <- rep(seq_len(n_class), each = class_size)
  booklet <- (seq_len(N) - 1 + rep(sample.int(n_blocks, n_class, TRUE), each = class_size)) %% n_blocks + 1
  block <- rep(seq_len(n_blocks), each = items_per_block)
  theta <- stats::rnorm(n_class, 0, sd_class)[class] + stats::rnorm(N, 0, sqrt(1 - sd_class^2))
  a <- stats::runif(J, .8, 1.6); b <- stats::rnorm(J, 0, .8); x <- matrix(NA_integer_, N, J)
  key <- sample.int(n_options, J, TRUE)
  for (j in seq_len(J)) {
    second <- block[j] %% n_blocks + 1       # booklet b holds blocks b and b - 1
    i <- which(booklet == block[j] | booklet == second); n <- length(i)
    int <- stats::rnorm(D, 0, .6); sl <- stats::rnorm(D, 0, .3)
    U <- matrix(stats::rnorm(n_class * D, 0, sd_shared), n_class)
    if (shared_dist == "sparse")           # few classes hold a strong misconception
      U <- matrix(0, n_class, D) + outer(stats::rbinom(n_class, 1, .15) * sd_shared * sqrt(D / .15),
        rep(1, D)) * (col(U) == sample.int(D, n_class, TRUE))
    Q <- rbind(0, stats::rnorm(D, 0, sd_position))
    E <- rep(int, each = n) + outer(theta[i], sl) + U[class[i], , drop = FALSE] +
      Q[1 + (booklet[i] == second), , drop = FALSE]
    P <- exp(E); P <- P / rowSums(P)
    ok <- stats::runif(n) < stats::plogis(a[j] * (theta[i] - b[j]))
    x[i, j] <- ifelse(ok, key[j], setdiff(seq_len(n_options), key[j])[draw(P)])
  }
  cp <- copy_step(x, class, booklet, copy_prev, copy_share)
  dimnames(cp$x) <- list(NULL, sprintf("i%02d", seq_len(J)))
  list(responses = cp$x, key = key, class = class, booklet = booklet,
    ability = theta + stats::rnorm(N, 0, ability_error), theta = theta, source = cp$source)
}

## new data on the observed design, from a fitted model
sim_from <- function(model, sd_shared, prev, share, ability_error) {
  d <- model$data; N <- nrow(d$Y); J <- ncol(d$Y); th <- rowMeans(d$ability)
  x <- matrix(NA_integer_, N, J); cl <- as.integer(d$class)
  for (j in seq_len(J)) {
    i <- which(!is.na(d$right[, j])); D <- length(d$alt[[j]]); n <- length(i)
    pc <- stats::plogis(basis(th[i], 1) %*% model$pc[, j])
    B <- basis(th[i], model$degree); b <- model$beta[[j]]
    if (model$booklet_effects) {           # average booklet effect: position is a nuisance
      w <- colMeans(model$set[[j]]$X)[-seq_len(model$degree + 1)]
      if (length(w)) { b1 <- b[seq_len(model$degree + 1), , drop = FALSE]
        b1[1, ] <- b1[1, ] + w %*% b[-seq_len(model$degree + 1), , drop = FALSE]; b <- b1 }
    }
    E <- cbind(0, B %*% b) + matrix(stats::rnorm(nlevels(d$class) * D, 0, sd_shared), ncol = D)[cl[i], , drop = FALSE]
    E <- exp(E - apply(E, 1, max)); P <- E / rowSums(E)
    x[i, j] <- ifelse(stats::runif(n) < pc, 0L, draw(P))
  }
  x <- copy_step(x, cl, as.integer(d$booklet), prev, share)$x
  d$right <- x == 0L; d$Y <- x; d$Y[x %in% 0L] <- NA_integer_
  d$ability <- matrix(th + stats::rnorm(N, 0, ability_error)); d
}

cs_power <- function(model, copy_prev = c(0, .05, .10), copy_share = .20, reps = 200,
                     alpha = .05, sd_shared = NULL, ability_error = 0, test = c("concord", "model")) {
  if (!inherits(model, "cs_model")) stop("'model' must come from cs_model().")
  test <- match.arg(test)
  if (is.null(sd_shared)) sd_shared <- model$components$sd[1]
  d <- model$data; th <- rowMeans(d$ability)
  model$pc <- vapply(seq_len(ncol(d$Y)), function(j) {
    i <- !is.na(d$right[, j]); y <- d$right[i, j]
    stats::coef(suppressWarnings(stats::glm.fit(basis(th[i], 1), y, family = stats::binomial())))
  }, numeric(2))
  g <- expand.grid(copy_prev = copy_prev, copy_share = copy_share)
  out <- lapply(seq_len(nrow(g)), function(k) {
    r <- replicate(reps, {
      s <- sim_from(model, sd_shared, g$copy_prev[k], g$copy_share[k], ability_error)
      if (test == "concord") { z <- cs_concord(s, degree = model$degree)$table[3, ]; c(z$estimate, z$p) }
      else { z <- cs_model(s, degree = model$degree, quad = model$quad,
        booklet_effects = model$booklet_effects, adjust = model$adjust)$components[2, ]; c(z$variance, z$p) }
    })
    data.frame(g[k, ], estimate = mean(r[1, ]), sd = stats::sd(r[1, ]),
      rejection = mean(r[2, ] < alpha), mc_se = sqrt(mean(r[2, ] < alpha) * mean(r[2, ] >= alpha) / reps))
  })
  structure(do.call(rbind, out), row.names = seq_len(nrow(g)), class = c("cs_power", "data.frame"),
    test = test, alpha = alpha, reps = reps)
}
print.cs_power <- function(x, digits = 3, ...) {
  cat(sprintf("Simulated rejection rates (%s test, alpha = %.3g, %d replications)\n",
    attr(x, "test"), attr(x, "alpha"), attr(x, "reps")))
  print(format(as.data.frame(unclass(x)), digits = digits), row.names = FALSE); invisible(x)
}
