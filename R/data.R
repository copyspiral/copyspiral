cs_data <- function(responses, key, class, booklet, ability = NULL,
                    cluster = class, min_count = 5, linked_only = TRUE) {
  x <- as.matrix(responses)
  storage.mode(x) <- "character"
  N <- nrow(x); J <- ncol(x)
  if (is.null(colnames(x))) colnames(x) <- paste0("item", seq_len(J))
  key <- as.character(key)
  if (length(key) != J) stop("'key' must have one entry per item.")
  if (length(class) != N || length(booklet) != N || length(cluster) != N)
    stop("'class', 'booklet' and 'cluster' must have one entry per examinee.")
  if (anyNA(class) || anyNA(booklet) || anyNA(cluster))
    stop("'class', 'booklet' and 'cluster' cannot contain missing values.")
  if (any(tapply(as.character(cluster), as.character(class),
                 function(v) length(unique(v))) > 1))
    stop("Each class must belong to exactly one cluster.")
  cl <- factor(class); bk <- factor(booklet); cu <- factor(cluster)
  if (is.null(ability)) {
    ok <- t(t(x) == key)
    sc <- (rowSums(ok, na.rm = TRUE) + .5) / (rowSums(!is.na(x)) + 1)
    sc <- stats::qlogis(sc)
    ab <- matrix(stats::ave(sc, bk, FUN = function(v)
      if (length(v) > 1 && stats::sd(v) > 0) (v - mean(v)) / stats::sd(v) else 0 * v))
    ab_source <- "booklet-standardized logit number-correct score"
  } else {
    ab <- as.matrix(ability)
    if (nrow(ab) != N || !is.numeric(ab) || anyNA(ab))
      stop("'ability' must be a complete numeric vector or matrix with one row per examinee.")
    ab <- (ab - mean(ab)) / stats::sd(as.vector(ab))
    ab_source <- if (ncol(ab) > 1) paste(ncol(ab), "plausible values") else "supplied"
  }
  dimnames(ab) <- NULL
  Y <- matrix(NA_integer_, N, J, dimnames = list(NULL, colnames(x)))
  alt <- vector("list", J); linked <- logical(J); why <- character(J)
  right <- t(t(x) == key)
  nb <- table(bk)
  for (j in seq_len(J)) {
    w <- !is.na(x[, j]) & !right[, j]
    tb <- table(x[w, j]); a <- as.character(names(tb)[tb >= min_count])
    alt[[j]] <- a
    Y[w, j] <- match(x[w, j], a)
    admin <- table(bk[!is.na(x[, j])]) / nb
    linked[j] <- sum(admin > .05) >= 2
    why[j] <- if (length(a) < 2) "fewer than two usable distractors" else
      if (!linked[j]) "administered in one booklet only" else ""
  }
  keep <- vapply(alt, length, 1L) >= 2 & (linked | !linked_only)
  if (!any(keep)) stop("No usable item: an item needs two distractors and at least two booklets.")
  structure(list(Y = Y[, keep, drop = FALSE], right = right[, keep, drop = FALSE],
    alt = alt[keep], key = key[keep], class = cl, booklet = bk, cluster = cu,
    ability = ab, ability_source = ab_source,
    items = colnames(x)[keep], linked = linked[keep],
    dropped = data.frame(item = colnames(x)[!keep], reason = why[!keep])),
    class = "cs_data")
}

print.cs_data <- function(x, ...) {
  cat("copyspiral data\n")
  cat(sprintf("  %d examinees, %d classes, %d booklets, %d items used (%d dropped)\n",
    nrow(x$Y), nlevels(x$class), nlevels(x$booklet), ncol(x$Y), nrow(x$dropped)))
  cat(sprintf("  %d incorrect responses; ability: %s\n", sum(!is.na(x$Y)), x$ability_source))
  invisible(x)
}

chk <- function(data) if (!inherits(data, "cs_data")) stop("'data' must come from cs_data().")

## counts of jointly incorrect item responses for within-class pairs
cs_design <- function(data) {
  chk(data)
  W <- !is.na(data$Y); ix <- split(seq_len(nrow(W)), data$class)
  cnt <- t(vapply(ix, function(i) {
    M <- tcrossprod(W[i, , drop = FALSE] * 1)
    s <- outer(as.integer(data$booklet)[i], as.integer(data$booklet)[i], "==")
    u <- upper.tri(M)
    c(n = length(i), same = sum(M[u & s]), diff = sum(M[u & !s]))
  }, numeric(3)))
  bi <- vapply(seq_len(ncol(W)), function(j)
    sum(table(data$booklet[W[, j] | data$right[, j] %in% TRUE]) > 0), 1)
  tot <- colSums(cnt)
  ## concentration of same-booklet information (Kish effective number of classes)
  eff <- if (tot["same"] > 0) sum(cnt[, "same"])^2 / sum(cnt[, "same"]^2) else 0
  ident <- tot["same"] > 0 && tot["diff"] > 0
  res <- list(per_class = data.frame(class = rownames(cnt), cnt, row.names = NULL),
    totals = tot, booklets_per_item = stats::setNames(bi, data$items),
    informative = sum(cnt[, "same"] > 0 & cnt[, "diff"] > 0), effective = eff,
    identified = unname(ident), dropped = data$dropped)
  res$messages <- c(
    if (tot["diff"] == 0) "Classmates never share an item across booklets: shared instruction and copying cannot be separated.",
    if (tot["same"] == 0) "No classmates share a booklet: the copying-consistent component cannot be estimated.",
    if (ident && eff < 20) "Fewer than 20 effective classes: cluster-robust inference is unreliable.")
  structure(res, class = "cs_design")
}

print.cs_design <- function(x, ...) {
  cat("Booklet design check\n")
  cat(sprintf("  jointly incorrect responses within class: %s same-booklet, %s different-booklet\n",
    format(x$totals[["same"]], big.mark = ","), format(x$totals[["diff"]], big.mark = ",")))
  cat(sprintf("  informative classes: %d (effective: %.1f)\n", x$informative, x$effective))
  cat(sprintf("  booklets per item: %d to %d\n", min(x$booklets_per_item), max(x$booklets_per_item)))
  cat("  components separable:", if (x$identified) "yes" else "NO", "\n")
  for (m in x$messages) cat("  !", m, "\n")
  invisible(x)
}
