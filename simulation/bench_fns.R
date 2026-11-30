ancf <- function(tr, c) { o <- character(0); while (tr[[c]] != "*") { c <- tr[[c]]; o <- c(o, c) }; o }

# earliest clone(s) carrying each event under one tree
earliest <- function(ev, tree) {
  ev <- ev[ev$in_alphabet & ev$clone %in% names(tree), ]
  lapply(split(ev$clone, ev$event), function(cls) {
    cls <- unique(cls); cls[vapply(cls, function(c) !any(ancf(tree, c) %in% cls), TRUE)] })
}
# strict precedence matrix among this patient's events
constraints <- function(ec, tree) {
  evs <- names(ec); n <- length(evs)
  cl <- vapply(ec, function(x) if (length(x) == 1) x else x[sample(length(x), 1)], "")
  anc <- lapply(cl, function(c) ancf(tree, c))
  prec <- matrix(FALSE, n, n, dimnames = list(evs, evs))
  for (i in seq_len(n)) for (j in seq_len(n)) if (i != j && cl[i] %in% anc[[j]]) prec[i, j] <- TRUE
  prec
}
# random linear extension; `pref` gives sampling weights among available events
linext <- function(prec, pref = NULL) {
  n <- nrow(prec); if (n == 0) return(character(0))
  placed <- rep(FALSE, n); out <- integer(0); nm <- rownames(prec)
  for (k in seq_len(n)) {
    avail <- which(!placed & colSums(prec[!placed, , drop = FALSE]) == 0)
    if (!length(avail)) avail <- which(!placed)
    pick <- if (length(avail) == 1) avail else {
      w <- if (is.null(pref)) rep(1, length(avail)) else pmax(pref[nm[avail]], 1e-9)
      avail[sample(length(avail), 1, prob = w)] }
    out <- c(out, pick); placed[pick] <- TRUE
  }
  nm[out]
}
draw_orderings <- function(dl, idx, pref = NULL) {
  lapply(dl$patients, function(pt) {
    tr <- pt$trees[[if (length(pt$trees) == 1) 1 else sample(length(pt$trees), 1, prob = pt$tree_w)]]
    ec <- earliest(pt$events, tr)
    if (length(ec) < 2) return(integer(0))
    unname(idx[linext(constraints(ec, tr), pref)]) })
}
ari <- function(a, b) {
  t <- table(a, b); n <- sum(t)
  a1 <- sum(choose(rowSums(t), 2)); b1 <- sum(choose(colSums(t), 2)); ab <- sum(choose(t, 2))
  e <- a1 * b1 / choose(n, 2); (ab - e) / ((a1 + b1) / 2 - e)
}
# fraction of true ancestor-descendant event pairs that the inferred edges recover
tree_accuracy <- function(dl, chosen = NULL) {
  num <- 0; den <- 0
  for (nm in names(dl$patients)) {
    pt <- dl$patients[[nm]]
    tt <- pt$truth$tree; ev <- pt$events[pt$events$in_alphabet, ]
    cl <- tapply(ev$clone, ev$event, function(x) x[1]); evs <- names(cl)
    if (length(evs) < 2) next
    best <- if (is.null(chosen)) pt$trees[[which.max(pt$tree_w)]] else chosen[[nm]]
    for (i in seq_along(evs)) for (j in seq_along(evs)) if (i != j) {
      a <- cl[[i]]; b <- cl[[j]]
      if (!(a %in% names(tt)) || !(b %in% names(tt))) next
      true_rel <- a %in% ancf(tt, b)
      if (!true_rel) next
      den <- den + 1
      if (a %in% names(best) && b %in% names(best) && a %in% ancf(best, b)) num <- num + 1
    }
  }
  if (den == 0) NA else num / den
}

