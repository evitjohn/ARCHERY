# =====================================================================
# ARCHERY benchmark on simulated cohorts.
#
# Arms
#   revolver  : old pipeline (transfer learning + order distance + dynamic tree cut)
#   archery   : PL mixture on tree-derived partial orders, ties broken uniformly
#   archery_r : same, co-clonal ties broken by the fitted G=1 consensus (the resolver)
#   oracle    : same, ties broken by the TRUE population order (upper bound)
#
# Metrics
#   dBIC      : BIC(1) - BIC(2); the test statistic for "more than one group"
#   detect    : dBIC above the sep = 0 95th percentile for that (arm, n)
#   ARI       : agreement of G = 2 labels with the true group
#   tau       : Kendall tau of fitted G=1 ranks vs the true population ranks
#   tree_acc  : fraction of true ancestor-descendant event pairs recovered
#   k / ARI_k : clusters found and their ARI (revolver arm)
#
# Usage: Rscript bench.R <reps> <outfile> [arms] [ns] [seps]
# =====================================================================
suppressPackageStartupMessages({ library(archery); library(dynamicTreeCut) })
ns_pkg <- asNamespace("archery")
source("sim.R")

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

fit_arm <- function(dl, arm, seed) {
  set.seed(seed)
  A <- dl$alphabet; K <- length(A); idx <- stats::setNames(seq_len(K), A)
  true_rank <- stats::setNames(dl$truth$EM$rank, dl$truth$EM$event)[A]
  if (arm == "revolver") {
    rows <- lapply(names(dl$patients), function(p) {
      pt <- dl$patients[[p]]; M <- pt$ccf
      ccf_str <- function(cl) paste0(colnames(M), ":", sprintf("%.6f", M[cl, ]), collapse = ";")
      anchors <- data.frame(patientID = p, variantID = paste0("cluster_", rownames(M)), cluster = rownames(M),
                            is.driver = FALSE, CCF = vapply(rownames(M), ccf_str, ""))
      ev <- pt$events[pt$events$in_alphabet, ]
      ev <- ev[order(ev$event, ev$depth_default), ]; ev <- ev[!duplicated(ev[, c("event", "clone")]), ]
      rbind(anchors, if (nrow(ev)) data.frame(patientID = p, variantID = ev$event, cluster = ev$clone,
                                              is.driver = TRUE, CCF = vapply(ev$clone, ccf_str, "")) else NULL) })
    md <- do.call(rbind, rows); rownames(md) <- NULL
    co <- suppressWarnings(archery_cohort(md, root_rule = stats::setNames(sapply(dl$patients, `[[`, "root"), names(dl$patients))))
    tobj <- lapply(dl$patients, function(pt) {
      tl <- lapply(pt$trees, function(v) v[v != "*"])
      list(root = pt$root, all_trees = tl, all_scores = pt$tree_w, n_trees = length(tl), n_nonzero = length(tl)) })
    init <- lapply(tobj, function(t) t$all_trees[[1]])
    fit <- archery_revolver_fit(co, tobj, A, init, verbose = FALSE)
    tr <- list(cohort = co, trees = tobj, event_alphabet = A, fit = fit)
    d1 <- archery_order_distance(tr)
    cl <- archery_cluster(d1, seed = seed, n_resample = 50)
    lab <- cl$labels[names(dl$patients)]; ok <- lab > 0
    tl_trees <- lapply(fit$trees, function(v) c(v, stats::setNames("*", setdiff(unlist(lapply(dl$patients, `[[`, "root"))[1], names(v)))))
    tl_trees <- lapply(names(dl$patients), function(nm) { v <- fit$trees[[nm]]; c(v, stats::setNames("*", dl$patients[[nm]]$root)) })
    names(tl_trees) <- names(dl$patients)
    return(data.frame(k = length(cl$sizes), ARI_k = if (sum(ok) > 2) ari(lab[ok], dl$truth$group[ok]) else NA,
                      dBIC = NA, ARI = NA, tau = NA, tree_acc = tree_accuracy(dl),
                      tree_acc_tl = tree_accuracy(dl, tl_trees)))
  }
  # --- mixture arms
  pref <- NULL
  if (arm == "oracle") pref <- stats::setNames(1 / true_rank^1.5, A)
  if (arm == "archery_r") {
    o0 <- draw_orderings(dl, idx)
    o0 <- o0[lengths(o0) >= 2]
    a0 <- ns_pkg$pl_fit(o0, K)$alpha; names(a0) <- A
    pref <- a0
  }
  ords <- draw_orderings(dl, idx, pref); ords <- ords[lengths(ords) >= 2]
  f1 <- ns_pkg$plmix_fit(ords, K, 1, restarts = 3, iters = 40, seed = seed, inner = 15)
  f2 <- ns_pkg$plmix_fit(ords, K, 2, restarts = 4, iters = 40, seed = seed + 1, inner = 15)
  alpha <- f1$alpha[[1]]; names(alpha) <- A
  data.frame(k = NA, ARI_k = NA, dBIC = f1$BIC - f2$BIC,
             ARI = ari(f2$assign, dl$truth$group[names(ords)]),
             tau = cor(rank(-alpha), true_rank, method = "kendall"),
             tree_acc = tree_accuracy(dl), tree_acc_tl = NA)
}

# ---- driver -----------------------------------------------------------
args <- commandArgs(TRUE)
REPS <- if (length(args) >= 1) as.integer(args[1]) else 10
OUT  <- if (length(args) >= 2) args[2] else "bench.rds"
ARMS <- if (length(args) >= 3) strsplit(args[3], ",")[[1]] else c("revolver", "archery", "archery_r", "oracle")
NS   <- if (length(args) >= 4) as.integer(strsplit(args[4], ",")[[1]]) else c(54, 100, 200)
SEPS <- if (length(args) >= 5) as.numeric(strsplit(args[5], ",")[[1]]) else c(0, 2, 4, 6)

res <- list(); t0 <- Sys.time()
for (n in NS) for (sep in SEPS) for (r in seq_len(REPS)) {
  seed <- 1000 * n + 100 * sep + r
  dl <- sim_cohort(n = n, G = if (sep == 0) 1 else 2, sep = sep, seed = seed)
  for (arm in ARMS) {
    out <- tryCatch(fit_arm(dl, arm, seed), error = function(e) { message("  fail ", arm, " n", n, " sep", sep, " r", r, ": ", conditionMessage(e)); NULL })
    if (is.null(out)) next
    res[[length(res) + 1]] <- cbind(data.frame(arm = arm, n = n, sep = sep, rep = r), out)
  }
  cat(sprintf("n=%d sep=%s rep=%d done (%.0f min elapsed)\n", n, format(sep), r, as.numeric(difftime(Sys.time(), t0, units = "mins")))); flush.console()
  saveRDS(do.call(rbind, res), OUT)
}
R <- do.call(rbind, res); saveRDS(R, OUT)

# ---- scoring ----------------------------------------------------------
cat("\n==== results ====\n")
mix <- R[R$arm != "revolver", ]
thr <- tapply(mix$dBIC[mix$sep == 0], list(mix$arm[mix$sep == 0], mix$n[mix$sep == 0]), quantile, 0.95)
summ <- do.call(rbind, lapply(split(mix, list(mix$arm, mix$n, mix$sep), drop = TRUE), function(d) {
  t <- thr[as.character(d$arm[1]), as.character(d$n[1])]
  data.frame(arm = d$arm[1], n = d$n[1], sep = d$sep[1], reps = nrow(d),
             detect = mean(d$dBIC > t, na.rm = TRUE), dBIC = mean(d$dBIC, na.rm = TRUE),
             ARI = mean(d$ARI, na.rm = TRUE), tau = mean(d$tau, na.rm = TRUE),
             tree_acc = mean(d$tree_acc, na.rm = TRUE)) }))
print(summ[order(summ$n, summ$sep, summ$arm), ], digits = 2, row.names = FALSE)
rev <- R[R$arm == "revolver", ]
if (nrow(rev)) { cat("\nREVOLVER arm (clusters found, ARI vs truth):\n")
  print(do.call(rbind, lapply(split(rev, list(rev$n, rev$sep), drop = TRUE), function(d)
    data.frame(n = d$n[1], sep = d$sep[1], reps = nrow(d), k_median = median(d$k), k_range = paste(range(d$k), collapse = "-"),
               ARI = round(mean(d$ARI_k, na.rm = TRUE), 3),
               tree_top = round(mean(d$tree_acc, na.rm = TRUE), 3),
               tree_after_TL = round(mean(d$tree_acc_tl, na.rm = TRUE), 3)))), row.names = FALSE) }
