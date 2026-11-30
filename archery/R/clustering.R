#' @keywords internal
.full_order_relation <- function(pt, tree, event_alphabet, pl_resolver = NULL) {
  ebc <- .ebc_for_alphabet(pt, event_alphabet); ebc <- ebc[lengths(ebc) > 0]
  if (!length(ebc)) return(list(events = character(0), precedes = matrix(logical(0), 0, 0)))
  clusters_with_events <- names(ebc); root <- pt$root
  anc_of <- function(c) {
    if (c == root) return(character(0))
    chain <- c(); cur <- c
    while (cur != root) { cur <- tree[cur]; if (is.na(cur)) break; chain <- c(chain, cur) }
    chain
  }
  anc_cache <- stats::setNames(lapply(clusters_with_events, anc_of), clusters_with_events)
  all_events <- unique(unlist(ebc))
  P <- matrix(FALSE, length(all_events), length(all_events), dimnames = list(all_events, all_events))
  for (cy in clusters_with_events) {
    ys <- ebc[[cy]]
    for (cx in anc_cache[[cy]]) { xs <- ebc[[cx]]; if (length(xs)) P[xs, ys] <- TRUE }
  }
  diag(P) <- FALSE   # an event can never precede itself (can arise from stacked/
                      # repeated CN events on ancestor + descendant clusters)
  if (!is.null(pl_resolver)) {
    for (cy in clusters_with_events) {
      ev <- ebc[[cy]]; if (length(ev) < 2) next
      resolved <- pl_resolver(ev)
      if (is.null(resolved)) next
      for (i in seq_len(nrow(resolved))) {
        if (!P[resolved$x[i], resolved$y[i]] && !P[resolved$y[i], resolved$x[i]]) {
          P[resolved$x[i], resolved$y[i]] <- TRUE
        }
      }
    }
  }
  list(events = all_events, precedes = P)
}

#' @keywords internal
.order_distance_pair <- function(ri, rj) {
  shared <- intersect(ri$events, rj$events)
  if (length(shared) < 2) return(c(dist = NA, n_comparable = 0))
  concord <- 0L; discord <- 0L
  for (a in seq_along(shared)) for (b in seq_along(shared)) {
    if (a >= b) next
    x <- shared[a]; y <- shared[b]
    i_dir <- if (ri$precedes[x, y]) "xy" else if (ri$precedes[y, x]) "yx" else "tie"
    j_dir <- if (rj$precedes[x, y]) "xy" else if (rj$precedes[y, x]) "yx" else "tie"
    if (i_dir == "tie" || j_dir == "tie") next
    if (i_dir == j_dir) concord <- concord + 1L else discord <- discord + 1L
  }
  n_comp <- concord + discord
  c(dist = if (n_comp == 0) NA else discord / n_comp, n_comparable = n_comp)
}

#' Order-concordance distance between all patient pairs
#'
#' Distance is restricted to each pair's *shared* recurrent events -- not
#' driven by how many events a patient happens to have (an earlier,
#' simpler Jaccard-based distance was, and was discarded for exactly that
#' reason: patients with more events looked artificially different from
#' patients with fewer, regardless of actual trajectory pattern).
#' Empirical-Bayes shrinkage pulls low-evidence pairs toward the cohort's
#' overall discordance rate, so a pair with only 1-2 comparable events
#' doesn't get an extreme, noisy distance.
#'
#' @param trajectories An `archery_trajectories` object.
#' @param pl_resolver Optional resolver from `archery_pl_resolver()`, to
#'   resolve co-clonal ties using a Stage 1 ordering. Omit to skip
#'   expansion.
#' @param k_shrink Shrinkage pseudocount. Default 4.
#' @return An object of class `archery_distance` (list with `D`, the
#'   shrunk distance matrix, and `n_comparable`, the raw comparable-pair
#'   counts).
#' @export
archery_order_distance <- function(trajectories, pl_resolver = NULL, k_shrink = 4) {
  cohort <- trajectories$cohort
  tree_assign <- trajectories$fit$trees
  alphabet <- trajectories$event_alphabet
  PATIENTS <- names(tree_assign); n <- length(PATIENTS)

  rels <- lapply(PATIENTS, function(p)
    .full_order_relation(cohort$patients[[p]], tree_assign[[p]], alphabet, pl_resolver))
  names(rels) <- PATIENTS

  D <- matrix(NA, n, n, dimnames = list(PATIENTS, PATIENTS))
  NCOMP <- matrix(0, n, n, dimnames = list(PATIENTS, PATIENTS))
  for (i in seq_len(n)) for (j in seq_len(n)) {
    if (i >= j) next
    r <- .order_distance_pair(rels[[PATIENTS[i]]], rels[[PATIENTS[j]]])
    D[i, j] <- r["dist"]; D[j, i] <- r["dist"]
    NCOMP[i, j] <- r["n_comparable"]; NCOMP[j, i] <- r["n_comparable"]
  }
  diag(D) <- 0
  valid <- upper.tri(D) & !is.na(D) & NCOMP > 0
  prior_rate <- sum(D[valid] * NCOMP[valid]) / sum(NCOMP[valid])

  Ds <- matrix(NA, n, n, dimnames = dimnames(D))
  for (i in seq_len(n)) for (j in seq_len(n)) {
    if (i == j) { Ds[i, j] <- 0; next }; if (i > j) next
    nc <- NCOMP[i, j]; discord <- if (is.na(D[i, j])) 0 else D[i, j] * nc
    d <- (discord + prior_rate * k_shrink) / (nc + k_shrink)
    Ds[i, j] <- d; Ds[j, i] <- d
  }
  structure(list(D = Ds, n_comparable = NCOMP, prior_rate = prior_rate,
                 pct_unresolved = mean(is.na(D[upper.tri(D)]))),
            class = "archery_distance")
}

#' Dynamic-cut clustering with jackknife stability
#'
#' Requires the `dynamicTreeCut` package (Suggests). Matches the
#' `cutreeHybrid` methodology REVOLVER's own stratification uses.
#'
#' @param dist An `archery_distance` object.
#' @param min_cluster_size,deep_split Passed to `dynamicTreeCut::cutreeDynamic()`.
#' @param n_resample,leave_out Jackknife parameters. Default 300 resamples,
#'   leave out 10%.
#' @param seed Optional integer for reproducible jackknife resampling,
#'   without altering the caller's RNG state.
#' @return An object of class `archery_clusters`.
#' @export
archery_cluster <- function(dist, min_cluster_size = 3, deep_split = 2,
                             n_resample = 300, leave_out = 0.1, seed = NULL) {
  if (!is.null(seed)) {
    return(.with_seed(seed, archery_cluster(dist, min_cluster_size, deep_split,
                                             n_resample, leave_out, seed = NULL)))
  }
  if (!requireNamespace("dynamicTreeCut", quietly = TRUE)) {
    stop("archery_cluster() requires the 'dynamicTreeCut' package: ",
         'install.packages("dynamicTreeCut")', call. = FALSE)
  }
  D <- dist$D; pats <- rownames(D); n <- nrow(D)

  .cut <- function(Dmat) {
    h <- stats::hclust(stats::as.dist(Dmat), method = "average")
    dynamicTreeCut::cutreeDynamic(h, distM = Dmat, method = "hybrid",
                                   minClusterSize = min_cluster_size,
                                   deepSplit = deep_split, verbose = 0)
  }
  full_labels <- .cut(D); names(full_labels) <- pats

  agree <- matrix(0, n, n, dimnames = list(pats, pats))
  count <- matrix(0, n, n, dimnames = list(pats, pats))
  for (r in seq_len(n_resample)) {
    keep <- sort(sample(n, round(n * (1 - leave_out))))
    sub_labels <- tryCatch({
      l <- .cut(D[keep, keep, drop = FALSE]); names(l) <- pats[keep]; l
    }, error = function(e) NULL)
    if (is.null(sub_labels)) next
    idx <- pats[keep]
    same_full <- outer(full_labels[idx], full_labels[idx], "==")
    same_sub  <- outer(sub_labels, sub_labels, "==")
    agree[idx, idx] <- agree[idx, idx] + (same_full == same_sub)
    count[idx, idx] <- count[idx, idx] + 1
  }
  consensus <- agree / pmax(count, 1)
  ut <- consensus[upper.tri(consensus)]
  pac <- mean(ut > 0.1 & ut < 0.9, na.rm = TRUE)

  structure(list(labels = full_labels, consensus = consensus,
                 mean_agreement = mean(ut, na.rm = TRUE), pac = pac,
                 sizes = table(full_labels[full_labels != 0])),
            class = "archery_clusters")
}

#' @export
print.archery_clusters <- function(x, ...) {
  cat("<archery_clusters>", length(x$sizes), "clusters, sizes:",
      paste(x$sizes, collapse = ","), "\n")
  cat(" jackknife: mean agreement", round(x$mean_agreement, 3),
      " PAC", round(x$pac, 3), "\n")
  if (any(x$labels == 0)) cat(" ", sum(x$labels == 0), "patient(s) unassigned (outliers)\n")
}

#' Tie-robust consensus clustering (v2)
#'
#' A single dynamic tree cut on an order-concordance distance matrix is not
#' reproducible when many distances are tied (e.g. every pair with no
#' comparable events receives the same shrinkage prior): average-linkage merge
#' order, and hence the partition, then depends on row order. This function
#' breaks ties `n_tiebreak` times with negligible symmetric jitter, cuts each
#' with dynamicTreeCut, and reports groups of patients that co-cluster in at
#' least `threshold` of tie-breaks (connected components, size >=
#' `min_group_size`). Patients outside such groups are reported as unassigned
#' (label 0) rather than forced into a cluster.
#'
#' @param dist An `archery_distance` object, or a numeric distance matrix.
#' @param n_tiebreak Number of tie-breaks. Default 200.
#' @param jitter Maximum jitter added to distances. Default 1e-9.
#' @param threshold Co-clustering fraction defining a stable link. Default 0.9.
#' @param min_group_size Minimum stable group size. Default 3.
#' @param min_cluster_size,deep_split Passed to `dynamicTreeCut::cutreeDynamic()`.
#' @param seed Base seed; tie-break b uses seed + b. Caller's RNG untouched.
#' @param linkage `hclust()` method. Default "average"; REVOLVER uses Ward
#'   ("ward.D2") on its trajectory distance.
#' @param linkage `stats::hclust()` method. "average" (default) or "ward.D2"
#'   (equivalent to REVOLVER's `cluster::agnes(method = "ward")`).
#' @return An object of class `archery_consensus`: `labels` (0 = unassigned),
#'   `coclust` (patient x patient fraction), `n_clusters_per_tiebreak`,
#'   `median_ari_between_tiebreaks`, `frac_tied_pairs`.
#' @export
archery_cluster_consensus <- function(dist, n_tiebreak = 200, jitter = 1e-9, threshold = 0.9,
                                      min_group_size = 3, min_cluster_size = 3, deep_split = 2,
                                      seed = 1000, linkage = "average") {
  if (!requireNamespace("dynamicTreeCut", quietly = TRUE)) {
    stop("archery_cluster_consensus() requires the 'dynamicTreeCut' package.", call. = FALSE)
  }
  D <- if (inherits(dist, "archery_distance")) dist$D else as.matrix(dist)
  pats <- rownames(D); n <- nrow(D)
  jitter <- jitter * max(1, max(D))     # scale-free: distances need not lie in [0, 1]
  ut <- D[upper.tri(D)]
  # share of pairs sitting at the single most common distance value (for an
  # order-concordance matrix: the shrinkage prior, i.e. no comparable events)
  frac_tied <- max(table(round(ut, 12))) / length(ut)
  L <- matrix(0L, n_tiebreak, n)
  co <- matrix(0, n, n, dimnames = list(pats, pats))
  for (b in seq_len(n_tiebreak)) {
    E <- .with_seed(seed + b, matrix(stats::runif(n * n, 0, jitter), n))
    E[lower.tri(E)] <- t(E)[lower.tri(E)]; diag(E) <- 0
    Dj <- D + E
    h <- stats::hclust(stats::as.dist(Dj), method = linkage)
    l <- dynamicTreeCut::cutreeDynamic(h, distM = Dj, method = "hybrid",
                                       minClusterSize = min_cluster_size,
                                       deepSplit = deep_split, verbose = 0)
    L[b, ] <- l
    co <- co + (outer(l, l, "==") & outer(l > 0, l > 0, "&"))
  }
  co <- co / n_tiebreak
  # connected components of the stable-link graph
  A <- co >= threshold; diag(A) <- FALSE
  comp <- rep(0L, n); k <- 0L
  for (i in seq_len(n)) {
    if (comp[i] || !any(A[i, ])) next
    k <- k + 1L; stack <- i
    while (length(stack)) {
      v <- stack[1]; stack <- stack[-1]
      if (comp[v]) next
      comp[v] <- k; stack <- c(stack, which(A[v, ] & comp == 0L))
    }
  }
  sz <- table(comp[comp > 0])
  keep <- as.integer(names(sz)[sz >= min_group_size])
  labels <- ifelse(comp %in% keep, match(comp, keep), 0L)
  names(labels) <- pats
  .ari <- function(a, b) {
    tab <- table(a, b); nn <- sum(tab); s <- sum(choose(tab, 2))
    sa <- sum(choose(rowSums(tab), 2)); sb <- sum(choose(colSums(tab), 2))
    e <- sa * sb / choose(nn, 2); den <- (sa + sb) / 2 - e
    if (den == 0) return(1); (s - e) / den
  }
  np <- min(n_tiebreak, 50)
  aris <- utils::combn(np, 2, function(ix) .ari(L[ix[1], ], L[ix[2], ]))
  structure(list(labels = labels, coclust = co, tiebreak_labels = L,
                 n_clusters_per_tiebreak = apply(L, 1, function(l) length(unique(l[l > 0]))),
                 median_ari_between_tiebreaks = stats::median(aris),
                 frac_tied_pairs = frac_tied, threshold = threshold),
            class = "archery_consensus")
}

#' @export
print.archery_consensus <- function(x, ...) {
  g <- table(x$labels[x$labels > 0])
  cat("<archery_consensus>", length(g), "stable group(s), sizes:", paste(g, collapse = ","),
      "|", sum(x$labels == 0), "of", length(x$labels), "patients unassigned\n")
  cat(" tie-breaks: clusters per cut", paste(range(x$n_clusters_per_tiebreak), collapse = "-"),
      "; median ARI between tie-breaks", round(x$median_ari_between_tiebreaks, 3),
      "; pairs at the modal distance", sprintf("%.0f%%", 100 * x$frac_tied_pairs), "\n")
}
