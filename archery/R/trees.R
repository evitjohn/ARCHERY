# =====================================================================
# Stage 2, part 1: per-patient candidate tree generation.
# Builds candidate evolutionary trees from CCF via exhaustive,
# pigeonhole-principle-respecting enumeration, scored with REVOLVER's
# eta(T). Fully generic -- operates on the CCF matrix already built by
# archery_cohort(), no cancer-type-specific logic here.
# =====================================================================

candidate_graph <- function(M, root, tol=0.05){
  cl <- rownames(M); ns <- ncol(M)
  lambda <- matrix(0, length(cl), length(cl), dimnames=list(cl,cl))
  compatible <- matrix(FALSE, length(cl), length(cl), dimnames=list(cl,cl))
  for(y in cl){
    if(y == root) next
    present <- which(M[y,] > 0)
    if(!length(present)){ present <- seq_len(ns) }  # all-zero row edge case
    # GLOBAL compatibility: x is a candidate parent of y only if it
    # dominates y's CCF in EVERY sample where y is present -- not just
    # some. A per-sample-only check lets edges through that badly
    # violate pigeonhole in samples the child also appears in.
    for(x in setdiff(cl, y)){
      if(all(M[x, present] >= M[y, present] - tol)) compatible[x, y] <- TRUE
    }
    cand <- rownames(compatible)[compatible[, y]]
    if(!length(cand)) next
    # lambda: among GLOBALLY compatible candidates, tally which one has
    # the tightest (smallest) margin in each sample -- this restricts
    # the per-sample "winner" vote to the pre-filtered valid set.
    winners <- vapply(present, function(s){
      margin <- M[cand, s] - M[y, s]
      cand[which.min(margin)]
    }, character(1))
    tb <- table(winners)
    lambda[names(tb), y] <- as.numeric(tb) / length(present)
  }
  compatible[root, ] <- compatible[root, ] | (rownames(compatible)==root & TRUE) # root can parent anyone if compatible already computed

  # Fallback: a node with NO compatible parent under `tol` (CCF-noise
  # pigeonhole violation, not a structural impossibility) gets attached
  # to whichever node has the smallest violation margin, so enumeration
  # never silently returns zero trees. This does not hide the violation:
  # score_tree()'s epsilon term still penalizes the resulting fit.
  orphans <- setdiff(cl, root)[!colSums(compatible[, setdiff(cl,root), drop=FALSE]) > 0]
  for(y in orphans){
    present <- which(M[y,] > 0); if(!length(present)) present <- seq_len(ncol(M))
    best_margin <- -Inf; best_x <- root   # want LARGEST (least-negative) margin = smallest violation
    for(x in setdiff(cl, y)){
      m <- min(M[x,present] - M[y,present])
      if(m < best_margin){ next }
      best_margin <- m; best_x <- x
    }
    compatible[best_x, y] <- TRUE
    lambda[best_x, y] <- 1e-6   # near-zero but nonzero: heavily disfavored, never selected over a real fit
  }
  list(lambda=lambda, compatible=compatible, orphans=orphans)
}

#' Per-node pigeonhole goodness: epsilon(x) = fraction of samples where
#' ccf(x,s) >= sum of ccf(children,s) - tol.  Overall score eta(T) = prod
#' lambda(parent(x),x) * prod epsilon(x), matching REVOLVER's eta(T).
#' @noRd
score_tree <- function(parent, M, lambda, tol=0.05){
  cl <- names(parent)
  eps <- setNames(rep(1, length(cl)), cl)
  for(x in cl){
    kids <- names(parent)[parent == x]
    if(!length(kids)) next
    if(length(kids)==1) childsum <- M[kids,,drop=FALSE][1,] else childsum <- colSums(M[kids,,drop=FALSE])
    eps[x] <- mean(M[x,] >= childsum - tol)
  }
  lam <- vapply(cl, function(x) if(is.na(parent[x])) 1 else lambda[parent[x], x], numeric(1))
  list(eta = prod(lam) * prod(eps), lambda_term = prod(lam), eps_term = prod(eps), eps=eps)
}

#' Exhaustive enumeration of all spanning arborescences rooted at `root`
#' using only edges in `compatible`. Returns list of parent-vectors.
#' Backtracking with cycle-avoidance: process nodes in an order, at each
#' step only allow parents that are root OR already placed earlier in a
#' VALID partial tree -> guarantees acyclicity by construction.
#' @noRd
enumerate_exhaustive <- function(compatible, root, cl, max_trees=2e6){
  others <- setdiff(cl, root)
  cand_sets <- lapply(others, function(y) intersect(rownames(compatible)[compatible[,y]], cl))
  names(cand_sets) <- others
  results <- list(); count <- 0L
  # order nodes to process: repeatedly pick a node whose full candidate
  # set size is smallest first is a good heuristic for pruning but any
  # valid order works since we check reachability-to-root, not sequence.
  order <- others[order(vapply(cand_sets, length, 1L))]

  rec <- function(idx, parent_so_far){
    if(idx > length(order)){
      count <<- count + 1L
      results[[count]] <<- parent_so_far
      return(invisible())
    }
    if(count >= max_trees) return(invisible())
    y <- order[idx]
    for(x in cand_sets[[y]]){
      pv <- parent_so_far; pv[y] <- x
      # cycle check: follow parent pointers from y, must reach root without revisiting
      cur <- x; seen <- y; ok <- TRUE
      steps <- 0L
      while(cur != root){
        if(cur %in% seen || is.na(pv[cur])){ 
          if(is.na(pv[cur]) && cur != root){ ok <- TRUE; break } # parent not yet assigned -> can't form cycle yet
          ok <- FALSE; break
        }
        seen <- c(seen, cur); cur <- pv[cur]; steps <- steps+1L
        if(steps > length(cl)+2){ ok <- FALSE; break }
      }
      if(ok){ rec(idx+1L, pv); if(count >= max_trees) return(invisible()) }
    }
  }
  init <- setNames(rep(NA_character_, length(others)), others)
  rec(1L, init)
  results
}

#' Exhaustive enumeration, memory-bounded: identical search to
#' enumerate_exhaustive() -- every valid tree is generated and scored --
#' but only the top-K highest-scoring trees are RETAINED, via bounded
#' sorted insertion, instead of materializing all N completions. Needed
#' for patients where N is too large to hold in memory (patient 111:
#' several million trees). This is still exhaustive search; nothing is
#' skipped, only discarded after scoring.
#' @noRd
enumerate_exhaustive_topk <- function(compatible, root, cl, M, lambda, K=20000, tol=0.05, max_examine=Inf, preset=NULL){
  others <- setdiff(cl, root)
  cand_sets <- lapply(others, function(y) intersect(rownames(compatible)[compatible[,y]], cl))
  names(cand_sets) <- others
  order <- others[order(vapply(cand_sets, length, 1L))]
  fixed_nodes <- character(0)
  if(!is.null(preset)){
    fixed_nodes <- names(preset)
    order <- c(fixed_nodes, setdiff(order, fixed_nodes))
  }

  topscores <- numeric(0); toptrees <- list()
  n_seen <- 0L; n_kept_ever <- 0L

  insert_topk <- function(score, tree){
    n <- length(topscores)
    if(n < K){
      pos <- sum(topscores > score) + 1L
      topscores <<- append(topscores, score, after=pos-1L)
      toptrees  <<- append(toptrees, list(tree), after=pos-1L)
    } else if(score > topscores[K]){
      pos <- sum(topscores > score) + 1L
      topscores <<- append(topscores[-K], score, after=pos-1L)
      toptrees  <<- append(toptrees[-K], list(tree), after=pos-1L)
    }
  }

  rec <- function(idx, parent_so_far){
    if(n_seen >= max_examine) return(invisible())
    if(idx > length(order)){
      n_seen <<- n_seen + 1L
      sc <- score_tree(parent_so_far, M, lambda, tol)$eta
      insert_topk(sc, parent_so_far)
      return(invisible())
    }
    y <- order[idx]
    for(x in cand_sets[[y]]){
      if(n_seen >= max_examine) return(invisible())
      pv <- parent_so_far; pv[y] <- x
      cur <- x; seen <- y; ok <- TRUE; steps <- 0L
      while(cur != root){
        if(cur %in% seen || is.na(pv[cur])){
          if(is.na(pv[cur]) && cur != root){ ok <- TRUE; break }
          ok <- FALSE; break
        }
        seen <- c(seen, cur); cur <- pv[cur]; steps <- steps+1L
        if(steps > length(cl)+2){ ok <- FALSE; break }
      }
      if(ok) rec(idx+1L, pv)
    }
  }
  init <- setNames(rep(NA_character_, length(others)), others)
  if(!is.null(preset)) init[names(preset)] <- preset
  start_idx <- length(fixed_nodes) + 1L
  rec(start_idx, init)
  list(trees=toptrees, scores=topscores, n_total_examined=n_seen, K=K, order=order)
}

#' Build candidate trees for one patient from their archery_cohort entry
#'
#' @param pt One element of `cohort$patients` (i.e. `cohort$patients[[p]]`).
#' @param max_trees Unused; kept for backward compatibility.
#' @param version `"v1"` (default; kept after the pre-registered simulation
#'   check in DEFINITIONS_v2_FROZEN.md, where v2 + transfer learning recovered
#'   true trees less often at CCF noise >= 0.08) or `"v2"`: REVOLVER-paper edge evidence lambda
#'   (per-sample frequency of each edge among pigeonhole-compatible trees)
#'   and a pigeonhole term for every node including the root. `"v1"`: the
#'   original pipeline's scoring (single tightest parent per sample; root
#'   not scored). See DEFINITIONS_v2_FROZEN.md.
#' @param top_k Number of top-scoring trees to retain when the top-K
#'   variant is used.
#' @return list(root, all_trees, all_scores, n_trees, n_nonzero), trees sorted
#'   best-first. `n_nonzero` counts retained trees with eta > 0.
#' @export
archery_build_patient_trees <- function(pt, max_trees = 250000, top_k = 500,
                                        version = c("v1", "v2")) {
  # Exhaustive search via the vectorised enumerator (byte-identical to the
  # recursive enumerate_exhaustive() + score_tree() path on 53/53
  # patients for v1). `max_trees` is unused, kept for compatibility.
  version <- match.arg(version)
  cg <- if (version == "v1") candidate_graph(pt$M, pt$root, tol = 0.05) else
    candidate_graph_v2(pt$M, pt$root, tol = 0.05)
  res <- enumerate_vectorized_topk(cg$compatible, pt$root, pt$clusters, pt$M, cg$lambda,
                                   K = top_k, score_root = (version == "v2"))
  list(root = pt$root, all_trees = res$trees, all_scores = res$scores,
       n_trees = res$n_total_examined, n_nonzero = sum(res$scores > 0), version = version)
}

#' Vectorised exhaustive top-K enumeration.
#'
#' Same search space, same eta(T) and the same tie-breaking as
#' enumerate_exhaustive_topk() (lexicographic enumeration in the same node
#' order; among exactly equal scores the earliest-enumerated tree wins), but
#' decodes assignments in chunks via mixed-radix indexing and scores them
#' with matrix operations instead of one R call per tree. Cyclic parent
#' assignments are detected and dropped vectorially.
#'
#' @param score_root If FALSE (default, identical to score_tree()), the
#'   root's own pigeonhole term is not scored -- this reproduces the
#'   original pipeline. TRUE also scores the root (see NEWS: the original
#'   scorer never checked sum-of-children <= root, so star-shaped trees
#'   under the root were never penalised).
#' @noRd
enumerate_vectorized_topk <- function(compatible, root, cl, M, lambda, K = 500, tol = 0.05,
                                      score_root = FALSE, chunk = 2e5) {
  others <- setdiff(cl, root)
  cand_sets <- lapply(others, function(y) intersect(rownames(compatible)[compatible[, y]], cl))
  names(cand_sets) <- others
  ord <- others[order(vapply(cand_sets, length, 1L))]     # same order as the recursive search
  sizes <- vapply(cand_sets[ord], length, 1L)
  N <- prod(as.numeric(sizes))
  # mixed radix: first node in `ord` is the most significant digit
  radix <- rev(cumprod(rev(c(sizes[-1], 1))))
  node_idx <- stats::setNames(seq_along(cl), cl)
  cand_idx <- lapply(cand_sets[ord], function(v) node_idx[v])
  Mo <- M[cl, , drop = FALSE]
  score_nodes <- if (score_root) cl else others            # which nodes get an eps term
  topS <- numeric(0); topP <- NULL; topI <- numeric(0); n_valid <- 0
  starts <- seq(0, N - 1, by = chunk)
  for (s0 in starts) {
    idx <- seq(s0, min(N - 1, s0 + chunk - 1))
    n <- length(idx)
    P <- matrix(0L, n, length(cl), dimnames = list(NULL, cl))  # parent index; 0 = none (root)
    lam <- rep(1, n); lam_mat <- matrix(1, n, length(others), dimnames = list(NULL, others))
    for (j in seq_along(ord)) {
      d <- (idx %/% radix[j]) %% sizes[j]
      pj <- cand_idx[[j]][d + 1]
      P[, ord[j]] <- pj
      lam_mat[, ord[j]] <- lambda[cbind(cl[pj], ord[j])]   # by name: rownames(lambda) need not follow `cl` order
    }
    # cycle check: walk parent pointers length(cl) steps; valid iff every node reaches root
    cur <- P[, others, drop = FALSE]
    r <- node_idx[[root]]
    for (step in seq_along(cl)) {
      at_root <- cur == r | cur == 0L
      if (all(at_root)) break
      nxt <- cur
      nxt[!at_root] <- P[cbind(row(cur)[!at_root], cur[!at_root])]
      nxt[!at_root & nxt == 0L] <- r
      cur <- nxt
    }
    valid <- rowSums(cur == r | cur == 0L) == length(others)
    if (!any(valid)) next
    P <- P[valid, , drop = FALSE]; lam_mat <- lam_mat[valid, , drop = FALSE]; idx <- idx[valid]
    n <- nrow(P); n_valid <- n_valid + n
    # eps terms, in names(parent) order like score_tree(); prod(lam) then prod(eps)
    eps_mat <- matrix(1, n, length(score_nodes), dimnames = list(NULL, score_nodes))
    for (x in score_nodes) {
      xi <- node_idx[[x]]
      is_kid <- P[, others, drop = FALSE] == xi                 # n x |others|
      if (!any(is_kid)) next
      childsum <- is_kid %*% Mo[others, , drop = FALSE]       # n x samples
      has_kid <- rowSums(is_kid) > 0
      ok <- sweep(childsum - tol, 2, Mo[x, ], function(a, b) b >= a)
      e <- rowMeans(ok)
      eps_mat[has_kid, x] <- e[has_kid]
    }
    pl <- lam_mat[, 1]; for (j in seq_len(ncol(lam_mat))[-1]) pl <- pl * lam_mat[, j]
    pe <- eps_mat[, 1]; if (ncol(eps_mat) > 1) for (j in 2:ncol(eps_mat)) pe <- pe * eps_mat[, j]
    sc <- unname(pl * pe)
    allS <- c(topS, sc); allI <- c(topI, idx)
    allP <- rbind(topP, P[, others, drop = FALSE])
    o <- order(-allS, allI)[seq_len(min(K, length(allS)))]
    topS <- allS[o]; topI <- allI[o]; topP <- allP[o, , drop = FALSE]
  }
  trees <- lapply(seq_len(nrow(topP)), function(i) stats::setNames(cl[topP[i, ]], others))
  list(trees = trees, scores = topS, n_total_examined = n_valid, n_assignments = N, order = ord)
}

#' Iterate over all valid parent assignments in vectorised chunks.
#' Calls FUN(P) with P an integer matrix (trees x nodes) of parent indices
#' into `cl` (0 for the root). Same enumeration as enumerate_vectorized_topk().
#' @noRd
.for_each_tree_chunk <- function(compatible, root, cl, FUN, chunk = 2e5) {
  others <- setdiff(cl, root)
  cand_sets <- lapply(others, function(y) intersect(rownames(compatible)[compatible[, y]], cl))
  names(cand_sets) <- others
  ord <- others[order(vapply(cand_sets, length, 1L))]
  sizes <- vapply(cand_sets[ord], length, 1L)
  N <- prod(as.numeric(sizes))
  radix <- rev(cumprod(rev(c(sizes[-1], 1))))
  node_idx <- stats::setNames(seq_along(cl), cl)
  cand_idx <- lapply(cand_sets[ord], function(v) node_idx[v])
  r <- node_idx[[root]]
  for (s0 in seq(0, N - 1, by = chunk)) {
    idx <- seq(s0, min(N - 1, s0 + chunk - 1))
    P <- matrix(0L, length(idx), length(cl), dimnames = list(NULL, cl))
    for (j in seq_along(ord)) P[, ord[j]] <- cand_idx[[j]][(idx %/% radix[j]) %% sizes[j] + 1]
    cur <- P[, others, drop = FALSE]
    for (step in seq_along(cl)) {
      at_root <- cur == r | cur == 0L
      if (all(at_root)) break
      nxt <- cur
      nxt[!at_root] <- P[cbind(row(cur)[!at_root], cur[!at_root])]
      nxt[!at_root & nxt == 0L] <- r
      cur <- nxt
    }
    valid <- rowSums(cur == r | cur == 0L) == length(others)
    if (any(valid)) FUN(P[valid, , drop = FALSE])
  }
  invisible(N)
}

#' v2 edge evidence lambda, as defined in the REVOLVER paper: for each sample,
#' the frequency of edge x -> y among trees satisfying the pigeonhole
#' principle in that sample (all nodes, root included), averaged over samples
#' where y is present and at least one tree is compatible. Support is the v1
#' global candidate graph, so v1 and v2 score the same set of trees.
#' @noRd
candidate_graph_v2 <- function(M, root, tol = 0.05) {
  g1 <- candidate_graph(M, root, tol)
  cl <- rownames(M); ns <- ncol(M); others <- setdiff(cl, root)
  cnt <- array(0, c(ns, length(cl), length(cl)), dimnames = list(colnames(M), cl, cl))
  n_ok <- numeric(ns)
  .for_each_tree_chunk(g1$compatible, root, cl, function(P) {
    Po <- P[, others, drop = FALSE]
    ok <- matrix(TRUE, nrow(P), ns)
    for (xi in seq_along(cl)) {
      is_kid <- Po == xi
      if (!any(is_kid)) next
      cs <- is_kid %*% M[others, , drop = FALSE]
      ok <- ok & sweep(cs - tol, 2, M[xi, ], function(a, b) b >= a)
    }
    for (s in seq_len(ns)) {
      v <- ok[, s]; if (!any(v)) next
      n_ok[s] <<- n_ok[s] + sum(v)
      for (y in others) {
        tb <- tabulate(Po[v, y], nbins = length(cl))
        cnt[s, , y] <<- cnt[s, , y] + tb
      }
    }
  })
  lambda <- matrix(0, length(cl), length(cl), dimnames = list(cl, cl))
  for (y in others) {
    use <- which(M[y, ] > 0 & n_ok > 0)
    cand <- rownames(g1$compatible)[g1$compatible[, y]]
    if (!length(use)) { lambda[cand, y] <- 1 / length(cand); next }
    lambda[, y] <- colMeans(cnt[use, , y, drop = FALSE] / n_ok[use])
  }
  list(lambda = lambda, compatible = g1$compatible, orphans = g1$orphans,
       n_compatible_per_sample = n_ok)
}
