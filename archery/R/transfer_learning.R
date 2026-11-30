# =====================================================================
# Stage 2, part 2: REVOLVER-style transfer learning across patients.
# f(Ti) = log eta(Ti) + alpha * log p(Ti|w)
# p(Ti|w) = prod_{y in Gamma_i} [ w(pi(y),y) / sum_x w(x,y) ]
# where pi(y) = nearest recurrent-event ancestor(s) of y in Ti's tree.
# w(x,y) = # patients whose CURRENT tree has x as such an ancestor of y.
#
# Adapted from a REVOLVER-style transfer-learning step: instead of a separate
# `unified` object with driver_mutations/cn_events tables, this works
# directly off `cohort$patients[[p]]$events_by_cluster`, which
# archery_cohort() already builds.
# =====================================================================

#' For a given patient's cluster-tree + event-per-cluster map, find each
#' event's nearest non-empty ancestor cluster's event set (its upstream
#' candidates), walking up the tree. Root symbol "*" used when an event
#' is first in its patient (no recurrent ancestor).
#' @keywords internal
nearest_ancestor_events <- function(tree_parent, root, events_by_cluster) {
  clusters <- c(root, names(tree_parent))
  anc_chain <- function(c) {
    if (c == root) return(character(0))
    chain <- c(); cur <- c
    while (cur != root) {
      cur <- tree_parent[cur]
      if (is.na(cur)) break
      chain <- c(chain, cur)
    }
    chain
  }
  out <- list()
  for (c in clusters) {
    evs <- events_by_cluster[[c]]
    if (is.null(evs) || !length(evs)) next
    chain <- anc_chain(c)
    anc_events <- character(0)
    for (a in chain) {
      ae <- events_by_cluster[[a]]
      if (length(ae)) { anc_events <- ae; break }
    }
    for (y in evs) out[[y]] <- if (length(anc_events)) anc_events else "*"
  }
  out
}

#' Restrict a patient's events_by_cluster to the recurrent alphabet.
#' @keywords internal
.ebc_for_alphabet <- function(pt, event_alphabet) {
  lapply(pt$events_by_cluster, function(e) intersect(e, event_alphabet))
}

#' Build the consensus matrix w from the CURRENT set of selected trees.
#' @keywords internal
build_w <- function(current_trees, cohort, event_alphabet) {
  items <- c("*", event_alphabet)
  w <- matrix(0, length(items), length(items), dimnames = list(items, items))
  for (p in names(current_trees)) {
    pt <- cohort$patients[[p]]; ebc <- .ebc_for_alphabet(pt, event_alphabet)
    tree <- current_trees[[p]]
    na <- nearest_ancestor_events(tree, pt$root, ebc)
    for (y in names(na)) for (x in na[[y]]) w[x, y] <- w[x, y] + 1
  }
  w
}

#' REVOLVER score f(Ti) for one candidate tree of patient p, given w.
#' @keywords internal
revolver_score <- function(tree, pt, event_alphabet, w, eta, alpha = 1) {
  ebc <- .ebc_for_alphabet(pt, event_alphabet)
  na <- nearest_ancestor_events(tree, pt$root, ebc)
  if (!length(na)) return(log(eta))
  terms <- vapply(names(na), function(y) {
    xs <- na[[y]]
    denom <- sum(w[, y])
    if (denom <= 0) return(0)
    mean(log(pmax(w[xs, y], 1e-9) / denom))
  }, numeric(1))
  log(eta) + alpha * sum(terms)
}

#' REVOLVER fixed-point EM across the cohort.
#'
#' @param cohort An `archery_cohort` object.
#' @param trees Named list (by patient) of `archery_build_patient_trees()`
#'   output.
#' @param event_alphabet Character vector of recurrent events to track.
#' @param init_trees Named list of starting trees per patient (e.g. each
#'   patient's best_tree by eta, or a random candidate for a
#'   multi-restart robustness check -- verified during development that
#'   convergence should be checked from more than one starting point,
#'   since REVOLVER's fixed point is not guaranteed unique).
#' @param alpha Weight of the cohort-consensus term, as in REVOLVER. Default 1.
#' @param max_iter Maximum fixed-point iterations. Default 30.
#' @param verbose Print per-iteration progress.
#' @return list(trees, w, trace, iters, converged).
#' @export
archery_revolver_fit <- function(cohort, trees, event_alphabet, init_trees,
                                  alpha = 1, max_iter = 30, verbose = TRUE) {
  current <- init_trees
  trace <- numeric(0)
  for (it in seq_len(max_iter)) {
    w <- build_w(current, cohort, event_alphabet)
    changed <- 0L; total_score <- 0
    new_trees <- current
    for (p in names(trees)) {
      pt <- cohort$patients[[p]]
      cand_trees <- trees[[p]]$all_trees; cand_eta <- trees[[p]]$all_scores
      scores <- vapply(seq_along(cand_trees), function(i)
        revolver_score(cand_trees[[i]], pt, event_alphabet, w, cand_eta[i], alpha), numeric(1))
      best_i <- which.max(scores)
      key_old <- paste(names(current[[p]]), current[[p]], collapse = ";")
      key_new <- paste(names(cand_trees[[best_i]]), cand_trees[[best_i]], collapse = ";")
      if (key_old != key_new) changed <- changed + 1L
      new_trees[[p]] <- cand_trees[[best_i]]
      total_score <- total_score + scores[best_i]
    }
    trace <- c(trace, total_score)
    if (verbose) cat(sprintf("  iter %2d: %d/%d patients changed tree, total score=%.2f\n",
                              it, changed, length(trees), total_score))
    current <- new_trees
    if (changed == 0L) break
  }
  list(trees = current, w = build_w(current, cohort, event_alphabet), trace = trace,
       iters = length(trace), converged = (changed == 0L))
}
