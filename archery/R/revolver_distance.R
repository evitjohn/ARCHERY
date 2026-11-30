#' Per-patient information transfer (REVOLVER-style trajectory edges)
#'
#' For each patient's selected tree, lists the driver-level edges x -> y
#' where x is in the nearest upstream cluster carrying recurrent events
#' (`*` if none: y initiates the tumour), as in REVOLVER's information
#' transfer. Events in the same cluster cannot be ordered by that patient's
#' data; REVOLVER orders them from its own cohort counts ("expansion"),
#' ARCHERY uses the Stage 1 population ordering instead via `pl_resolver`:
#' resolved co-clonal events are chained (x -> y), unresolved ones stay
#' siblings sharing the same parents. Without a resolver every event in an
#' ancestor cluster is a parent of every event in the child (REVOLVER's
#' unexpanded combinatorial form).
#'
#' @param traj An `archery_trajectories` object.
#' @param pl_resolver Optional, from [archery_pl_resolver()].
#' @return data.frame(patient, from, to).
#' @export
archery_information_transfer <- function(traj, pl_resolver = NULL) {
  alph <- traj$event_alphabet
  do.call(rbind, lapply(names(traj$fit$trees), function(p) {
    pt <- traj$cohort$patients[[p]]; tree <- traj$fit$trees[[p]]
    ebc <- .ebc_for_alphabet(pt, alph)
    # within-cluster expansion: immediate-predecessor edges, first and last layers
    layer <- lapply(ebc, function(ev) {
      if (!length(ev)) return(NULL)
      pr <- if (!is.null(pl_resolver) && length(ev) > 1) pl_resolver(ev) else NULL
      pr <- if (is.null(pr)) data.frame(x = character(0), y = character(0)) else pr[, c("x", "y")]
      # transitive reduction of the resolved order
      red <- pr[!vapply(seq_len(nrow(pr)), function(i)
        any(pr$y[pr$x == pr$x[i]] %in% pr$x[pr$y == pr$y[i]]), logical(1)), , drop = FALSE]
      list(first = setdiff(ev, pr$y), last = setdiff(ev, pr$x), internal = red)
    })
    parent_of <- function(cl) {           # last-layer events of nearest event-bearing ancestor
      cur <- cl
      repeat {
        cur <- if (cur == pt$root) NA else tree[[cur]]
        if (is.na(cur)) return("*")
        if (!is.null(layer[[cur]])) return(layer[[cur]]$last)
      }
    }
    out <- list()
    for (cl in names(layer)) {
      L <- layer[[cl]]; if (is.null(L)) next
      par <- parent_of(cl)
      out[[length(out) + 1]] <- expand.grid(from = par, to = L$first, stringsAsFactors = FALSE)
      if (nrow(L$internal)) out[[length(out) + 1]] <- data.frame(from = L$internal$x, to = L$internal$y)
    }
    e <- unique(do.call(rbind, out))
    if (is.null(e) || !nrow(e)) return(NULL)
    data.frame(patient = p, from = e$from, to = e$to, stringsAsFactors = FALSE)
  }))
}

#' REVOLVER evolutionary distance between patients
#'
#' Each patient is represented by its information-transfer edges (order
#' and content together). Edges are weighted by how many patients carry them,
#' so recurrent trajectories dominate. `method = "symdiff"` (default) sums the
#' weights of edges present in exactly one of the two patients -- the
#' distance REVOLVER's code comment and paper describe.
#' `method = "revolver_code"` reproduces what REVOLVER's released
#' `revolver_cluster()` actually computes: `distinct()` on the union of both
#' patients' edges, so SHARED edges are also summed and the distance grows
#' with how much the two patients carry, not with how they differ. Provided
#' only for replication. `method = "weighted_jaccard"` divides the symmetric
#' difference by the union, so patients carrying many events are not
#' automatically far from everyone (a burden control; not in REVOLVER).
#'
#' @param traj An `archery_trajectories` object.
#' @param pl_resolver Optional Stage 1 resolver for within-cluster expansion.
#' @param min_patients Keep only edges seen in at least this many patients
#'   (REVOLVER uses recurrent drivers only; default 2).
#' @param method `"symdiff"`, `"weighted_jaccard"` or `"revolver_code"`.
#' @return An `archery_distance` object: D, edges (patient x edge 0/1 matrix),
#'   weights, n_events per patient.
#' @export
archery_revolver_distance <- function(traj, pl_resolver = NULL, min_patients = 2,
                                      method = c("symdiff", "weighted_jaccard", "revolver_code")) {
  method <- match.arg(method)
  it <- archery_information_transfer(traj, pl_resolver)
  it$edge <- paste(it$from, "->", it$to)
  pats <- names(traj$fit$trees)
  X <- table(factor(it$patient, levels = pats), it$edge) > 0
  X <- matrix(as.integer(X), nrow(X), dimnames = dimnames(X))
  w <- colSums(X); keep <- w >= min_patients
  X <- X[, keep, drop = FALSE]; w <- w[keep]
  D <- matrix(0, length(pats), length(pats), dimnames = list(pats, pats))
  for (i in seq_along(pats)) for (j in seq_along(pats)) {
    if (j <= i) next
    sd <- sum(w[xor(X[i, ] == 1, X[j, ] == 1)]); un <- sum(w[X[i, ] == 1 | X[j, ] == 1])
    d <- switch(method, symdiff = sd, revolver_code = un, weighted_jaccard = if (un > 0) sd / un else 0)
    D[i, j] <- D[j, i] <- d
  }
  n_events <- vapply(pats, function(p) length(unique(unlist(
    .ebc_for_alphabet(traj$cohort$patients[[p]], traj$event_alphabet)))), 1L)
  structure(list(D = D, edges = X, weights = w, n_events = n_events, method = method,
                 information_transfer = it), class = "archery_distance")
}
