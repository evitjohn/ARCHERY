#' Characteristic trajectories per cluster
#'
#' For each cluster, reports which event-precedes-event trajectories are
#' enriched within it relative to the rest of the cohort -- answering
#' "what actually distinguishes this cluster" rather than leaving you with
#' just a patient-to-cluster-number lookup.
#'
#' @param trajectories An `archery_trajectories` object.
#' @param clusters An `archery_clusters` object from `archery_cluster()`.
#' @param pl_resolver Optional, same resolver used when building the
#'   distance matrix (for consistency -- pass the same one you used in
#'   `archery_order_distance()` if you used one).
#' @param min_patients Minimum patients within a cluster sharing a
#'   trajectory before it's reported. Default 2.
#' @param top_n Maximum trajectories reported per cluster. Default 8.
#' @return A data.frame with columns cluster, trajectory, n_in_cluster,
#'   cluster_size, n_in_rest, rest_size -- one row per reported
#'   trajectory, sorted by cluster then by within-cluster frequency.
#' @export
archery_cluster_summary <- function(trajectories, clusters, pl_resolver = NULL,
                                     min_patients = 2, top_n = 8) {
  cohort <- trajectories$cohort
  tree_assign <- trajectories$fit$trees
  alphabet <- trajectories$event_alphabet
  labels <- clusters$labels

  traj_pairs <- lapply(names(tree_assign), function(p) {
    r <- .full_order_relation(cohort$patients[[p]], tree_assign[[p]], alphabet, pl_resolver)
    idx <- which(r$precedes, arr.ind = TRUE)
    if (!nrow(idx)) return(character(0))
    paste(r$events[idx[, 1]], r$events[idx[, 2]], sep = " -> ")
  })
  names(traj_pairs) <- names(tree_assign)

  cluster_ids <- sort(unique(labels[labels != 0]))
  rows <- vector("list", 0)
  for (cl in cluster_ids) {
    members <- names(labels)[labels == cl]
    rest <- setdiff(names(labels), members)
    in_tab <- table(unlist(traj_pairs[members]))
    in_tab <- in_tab[in_tab >= min_patients]
    if (!length(in_tab)) next
    in_tab <- sort(in_tab, decreasing = TRUE)
    keep <- names(in_tab)[seq_len(min(top_n, length(in_tab)))]
    for (traj in keep) {
      n_in <- in_tab[traj]
      n_out <- sum(vapply(traj_pairs[rest], function(x) traj %in% x, logical(1)))
      rows[[length(rows) + 1]] <- data.frame(
        cluster = cl, trajectory = traj, n_in_cluster = as.integer(n_in),
        cluster_size = length(members), n_in_rest = n_out, rest_size = length(rest),
        stringsAsFactors = FALSE
      )
    }
  }
  out <- do.call(rbind, rows)
  if (is.null(out)) {
    warning("archery_cluster_summary(): no trajectory met min_patients=", min_patients,
             " in any cluster.", call. = FALSE)
    return(out)
  }
  out <- out[order(out$cluster, -out$n_in_cluster), ]
  class(out) <- c("archery_cluster_summary", "data.frame")
  out
}

#' @export
print.archery_cluster_summary <- function(x, ...) {
  for (cl in unique(x$cluster)) {
    d <- x[x$cluster == cl, ]
    cat(sprintf("Cluster %s (n=%d):\n", cl, d$cluster_size[1]))
    for (i in seq_len(nrow(d))) {
      cat(sprintf("  %-45s  in: %d/%d   rest: %d/%d\n", d$trajectory[i],
                   d$n_in_cluster[i], d$cluster_size[i], d$n_in_rest[i], d$rest_size[i]))
    }
    cat("\n")
  }
}
