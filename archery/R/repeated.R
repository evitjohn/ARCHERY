# =====================================================================
# Step 2 -> 3, following REVOLVER (Caravagna et al. 2018):
#   Step 2: each patient's evolutionary trajectories x -> y, where x is the
#           nearest upstream recurrent event of y in the selected tree
#           ("*" = germline/start). Events sharing a clone are ordered by
#           Step 1 (the "expansion"); pairs Step 1 cannot resolve stay
#           parallel. Trajectories seen in >= min_patients are "repeated".
#   Step 3: patients are clustered on their repeated trajectories, each
#           weighted by its cohort frequency (order + content).
# =====================================================================

# Expanded per-patient trajectory set.
# Within a clone, Step 1 gives a partial order (confident pairs only). An
# event's parents are its IMMEDIATE resolved predecessors in the clone; if it
# has none, the maximal events (no resolved successor) of the nearest
# ancestor clone that carries events, or "*". Unresolved co-clonal events are
# never made parents of each other, so an unordered truncal event (e.g. a CN
# loss Step 1 cannot place) is not asserted to precede a resolved one.
.patient_trajectories <- function(pt, tree, alphabet, pl_resolver = NULL) {
  ebc <- .ebc_for_alphabet(pt, alphabet); ebc <- ebc[lengths(ebc) > 0]
  if (!length(ebc)) return(character(0))
  rel <- lapply(ebc, function(ev) {
    B <- matrix(FALSE, length(ev), length(ev), dimnames = list(ev, ev))   # B[x, y]: x before y
    pr <- if (!is.null(pl_resolver) && length(ev) > 1) pl_resolver(ev) else NULL
    if (!is.null(pr) && nrow(pr)) B[cbind(pr$x, pr$y)] <- TRUE
    B
  })
  maximal <- function(B) rownames(B)[rowSums(B) == 0]
  anc_events <- function(cl) {
    cur <- cl
    repeat {
      if (cur == pt$root) return("*")
      cur <- tree[[cur]]
      if (is.null(cur) || is.na(cur)) return("*")
      if (cur %in% names(rel)) return(maximal(rel[[cur]]))
    }
  }
  out <- character(0)
  for (cl in names(rel)) {
    B <- rel[[cl]]
    for (e in rownames(B)) {
      preds <- rownames(B)[B[, e]]
      imm <- preds[!vapply(preds, function(x) any(B[x, preds]), logical(1))]
      par <- if (length(imm)) imm else anc_events(cl)
      out <- c(out, paste(par, e, sep = " -> "))
    }
  }
  unique(out)
}

#' Step 2: repeated evolutionary trajectories across the cohort
#'
#' For every patient's selected tree, lists trajectories x -> y (x = nearest
#' upstream recurrent event of y; `*` = start), with events in the same clone
#' ordered by the Step 1 ordering where it is confident ("expansion"; pairs
#' Step 1 cannot resolve stay unordered), and keeps those observed in at
#' least `min_patients` patients.
#'
#' @param traj An `archery_trajectories` object.
#' @param pl_resolver Optional resolver from [archery_pl_resolver()] (Step 1).
#' @param min_patients Minimum number of patients for a trajectory to count
#'   as repeated. Default 3.
#' @param include_start Keep trajectories from `*` (i.e. "y is the first
#'   recurrent event"). Default TRUE.
#' @return An object of class `archery_repeated`: `X` (patient x repeated
#'   trajectory 0/1 matrix), `freq` (patients per trajectory), `all` (list of
#'   every patient's full trajectory set).
#' @export
archery_repeated_trajectories <- function(traj, pl_resolver = NULL, min_patients = 3,
                                          include_start = TRUE) {
  pats <- names(traj$fit$trees)
  all <- lapply(stats::setNames(pats, pats), function(p)
    .patient_trajectories(traj$cohort$patients[[p]], traj$fit$trees[[p]], traj$event_alphabet, pl_resolver))
  if (!include_start) all <- lapply(all, function(t) t[!startsWith(t, "* -> ")])
  freq <- sort(table(unlist(all)), decreasing = TRUE)
  keep <- names(freq)[freq >= min_patients]
  X <- t(vapply(all, function(t) as.integer(keep %in% t), integer(length(keep))))
  if (length(keep) == 1) X <- t(X)
  dimnames(X) <- list(pats, keep)
  structure(list(X = X, freq = as.integer(freq[keep]), all = all, min_patients = min_patients),
            class = "archery_repeated")
}

#' @export
print.archery_repeated <- function(x, ...) {
  cat("<archery_repeated>", ncol(x$X), "repeated trajectories (>=", x$min_patients, "patients) across",
      nrow(x$X), "patients;", sum(rowSums(x$X) == 0), "patients carry none\n")
  top <- utils::head(order(-x$freq), 10)
  for (i in top) cat(sprintf("  %-40s %d patients\n", colnames(x$X)[i], x$freq[i]))
}

#' Step 3 distance: patients compared on their repeated trajectories
#'
#' Frequency-weighted Jaccard distance between patients' repeated-trajectory
#' sets: each trajectory contributes in proportion to its cohort frequency
#' (as in REVOLVER). Captures both content (which trajectories) and order
#' (x -> y and y -> x are different trajectories). Pairs where neither
#' patient has a repeated trajectory get distance 1.
#' @param rep An `archery_repeated` object.
#' @param weight `"frequency"` (default) or `"none"`.
#' @return An `archery_distance` object (field `D`).
#' @export
archery_trajectory_distance <- function(rep, weight = c("frequency", "none")) {
  weight <- match.arg(weight)
  X <- rep$X; w <- if (weight == "frequency") rep$freq / nrow(X) else rep(1, ncol(X))
  Xw <- sweep(X, 2, w, "*")
  inter <- Xw %*% t(X)                                   # sum_t w_t * x_it * x_jt
  tot <- rowSums(Xw)
  uni <- outer(tot, tot, "+") - inter
  D <- ifelse(uni > 0, 1 - inter / uni, 1); diag(D) <- 0
  structure(list(D = D, method = paste0("weighted Jaccard (", weight, ")")), class = "archery_distance")
}
