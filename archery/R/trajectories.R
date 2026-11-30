#' Stage 2: find repeated evolutionary trajectories across the cohort
#'
#' Builds per-patient candidate trees, then uses REVOLVER-style transfer
#' learning to select the best-supported tree per patient given population
#' consensus. Robustness is checked automatically with a second random
#' initialization -- REVOLVER's fixed-point EM is not guaranteed to have a
#' unique solution, and this was verified to matter during development
#' (checked with 4 different starting points on real data; 53/54 patients
#' converged identically in every case, the one exception a genuine near-tie
#' between two similarly-scored trees, not an unstable fit).
#'
#' @param cohort An `archery_cohort` object.
#' @param min_recurrence Minimum patients an event must appear in to be
#'   part of the trajectory alphabet. Default 4 (see `archery_order()` for
#'   why).
#' @param max_trees,top_k Passed to `archery_build_patient_trees()`.
#' @param alpha,max_iter Passed to `archery_revolver_fit()`.
#' @param check_robustness If TRUE (default), refit from a random
#'   initialization and report how many patients converge to the same
#'   tree as the eta-based initialization. A low agreement rate is a
#'   signal to investigate, not ignore.
#' @param verbose Print progress.
#' @param version Tree-scoring definitions, `"v1"` (default) or `"v2"`;
#'   see [archery_build_patient_trees()].
#' @return An object of class `archery_trajectories`.
#' @export
archery_trajectories <- function(cohort, min_recurrence = 4, max_trees = 250000,
                                  top_k = 500, alpha = 1, max_iter = 30,
                                  check_robustness = TRUE, verbose = TRUE,
                                  version = c("v1", "v2")) {
  version <- match.arg(version)
  ev_counts <- table(unlist(lapply(cohort$patients, function(pt) {
    unique(unlist(pt$events_by_cluster))
  })))
  event_alphabet <- sort(names(ev_counts)[ev_counts >= min_recurrence])
  if (length(event_alphabet) < 2) {
    stop("archery_trajectories(): fewer than 2 events clear min_recurrence=",
         min_recurrence, ".", call. = FALSE)
  }
  if (verbose) cat("Building candidate trees for", length(cohort$patients), "patients...\n")
  trees <- lapply(cohort$patients, archery_build_patient_trees,
                   max_trees = max_trees, top_k = top_k, version = version)

  init_trees <- lapply(trees, function(t) t$all_trees[[1]])
  if (verbose) cat("\nFitting REVOLVER transfer learning (eta-based init)...\n")
  fit <- archery_revolver_fit(cohort, trees, event_alphabet, init_trees,
                               alpha = alpha, max_iter = max_iter, verbose = verbose)

  robustness <- NULL
  if (check_robustness) {
    if (verbose) cat("\nRobustness check: refitting from a random initialization...\n")
    # .with_seed(): fixed seed for reproducibility WITHOUT resetting the
    # caller's global RNG stream (a bare set.seed() here would).
    rand_init <- .with_seed(42, lapply(trees, function(t)
      t$all_trees[[sample(length(t$all_trees), 1)]]))
    fit_rand <- archery_revolver_fit(cohort, trees, event_alphabet, rand_init,
                                      alpha = alpha, max_iter = max_iter, verbose = FALSE)
    same <- sum(vapply(names(fit$trees), function(p) identical(fit$trees[[p]], fit_rand$trees[[p]]),
                        logical(1)))
    robustness <- list(n_matching = same, n_total = length(fit$trees))
    if (verbose) cat(sprintf("  %d/%d patients converged identically from a random start.\n",
                              same, length(fit$trees)))
    if (same < 0.9 * length(fit$trees)) {
      warning("archery_trajectories(): only ", same, "/", length(fit$trees),
              " patients converged identically from a random initialization -- ",
              "results may be sensitive to starting point. Investigate before trusting ",
              "downstream clustering.", call. = FALSE)
    }
  }

  structure(list(cohort = cohort, trees = trees, event_alphabet = event_alphabet,
                 fit = fit, robustness = robustness, min_recurrence = min_recurrence,
                 version = version),
            class = "archery_trajectories")
}

#' @export
print.archery_trajectories <- function(x, ...) {
  cat("<archery_trajectories>", length(x$trees), "patients,", length(x$event_alphabet),
      "recurrent events\n")
  cat(" fit converged:", x$fit$converged, "in", x$fit$iters, "iterations\n")
  if (!is.null(x$robustness)) {
    cat(" robustness:", x$robustness$n_matching, "/", x$robustness$n_total,
        "patients match a random-init refit\n")
  }
}
