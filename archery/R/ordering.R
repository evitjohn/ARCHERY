#' Default event tiers derived from cluster + CCF alone.
#'
#' Tier 0 = root cluster (clonal). Non-root clusters are ranked by
#' descending mean CCF into tiers 1, 2, 3... This is a general-purpose
#' approximation usable from just the simple schema (cluster + CCF) --
#' it does not require raw CN segments or branch depth. If you have richer
#' timing information (e.g. WGD-aware early/late-clonal splitting, or
#' branch-depth-ordered subclonal tiers), build your own tiers data.frame
#' with columns (patient, event, tier) and pass it to `archery_order()`
#' via `tiers =` instead of relying on this default.
#'
#' @param cohort An `archery_cohort` object.
#' @return A data.frame(patient, event, tier).
#' @export
archery_default_tiers <- function(cohort) {
  rows <- vector("list", 0)
  for (p in names(cohort$patients)) {
    pt <- cohort$patients[[p]]
    cluster_mean_ccf <- rowMeans(pt$M)
    non_root <- setdiff(pt$clusters, pt$root)
    ranked <- non_root[order(-cluster_mean_ccf[non_root])]
    tier_of <- setNames(c(0L, seq_along(ranked)), c(pt$root, ranked))
    for (cl in names(pt$events_by_cluster)) {
      ev <- pt$events_by_cluster[[cl]]
      if (!length(ev)) next
      rows[[length(rows) + 1]] <- data.frame(
        patient = p, event = ev, tier = tier_of[[cl]], stringsAsFactors = FALSE
      )
    }
  }
  do.call(rbind, rows)
}

#' One Monte-Carlo ordering draw for one patient: sort by tier, randomize
#' within tier. `unobserved` controls how events absent from this patient
#' are handled -- verified during development that restarts and MC count
#' matter more for the mixture fit than this choice does, but "notIncluded"
#' (partial ranking, missing events simply omitted) was the most stable of
#' the three across repeated testing.
#' @keywords internal
sample_ordering <- function(tiers, item_index,
                             unobserved = c("notIncluded", "end", "interspersed")) {
  unobserved <- match.arg(unobserved)
  d <- tiers[tiers$event %in% names(item_index), , drop = FALSE]
  if (!nrow(d)) return(integer(0))
  d <- d[order(d$tier, stats::runif(nrow(d))), ]
  ord <- unname(item_index[d$event]); ord <- ord[!duplicated(ord)]
  miss <- setdiff(unname(item_index), ord)
  if (unobserved == "end" && length(miss)) {
    ord <- c(ord, sample(miss))
  } else if (unobserved == "interspersed" && length(miss)) {
    miss <- sample(miss)
    pos <- sort(sample(seq_len(length(ord) + length(miss)), length(miss)))
    out <- integer(length(ord) + length(miss))
    out[pos] <- miss; out[-pos] <- ord
    ord <- out
  }
  ord
}

#' Stage 1: population-level evolutionary event ordering
#'
#' Fits a Plackett-Luce mixture model to partial event rankings derived
#' from each patient's clonal/subclonal structure, to find a consensus
#' ordering of recurrent events across the cohort.
#'
#' @param cohort An `archery_cohort` object.
#' @param tiers Optional pre-built tiers data.frame (patient, event, tier)
#'   -- overrides the default CCF-rank-based tiering from `archery_cohort`.
#'   Use this if you have richer timing information available.
#' @param min_recurrence Minimum number of patients an event must appear in
#'   to be included in the ordering alphabet. Default 4 -- verified during
#'   development that items below this show rank-position standard
#'   deviations of 6+ (essentially unresolved); lower this only if you
#'   understand that tradeoff.
#' @param unobserved Censoring mode for events missing from a patient. See
#'   `sample_ordering()`. Default "notIncluded", the most stable of the
#'   three options across repeated testing during development.
#' @param n_mc Number of Monte Carlo ordering draws. Default 16.
#' @param restarts EM restarts per draw, per mixture component count.
#'   **Do not lower this without understanding why**: restarts=1 was
#'   verified during development to show a ~65 BIC-point spread from
#'   initialization alone at G=2 (the single-population G=1 fit is provably
#'   stable regardless, since that likelihood is concave; only the mixture
#'   fits are sensitive). Default 10 was the minimum found to reliably
#'   reach the global optimum in that test.
#' @param g_max Maximum number of mixture components (candidate trajectory
#'   "modes") to test via BIC. Default 3.
#' @param verbose Print progress per MC draw. Default TRUE.
#' @param seed Optional integer. If supplied, the Monte Carlo tie-breaking
#'   draws are made reproducible, without altering the caller's RNG state.
#' @return An object of class `archery_ordering`.
#' @export
archery_order <- function(cohort, tiers = NULL, min_recurrence = 4,
                           unobserved = "notIncluded", n_mc = 16, restarts = 10,
                           g_max = 3, verbose = TRUE, seed = NULL) {
  if (!is.null(seed)) {
    return(.with_seed(seed, archery_order(cohort, tiers, min_recurrence, unobserved,
                                           n_mc, restarts, g_max, verbose, seed = NULL)))
  }
  if (restarts < 10) {
    warning("archery_order(): restarts < 10 -- verified during development that ",
            "mixture fits (G>=2) can show large BIC swings from EM initialization ",
            "alone below this. Proceed only if you understand this tradeoff.",
            call. = FALSE)
  }

  if (is.null(tiers)) tiers <- archery_default_tiers(cohort)

  ev_counts <- table(unique(tiers[, c("patient", "event")])$event)
  ITEMS <- sort(names(ev_counts)[ev_counts >= min_recurrence])
  if (length(ITEMS) < 2) {
    stop("archery_order(): fewer than 2 events clear min_recurrence=", min_recurrence,
         ". Lower min_recurrence or check your driver alphabet.", call. = FALSE)
  }
  item_index <- setNames(seq_along(ITEMS), ITEMS)
  K <- length(ITEMS)
  PATIENTS <- names(cohort$patients)
  tl <- split(tiers, tiers$patient)

  bic <- matrix(NA, n_mc, g_max)
  ASSIGN <- vector("list", n_mc); ALPHA <- vector("list", n_mc)
  for (mc in seq_len(n_mc)) {
    ords <- lapply(PATIENTS, function(p) {
      d <- tl[[p]]; if (is.null(d)) return(integer(0))
      sample_ordering(d, item_index, unobserved)
    })
    names(ords) <- PATIENTS
    ok <- vapply(ords, length, 1L) >= 2
    oo <- ords[ok]
    fits <- lapply(seq_len(g_max), function(G)
      plmix_fit(oo, K, G, restarts = restarts, iters = 40, seed = mc * 100 + G, inner = 15))
    bic[mc, ] <- vapply(fits, function(f) f$BIC, numeric(1))
    bg <- which.min(bic[mc, ])
    ASSIGN[[mc]] <- stats::setNames(fits[[bg]]$assign, names(oo))
    ALPHA[[mc]] <- fits[[bg]]$alpha
    if (verbose) cat(sprintf("  MC %2d/%d: G=%d selected (BIC: %s)\n",
                              mc, n_mc, bg, paste(round(bic[mc, ], 1), collapse = ", ")))
  }

  g_selected <- apply(bic, 1, which.min)
  alphas <- sapply(seq_len(n_mc), function(i) if (g_selected[i] == 1) ALPHA[[i]][[1]] else NA)
  consensus <- NULL
  if (all(g_selected == 1)) {
    alpha_mat <- sapply(ALPHA, function(a) a[[1]]); rownames(alpha_mat) <- ITEMS
    rank_mat <- apply(-alpha_mat, 2, rank)
    consensus <- data.frame(
      event = ITEMS, mean_rank = rowMeans(rank_mat), sd_rank = apply(rank_mat, 1, sd),
      mean_alpha = rowMeans(alpha_mat)
    )
    consensus <- consensus[order(consensus$mean_rank), ]
    consensus$confident <- consensus$sd_rank < 1.5
  }

  structure(list(bic = bic, g_selected = g_selected, assign = ASSIGN, alpha = ALPHA,
                 items = ITEMS, item_index = item_index, consensus = consensus,
                 n_mc = n_mc, restarts = restarts, unobserved = unobserved),
            class = "archery_ordering")
}

#' @export
print.archery_ordering <- function(x, ...) {
  cat("<archery_ordering>", length(x$items), "items,", x$n_mc, "MC draws, G selected:",
      paste(x$g_selected, collapse = ","), "\n")
  if (!is.null(x$consensus)) {
    cat("\nConsensus ordering (* = confident, rank SD < 1.5):\n")
    for (i in seq_len(nrow(x$consensus))) {
      r <- x$consensus[i, ]
      cat(sprintf("  %2d. %-20s rank=%.1f (sd %.2f)%s\n", i, r$event, r$mean_rank,
                  r$sd_rank, if (r$confident) " *" else ""))
    }
  } else {
    cat("  (mixture selected in some draws -- no single consensus ordering; inspect $bic)\n")
  }
}
