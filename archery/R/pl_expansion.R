#' Build a PL-based tie resolver from a Stage 1 `archery_ordering`
#'
#' Resolves co-clonal (same-cluster) ties using the population-level PL
#' consensus ordering -- REVOLVER's "expansion" feature. Only applied to
#' pairs where BOTH items are confidently ranked (rank SD below
#' `sd_threshold`) AND separated by more than their combined uncertainty
#' (not an arbitrary flat cutoff -- verified during development that a
#' flat "1 full rank position" threshold incorrectly excluded a pair whose
#' true gap was 0.94 but individually very well-resolved; comparing the
#' gap to the pooled standard error catches this correctly).
#'
#' @param ordering An `archery_ordering` object from `archery_order()`.
#'   Must have converged to a single ordering (all MC draws selecting
#'   G=1) -- if G>1 was selected in some draws, there is no single
#'   consensus rank to resolve ties with, and this returns a resolver
#'   that never resolves anything (with a warning).
#' @param item_map Optional function mapping an event name in your
#'   trajectory alphabet to its corresponding name in the ordering
#'   alphabet, for cases where the two use different granularity (e.g.
#'   trajectories track "GENE_A_FRAME_SHIFT_DEL" but the ordering was fit at
#'   gene level, "GENE_A"). Default is the identity function (same alphabet
#'   in both).
#' @param sd_threshold Rank SD below which an item is "confident" enough
#'   to use for tie resolution. Default 1.5.
#' @return A resolver function to pass to `archery_cluster(pl_resolver = )`.
#' @export
archery_pl_resolver <- function(ordering, item_map = identity, sd_threshold = 1.5) {
  if (is.null(ordering$consensus)) {
    warning("archery_pl_resolver(): the supplied ordering has no single consensus ",
            "(mixture selected G>1 in some MC draws) -- returning a resolver that ",
            "will not resolve any ties.", call. = FALSE)
    return(function(events) NULL)
  }
  pl_mean_rank <- stats::setNames(ordering$consensus$mean_rank, ordering$consensus$event)
  pl_sd_rank   <- stats::setNames(ordering$consensus$sd_rank, ordering$consensus$event)
  confident <- names(pl_sd_rank)[pl_sd_rank < sd_threshold]

  function(events) {
    if (length(events) < 2) return(NULL)
    pl_ids <- vapply(events, item_map, character(1))
    eligible <- pl_ids %in% confident
    if (sum(eligible) < 2) return(NULL)
    ev <- events[eligible]; pid <- pl_ids[eligible]
    pairs <- NULL
    for (a in seq_along(ev)) for (b in seq_along(ev)) {
      if (a >= b) next
      ra <- pl_mean_rank[pid[a]]; rb <- pl_mean_rank[pid[b]]
      sa <- pl_sd_rank[pid[a]];   sb <- pl_sd_rank[pid[b]]
      pooled_se <- sqrt(sa^2 + sb^2)
      if (abs(ra - rb) <= pooled_se) next
      if (ra < rb) pairs <- rbind(pairs, data.frame(x = ev[a], y = ev[b]))
      else         pairs <- rbind(pairs, data.frame(x = ev[b], y = ev[a]))
    }
    pairs
  }
}
