#' ARCHERY: Aggregating Repeated Cancer Heterogeneity via Evolutionary
#' Reconstruction analYsis
#'
#' Two-stage analysis of multi-region tumour sequencing data: population-level
#' event ordering (Plackett-Luce mixture; [archery_order()]) and repeated
#' evolutionary trajectory detection (REVOLVER-style transfer learning;
#' [archery_trajectories()], [archery_order_distance()], [archery_cluster()]).
#'
#' @keywords internal
#' @importFrom stats hclust as.dist runif setNames sd
#' @importFrom utils head
"_PACKAGE"

# Run `expr` with a fixed seed without disturbing the caller's RNG stream.
# Used wherever the package needs reproducible randomness internally, so a
# user's own set.seed() sequence is not silently perturbed by calling us.
.with_seed <- function(seed, expr) {
  if (exists(".Random.seed", envir = .GlobalEnv)) {
    old <- get(".Random.seed", envir = .GlobalEnv)
    on.exit(assign(".Random.seed", old, envir = .GlobalEnv), add = TRUE)
  } else {
    on.exit(rm(".Random.seed", envir = .GlobalEnv), add = TRUE)
  }
  set.seed(seed)
  expr
}
