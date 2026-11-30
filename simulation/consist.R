# Does the oracle's gain come from CORRECT order information, or merely from
# making tie-breaks CONSISTENT across patients?
#   none        : uniform ties
#   fixed_rand  : one random permutation of the alphabet, same for every patient,
#                 drawn per cohort and independent of the truth
#   reversed    : the exact reverse of the true order (maximally wrong, fully consistent)
#   oracle      : the true (group-1) population order
# If fixed_rand and reversed gain as much as oracle, the gain is consistency,
# not information, and the recommendation changes.
suppressPackageStartupMessages(library(archery)); ns <- asNamespace("archery")
source("sim.R"); source("bench_fns.R")
args <- commandArgs(TRUE)
REPS <- if (length(args) >= 1) as.integer(args[1]) else 20
NMC  <- if (length(args) >= 2) as.integer(args[2]) else 5
SEPS <- if (length(args) >= 3) as.numeric(strsplit(args[3], ",")[[1]]) else c(0, 0.75)
OUT <- list()
for (sep in SEPS) for (r in seq_len(REPS)) {
  seed <- 5000 + 100 * sep + r
  dl <- sim_cohort(n = 54, G = if (sep == 0) 1 else 2, sep = sep, seed = seed)
  A <- dl$alphabet; K <- length(A); idx <- setNames(seq_len(K), A)
  true_rank <- setNames(dl$truth$EM$rank, dl$truth$EM$event)[A]
  set.seed(seed * 101); rand_rank <- setNames(sample(seq_len(K)), A)
  prefs <- list(none = NULL,
                fixed_rand = 1 / rand_rank^1.5,
                reversed   = 1 / ((K + 1 - rank(true_rank))^1.5),
                oracle     = 1 / true_rank^1.5)
  for (nm in names(prefs)) {
    p <- prefs[[nm]]; if (!is.null(p)) names(p) <- A
    st <- t(sapply(seq_len(NMC), function(m) {
      set.seed(seed * 31 + m)
      ords <- draw_orderings(dl, idx, p); ords <- ords[lengths(ords) >= 2]
      f1 <- ns$plmix_fit(ords, K, 1, restarts = 3, iters = 40, seed = seed + m, inner = 15)
      f2 <- ns$plmix_fit(ords, K, 2, restarts = 4, iters = 40, seed = seed + m + 1, inner = 15)
      c(dBIC = f1$BIC - f2$BIC, ARI = ari(f2$assign, dl$truth$group[names(ords)]),
        tau = cor(rank(-f1$alpha[[1]]), true_rank, method = "kendall")) }))
    OUT[[length(OUT) + 1]] <- data.frame(sep = sep, rep = r, arm = nm,
      dBIC = mean(st[, "dBIC"]), ARI = mean(st[, "ARI"]), tau = mean(st[, "tau"]))
  }
  saveRDS(do.call(rbind, OUT), "consist.rds")
  cat(sprintf("sep=%s rep=%d\n", format(sep), r))
}
