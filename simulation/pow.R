# Pin down detection power at n = 54 for the two arms that matter, with more
# replicates and more MC draws than res3.  Arms: none (uniform ties), oracle.
suppressPackageStartupMessages(library(archery)); ns <- asNamespace("archery")
source("sim.R"); source("bench_fns.R")
args <- commandArgs(TRUE)
REPS <- if (length(args) >= 1) as.integer(args[1]) else 40
NMC  <- if (length(args) >= 2) as.integer(args[2]) else 8
SEPS <- if (length(args) >= 3) as.numeric(strsplit(args[3], ",")[[1]]) else c(0, 0.5, 0.75, 1)
OUT <- list()
for (sep in SEPS) for (r in seq_len(REPS)) {
  seed <- 7000 + 100 * sep + r
  dl <- sim_cohort(n = 54, G = if (sep == 0) 1 else 2, sep = sep, seed = seed)
  A <- dl$alphabet; K <- length(A); idx <- setNames(seq_len(K), A)
  true_rank <- setNames(dl$truth$EM$rank, dl$truth$EM$event)[A]
  for (nm in c("none", "oracle")) {
    pref <- if (nm == "oracle") setNames(1 / true_rank^1.5, A) else NULL
    st <- t(sapply(seq_len(NMC), function(m) {
      set.seed(seed * 31 + m)
      ords <- draw_orderings(dl, idx, pref); ords <- ords[lengths(ords) >= 2]
      f1 <- ns$plmix_fit(ords, K, 1, restarts = 3, iters = 40, seed = seed + m, inner = 15)
      f2 <- ns$plmix_fit(ords, K, 2, restarts = 4, iters = 40, seed = seed + m + 1, inner = 15)
      c(dBIC = f1$BIC - f2$BIC, ARI = ari(f2$assign, dl$truth$group[names(ords)])) }))
    OUT[[length(OUT) + 1]] <- data.frame(sep = sep, rep = r, arm = nm,
      dBIC = mean(st[, "dBIC"]), dBIC_sd = sd(st[, "dBIC"]), ARI = mean(st[, "ARI"]))
  }
  saveRDS(do.call(rbind, OUT), "pow.rds")
  cat(sprintf("sep=%s rep=%d\n", format(sep), r)); flush.console()
}
