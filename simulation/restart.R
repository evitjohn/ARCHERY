# EM-restart sensitivity: does the headline power number depend on the optimiser setting?
# Re-estimates BOTH the null threshold and the alternative under high-restart settings,
# none arm only, so the comparison is internally calibrated.
suppressPackageStartupMessages(library(archery)); ns <- asNamespace("archery")
source("sim.R"); source("bench_fns.R")
NMC <- 6
R1 <- 12; R2 <- 16; IT <- 120; INN <- 30   # vs 3/4, 40, 15 in pow.R
TARGET <- list("0" = 30, "0.75" = 30)
have <- if (file.exists("restart.rds")) readRDS("restart.rds") else NULL
OUT  <- if (is.null(have)) list() else split(have, seq_len(nrow(have)))
done <- if (is.null(have)) character(0) else unique(paste(have$sep, have$rep))
for (sk in names(TARGET)) { sep <- as.numeric(sk)
  for (r in seq_len(TARGET[[sk]])) {
    if (paste(sep, r) %in% done) next
    seed <- 7000 + 100 * sep + r          # SAME seeds as pow.R -> paired with it
    dl <- sim_cohort(n = 54, G = if (sep == 0) 1 else 2, sep = sep, seed = seed)
    A <- dl$alphabet; K <- length(A); idx <- setNames(seq_len(K), A)
    st <- t(sapply(seq_len(NMC), function(m) {
      set.seed(seed * 31 + m)             # SAME draw seeds as pow.R
      ords <- draw_orderings(dl, idx, NULL); ords <- ords[lengths(ords) >= 2]
      f1 <- ns$plmix_fit(ords, K, 1, restarts = R1, iters = IT, seed = seed + m,     inner = INN)
      f2 <- ns$plmix_fit(ords, K, 2, restarts = R2, iters = IT, seed = seed + m + 1, inner = INN)
      c(dBIC = f1$BIC - f2$BIC, ARI = ari(f2$assign, dl$truth$group[names(ords)])) }))
    OUT[[length(OUT) + 1]] <- data.frame(sep = sep, rep = r, arm = "none_hi",
      dBIC = mean(st[, "dBIC"]), dBIC_sd = sd(st[, "dBIC"]), ARI = mean(st[, "ARI"]))
    saveRDS(do.call(rbind, OUT), "restart.rds")
    cat(sprintf("sep=%s rep=%d\n", format(sep), r))
  } }
