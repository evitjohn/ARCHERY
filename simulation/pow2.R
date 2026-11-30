# Resume pow.R: fill the (sep, rep) cells not already in pow.rds.
suppressPackageStartupMessages(library(archery)); ns <- asNamespace("archery")
source("sim.R"); source("bench_fns.R")
NMC <- 8
TARGET <- list("0" = 40, "0.5" = 40, "0.75" = 40)
have <- if (file.exists("pow.rds")) readRDS("pow.rds") else NULL
OUT <- if (is.null(have)) list() else split(have, seq_len(nrow(have)))
done <- if (is.null(have)) character(0) else unique(paste(have$sep, have$rep))
for (sk in names(TARGET)) { sep <- as.numeric(sk)
  for (r in seq_len(TARGET[[sk]])) {
    if (paste(sep, r) %in% done) next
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
    cat(sprintf("sep=%s rep=%d\n", format(sep), r))
  } }
