# EM-restart sensitivity, exactly paired.
# For each cohort and each tie-break draw, fit the SAME orderings at the
# published setting (3/4 restarts, 40 iters, inner 15) and at a high setting
# (12/16, 120, 30). Per-draw dBIC is recorded for both, so the paired
# difference isolates the optimiser. Null (sep=0) is re-estimated at both
# settings, so each has its own calibrated threshold.
suppressPackageStartupMessages(library(archery)); ns <- asNamespace("archery")
source("sim.R"); source("bench_fns.R")
NMC <- 4
LO <- c(r1=3, r2=4, it=40, inn=15); HI <- c(r1=12, r2=16, it=120, inn=30)
TARGET <- list("0" = 20, "0.75" = 20)
have <- if (file.exists("restart2.rds")) readRDS("restart2.rds") else NULL
OUT  <- if (is.null(have)) list() else split(have, seq_len(nrow(have)))
done <- if (is.null(have)) character(0) else unique(paste(have$sep, have$rep))
t0 <- Sys.time()
fit <- function(ords, K, cfg, seed) {
  f1 <- ns$plmix_fit(ords, K, 1, restarts=cfg["r1"], iters=cfg["it"], seed=seed+1, inner=cfg["inn"])
  f2 <- ns$plmix_fit(ords, K, 2, restarts=cfg["r2"], iters=cfg["it"], seed=seed+2, inner=cfg["inn"])
  c(dBIC = f1$BIC - f2$BIC, ll1 = f1$loglik, ll2 = f2$loglik, assign = NA)
}
for (sk in names(TARGET)) { sep <- as.numeric(sk)
  for (r in seq_len(TARGET[[sk]])) {
    if (paste(sep, r) %in% done) next
    seed <- 7000 + 100 * sep + r              # same seeds as pow.R
    dl <- sim_cohort(n = 54, G = if (sep == 0) 1 else 2, sep = sep, seed = seed)
    A <- dl$alphabet; K <- length(A); idx <- setNames(seq_len(K), A)
    for (m in seq_len(NMC)) {
      set.seed(seed * 31 + m)                 # same draw seeds as pow.R
      ords <- draw_orderings(dl, idx, NULL); ords <- ords[lengths(ords) >= 2]
      lo <- fit(ords, K, LO, seed + m); hi <- fit(ords, K, HI, seed + m)
      OUT[[length(OUT)+1]] <- data.frame(sep=sep, rep=r, draw=m,
        dBIC_lo=lo["dBIC"], dBIC_hi=hi["dBIC"],
        ll1_lo=lo["ll1"], ll1_hi=hi["ll1"], ll2_lo=lo["ll2"], ll2_hi=hi["ll2"])
    }
    saveRDS(do.call(rbind, OUT), "restart2.rds")
    cat(sprintf("sep=%s rep=%d  %.1f min\n", format(sep), r,
                as.numeric(difftime(Sys.time(), t0, units="mins"))))
  } }
