# =====================================================================
# calib.R found both PL nulls sit ~5 dBIC points BELOW the observed
# statistic's own distribution under a true one-group null, making the
# test anti-conservative. The structure-preserving PL null (null B) did
# not fix it, which points at the PL assumption itself rather than at
# tie handling: sim_cohort generates tree-structured evolution, whose
# induced ordering distribution is only approximately Plackett-Luce.
#
# This adds the third null the pipeline actually offers and that calib.R
# did not test: the WITHIN-PATIENT PERMUTATION null, which shuffles which
# driver sits on which clone and preserves trees, clone sizes, event sets
# and tie structure, so it makes no PL assumption at all. If it is
# calibrated where the parametric bootstrap is not, it should be the
# primary test rather than the second null.
#
# Same seeds and same cohorts as calib.R, so T_obs is reused and the
# three nulls are directly comparable.
# =====================================================================
suppressPackageStartupMessages(library(archery)); ns <- asNamespace("archery")
source("sim.R"); source("bench_fns.R")

NMC <- 4; R <- 30; B <- 16
RST <- c(3, 4); IT <- 40; INN <- 15

fitpair <- function(ords, K, seed) {
  f1 <- ns$plmix_fit(ords, K, 1, restarts = RST[1], iters = IT, seed = seed + 1, inner = INN)
  f2 <- ns$plmix_fit(ords, K, 2, restarts = RST[2], iters = IT, seed = seed + 2, inner = INN)
  f1$BIC - f2$BIC }

# shuffle event -> clone within each patient, exactly as 02_ordering.R does
perm_dl <- function(dl, seed) { set.seed(seed)
  for (p in names(dl$patients)) {
    ev <- dl$patients[[p]]$events; a <- which(ev$in_alphabet)
    if (length(a) > 1) ev$clone[a] <- sample(ev$clone[a])
    dl$patients[[p]]$events <- ev }
  dl }

have <- if (file.exists("calib2.rds")) readRDS("calib2.rds") else NULL
OUT  <- if (is.null(have)) list() else split(have, seq_len(nrow(have)))
done <- if (is.null(have)) integer(0) else have$b
t0 <- Sys.time()

for (b in seq_len(B)) {
  if (b %in% done) next
  seed <- 31000 + b                                   # same cohorts as calib.R
  dl <- sim_cohort(n = 54, G = 1, sep = 0, seed = seed)
  A <- dl$alphabet; K <- length(A); idx <- setNames(seq_len(K), A)

  T_obs <- mean(sapply(seq_len(NMC), function(m) {    # same draw seeds as calib.R
    set.seed(seed * 31 + m)
    o <- draw_orderings(dl, idx, NULL); o <- o[lengths(o) >= 2]
    fitpair(o, K, seed * 7 + m) }))

  nullC <- sapply(seq_len(R), function(r) {
    dp <- perm_dl(dl, seed * 61 + r)
    set.seed(seed * 67 + r)
    o <- draw_orderings(dp, idx, NULL); o <- o[lengths(o) >= 2]
    fitpair(o, K, seed * 17 + r) })

  OUT[[length(OUT) + 1]] <- data.frame(b = b, T_obs = T_obs,
    pC = mean(nullC >= T_obs), thrC = quantile(nullC, .95, names = FALSE),
    meanC = mean(nullC), sdC = sd(nullC))
  saveRDS(do.call(rbind, OUT), "calib2.rds")
  cat(sprintf("b=%2d T_obs %+7.2f  pC %.2f  meanC %+7.2f sdC %5.2f  %.1f min\n",
      b, T_obs, mean(nullC >= T_obs), mean(nullC), sd(nullC),
      as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
