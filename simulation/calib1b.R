# Extend calib.R's tree-data bias estimate from 16 cohorts to 40, null A only.
# The real-data p-value correction rests on this number, and at 16 cohorts its CI
# is +/-2.8 dBIC points. Null B has served its purpose and is dropped, which
# halves the cost per cohort.
#
# Cohorts 1-16 are in calib.rds under the same seeds; this covers 17-40 and is
# pooled with them at scoring time.
suppressPackageStartupMessages(library(archery)); ns <- asNamespace("archery")
source("sim.R"); source("bench_fns.R")

NMC <- 4; R <- 30; B_FROM <- 17; B_TO <- 40
RST <- c(3, 4); IT <- 40; INN <- 15

sim_pl <- function(alpha, items) { out <- integer(0); rem <- items
  while (length(rem)) { pick <- if (length(rem)==1) rem else sample(rem,1,prob=alpha[rem])
    out <- c(out,pick); rem <- setdiff(rem,pick) }; out }

fitpair <- function(ords, K, seed) {
  f1 <- ns$plmix_fit(ords, K, 1, restarts=RST[1], iters=IT, seed=seed+1, inner=INN)
  f2 <- ns$plmix_fit(ords, K, 2, restarts=RST[2], iters=IT, seed=seed+2, inner=INN)
  list(dBIC = f1$BIC - f2$BIC, alpha = f1$alpha[[1]]) }

have <- if (file.exists("calib1b.rds")) readRDS("calib1b.rds") else NULL
OUT  <- if (is.null(have)) list() else split(have, seq_len(nrow(have)))
done <- if (is.null(have)) integer(0) else have$b
t0 <- Sys.time()

for (b in B_FROM:B_TO) {
  if (b %in% done) next
  seed <- 31000 + b                       # same seed scheme as calib.R
  dl <- sim_cohort(n = 54, G = 1, sep = 0, seed = seed)
  A <- dl$alphabet; K <- length(A); idx <- setNames(seq_len(K), A)

  obs <- lapply(seq_len(NMC), function(m) {
    set.seed(seed * 31 + m)
    o <- draw_orderings(dl, idx, NULL); o <- o[lengths(o) >= 2]
    list(ords = o, fit = fitpair(o, K, seed * 7 + m)) })
  T_obs <- mean(sapply(obs, function(o) o$fit$dBIC))

  nullA <- sapply(seq_len(R), function(r) {
    set.seed(seed * 97 + r); mc <- ((r - 1) %% NMC) + 1
    al <- obs[[mc]]$fit$alpha
    o <- lapply(obs[[mc]]$ords, function(v) if (length(v) < 2) v else sim_pl(al, v))
    o <- o[lengths(o) >= 2]
    fitpair(o, K, seed * 11 + r)$dBIC })

  OUT[[length(OUT)+1]] <- data.frame(b = b, T_obs = T_obs,
    pA = mean(nullA >= T_obs), meanA = mean(nullA), sdA = sd(nullA),
    thrA = quantile(nullA, .95, names = FALSE))
  saveRDS(do.call(rbind, OUT), "calib1b.rds")
  cat(sprintf("b=%2d T_obs %+7.2f  pA %.2f  bias %+6.2f  %.1f min\n",
      b, T_obs, mean(nullA >= T_obs), mean(nullA) - T_obs,
      as.numeric(difftime(Sys.time(), t0, units="mins"))))
}
