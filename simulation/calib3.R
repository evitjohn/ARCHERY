# =====================================================================
# calib.R / calib2.R: all three nulls sit ~5 dBIC points below the
# observed statistic's own distribution under a true one-group null
# (A -5.39, B -4.72, C -5.45), and the permutation null -- which makes no
# Plackett-Luce assumption at all -- is indistinguishable from the
# parametric one (-0.07, CI -1.35 to +1.22). So neither the PL assumption
# nor the tie handling explains the bias. What the three nulls share is
# that each destroys PATIENT-LEVEL variation in ordering tendency, which
# exists in tree-generated cohorts even when there is one group.
#
# This isolates that. The observed cohort is generated from ONE
# Plackett-Luce population directly, with no trees and no ties, so the
# data satisfy the bootstrap's null model exactly. Event-set sizes are
# taken from a simulated cohort so the design matches.
#
#   p-values uniform here  -> the bootstrap is correct and the bias in
#                             calib/calib2 is entirely model misspecification:
#                             tree-induced overdispersion relative to PL.
#   p-values still low     -> a plug-in bias is present too, and the
#                             remedy is a double bootstrap, not a better model.
# =====================================================================
suppressPackageStartupMessages(library(archery)); ns <- asNamespace("archery")
source("sim.R"); source("bench_fns.R")

R <- 30; B <- 40
RST <- c(3, 4); IT <- 40; INN <- 15

sim_pl <- function(alpha, items) { out <- integer(0); rem <- items
  while (length(rem)) { pick <- if (length(rem)==1) rem else sample(rem,1,prob=alpha[rem])
    out <- c(out,pick); rem <- setdiff(rem,pick) }; out }

fit <- function(ords, K, seed) {
  f1 <- ns$plmix_fit(ords, K, 1, restarts=RST[1], iters=IT, seed=seed+1, inner=INN)
  f2 <- ns$plmix_fit(ords, K, 2, restarts=RST[2], iters=IT, seed=seed+2, inner=INN)
  list(dBIC = f1$BIC - f2$BIC, alpha = f1$alpha[[1]],
       ari = ari(f2$assign, rep(1, length(ords)))) }

have <- if (file.exists("calib3.rds")) readRDS("calib3.rds") else NULL
OUT  <- if (is.null(have)) list() else split(have, seq_len(nrow(have)))
done <- if (is.null(have)) integer(0) else have$b
t0 <- Sys.time()

for (b in seq_len(B)) {
  if (b %in% done) next
  seed <- 41000 + b
  # event-set sizes and alphabet from a simulated cohort, so the design matches
  dl <- sim_cohort(n = 54, G = 1, sep = 0, seed = 31000 + ((b - 1) %% 16) + 1)
  A <- dl$alphabet; K <- length(A); idx <- setNames(seq_len(K), A)
  set.seed(seed)
  items <- lapply(dl$patients, function(pt) {
    e <- unique(pt$events$event[pt$events$in_alphabet]); unname(idx[e]) })
  items <- items[lengths(items) >= 2]
  # ONE true PL population. The rank order is a seeded random permutation of
  # the alphabet: any order serves, since the only thing being tested is that
  # the data come from a single PL. (Reading it off dl$truth$EM gave NA for
  # events present in the alphabet but absent from that table.)
  set.seed(seed * 5)
  rk <- setNames(sample(seq_len(K)), A)
  alpha <- 1 / rk^1.1; alpha <- alpha / sum(alpha)
  stopifnot(!any(is.na(alpha)), length(alpha) == K)

  set.seed(seed * 3)
  ords <- lapply(items, function(v) sim_pl(alpha, v))
  o1 <- fit(ords, K, seed * 7)
  T_obs <- o1$dBIC

  nullA <- sapply(seq_len(R), function(r) {
    set.seed(seed * 97 + r)
    o <- lapply(items, function(v) sim_pl(o1$alpha, v))
    fit(o, K, seed * 11 + r)$dBIC })

  OUT[[length(OUT)+1]] <- data.frame(b = b, T_obs = T_obs,
    pA = mean(nullA >= T_obs), meanA = mean(nullA), sdA = sd(nullA),
    thrA = quantile(nullA, .95, names = FALSE))
  saveRDS(do.call(rbind, OUT), "calib3.rds")
  cat(sprintf("b=%2d T_obs %+7.2f  pA %.2f  meanA %+7.2f sdA %5.2f  %.1f min\n",
      b, T_obs, mean(nullA >= T_obs), mean(nullA), sd(nullA),
      as.numeric(difftime(Sys.time(), t0, units="mins"))))
}
