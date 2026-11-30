# =====================================================================
# Is the Stage-1 parametric bootstrap calibrated?
#
# The pipeline's observed statistic is dBIC computed on UNIFORM linear
# extensions of each patient's partial order, averaged over tie-break
# draws. Its null (02_ordering.R) simulates COMPLETE orderings from the
# fitted G=1 alpha on each patient's event set. Those two data types are
# not the same object: the observed orderings carry co-clonal ties
# resolved arbitrarily, the null orderings carry none. If that changes
# the dBIC distribution, the test is mis-calibrated and its p-value does
# not mean what it says.
#
# Test: simulate B cohorts with ONE true group, run the pipeline's own
# observed-statistic and null procedures on each, and ask whether the
# resulting p-values are Uniform(0,1). Under a correct null they must be.
# =====================================================================
suppressPackageStartupMessages(library(archery)); ns <- asNamespace("archery")
source("sim.R"); source("bench_fns.R")

NMC <- 4            # tie-break draws behind the observed statistic
R   <- 30           # bootstrap replicates per cohort
B   <- 16           # null cohorts
RST <- c(3, 4); IT <- 40; INN <- 15

sim_pl <- function(alpha, items) {        # verbatim from 02_ordering.R
  out <- integer(0); rem <- items
  while (length(rem)) {
    pick <- if (length(rem) == 1) rem else sample(rem, 1, prob = alpha[rem])
    out <- c(out, pick); rem <- setdiff(rem, pick) }
  out }

fitpair <- function(ords, K, seed) {
  f1 <- ns$plmix_fit(ords, K, 1, restarts = RST[1], iters = IT, seed = seed + 1, inner = INN)
  f2 <- ns$plmix_fit(ords, K, 2, restarts = RST[2], iters = IT, seed = seed + 2, inner = INN)
  list(dBIC = f1$BIC - f2$BIC, alpha = f1$alpha[[1]]) }

have <- if (file.exists("calib.rds")) readRDS("calib.rds") else NULL
OUT  <- if (is.null(have)) list() else split(have, seq_len(nrow(have)))
done <- if (is.null(have)) integer(0) else have$b
t0 <- Sys.time()

for (b in seq_len(B)) {
  if (b %in% done) next
  seed <- 31000 + b
  dl <- sim_cohort(n = 54, G = 1, sep = 0, seed = seed)   # truth: ONE group
  A <- dl$alphabet; K <- length(A); idx <- setNames(seq_len(K), A)

  # --- observed statistic, exactly as the pipeline computes it ---
  obs <- lapply(seq_len(NMC), function(m) {
    set.seed(seed * 31 + m)
    o <- draw_orderings(dl, idx, NULL); o <- o[lengths(o) >= 2]
    list(ords = o, fit = fitpair(o, K, seed * 7 + m)) })
  T_obs <- mean(sapply(obs, function(o) o$fit$dBIC))

  # --- null A: the pipeline's own bootstrap (complete PL orderings) ---
  nullA <- sapply(seq_len(R), function(r) {
    set.seed(seed * 97 + r); mc <- ((r - 1) %% NMC) + 1
    al <- obs[[mc]]$fit$alpha
    o <- lapply(obs[[mc]]$ords, function(v) if (length(v) < 2) v else sim_pl(al, v))
    o <- o[lengths(o) >= 2]
    fitpair(o, K, seed * 11 + r)$dBIC })

  # --- null B: structure-preserving (PL-weighted linear extensions of the
  #     patient's own partial order, so ties survive) ---
  nullB <- sapply(seq_len(R), function(r) {
    set.seed(seed * 89 + r); mc <- ((r - 1) %% NMC) + 1
    al <- obs[[mc]]$fit$alpha; names(al) <- A
    o <- draw_orderings(dl, idx, al); o <- o[lengths(o) >= 2]
    fitpair(o, K, seed * 13 + r)$dBIC })

  OUT[[length(OUT) + 1]] <- data.frame(
    b = b, T_obs = T_obs,
    pA = mean(nullA >= T_obs), pB = mean(nullB >= T_obs),
    thrA = quantile(nullA, .95, names = FALSE), thrB = quantile(nullB, .95, names = FALSE),
    meanA = mean(nullA), meanB = mean(nullB),
    sdA = sd(nullA), sdB = sd(nullB))
  saveRDS(do.call(rbind, OUT), "calib.rds")
  cat(sprintf("b=%2d T_obs %+7.2f  pA %.2f pB %.2f  sdA %5.2f sdB %5.2f  %.1f min\n",
      b, T_obs, mean(nullA >= T_obs), mean(nullB >= T_obs), sd(nullA), sd(nullB),
      as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
