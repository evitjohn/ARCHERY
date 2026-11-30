# Why does the resolver hurt? Test shrinkage of the consensus tie-break.
suppressPackageStartupMessages(library(archery)); ns_pkg <- asNamespace("archery")
source("sim.R"); source("bench_fns.R")
REPS <- 12; OUT <- list()
for (n in c(54)) for (sep in c(0, 0.5, 0.75, 1)) for (r in seq_len(REPS)) {
  seed <- 1000*n + 100*sep + r
  dl <- sim_cohort(n=n, G=if(sep==0) 1 else 2, sep=sep, seed=seed)
  A <- dl$alphabet; K <- length(A); idx <- setNames(seq_len(K), A)
  set.seed(seed)
  o0 <- draw_orderings(dl, idx); o0 <- o0[lengths(o0)>=2]
  a0 <- ns_pkg$pl_fit(o0, K)$alpha; names(a0) <- A; a0 <- a0/sum(a0)
  unif <- setNames(rep(1/K, K), A)
  for (lam in c(0, 0.25, 0.5, 1)) {
    pref <- (1-lam)*unif + lam*a0
    set.seed(seed+7)
    ords <- draw_orderings(dl, idx, pref); ords <- ords[lengths(ords)>=2]
    f1 <- ns_pkg$plmix_fit(ords, K, 1, restarts=3, iters=40, seed=seed, inner=15)
    f2 <- ns_pkg$plmix_fit(ords, K, 2, restarts=4, iters=40, seed=seed+1, inner=15)
    OUT[[length(OUT)+1]] <- data.frame(n=n, sep=sep, rep=r, lambda=lam, dBIC=f1$BIC-f2$BIC,
      ARI=ari(f2$assign, dl$truth$group[names(ords)]))
  }
  cat("."); flush.console()
}
R <- do.call(rbind, OUT); saveRDS(R, "res_test.rds"); cat("\n")
thr <- tapply(R$dBIC[R$sep==0], R$lambda[R$sep==0], quantile, 0.95)
for (lam in unique(R$lambda)) { d <- R[R$lambda==lam,]
  pw <- tapply(d$dBIC > thr[as.character(lam)], d$sep, mean)
  ar <- tapply(d$ARI, d$sep, mean)
  cat(sprintf("lambda=%.2f  power: %s | ARI: %s\n", lam,
    paste(names(pw), round(pw,2), sep=":", collapse=" "), paste(names(ar), round(ar,2), sep=":", collapse=" "))) }
