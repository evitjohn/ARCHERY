# Resolver comparison with the variance fix: average dBIC over MC tie-break
# draws per dataset (as the real pipeline does), paired across arms.
suppressPackageStartupMessages(library(archery)); ns_pkg <- asNamespace("archery")
source("sim.R"); source("bench_fns.R")
REPS <- 15; NMC <- 5; OUT <- list()
for (sep in c(0, 0.5, 0.75, 1)) for (r in seq_len(REPS)) {
  seed <- 100*sep + r
  dl <- sim_cohort(n=54, G=if(sep==0) 1 else 2, sep=sep, seed=seed)
  A <- dl$alphabet; K <- length(A); idx <- setNames(seq_len(K), A)
  set.seed(seed); o0 <- draw_orderings(dl, idx); o0 <- o0[lengths(o0)>=2]
  a0 <- ns_pkg$pl_fit(o0, K)$alpha; names(a0) <- A; a0 <- a0/sum(a0)
  true_rank <- setNames(dl$truth$EM$rank, dl$truth$EM$event)[A]
  prefs <- list(none=NULL, resolver=a0, oracle=setNames(1/true_rank^1.5, A))
  for (nm in names(prefs)) {
    st <- t(sapply(seq_len(NMC), function(m) {
      set.seed(seed*31 + m)                      # same tie-break seeds for every arm
      ords <- draw_orderings(dl, idx, prefs[[nm]]); ords <- ords[lengths(ords)>=2]
      f1 <- ns_pkg$plmix_fit(ords, K, 1, restarts=3, iters=40, seed=seed+m, inner=15)
      f2 <- ns_pkg$plmix_fit(ords, K, 2, restarts=4, iters=40, seed=seed+m+1, inner=15)
      c(dBIC=f1$BIC-f2$BIC, ARI=ari(f2$assign, dl$truth$group[names(ords)])) }))
    OUT[[length(OUT)+1]] <- data.frame(sep=sep, rep=r, arm=nm, dBIC=mean(st[,"dBIC"]),
      dBIC_sd=sd(st[,"dBIC"]), ARI=mean(st[,"ARI"]))
  }
  cat("."); flush.console()
}
R <- do.call(rbind, OUT); saveRDS(R, "res_test2.rds"); cat("\n")
cat("Within-dataset SD of dBIC across tie-break draws (the variance a single draw carries):\n")
print(round(tapply(R$dBIC_sd, list(R$arm, R$sep), mean), 1))
thr <- tapply(R$dBIC[R$sep==0], R$arm[R$sep==0], quantile, 0.95)
cat("\nPower (threshold = that arm's 95th pct at sep=0):\n")
for (a in unique(R$arm)) { d <- R[R$arm==a,]
  cat(sprintf("%-9s power: %s | ARI: %s\n", a,
    paste(names(tapply(d$dBIC>thr[a], d$sep, mean)), round(tapply(d$dBIC>thr[a], d$sep, mean),2), sep=":", collapse=" "),
    paste(names(tapply(d$ARI, d$sep, mean)), round(tapply(d$ARI, d$sep, mean),2), sep=":", collapse=" "))) }
cat("\nPaired dBIC differences vs no resolution (mean, and sign test p):\n")
w <- reshape(R[,c("sep","rep","arm","dBIC")], idvar=c("sep","rep"), timevar="arm", direction="wide")
for (a in c("dBIC.resolver","dBIC.oracle")) for (s in c(0.5,0.75,1)) {
  d <- w[w$sep==s,]; df <- d[[a]] - d$dBIC.none
  cat(sprintf("  %-14s sep=%.2f: mean %+6.1f  (better in %d/%d, p=%.3f)\n", sub("dBIC.","",a), s,
    mean(df), sum(df>0), length(df), binom.test(sum(df>0), length(df))$p.value)) }
