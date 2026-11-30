R <- readRDS("res3.rds")
w <- reshape(R[,c("sep","rep","arm","dBIC")], idvar=c("sep","rep"), timevar="arm", direction="wide")
w <- w[complete.cases(w),]
cat("Paired gain over `none`: mean +- SE, and 95% CI\n")
for (s in sort(unique(w$sep))) { d <- w[w$sep==s,]
  cat(sprintf(" sep %.2f (n=%d):\n", s, nrow(d)))
  for (a in c("current","bootstrap","shrunk","oracle")) {
    x <- d[[paste0("dBIC.",a)]] - d$dBIC.none
    ci <- t.test(x)$conf.int
    cat(sprintf("   %-10s %+6.2f +- %.2f   95%% CI [%+.1f, %+.1f]\n", a, mean(x), sd(x)/sqrt(length(x)), ci[1], ci[2])) } }
# pooled across sep>0, as a fraction of the oracle gain in the same cohorts
cat("\nPooled over sep > 0 (41 cohorts), gain as share of the oracle's gain in the same cohort set:\n")
d <- w[w$sep>0,]
og <- mean(d$dBIC.oracle - d$dBIC.none)
for (a in c("current","bootstrap","shrunk","oracle")) {
  x <- d[[paste0("dBIC.",a)]] - d$dBIC.none; ci <- t.test(x)$conf.int
  cat(sprintf("   %-10s %+6.2f  95%% CI [%+.1f, %+.1f]  = %.0f%% of oracle (CI %.0f-%.0f%%)  sign %d/%d p=%.3f\n",
     a, mean(x), ci[1], ci[2], 100*mean(x)/og, 100*ci[1]/og, 100*ci[2]/og,
     sum(x>0), length(x), binom.test(sum(x>0), length(x))$p.value)) }
# power contrasts at sep .75 and .5 vs none
thr <- tapply(R$dBIC[R$sep==0], R$arm[R$sep==0], quantile, 0.95)
cat("\nDetection counts and Fisher p vs `none`:\n")
for (s in c(0.5,0.75,1)) { cat(sprintf(" sep %.2f: ", s))
  k <- sapply(c("none","current","bootstrap","shrunk","oracle"), function(a){ d<-R[R$arm==a&R$sep==s,]; sum(d$dBIC>thr[a]) })
  nn <- sum(R$arm=="none"&R$sep==s)
  for (a in names(k)) cat(sprintf("%s %d/%d%s  ", a, k[a], nn,
    if (a=="none") "" else sprintf("(p=%.2f)", fisher.test(matrix(c(k[a],nn-k[a],k["none"],nn-k["none"]),2))$p.value)))
  cat("\n") }
cat("\npercomp null inflation: mean dBIC at sep=0 is", round(mean(R$dBIC[R$arm=="percomp"&R$sep==0]),1),
    "vs", round(mean(R$dBIC[R$arm=="none"&R$sep==0]),1), "for none; ARI at sep=0 =",
    round(mean(R$ARI[R$arm=="percomp"&R$sep==0]),3), "\n")
