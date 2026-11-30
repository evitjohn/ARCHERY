p <- readRDS("pow.rds")
thr <- sapply(split(p$dBIC[p$sep==0], p$arm[p$sep==0]), quantile, 0.95, names=FALSE)
wilson <- function(k,n){ph<-k/n;z<-1.959964;d<-1+z^2/n;c0<-(ph+z^2/(2*n))/d
  h<-z*sqrt(ph*(1-ph)/n+z^2/(4*n^2))/d; c(c0-h,c0+h)}

cat("=== raw BIC: how often would BIC alone select G=2 (dBIC > 0)? ===\n")
for (s in sort(unique(p$sep))) for (a in c("none","oracle")) {
  d <- p[p$sep==s & p$arm==a,]
  cat(sprintf("  sep=%-5s %-7s  %2d/%2d  (max dBIC %+6.1f)\n", s, a, sum(d$dBIC>0), nrow(d), max(d$dBIC)))
}

cat("\n=== paired none vs oracle on same seeds ===\n")
for (s in sort(unique(p$sep))) {
  n1 <- p[p$sep==s & p$arm=="none",c("rep","dBIC","ARI")]
  o1 <- p[p$sep==s & p$arm=="oracle",c("rep","dBIC","ARI")]
  m <- merge(n1,o1,by="rep",suffixes=c(".none",".or"))
  dd <- m$dBIC.or - m$dBIC.none; tt <- t.test(dd)
  cat(sprintf("sep=%-5s n=%2d  oracle-none dBIC %+6.2f (CI %+6.2f,%+6.2f) sign %2d/%2d p=%.2g | ARI none %.3f oracle %.3f\n",
    s, nrow(m), mean(dd), tt$conf.int[1], tt$conf.int[2], sum(dd>0), nrow(m),
    binom.test(sum(dd>0),nrow(m))$p.value, mean(m$ARI.none), mean(m$ARI.or)))
  dn <- m$dBIC.none > thr["none"]; do <- m$dBIC.or > thr["oracle"]
  cat(sprintf("           detect none %2d/%2d, oracle %2d/%2d; discordant n+o- =%d, n-o+ =%d, McNemar p=%.3g\n",
    sum(dn),nrow(m),sum(do),nrow(m), sum(dn&!do), sum(!dn&do),
    if (sum(dn!=do)>0) binom.test(sum(!dn&do), sum(dn!=do))$p.value else NA))
}

cat("\n=== within-cohort MC noise (sd of dBIC across 8 draws) ===\n")
print(round(tapply(p$dBIC_sd, list(p$sep,p$arm), mean),2))
cat("MC SE of the cohort mean (sd/sqrt(8)):\n")
print(round(tapply(p$dBIC_sd/sqrt(8), list(p$sep,p$arm), mean),2))

cat("\n=== comparison: thresholds used in earlier runs ===\n")
for (f in c("res3.rds","consist.rds")) if (file.exists(f)) {
  R <- readRDS(f)
  if ("none" %in% R$arm) {
    t0 <- quantile(R$dBIC[R$sep==0 & R$arm=="none"], 0.95, names=FALSE)
    cat(sprintf("  %-12s none-arm thr from %2d null cohorts = %+7.2f\n", f,
                sum(R$sep==0 & R$arm=="none"), t0))
  }
}
cat(sprintf("  %-12s none-arm thr from %2d null cohorts = %+7.2f\n", "pow.rds",
            sum(p$sep==0 & p$arm=="none"), thr["none"]))
