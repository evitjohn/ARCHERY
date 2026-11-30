p <- readRDS("restart2.rds")
cat("cohorts:", length(unique(paste(p$sep,p$rep))), " paired draws:", nrow(p), "\n\n")
cat("=== per-draw paired difference, high minus published EM setting ===\n")
for (s in sort(unique(p$sep))) {
  d <- p[p$sep==s,]; dd <- d$dBIC_hi - d$dBIC_lo; tt <- t.test(dd)
  cat(sprintf("sep=%-5s n=%3d draws  mean %+6.2f dBIC (95%% CI %+6.2f to %+6.2f)  hi>lo in %3d/%3d\n",
      s, nrow(d), mean(dd), tt$conf.int[1], tt$conf.int[2], sum(dd>0), nrow(dd<-d)))
}
cat("\n=== log-likelihood: did the high setting find better optima? ===\n")
for (s in sort(unique(p$sep))) {
  d <- p[p$sep==s,]
  cat(sprintf("sep=%-5s G=1: hi-lo loglik mean %+7.3f (hi better in %3d/%3d) | G=2: %+7.3f (%3d/%3d)\n", s,
      mean(d$ll1_hi-d$ll1_lo), sum(d$ll1_hi>d$ll1_lo+1e-6), nrow(d),
      mean(d$ll2_hi-d$ll2_lo), sum(d$ll2_hi>d$ll2_lo+1e-6), nrow(d)))
}
cat("\n=== cohort-level statistic and detection, each setting with its OWN null ===\n")
agg <- aggregate(cbind(dBIC_lo,dBIC_hi) ~ sep + rep, p, mean)
wilson <- function(k,n){ph<-k/n;z<-1.959964;dn<-1+z^2/n;c0<-(ph+z^2/(2*n))/dn
  h<-z*sqrt(ph*(1-ph)/n+z^2/(4*n^2))/dn; sprintf("%.2f (%.2f-%.2f)", ph, c0-h, c0+h)}
thr_lo <- quantile(agg$dBIC_lo[agg$sep==0], .95, names=FALSE)
thr_hi <- quantile(agg$dBIC_hi[agg$sep==0], .95, names=FALSE)
cat(sprintf("null 95th pct: published %.2f, high %.2f\n", thr_lo, thr_hi))
for (s in sort(unique(agg$sep))) {
  a <- agg[agg$sep==s,]
  cat(sprintf("sep=%-5s n=%2d  mean dBIC: pub %+7.2f hi %+7.2f | detection pub %s hi %s\n",
      s, nrow(a), mean(a$dBIC_lo), mean(a$dBIC_hi),
      wilson(sum(a$dBIC_lo>thr_lo), nrow(a)), wilson(sum(a$dBIC_hi>thr_hi), nrow(a))))
}
