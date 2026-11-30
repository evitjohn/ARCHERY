p <- readRDS("pow.rds")

# per-arm null threshold from sep=0, 40 cohorts
thr <- sapply(split(p$dBIC[p$sep==0], p$arm[p$sep==0]), quantile, 0.95, names=FALSE)
cat("=== null thresholds (95th pct of dBIC at sep=0, n=40 cohorts each) ===\n")
print(round(thr,2))

# bootstrap CI on the threshold itself
set.seed(1)
for (a in names(thr)) {
  x <- p$dBIC[p$sep==0 & p$arm==a]
  bs <- replicate(4000, quantile(sample(x, length(x), TRUE), 0.95, names=FALSE))
  cat(sprintf("  %-7s thr=%6.2f  boot 95%% CI %6.2f to %6.2f\n", a, thr[a],
              quantile(bs,0.025), quantile(bs,0.975)))
}

wilson <- function(k, n) {
  if (n==0) return(c(NA,NA))
  ph <- k/n; z <- 1.959964
  d <- 1 + z^2/n
  c <- (ph + z^2/(2*n))/d
  h <- z*sqrt(ph*(1-ph)/n + z^2/(4*n^2))/d
  c(c-h, c+h)
}

cat("\n=== detection rate (dBIC > own-arm null threshold) ===\n")
out <- NULL
for (s in sort(unique(p$sep))) for (a in sort(unique(p$arm))) {
  d <- p[p$sep==s & p$arm==a,]
  k <- sum(d$dBIC > thr[a]); n <- nrow(d)
  ci <- wilson(k,n)
  out <- rbind(out, data.frame(sep=s, arm=a, k=k, n=n, rate=k/n,
                               lo=ci[1], hi=ci[2],
                               mean_dBIC=mean(d$dBIC),
                               se_dBIC=sd(d$dBIC)/sqrt(n),
                               mean_ARI=mean(d$ari, na.rm=TRUE),
                               mean_tau=mean(d$tau, na.rm=TRUE)))
}
print(format(out, digits=3), row.names=FALSE)

cat("\n=== paired none vs oracle (same seeds) ===\n")
for (s in sort(unique(p$sep))) {
  n1 <- p[p$sep==s & p$arm=="none",]
  o1 <- p[p$sep==s & p$arm=="oracle",]
  m <- merge(n1[,c("rep","dBIC","tau","ari")], o1[,c("rep","dBIC","tau","ari")],
             by="rep", suffixes=c(".none",".or"))
  dd <- m$dBIC.or - m$dBIC.none
  tt <- t.test(dd)
  cat(sprintf("sep=%-5s n=%2d  oracle-none dBIC = %+6.2f (95%% CI %+6.2f to %+6.2f)  sign %d/%d p=%.3g\n",
      s, nrow(m), mean(dd), tt$conf.int[1], tt$conf.int[2],
      sum(dd>0), nrow(m), binom.test(sum(dd>0), nrow(m))$p.value))
  # McNemar on detection
  dn <- n1$dBIC[match(m$rep,n1$rep)] > thr["none"]
  do <- o1$dBIC[match(m$rep,o1$rep)] > thr["oracle"]
  tb <- table(factor(dn,c(FALSE,TRUE)), factor(do,c(FALSE,TRUE)))
  cat(sprintf("           detect: none %d/%d, oracle %d/%d; discordant %d(n+/o-) vs %d(n-/o+)\n",
      sum(dn), length(dn), sum(do), length(do), tb[2,1], tb[1,2]))
}
