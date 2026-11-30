R <- readRDS("res3.rds")
w <- reshape(R[,c("sep","rep","arm","dBIC")], idvar=c("sep","rep"), timevar="arm", direction="wide")
w <- w[complete.cases(w),]
arms <- c("current","bootstrap","shrunk","oracle")
labs <- c("one-pass\nconsensus","bootstrap\nconsensus","shrunk to\nuniform","oracle\n(true order)")
d <- w[w$sep>0,]
est <- sapply(arms, function(a){ x <- d[[paste0("dBIC.",a)]] - d$dBIC.none; c(mean(x), t.test(x)$conf.int) })
wil <- function(k, n) { z <- 1.96; p <- k/n; c <- (p + z^2/(2*n))/(1+z^2/n)
  h <- z*sqrt(p*(1-p)/n + z^2/(4*n^2))/(1+z^2/n); c(max(0,c-h), min(1,c+h)) }
png("fig_resolver.png", 2100, 900, res=200)
par(mfrow=c(1,2), mar=c(4.6,4.6,3.4,1.4), mgp=c(2.8,0.7,0))
cols <- c(rep("#9a9a9a",3), "#1f5fa8")
b <- barplot(est[1,], names.arg=labs, col=cols, border=NA, ylim=c(-4,24),
             ylab=expression(paste("paired gain in ", Delta, "BIC over uniform ties")), las=1, cex.names=.78)
arrows(b, est[2,], b, est[3,], angle=90, code=3, length=.05, lwd=1.6, col="#333333")
abline(h=0, col="#333333"); abline(h=2.7, lty=3, col="#c8553d")
text(b[1], 5.0, "smallest gain\nthis test could see", cex=.6, col="#c8553d")
title("Only external order information helps", adj=0, cex.main=.98, font.main=1)
thr <- tapply(R$dBIC[R$sep==0], R$arm[R$sep==0], quantile, 0.95)
sp <- sort(unique(R$sep)); show <- c("none","bootstrap","oracle")
cl <- c("#9a9a9a","#7a9a4a","#1f5fa8"); off <- c(-.012, 0, .012)
plot(NA, xlim=c(-.03,1.03), ylim=c(0,1.03), xlab="separation (swapped event pairs)",
     ylab="detection rate", las=1, bty="l", xaxs="i", yaxs="i")
for (k in seq_along(show)) { a <- show[k]
  st <- t(sapply(sp, function(s){ x <- R$dBIC[R$arm==a & R$sep==s]; c(mean(x>thr[a]), wil(sum(x>thr[a]), length(x))) }))
  xx <- sp + off[k]
  arrows(xx, st[,2], xx, st[,3], angle=90, code=3, length=.03, lwd=1.3, col=adjustcolor(cl[k],.7))
  lines(xx, st[,1], col=cl[k], lwd=2.4); points(xx, st[,1], col=cl[k], pch=19, cex=.8) }
abline(h=0.05, lty=3, col="#888888")
legend("topleft", c("uniform ties","bootstrap consensus","oracle"), col=cl, lwd=2.4, bty="n", cex=.78)
title("Oracle detects at half a pair; estimators do not", adj=0, cex.main=.98, font.main=1)
dev.off(); cat("done\n")
