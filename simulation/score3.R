R <- readRDS("res3.rds")
cat("cohorts per sep:\n"); print(table(R$sep, R$arm))
ARMS <- c("none","current","bootstrap","shrunk","percomp","oracle")
SEPS <- sort(unique(R$sep))
thr <- tapply(R$dBIC[R$sep==0], R$arm[R$sep==0], quantile, 0.95)
cat("\nPower (per-arm threshold from sep = 0) and ARI:\n")
for (a in ARMS) { d <- R[R$arm==a,]
  pw <- tapply(d$dBIC > thr[a], d$sep, mean); ar <- tapply(d$ARI, d$sep, mean)
  cat(sprintf("%-10s thr %5.1f | power: %s | ARI: %s | tau(sep0): %.2f\n", a, thr[a],
    paste(names(pw), sprintf("%.2f", pw), sep=":", collapse=" "),
    paste(names(ar), sprintf("%.2f", ar), sep=":", collapse=" "),
    mean(R$tau[R$arm==a & R$sep==0]))) }
cat("\nMean dBIC by arm and sep:\n")
print(round(tapply(R$dBIC, list(R$arm, R$sep), mean)[ARMS,], 1))
cat("\nMean tau by arm and sep:\n")
print(round(tapply(R$tau, list(R$arm, R$sep), mean)[ARMS,], 3))
cat("\nPaired dBIC gain over no resolution, and share of the oracle gap captured:\n")
w <- reshape(R[,c("sep","rep","arm","dBIC")], idvar=c("sep","rep"), timevar="arm", direction="wide")
w <- w[complete.cases(w),]
for (s in SEPS) { d <- w[w$sep==s,]; og <- mean(d$dBIC.oracle - d$dBIC.none)
  cat(sprintf("  sep = %.2f, n = %d cohorts (oracle gap %+.1f):\n", s, nrow(d), og))
  for (a in c("current","bootstrap","shrunk","percomp","oracle")) { df <- d[[paste0("dBIC.",a)]] - d$dBIC.none
    cat(sprintf("    %-10s %+6.1f  (%2d/%d better, p = %.3f, %s of gap)\n", a, mean(df), sum(df>0), length(df),
        binom.test(sum(df>0), length(df))$p.value,
        if (s==0) "n/a" else sprintf("%.0f%%", 100*mean(df)/og))) } }
cat("\nPaired ARI gain over no resolution:\n")
wa <- reshape(R[,c("sep","rep","arm","ARI")], idvar=c("sep","rep"), timevar="arm", direction="wide")
wa <- wa[complete.cases(wa),]
for (s in setdiff(SEPS,0)) { d <- wa[wa$sep==s,]
  cat(sprintf("  sep = %.2f: ", s))
  for (a in c("current","bootstrap","shrunk","percomp","oracle")) {
    df <- d[[paste0("ARI.",a)]] - d$ARI.none
    cat(sprintf("%s %+.3f  ", a, mean(df))) }; cat("\n") }
cat("\nSD of dBIC across cohorts (within arm, sep):\n")
print(round(tapply(R$dBIC, list(R$arm, R$sep), sd)[ARMS,], 1))
