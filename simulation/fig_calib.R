# Calibration figure: are Stage 1 p-values uniform under a true one-group null?
# Panel A: QQ plot of p-values against Uniform(0,1) for the four conditions.
# Panel B: bias of each null relative to the observed statistic, with 95% CIs.
a  <- readRDS("calib.rds")                       # tree data, nulls A and B, cohorts 1-16
c2 <- readRDS("calib2.rds")                      # tree data, null C, same cohorts
p3 <- readRDS("calib3.rds")                      # PL data, null A, 40 cohorts
ext <- if (file.exists("calib1b.rds")) readRDS("calib1b.rds") else NULL

treeA_p    <- c(a$pA, if (!is.null(ext)) ext$pA)
treeA_bias <- c(a$meanA - a$T_obs, if (!is.null(ext)) ext$meanA - ext$T_obs)

cond <- list(
  list(lab = "tree data, parametric bootstrap", p = treeA_p, bias = treeA_bias,
       col = "#c0392b", pch = 19),
  list(lab = "tree data, PL linear extensions", p = a$pB, bias = a$meanB - a$T_obs,
       col = "#e67e22", pch = 17),
  list(lab = "tree data, within-patient permutation", p = c2$pC, bias = c2$meanC - c2$T_obs,
       col = "#8e44ad", pch = 15),
  list(lab = "PL data, parametric bootstrap", p = p3$pA, bias = p3$meanA - p3$T_obs,
       col = "#1e8449", pch = 18))

png("fig_calib.png", width = 1700, height = 780, res = 130)
par(mfrow = c(1, 2), mar = c(4.6, 4.8, 3.4, 1.2), cex.axis = 0.9)

# --- Panel A: QQ against uniform -------------------------------------
plot(NA, xlim = c(0, 1), ylim = c(0, 1), xlab = "expected quantile under Uniform(0,1)",
     ylab = "observed p-value", main = "A. Stage 1 p-values under a true one-group null")
abline(0, 1, lty = 2, col = "grey45")
abline(h = 0.05, lty = 3, col = "grey65")
for (cc in cond) {
  pv <- sort(cc$p); n <- length(pv)
  points((seq_len(n) - 0.5) / n, pv, col = cc$col, pch = cc$pch, cex = 0.85)
  lines((seq_len(n) - 0.5) / n, pv, col = cc$col, lwd = 1.3)
}
legend("bottomright", legend = sapply(cond, `[[`, "lab"),
       col = sapply(cond, `[[`, "col"), pch = sapply(cond, `[[`, "pch"),
       bty = "n", cex = 0.76)
mtext("below the diagonal = p-values too small = anti-conservative", side = 3,
      line = 0.25, cex = 0.72, col = "grey35")

# --- Panel B: bias with CIs ------------------------------------------
est <- sapply(cond, function(cc) mean(cc$bias))
lo  <- sapply(cond, function(cc) t.test(cc$bias)$conf.int[1])
hi  <- sapply(cond, function(cc) t.test(cc$bias)$conf.int[2])
nn  <- sapply(cond, function(cc) length(cc$bias))
xr  <- range(c(lo, hi, 0)) + c(-0.6, 0.9)
plot(NA, xlim = xr, ylim = c(0.5, 4.5), yaxt = "n", ylab = "",
     xlab = "null mean minus observed statistic (dBIC points)",
     main = "B. How far each null sits below the truth")
abline(v = 0, lty = 2, col = "grey45")
for (i in seq_along(cond)) {
  y <- 5 - i
  segments(lo[i], y, hi[i], y, col = cond[[i]]$col, lwd = 3)
  points(est[i], y, col = cond[[i]]$col, pch = cond[[i]]$pch, cex = 1.5)
  text(xr[2], y, sprintf("n=%d", nn[i]), adj = 1, cex = 0.72, col = "grey35")
}
axis(2, at = 4:1, labels = c("bootstrap\n(tree)", "linear ext.\n(tree)",
                             "permutation\n(tree)", "bootstrap\n(PL)"),
     las = 1, cex.axis = 0.72, tick = FALSE, line = -0.4)
mtext("0 = correctly calibrated", side = 3, line = 0.25, cex = 0.72, col = "grey35")
dev.off()
cat("wrote fig_calib.png\n")
for (i in seq_along(cond))
  cat(sprintf("%-40s n=%2d  mean p %.3f  bias %+6.2f (%+6.2f, %+6.2f)  KS p %.4f\n",
      cond[[i]]$lab, nn[i], mean(cond[[i]]$p), est[i], lo[i], hi[i],
      suppressWarnings(ks.test(cond[[i]]$p, "punif"))$p.value))
