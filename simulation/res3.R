# Three resolver variants against the oracle ceiling.
#   none      : uniform tie-break
#   current   : one-pass PL consensus (what the package does)
#   bootstrap : consensus averaged over B patient-bootstrap PL fits
#   shrunk    : bootstrap consensus shrunk toward uniform by lambda
#   percomp   : resolve inside each component of an initial G=2 fit
#   oracle    : true population order (ceiling)
suppressPackageStartupMessages(library(archery)); ns <- asNamespace("archery")
source("sim.R"); source("bench_fns.R")
REPS <- 15; NMC <- 5; NBOOT <- 25; LAMBDA <- 0.5
args <- commandArgs(TRUE); SEPS <- if (length(args)) as.numeric(strsplit(args[1], ",")[[1]]) else c(0, 0.5, 0.75, 1)
OUT <- list()
for (sep in SEPS) for (r in seq_len(REPS)) {
  seed <- 100 * sep + r
  dl <- sim_cohort(n = 54, G = if (sep == 0) 1 else 2, sep = sep, seed = seed)
  A <- dl$alphabet; K <- length(A); idx <- setNames(seq_len(K), A); unif <- setNames(rep(1/K, K), A)
  true_rank <- setNames(dl$truth$EM$rank, dl$truth$EM$event)[A]
  set.seed(seed); o0 <- draw_orderings(dl, idx); o0 <- o0[lengths(o0) >= 2]
  # current: single-pass consensus
  a_cur <- ns$pl_fit(o0, K)$alpha; names(a_cur) <- A; a_cur <- a_cur / sum(a_cur)
  # bootstrap: average the fitted alphas over patient resamples (and fresh draws)
  ab <- replicate(NBOOT, { set.seed(seed * 17 + sample(1e6, 1))
    oo <- draw_orderings(dl, idx); oo <- oo[lengths(oo) >= 2]
    oo <- oo[sample(length(oo), replace = TRUE)]
    a <- ns$pl_fit(oo, K)$alpha; a / sum(a) })
  a_boot <- setNames(rowMeans(ab), A)
  a_shrunk <- (1 - LAMBDA) * unif + LAMBDA * a_boot
  # per-component: fit G=2 on unresolved draws, take each component's alpha
  f2a <- ns$plmix_fit(o0, K, 2, restarts = 4, iters = 40, seed = seed, inner = 15)
  comp_alpha <- lapply(f2a$alpha, function(a) setNames(a / sum(a), A))
  comp_of <- setNames(f2a$assign, names(o0))
  prefs <- list(none = NULL, current = a_cur, bootstrap = a_boot, shrunk = a_shrunk,
                percomp = "PERCOMP", oracle = setNames(1 / true_rank^1.5, A))
  for (nm in names(prefs)) {
    st <- t(sapply(seq_len(NMC), function(m) {
      set.seed(seed * 31 + m)
      ords <- if (identical(prefs[[nm]], "PERCOMP")) {
        lapply(names(dl$patients), function(p) {
          pt <- dl$patients[[p]]
          tr <- pt$trees[[if (length(pt$trees) == 1) 1 else sample(length(pt$trees), 1, prob = pt$tree_w)]]
          ec <- earliest(pt$events, tr); if (length(ec) < 2) return(integer(0))
          k <- if (!is.na(comp_of[p])) comp_of[p] else 1
          unname(idx[linext(constraints(ec, tr), comp_alpha[[k]])]) })
      } else draw_orderings(dl, idx, prefs[[nm]])
      if (identical(prefs[[nm]], "PERCOMP")) names(ords) <- names(dl$patients)
      ords <- ords[lengths(ords) >= 2]
      f1 <- ns$plmix_fit(ords, K, 1, restarts = 3, iters = 40, seed = seed + m, inner = 15)
      f2 <- ns$plmix_fit(ords, K, 2, restarts = 4, iters = 40, seed = seed + m + 1, inner = 15)
      c(dBIC = f1$BIC - f2$BIC, ARI = ari(f2$assign, dl$truth$group[names(ords)]),
        tau = cor(rank(-f1$alpha[[1]]), true_rank, method = "kendall")) }))
    OUT[[length(OUT) + 1]] <- data.frame(sep = sep, rep = r, arm = nm,
      dBIC = mean(st[, "dBIC"]), ARI = mean(st[, "ARI"]), tau = mean(st[, "tau"]))
  }
  saveRDS(do.call(rbind, OUT), "res3.rds")   # save after every cohort
  cat(sprintf("sep=%s rep=%d done\n", format(sep), r)); flush.console()
}
R <- do.call(rbind, OUT); saveRDS(R, "res3.rds"); cat("\n")
ARMS <- c("none", "current", "bootstrap", "shrunk", "percomp", "oracle")
thr <- tapply(R$dBIC[R$sep == 0], R$arm[R$sep == 0], quantile, 0.95)
cat("Power (per-arm threshold from sep = 0) and ARI:\n")
for (a in ARMS) { d <- R[R$arm == a, ]
  pw <- tapply(d$dBIC > thr[a], d$sep, mean); ar <- tapply(d$ARI, d$sep, mean)
  cat(sprintf("%-10s power: %s | ARI: %s | tau(sep0): %.2f\n", a,
    paste(names(pw), sprintf("%.2f", pw), sep = ":", collapse = " "),
    paste(names(ar), sprintf("%.2f", ar), sep = ":", collapse = " "),
    mean(R$tau[R$arm == a & R$sep == 0]))) }
cat("\nPaired dBIC gain over no resolution, and share of the oracle gap captured:\n")
w <- reshape(R[, c("sep", "rep", "arm", "dBIC")], idvar = c("sep", "rep"), timevar = "arm", direction = "wide")
for (s in setdiff(SEPS, 0)) { d <- w[w$sep == s, ]; og <- mean(d$dBIC.oracle - d$dBIC.none)
  cat(sprintf("  sep = %.2f (oracle gap %+.1f):\n", s, og))
  for (a in c("current", "bootstrap", "shrunk", "percomp")) { df <- d[[paste0("dBIC.", a)]] - d$dBIC.none
    cat(sprintf("    %-10s %+6.1f  (%2d/%d better, p = %.3f, %.0f%% of gap)\n", a, mean(df), sum(df > 0), length(df),
        binom.test(sum(df > 0), length(df))$p.value, 100 * mean(df) / og)) } }
