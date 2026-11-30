# =====================================================================
# Plackett-Luce ordering model + finite mixture (PLMIX equivalent)
# Implemented directly: PlackettLuce/PLMIX unavailable (no CRAN access).
#   P(L) = prod_k alpha_{l_k} / sum_{j in A_k} alpha_j
#   Mixture: P(L_s) = sum_g u_g P_g(L_s);  BIC = N log(M) - 2 loglik
# Efficiency: choice sets of an ordering are its SUFFIXES, so the
# normaliser is a reverse cumulative sum -> O(m) rather than O(m^2).
# =====================================================================

pl_loglik_each <- function(orderings, alpha){
  vapply(orderings, function(L){
    if(length(L) < 2) return(0)
    a <- alpha[L]; S <- rev(cumsum(rev(a)))
    sum(log(a) - log(S))
  }, numeric(1))
}

pl_fit <- function(orderings, K, weights=NULL, iters=200, tol=1e-7){
  n <- length(orderings)
  if(is.null(weights)) weights <- rep(1, n)
  keep <- which(vapply(orderings, length, 1L) >= 2 & weights > 1e-10)
  if(!length(keep)) return(list(alpha=rep(1/K,K), loglik=0, iters=0))
  ords <- orderings[keep]; wts <- weights[keep]
  wi <- numeric(K)
  for(s in seq_along(ords)){ L <- ords[[s]]; ch <- L[-length(L)]
    wi[ch] <- wi[ch] + wts[s] }
  alpha <- rep(1/K, K); prev <- -Inf; it <- 0L
  for(it in seq_len(iters)){
    denom <- numeric(K)
    for(s in seq_along(ords)){
      L <- ords[[s]]; m <- length(L); w <- wts[s]
      a <- alpha[L]; S <- rev(cumsum(rev(a)))
      C <- cumsum(1/S[-m]); idx <- pmin(seq_len(m), m-1L)
      denom[L] <- denom[L] + w * C[idx]
    }
    newa <- ifelse(denom > 0, wi/denom, alpha)
    newa[!is.finite(newa) | newa <= 0] <- 1e-12
    newa <- newa/sum(newa)
    ll <- sum(wts * pl_loglik_each(ords, newa))
    alpha <- newa
    if(is.finite(prev) && abs(ll - prev) < tol) break
    prev <- ll
  }
  list(alpha=alpha, loglik=sum(wts*pl_loglik_each(ords, alpha)), iters=it)
}

plmix_fit <- function(orderings, K, G, restarts=5, iters=80, seed=1, inner=25){
  # Isolate this call's RNG stream from the caller's: save/restore .Random.seed
  # so set.seed(seed) below does not silently perturb draws made by the caller
  # (e.g. sample_ordering()) after this function returns. Without this, results
  # were not reproducible independent of restarts/GMAX (found during Phase 2
  # re-validation: comparing restarts=1 vs restarts=5 runs at "the same" MC
  # iteration were actually comparing different underlying ordering draws from
  # iteration 2 onward).
  if (exists(".Random.seed", envir=.GlobalEnv)) {
    old_seed <- get(".Random.seed", envir=.GlobalEnv)
    on.exit(assign(".Random.seed", old_seed, envir=.GlobalEnv), add=TRUE)
  } else {
    on.exit(rm(".Random.seed", envir=.GlobalEnv), add=TRUE)
  }
  set.seed(seed); M <- length(orderings); best <- NULL
  for(r in seq_len(restarts)){
    z <- matrix(runif(M*G), M, G); z <- z/rowSums(z); u <- colMeans(z)
    alph <- lapply(seq_len(G), function(g){ a <- runif(K,.5,1.5); a/sum(a) })
    ll_old <- -Inf; ll <- -Inf
    for(it in seq_len(iters)){
      LL <- vapply(seq_len(G), function(g) pl_loglik_each(orderings, alph[[g]]), numeric(M))
      if(is.null(dim(LL))) LL <- matrix(LL, M, G)
      logw <- sweep(LL, 2, log(pmax(u,1e-300)), "+")
      mx <- apply(logw, 1, max)
      ez <- exp(logw - mx); rs <- rowSums(ez); z <- ez/rs
      ll <- sum(mx + log(rs))
      u <- pmax(colMeans(z), 1e-8); u <- u/sum(u)
      for(g in seq_len(G)) alph[[g]] <- pl_fit(orderings, K, weights=z[,g], iters=inner)$alpha
      if(is.finite(ll_old) && abs(ll-ll_old) < 1e-5) break
      ll_old <- ll
    }
    if(is.null(best) || ll > best$loglik) best <- list(alpha=alph,u=u,z=z,loglik=ll,G=G)
  }
  nparam <- G*(K-1) + (G-1)
  best$BIC <- nparam*log(M) - 2*best$loglik
  best$nparam <- nparam
  best$assign <- apply(best$z, 1, which.max)
  best
}

pl_ordering_index <- function(alpha) rank(-alpha, ties.method="average")
