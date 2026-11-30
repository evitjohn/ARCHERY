# =====================================================================
# ARCHERY simulator. Generates cohorts in the dl.rds format so they run
# through the same pipeline as the real data.
#
# Generative model, per patient:
#   1. draw n regions, n clones, assign primary/metastasis labels
#   2. grow a branching clone tree (depth distribution matched to cohort)
#   3. draw clone CCFs per region (region-private subclones, noise)
#   4. draw this patient's group g; place events on clones so that the
#      realised order is consistent with group g's partial order
#   5. corrupt: clone over-splitting, missed low-CCF events, parallel
#      (convergent) events, co-clonal ties
#   6. emit candidate trees (true tree + k alternatives) with weights
#
# Calibration targets (observed cohort, n = 54):
#   regions 2-5 (median 3); clones 3-17 (median 8); alphabet events 2-17
#   (median 9); 57% of non-root clone-sample CCF entries are 0;
#   clone depths 1:120 2:141 3:83 4:26 5:7 6:2; 44% of co-occurring
#   event pairs co-clonal, 8% on parallel branches; 21% of event
#   carriers metastasis-only; 1-124 candidate trees (median 4)
# =====================================================================

# ---- cohort-level event model ----------------------------------------
# 22 events with prevalence and a "true rank" (position in the population
# ordering). Group differences are applied to ranks, not prevalence.
sim_event_model <- function() {
  data.frame(
    event = c("E01_trunk_a", "E02_trunk_b", "E03", "E04", "E05", "E06", "E07", "E08",
              "E09", "E10", "E11", "E12", "E13", "E14", "E15", "E16", "E17", "E18",
              "E19", "E20", "E21", "E22"),
    prev  = c(1.00, 0.85, 0.65, 0.63, 0.61, 0.59, 0.56, 0.52, 0.50, 0.44, 0.44,
              0.41, 0.41, 0.35, 0.19, 0.17, 0.13, 0.13, 0.11, 0.11, 0.09, 0.07),
    rank  = 1:22,
    stringsAsFactors = FALSE)
}

# ---- group partial orders --------------------------------------------
# Group 1 uses the base ranks. Group 2 swaps s early events with s late
# events (the separation parameter). sep = 0 means one population.
group_ranks <- function(EM, g, sep) {
  r <- EM$rank
  if (g == 1 || sep == 0) return(r)
  ord <- order(r)
  k <- floor(sep); frac <- sep - k
  if (k >= 1) { early <- ord[seq_len(k)]; late <- ord[(length(r) - k + 1):length(r)]
                r[c(early, late)] <- r[c(late, early)] }
  # fractional part: shift one further pair only partway (a weaker difference)
  if (frac > 0) { i <- ord[k + 1]; j <- ord[length(r) - k]
                  d <- r[j] - r[i]; r[i] <- r[i] + frac * d; r[j] <- r[j] - frac * d }
  r
}

# ---- one patient ------------------------------------------------------
# depth_tab: target clone-depth distribution (depth 1..6)
sim_patient <- function(pid, EM, g, sep, par) {
  nreg <- sample(par$regions, 1, prob = par$region_w)
  ncl  <- max(3, min(par$clone_max, rpois(1, par$clone_mean)))
  nmet <- if (runif(1) < par$p_paired) max(1, rbinom(1, nreg - 1, 0.4)) else 0
  sample_type <- c(rep("primary", nreg - nmet), rep("met", nmet))
  samples <- paste0(pid, "_", ifelse(sample_type == "met", "M", "R"), seq_len(nreg))

  # --- tree: root + growth with depth-biased parent choice
  cl_ids <- as.character(seq_len(ncl)); root <- "1"
  tree <- stats::setNames(rep("*", 1), root)
  depth <- stats::setNames(0L, root)
  for (i in 2:ncl) {
    cand <- names(depth)
    w <- par$depth_pref[pmin(depth[cand] + 1L, length(par$depth_pref))]
    # discourage very wide nodes
    nkids <- table(factor(tree, levels = cand)); w <- w / (1 + 0.6 * as.numeric(nkids[cand]))
    p <- sample(cand, 1, prob = w)
    tree[as.character(i)] <- p; depth[as.character(i)] <- depth[p] + 1L
  }
  tree <- tree[cl_ids]

  # --- clone CCFs: each non-root clone is present in a subset of regions
  M <- matrix(0, ncl, nreg, dimnames = list(cl_ids, samples))
  M[root, ] <- 1
  anc <- function(c) { o <- character(0); while (tree[[c]] != "*") { c <- tree[[c]]; o <- c(o, c) }; o }
  for (c in cl_ids[-1]) {
    pa <- tree[[c]]
    present <- which(M[pa, ] > par$pres_t)
    if (!length(present)) next
    k <- max(1, rbinom(1, length(present), par$p_region))
    reg <- sample(present, k)
    # child CCF below parent's
    M[c, reg] <- pmin(M[pa, reg] * runif(k, 0.25, 0.85) + rnorm(k, 0, par$ccf_noise), 1)
    M[c, reg] <- pmax(M[c, reg], 0.05)
  }

  # --- events: which events this patient carries
  carried <- EM$event[runif(nrow(EM)) < EM$prev]
  if (length(carried) < 2) carried <- EM$event[order(-EM$prev)][1:2]
  r <- group_ranks(EM, g, sep); names(r) <- EM$event
  # order the carried events by group rank, with per-patient noise
  ordered_ev <- carried[order(r[carried] + rnorm(length(carried), 0, par$order_noise))]
  # --- place events on clones so that tree ancestry agrees with that order:
  # walk a random root-to-leaf "spine" and assign blocks of events to
  # successive clones down the spine; later events can also go to
  # off-spine clones that descend from the spine position.
  leaves <- cl_ids[!(cl_ids %in% tree)]
  # spine = root to the deepest leaf, so events spread down a real chain
  deep <- leaves[which.max(sapply(leaves, function(l) length(anc(l))))]
  spine <- c(rev(anc(deep)), deep)
  spine <- spine[!duplicated(spine)]
  nblock <- length(spine)
  # block sizes: trunk takes more events (matches 250 clones with 1 event etc.)
  sizes <- as.integer(round(length(ordered_ev) * diff(c(0, sort(runif(nblock - 1)^1.25), 1))))
  sizes[1] <- sizes[1] + (length(ordered_ev) - sum(sizes))
  sizes[sizes < 0] <- 0
  # Clamping a negative trunk size to 0 breaks the invariant that the block
  # sizes sum to the number of events (it happens in about 2.4% of draws).
  # Left unrestored, the cumulative index below runs past the end of
  # ordered_ev and places events named NA. Trim from the last non-empty block.
  while (sum(sizes) > length(ordered_ev)) {
    j <- max(which(sizes > 0)); sizes[j] <- sizes[j] - 1L
  }
  stopifnot(sum(sizes) == length(ordered_ev))
  place <- list(); i <- 0
  for (b in seq_len(nblock)) {
    if (sizes[b] == 0) next
    evs <- ordered_ev[(i + 1):(i + sizes[b])]; i <- i + sizes[b]
    for (e in evs) {
      cl <- spine[b]
      # with prob p_branch, move off the spine to a descendant of spine[b]
      if (b > 1 && runif(1) < par$p_branch) {
        desc <- cl_ids[sapply(cl_ids, function(c) spine[b] %in% anc(c))]
        desc <- setdiff(desc, spine)
        if (length(desc)) cl <- sample(desc, 1)
      }
      place[[length(place) + 1]] <- data.frame(event = e, clone = cl, stringsAsFactors = FALSE)
    }
  }
  ev <- do.call(rbind, place)
  # --- missed events: drop events on clones with low max CCF
  if (nrow(ev)) {
    maxccf <- apply(M[ev$clone, , drop = FALSE], 1, max)
    keep <- runif(nrow(ev)) > par$p_miss * (1 - pmin(maxccf, 1))
    if (sum(keep) >= 2) ev <- ev[keep, , drop = FALSE]
  }
  # --- parallel (convergent) events: duplicate some onto a sibling branch
  if (nrow(ev) && runif(1) < par$p_convergent_patient) {
    for (rep_i in seq_len(1 + rbinom(1, 2, 0.4))) {
      k <- sample(nrow(ev), 1)
      # most repeats are the same event re-called on a descendant clone;
      # a minority are true parallel acquisitions on a sibling branch
      desc <- cl_ids[sapply(cl_ids, function(c) ev$clone[k] %in% anc(c))]
      sib <- setdiff(cl_ids, c(ev$clone[k], anc(ev$clone[k]), desc))
      pool <- if (runif(1) < par$p_sibling_repeat && length(sib)) sib else desc
      if (length(pool)) ev <- rbind(ev, data.frame(event = ev$event[k], clone = pool[sample(length(pool), 1)], stringsAsFactors = FALSE))
    }
  }
  ev$in_alphabet <- TRUE
  ev$patient <- pid; ev$source <- "sim"; ev$class <- "sim"
  ev$instance <- paste(pid, ev$event, ev$clone, sep = "|"); ev$recovered <- "none"
  ev$depth_default <- as.integer(depth[ev$clone])

  # --- candidate trees: true tree plus alternatives that rewire clones
  ntree <- 1 + rnbinom(1, size = par$tree_size, mu = par$tree_mu * max(1, ncl / 8))
  trees <- list(tree)
  if (ntree > 1) for (j in 2:ntree) {
    t2 <- tree
    mv <- sample(cl_ids[-1], 1)
    cand <- setdiff(cl_ids, c(mv, cl_ids[sapply(cl_ids, function(c) mv %in% anc(c))]))
    # only rewire to a clone whose CCF still covers it (keeps alternatives plausible)
    cand <- cand[sapply(cand, function(c) all(M[c, M[mv, ] > par$pres_t] >= M[mv, M[mv, ] > par$pres_t] - 0.1))]
    if (length(cand)) { t2[mv] <- sample(cand, 1); trees[[length(trees) + 1]] <- t2 }
  }
  trees <- unique(trees)
  # weights: the caller does not know which tree is true, so score every
  # candidate noisily and let the truth win only most of the time
  sc <- rnorm(length(trees), 0, par$tree_score_sd); sc[1] <- sc[1] + par$tree_true_adv
  w <- exp(sc - max(sc)); w <- w / sum(w)
  o <- order(-w); trees <- trees[o]; w <- w[o]

  # --- clone over-splitting: split one clone's events across a new clone
  truth <- list(group = g, tree = tree, order = ordered_ev, root = root)
  if (runif(1) < par$p_oversplit && nrow(ev) > 2) {
    src <- sample(unique(ev$clone), 1)
    new <- as.character(ncl + 1)
    tree[new] <- src; M <- rbind(M, M[src, ] * runif(nreg, 0.6, 0.95)); rownames(M)[nrow(M)] <- new
    idx <- which(ev$clone == src); if (length(idx) > 1) { mv <- sample(idx, floor(length(idx) / 2)); ev$clone[mv] <- new }
    trees <- lapply(trees, function(t) { t[new] <- src; t })
  }

  list(ccf = M, trees = trees, tree_w = w, root = root, events = ev,
       samples = samples, sample_type = stats::setNames(sample_type, samples), truth = truth)
}

# ---- cohort -----------------------------------------------------------
default_par <- function() list(
  regions = 2:5, region_w = c(0.22, 0.46, 0.20, 0.12),
  clone_mean = 8.5, clone_max = 17,
  p_paired = 0.35,                 # patients with >= 1 metastatic sample
  p_region = 0.55,                 # fraction of parent's regions a subclone occupies
  pres_t = 0.05, ccf_noise = 0.06,
  depth_pref = c(1, 1.4, 1.0, 0.5, 0.25, 0.1),
  order_noise = 2.0,               # per-patient deviation from the group order
  p_branch = 0.085,                 # event placed off the spine (parallel branch)
  p_convergent_patient = 0.62,     # patients with a convergent event
  p_miss = 0.25,                   # missed-event rate scaled by (1 - max CCF)
  p_oversplit = 0.30, p_sibling_repeat = 0.45,
  tree_size = 0.55, tree_mu = 6, tree_decay = 2.5,
  tree_score_sd = 1.0, tree_true_adv = 1.1)

sim_cohort <- function(n = 54, G = 1, sep = 0, par = default_par(), seed = 1, EM = sim_event_model()) {
  set.seed(seed)
  g <- if (G == 1) rep(1, n) else sample(rep_len(seq_len(G), n))
  pats <- lapply(seq_len(n), function(i) sim_patient(sprintf("S%03d", i), EM, g[i], sep, par))
  names(pats) <- sprintf("S%03d", seq_len(n))
  alphabet <- sort(EM$event)
  events <- do.call(rbind, lapply(pats, `[[`, "events"))
  list(patients = pats, events = events, alphabet = alphabet,
       truth = list(group = stats::setNames(g, names(pats)), sep = sep, G = G, EM = EM),
       params = par)
}

# ---- summary, for calibration against an observed cohort -----------------
sim_summary <- function(dl) {
  P <- dl$patients
  ancf <- function(tr, c) { o <- character(0); while (tr[[c]] != "*") { c <- tr[[c]]; o <- c(o, c) }; o }
  ncl <- sapply(P, function(p) nrow(p$ccf)); nreg <- sapply(P, function(p) ncol(p$ccf))
  nev <- sapply(P, function(p) length(unique(p$events$event[p$events$in_alphabet])))
  ccfs <- unlist(lapply(P, function(p) p$ccf[rownames(p$ccf) != p$root, , drop = FALSE]))
  ds <- unlist(lapply(P, function(p) sapply(names(p$trees[[1]]), function(c) length(ancf(p$trees[[1]], c)))))
  # pairwise constraint classes
  cls <- c(forced = 0, tied = 0, parallel = 0)
  for (p in P) {
    tr <- p$trees[[1]]; e <- p$events[p$events$in_alphabet, ]
    cl <- tapply(e$clone, e$event, function(x) x[1]); evs <- names(cl)
    if (length(evs) < 2) next
    for (i in seq_along(evs)) for (j in seq_along(evs)) if (i != j) {
      a <- cl[[i]]; b <- cl[[j]]
      if (a == b) cls["tied"] <- cls["tied"] + 1
      else if (a %in% ancf(tr, b)) cls["forced"] <- cls["forced"] + 1
      else if (!(b %in% ancf(tr, a))) cls["parallel"] <- cls["parallel"] + 1
    }
  }
  cls <- cls / sum(cls)
  conv <- mean(sapply(P, function(p) any(duplicated(p$events$event[p$events$in_alphabet]))))
  list(clones = quantile(ncl), regions = quantile(nreg), events = quantile(nev),
       frac_ccf_zero = mean(ccfs < 0.05), depth = table(ds),
       constraints = round(cls, 2), frac_convergent = conv,
       trees = quantile(sapply(P, function(p) length(p$trees))))
}
