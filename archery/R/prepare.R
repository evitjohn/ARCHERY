# =====================================================================
# Generic input layer: raw tables -> archery_cohort + Stage 1 tiers.
#
#   snv       (required) SNV clustering output, long form, one row per
#             mutation x sample: patient, sample, chr, pos, ref, alt, cluster,
#             ccf, ref_count, alt_count [, gene, consequence, is_driver]
#   segments  (required) allele-specific CN, long form (e.g. ASCAT): sample,
#             chr, start, end, nMajor, nMinor, purity, ploidy
#   indels    (optional) patient, sample, chr, pos, ref, alt, ref_count,
#             alt_count [, gene, consequence, is_driver] -- assigned to SNV
#             clusters by CCF (indels are not clustered themselves)
#   medicc    (optional) list(events = data.frame(patient, branch, chr, start,
#             end, type), trees = named character vector of newick strings)
#   driver_genes / cn_drivers (optional) -- alternatives to is_driver flags
# =====================================================================

.req_cols <- function(df, cols, what) {
  miss <- setdiff(cols, names(df))
  if (length(miss)) stop(sprintf("`%s` is missing required column(s): %s", what,
                                 paste(miss, collapse = ", ")), call. = FALSE)
}

.strip_chr <- function(x) sub("^chr", "", as.character(x), ignore.case = TRUE)

#' hg38 chromosome-arm table used by default for arm-level CN events
#'
#' @return data.frame(chr, arm, start, end, armlen). Acrocentric p arms
#'   (13, 14, 15, 21, 22) are omitted; chrX/Y are not included.
#' @export
archery_arms_hg38 <- function() .arms_hg38()

# ---- CCF for any variant from read counts + local allele-specific CN ----
# n_mut = VAF (p*CN + 2(1-p)) / p ; multiplicity m = round(n_mut) in [1, nMajor]
.variant_ccf <- function(v, seg) {
  v$chr <- .strip_chr(v$chr); seg$chr <- .strip_chr(seg$chr)
  v$nMajor <- NA_real_; v$nMinor <- NA_real_; v$purity <- NA_real_
  for (s in unique(v$sample)) {
    i <- which(v$sample == s); sg <- seg[seg$sample == s, , drop = FALSE]
    if (!nrow(sg)) next
    v$purity[i] <- sg$purity[1]
    for (ch in unique(v$chr[i])) {
      j <- i[v$chr[i] == ch]; ss <- sg[sg$chr == ch, , drop = FALSE]
      if (!nrow(ss)) next
      k <- findInterval(v$pos[j], ss$start)
      ok <- k > 0; ok[ok] <- v$pos[j][ok] <= ss$end[k[ok]]
      v$nMajor[j[ok]] <- ss$nMajor[k[ok]]; v$nMinor[j[ok]] <- ss$nMinor[k[ok]]
    }
  }
  dep <- v$ref_count + v$alt_count
  v$vaf <- ifelse(dep > 0, v$alt_count / dep, NA_real_)
  CN <- v$nMajor + v$nMinor; p <- v$purity
  v$n_mut <- v$vaf * (p * CN + 2 * (1 - p)) / p
  v$mult <- pmax(1, pmin(round(v$n_mut), pmax(v$nMajor, 1)))
  v$ccf_est <- pmin(1, v$n_mut / v$mult)
  v
}

#' Assign indels (or any unclustered variants) to SNV clusters by CCF
#'
#' For each variant, and each SNV cluster of its patient, computes the
#' binomial log-likelihood of the observed alt/ref counts across all of the
#' patient's samples given that cluster's CCF, local allele-specific copy
#' number, purity and the best-fitting multiplicity. The variant goes to the
#' maximum-likelihood cluster; `posterior` is that cluster's share of the
#' likelihood under a uniform prior. Variants below `min_posterior` are left
#' unassigned (`cluster = NA`). Samples where the variant was not called count
#' as zero alt reads only if `absent_depth` is given.
#'
#' @param variants data.frame: patient, sample, chr, pos, ref, alt, ref_count,
#'   alt_count.
#' @param cluster_ccf Named list (by patient) of cluster x sample CCF matrices.
#' @param segments Long-form allele-specific CN (see [archery_prepare()]).
#' @param min_posterior Minimum posterior to accept an assignment. Default 0.5.
#' @param absent_depth How to treat a patient's samples where the variant has
#'   no row (typical of indel call tables, which list only samples where the
#'   variant was called): `"auto"` (default) adds them as 0 alt reads at that
#'   sample's median depth in `variants`; a number uses that depth; NULL
#'   ignores them (then absence carries no information).
#' @return data.frame, one row per variant: key, patient, cluster, posterior,
#'   n_samples.
#' @export
archery_assign_indels <- function(variants, cluster_ccf, segments,
                                  min_posterior = 0.5, absent_depth = "auto") {
  .req_cols(variants, c("patient", "sample", "chr", "pos", "ref", "alt", "ref_count", "alt_count"), "variants")
  variants$patient <- as.character(variants$patient)
  v <- .variant_ccf(variants, segments)
  v$key <- paste(v$patient, .strip_chr(v$chr), v$pos, v$ref, v$alt, sep = ":")
  med_depth <- tapply(v$ref_count + v$alt_count, v$sample, stats::median)
  out <- list()
  for (p in intersect(unique(v$patient), names(cluster_ccf))) {
    M <- cluster_ccf[[p]]; vp <- v[v$patient == p, , drop = FALSE]
    if (!is.null(absent_depth)) {
      miss <- do.call(rbind, lapply(unique(vp$key), function(k) {
        s <- setdiff(colnames(M), vp$sample[vp$key == k]); if (!length(s)) return(NULL)
        r <- vp[vp$key == k, ][rep(1, length(s)), ]; r$sample <- s
        r$alt_count <- 0
        r$ref_count <- if (identical(absent_depth, "auto")) med_depth[s] else absent_depth
        r[!is.na(r$ref_count), , drop = FALSE]
      }))
      if (!is.null(miss)) {
        mv <- .variant_ccf(miss[, names(variants)], segments)
        mv$key <- paste(mv$patient, .strip_chr(mv$chr), mv$pos, mv$ref, mv$alt, sep = ":")
        vp <- rbind(vp, mv[, names(vp)])
      }
    }
    vp <- vp[vp$sample %in% colnames(M) & !is.na(vp$nMajor) & !is.na(vp$purity), , drop = FALSE]
    if (!nrow(vp)) next
    keys <- unique(vp$key)
    ll <- matrix(0, length(keys), nrow(M), dimnames = list(keys, rownames(M)))
    CN <- vp$nMajor + vp$nMinor; pur <- vp$purity; den <- pur * CN + 2 * (1 - pur)
    for (cl in rownames(M)) {
      ccf <- M[cl, vp$sample]
      # best multiplicity per observation (1..max(nMajor,1)), as in the CCF formula
      best <- rep(-Inf, nrow(vp))
      for (m in seq_len(max(1, max(vp$nMajor, na.rm = TRUE)))) {
        okm <- m <= pmax(vp$nMajor, 1)
        f <- pmin(pmax(pur * m * ccf / den, 1e-4), 1 - 1e-4)
        l <- stats::dbinom(vp$alt_count, vp$alt_count + vp$ref_count, f, log = TRUE)
        best[okm] <- pmax(best[okm], l[okm])
      }
      best[!is.finite(best)] <- NA
      ll[, cl] <- tapply(best, factor(vp$key, levels = keys), sum, na.rm = TRUE)
    }
    post <- exp(ll - apply(ll, 1, max)); post <- post / rowSums(post)
    okr <- stats::complete.cases(post)
    if (!all(okr)) { post <- post[okr, , drop = FALSE]; keys <- keys[okr] }
    w <- max.col(post, ties.method = "first")
    out[[p]] <- data.frame(key = keys, patient = p, cluster = rownames(M)[w],
                           posterior = post[cbind(seq_along(keys), w)],
                           n_samples = as.integer(table(factor(vp$key, levels = keys))),
                           stringsAsFactors = FALSE)
  }
  res <- do.call(rbind, out)
  if (is.null(res)) return(data.frame(key = character(), patient = character(), cluster = character(),
                                      posterior = numeric(), n_samples = integer()))
  res$cluster[res$posterior < min_posterior] <- NA_character_
  rownames(res) <- NULL
  res
}

#' Arm-level copy-number events per sample from allele-specific segments
#'
#' Gain / loss relative to round(ploidy) and LOH (nMinor == 0), each called
#' when covering more than `min_fraction` of the arm.
#' @param segments Long-form segments (sample, chr, start, end, nMajor, nMinor, ploidy).
#' @param arms Arm table (default [archery_arms_hg38()]).
#' @param min_fraction Default 0.5.
#' @return data.frame(sample, arm, gain, loss, LOH, minor0_frac).
#' @export
archery_arm_events <- function(segments, arms = archery_arms_hg38(), min_fraction = 0.5) {
  seg <- segments; seg$chr <- .strip_chr(seg$chr)
  do.call(rbind, lapply(unique(seg$sample), function(s) {
    sg <- seg[seg$sample == s, ]; ref <- round(sg$ploidy[1])
    tot <- sg$nMajor + sg$nMinor
    r <- do.call(rbind, lapply(seq_len(nrow(arms)), function(i) {
      a <- arms[i, ]; k <- sg$chr == a$chr
      ov <- pmax(0, pmin(sg$end[k], a$end) - pmax(sg$start[k], a$start)); tt <- sum(ov)
      if (tt <= 0) return(NULL)
      data.frame(arm = a$arm, fg = sum(ov[tot[k] > ref]) / tt, fl = sum(ov[tot[k] < ref]) / tt,
                 fh = sum(ov[sg$nMinor[k] == 0]) / tt)
    }))
    data.frame(sample = s, arm = r$arm, gain = as.integer(r$fg > min_fraction),
               loss = as.integer(r$fl > min_fraction), LOH = as.integer(r$fh > min_fraction),
               minor0_frac = r$fh, stringsAsFactors = FALSE)
  }))
}

# WGD call per sample (Bielski et al. 2018): > 50% of the genome with nMajor >= 2
.wgd_per_sample <- function(segments) {
  seg <- segments; len <- seg$end - seg$start
  vapply(split(seq_len(nrow(seg)), seg$sample), function(i)
    sum(len[i][seg$nMajor[i] >= 2]) / sum(len[i]) > 0.5, logical(1))
}

#' Prepare ARCHERY inputs from SNV clustering + allele-specific copy number
#'
#' Project-agnostic entry point. Builds (i) the per-patient cluster CCF
#' matrices and truncal clusters, (ii) indel-to-cluster assignments,
#' (iii) arm-level CN events attached to SNV clusters (via MEDICC2 branches if
#' supplied, otherwise via the set of samples carrying each event), and
#' (iv) Wirth-style Stage 1 tiers: early clonal (pre-WGD; LOH losses and
#' mutations with multiplicity >= 2 in clonally-WGD tumours), clonal,
#' subclonal (MEDICC2 depth-ordered when available), with WGD itself as an
#' event.
#'
#' @param snv,segments,indels,medicc See the file header / vignette.
#' @param driver_genes Optional character vector; overrides `is_driver`.
#' @param cn_drivers Optional character vector of CN events (e.g. "ARM1_loss")
#'   to track. NULL (default): arm events recurrent across patients by a
#'   binomial test (BH q < `cn_q`).
#' @param arms Arm table (default hg38).
#' @param truncal_min Minimum CCF in every sample for the truncal cluster.
#' @param min_posterior,absent_depth Indel assignment settings; see
#'   [archery_assign_indels()].
#' @param split_by_consequence If TRUE, driver events are labelled
#'   gene_consequence when that split has >= `min_recurrence` patients.
#' @param min_recurrence Minimum patients per driver gene / split.
#' @param exclude Patients to drop.
#' @param cn_q FDR threshold for recurrent CN events.
#' @return list(cohort (an `archery_cohort`), tiers, item_map, truncal,
#'   indel_assignment, cn_events, wgd, cn_recurrence, mutation_data, cn_data).
#' @export
archery_prepare <- function(snv, segments, indels = NULL, medicc = NULL,
                            driver_genes = NULL, cn_drivers = NULL,
                            arms = archery_arms_hg38(), truncal_min = 0.7,
                            min_posterior = 0.5, absent_depth = "auto", split_by_consequence = FALSE,
                            min_recurrence = 4, exclude = character(0), cn_q = 0.05) {
  .req_cols(snv, c("patient", "sample", "chr", "pos", "ref", "alt", "cluster", "ccf",
                   "ref_count", "alt_count"), "snv")
  .req_cols(segments, c("sample", "chr", "start", "end", "nMajor", "nMinor", "purity", "ploidy"), "segments")
  snv$patient <- as.character(snv$patient); snv$cluster <- as.character(snv$cluster)
  snv <- snv[!(snv$patient %in% exclude), ]
  miss_s <- setdiff(unique(snv$sample), unique(segments$sample))
  if (length(miss_s)) stop("samples in `snv` with no rows in `segments`: ",
                           paste(utils::head(miss_s, 5), collapse = ", "), call. = FALSE)
  samp2pat <- unique(snv[, c("sample", "patient")])
  s2p <- stats::setNames(samp2pat$patient, samp2pat$sample)
  segments <- segments[segments$sample %in% names(s2p), ]
  segments$patient <- s2p[segments$sample]
  pats <- sort(unique(snv$patient))

  # ---- cluster CCF matrices + truncal cluster ----
  agg <- stats::aggregate(ccf ~ patient + cluster + sample, data = snv, FUN = mean)
  ccf_mats <- lapply(stats::setNames(pats, pats), function(p) {
    a <- agg[agg$patient == p, ]; cl <- sort(unique(a$cluster)); ss <- sort(unique(a$sample))
    M <- matrix(0, length(cl), length(ss), dimnames = list(cl, ss))
    M[cbind(a$cluster, a$sample)] <- a$ccf; pmin(pmax(M, 0), 1)
  })
  truncal <- vapply(ccf_mats, function(M) {
    mn <- apply(M, 1, min); if (max(mn) < truncal_min) NA_character_ else names(which.max(mn))
  }, character(1))
  if (any(is.na(truncal))) warning("no truncal cluster (min CCF >= ", truncal_min, ") for: ",
                                   paste(names(truncal)[is.na(truncal)], collapse = ", "), call. = FALSE)

  # ---- drivers ----
  flag <- function(d) {
    if (is.null(d)) return(d)
    if (!is.null(driver_genes)) { .req_cols(d, "gene", "variant table"); d$is_driver <- d$gene %in% driver_genes }
    if (is.null(d$is_driver)) d$is_driver <- FALSE
    d
  }
  snv <- flag(snv); indels <- flag(indels)
  snv$key <- paste(snv$patient, .strip_chr(snv$chr), snv$pos, snv$ref, snv$alt, sep = ":")

  # ---- indel assignment ----
  indel_assign <- NULL; drv_ind <- NULL
  if (!is.null(indels)) {
    indels$patient <- as.character(indels$patient)
    indels <- indels[indels$patient %in% pats & indels$sample %in% names(s2p), ]
    indel_assign <- archery_assign_indels(indels, ccf_mats[!is.na(truncal)], segments, min_posterior,
                                          absent_depth = absent_depth)
    indels$key <- paste(indels$patient, .strip_chr(indels$chr), indels$pos, indels$ref, indels$alt, sep = ":")
    indels$cluster <- indel_assign$cluster[match(indels$key, indel_assign$key)]
  }

  # ---- driver mutation events (SNV + assigned indels) ----
  cols <- c("patient", "sample", "key", "cluster", "gene", "consequence", "is_driver", "chr", "pos",
            "ref", "alt", "ref_count", "alt_count")
  pick <- function(d) { if (is.null(d)) return(NULL); for (c in setdiff(cols, names(d))) d[[c]] <- NA; d[d$is_driver %in% TRUE, cols] }
  dv <- rbind(pick(snv), pick(indels))
  dv <- dv[!is.na(dv$cluster) & !is.na(dv$gene), ]
  gfreq <- tapply(dv$patient, dv$gene, function(x) length(unique(x)))
  dv <- dv[dv$gene %in% names(gfreq)[gfreq >= min_recurrence], ]
  dv$event <- paste0("MUT_", dv$gene)
  if (split_by_consequence && any(!is.na(dv$consequence))) {
    u <- unique(dv[, c("patient", "gene", "consequence")])
    st <- table(u$gene, u$consequence); wp <- which(st >= min_recurrence, arr.ind = TRUE)
    for (i in seq_len(nrow(wp))) {
      g <- rownames(st)[wp[i, 1]]; cq <- colnames(st)[wp[i, 2]]
      dv$event[dv$gene == g & dv$consequence %in% cq] <- paste0("MUT_", g, "_", cq)
    }
  }
  item_map <- function(event) sub("^(MUT_[^_]+)(_.*)?$", "\\1", event)
  environment(item_map) <- baseenv()

  # ---- CN events: per-sample arm calls, recurrence, WGD ----
  arm_calls <- archery_arm_events(segments, arms)
  arm_calls$patient <- s2p[arm_calls$sample]
  long <- do.call(rbind, lapply(c("gain", "loss", "LOH"), function(ty) {
    x <- arm_calls[arm_calls[[ty]] == 1, c("patient", "sample", "arm", "minor0_frac")]
    if (!nrow(x)) return(NULL); x$type <- ty; x
  }))
  long$event <- paste0(long$arm, "_", long$type)
  if (is.null(cn_drivers)) {
    n_by <- tapply(long$patient, long$event, function(x) length(unique(x)))
    all_ev <- as.vector(outer(unique(arms$arm), c("gain", "loss", "LOH"), paste, sep = "_"))
    n <- stats::setNames(rep(0L, length(all_ev)), all_ev); n[names(n_by)] <- n_by
    bg <- sum(n) / (length(n) * length(pats))
    rec <- data.frame(event = names(n), n = as.integer(n),
                      p = stats::pbinom(n - 1, length(pats), bg, lower.tail = FALSE))
    rec$q <- stats::p.adjust(rec$p, "BH"); rec <- rec[order(rec$q, -rec$n), ]
    cn_drivers <- rec$event[rec$q < cn_q]
  } else rec <- NULL
  wgd_s <- .wgd_per_sample(segments)
  wgd <- do.call(rbind, lapply(pats, function(p) {
    s <- colnames(ccf_mats[[p]]); w <- wgd_s[s]
    data.frame(patient = p, n_wgd = sum(w, na.rm = TRUE), n_samples = length(s),
               wgd = if (all(w)) "clonal" else if (any(w)) "subclonal" else "none")
  }))

  # ---- CN events per patient: sample sets, timing, cluster attachment ----
  cn_ev <- list()
  for (p in pats[!is.na(truncal)]) {
    M <- ccf_mats[[p]]; S <- colnames(M); pres <- M > 0.05
    if (!is.null(medicc) && p %in% names(medicc$trees)) {
      ev <- medicc$events[as.character(medicc$events$patient) == p, ]
      ed <- .parse_newick(medicc$trees[[p]]); mrca <- .tree_mrca(ed)
      rows <- list()
      for (i in seq_len(nrow(ev))) {
        a <- arms[arms$chr == .strip_chr(ev$chr[i]), , drop = FALSE]; if (!nrow(a)) next
        ov <- pmax(0, pmin(ev$end[i], a$end) - pmax(ev$start[i], a$start))
        hit <- a$arm[ov / a$armlen > 0.5]; if (!length(hit)) next
        b <- ev$branch[i]
        leaves <- if (b %in% ed$child[ed$is_leaf]) b else .leaf_descendants(ed, b)
        tg <- S[vapply(S, function(s) any(endsWith(leaves, s)), logical(1))]
        clonal <- !is.na(mrca) && b == mrca
        for (h in hit) rows[[length(rows) + 1]] <- data.frame(patient = p, event = paste0(h, "_", ev$type[i]),
          timing = if (clonal) "clonal" else "subclonal", depth = ed$depth[match(b, ed$child)],
          samples = paste(sort(tg), collapse = ","), stringsAsFactors = FALSE)
      }
      e <- unique(do.call(rbind, rows))
    } else {
      lp <- long[long$patient == p, ]
      if (!nrow(lp)) next
      e <- do.call(rbind, lapply(split(lp$sample, lp$event), function(ss)
        data.frame(samples = paste(sort(ss), collapse = ","), n = length(ss))))
      e <- data.frame(patient = p, event = rownames(e), samples = e$samples,
                      timing = ifelse(e$n == length(S), "clonal", "subclonal"), depth = NA_real_,
                      stringsAsFactors = FALSE)
    }
    if (is.null(e) || !nrow(e)) next
    e$cluster <- vapply(seq_len(nrow(e)), function(i) {
      if (e$timing[i] == "clonal") return(truncal[[p]])
      .attach_event(pres, strsplit(e$samples[i], ",")[[1]], M)
    }, character(1))
    cn_ev[[p]] <- e
  }
  cn_ev <- do.call(rbind, cn_ev)
  cn_ev$type <- sub("^.*_", "", cn_ev$event); cn_ev$arm <- sub("_[^_]+$", "", cn_ev$event)

  # ---- archery_cohort input ----
  keep_p <- names(truncal)[!is.na(truncal) & vapply(ccf_mats, nrow, 1L) >= 2]
  ccf_string <- function(cl, M) paste0(colnames(M), ":", sprintf("%.17g", M[cl, ]), collapse = ";")
  mut_rows <- lapply(keep_p, function(p) {
    M <- ccf_mats[[p]]
    anc <- data.frame(patientID = p, variantID = paste0("cluster_", rownames(M)), cluster = rownames(M),
                      is.driver = FALSE, CCF = vapply(rownames(M), ccf_string, "", M = M))
    d <- unique(dv[dv$patient == p, c("event", "cluster")])
    if (nrow(d)) anc <- rbind(anc, data.frame(patientID = p, variantID = d$event, cluster = d$cluster,
                                              is.driver = TRUE, CCF = vapply(d$cluster, ccf_string, "", M = M)))
    anc
  })
  mutation_data <- do.call(rbind, mut_rows); rownames(mutation_data) <- NULL
  cc <- cn_ev[cn_ev$patient %in% keep_p & !is.na(cn_ev$cluster), ]
  cn_data <- unique(data.frame(patientID = cc$patient, variantID = cc$event, cluster = cc$cluster,
                               is.driver = cc$event %in% cn_drivers, timing = cc$timing,
                               stringsAsFactors = FALSE))
  cohort <- archery_cohort(mutation_data, cn_data, root_rule = truncal[keep_p])

  # ---- Stage 1 tiers (Wirth et al.): 1 early clonal, 2 clonal, 3+ subclonal ----
  wgd_clonal <- wgd$patient[wgd$wgd == "clonal"]
  # mutation multiplicity in clonal WGD tumours -> early (pre-WGD) if m >= 2 in most samples
  dvc <- .variant_ccf(dv, segments)
  mt <- stats::aggregate(cbind(early = dvc$mult >= 2) ~ patient + event + cluster, data = dvc, FUN = mean)
  mt$tier <- ifelse(mt$cluster != truncal[mt$patient], 3,
                    ifelse(mt$patient %in% wgd_clonal & mt$early > 0.5, 1, 2))
  # Stage 1 orders gene-level items (MUT_GENE_A), not consequence splits, so a
  # gene's evidence is not fragmented across rarer sub-events; Stage 2 maps
  # splits back to these items via item_map() when resolving ties.
  mt$event <- item_map(mt$event)
  mt <- stats::aggregate(tier ~ patient + event, data = mt, FUN = min)
  ce <- cn_ev[cn_ev$event %in% cn_drivers, ]
  ce$tier <- ifelse(ce$timing == "clonal", 2, 3)
  if (nrow(ce)) {
    m0 <- stats::aggregate(minor0_frac ~ patient + arm, data = arm_calls, FUN = mean)
    k <- match(paste(ce$patient, ce$arm), paste(m0$patient, m0$arm))
    early <- ce$timing == "clonal" & ce$patient %in% wgd_clonal & ce$type %in% c("loss", "LOH") &
      !is.na(k) & m0$minor0_frac[k] > 0.5
    ce$tier[early] <- 1
    sub <- ce$tier >= 3 & !is.na(ce$depth)
    if (any(sub)) ce$tier[sub] <- 3 + (ce$depth[sub] - min(ce$depth[sub]))
  }
  tiers <- rbind(mt[, c("patient", "event", "tier")], ce[, c("patient", "event", "tier")])
  ww <- wgd[wgd$wgd != "none", ]
  if (nrow(ww)) tiers <- rbind(tiers, data.frame(patient = ww$patient, event = "WGD",
                                                 tier = ifelse(ww$wgd == "clonal", 1.5, 3)))
  tiers <- stats::aggregate(tier ~ patient + event, data = tiers, FUN = min)
  tiers <- tiers[tiers$patient %in% keep_p, ]

  list(cohort = cohort, tiers = tiers, item_map = item_map, truncal = truncal,
       indel_assignment = indel_assign, driver_events = dv, cn_events = cn_ev, wgd = wgd,
       cn_recurrence = rec, cn_drivers = cn_drivers, mutation_data = mutation_data, cn_data = cn_data)
}
