# =====================================================================
# Genome constants and tree utilities used across the package.
#
# hg38 chromosome lengths and centromere positions, the arm table built
# from them, a Newick parser and the small tree walks that the MEDICC2
# input path in prepare.R needs.
# =====================================================================

.HG38 <- data.frame(
  chr = c(as.character(1:22), "X"),
  length = c(248956422,242193529,198295559,190214555,181538259,170805979,
             159345973,145138636,138394717,133797422,135086622,133275309,
             114364328,107043718,101991189,90338345,83257441,80373285,
             58617616,64444167,46709983,50818468,156040895),
  cen = c(123400000,93900000,90900000,50000000,48400000,60550000,
          60100000,45200000,43850000,39800000,53400000,35500000,
          17700000,17150000,19000000,36850000,25050000,18450000,
          26150000,28050000,11950000,15550000,60950000),
  stringsAsFactors = FALSE)
.AUTOSOMES    <- as.character(1:22)   # chrX excluded (male hemizygosity)
.ACROCENTRIC  <- c("13","14","15","21","22")
.ARM_FRACTION <- 0.50

.arms_hg38 <- function() {
  H <- .HG38
  out <- do.call(rbind, lapply(which(H$chr %in% .AUTOSOMES), function(i) {
    ch <- H$chr[i]; cen <- H$cen[i]; len <- H$length[i]
    rows <- data.frame(chr = ch, arm = paste0(ch, "q"), start = cen, end = len,
                       stringsAsFactors = FALSE)
    if (!(ch %in% .ACROCENTRIC)) {
      rows <- rbind(data.frame(chr = ch, arm = paste0(ch, "p"), start = 1, end = cen,
                               stringsAsFactors = FALSE), rows)
    }
    rows
  }))
  out$armlen <- out$end - out$start
  out
}

.parse_newick <- function(txt) {
  txt <- gsub("\\s", "", txt); txt <- sub(";$", "", txt)
  pos <- 1L; nodes <- list(); internal_ct <- 0L
  read_label <- function() {
    lab <- ""
    while (pos <= nchar(txt) && !(substr(txt, pos, pos) %in% c(",", ")", ":", ";"))) {
      lab <- paste0(lab, substr(txt, pos, pos)); pos <<- pos + 1L
    }
    lab
  }
  skip_length <- function() {
    if (substr(txt, pos, pos) == ":") {
      pos <<- pos + 1L
      while (pos <= nchar(txt) && grepl("[0-9.eE+-]", substr(txt, pos, pos))) pos <<- pos + 1L
    }
  }
  read_node <- function() {
    if (substr(txt, pos, pos) == "(") {
      pos <<- pos + 1L; kids <- c()
      repeat {
        kids <- c(kids, read_node())
        if (substr(txt, pos, pos) == ",") pos <<- pos + 1L else break
      }
      stopifnot(substr(txt, pos, pos) == ")"); pos <<- pos + 1L
      lab <- read_label()
      if (lab == "") { internal_ct <<- internal_ct + 1L; lab <- paste0("_unnamed", internal_ct) }
      skip_length()
      for (k in kids) nodes[[length(nodes) + 1L]] <<- c(lab, k)
      return(lab)
    }
    lab <- read_label(); skip_length(); lab
  }
  root <- read_node()
  ed <- do.call(rbind, lapply(nodes, function(x)
    data.frame(parent = x[1], child = x[2], stringsAsFactors = FALSE)))
  ed$is_leaf <- ed$child %in% setdiff(ed$child, ed$parent)
  allnodes <- unique(c(ed$parent, ed$child))
  depth <- stats::setNames(rep(NA_integer_, length(allnodes)), allnodes)
  depth[root] <- 0L
  changed <- TRUE
  while (changed) {
    changed <- FALSE
    for (i in seq_len(nrow(ed))) {
      if (!is.na(depth[ed$parent[i]]) && is.na(depth[ed$child[i]])) {
        depth[ed$child[i]] <- depth[ed$parent[i]] + 1L; changed <- TRUE
      }
    }
  }
  ed$depth <- as.integer(depth[ed$child])
  attr(ed, "root") <- root
  ed
}

.tree_mrca <- function(ed) {
  nd <- setdiff(ed$child[ed$parent == attr(ed, "root")], "diploid")
  if (length(nd) == 1) nd else NA_character_
}

.leaf_descendants <- function(ed, node) {
  if (node %in% ed$child[ed$is_leaf] || !(node %in% ed$parent)) return(node)
  kids <- ed$child[ed$parent == node]
  unlist(lapply(kids, function(k)
    if (ed$is_leaf[ed$child == k][1]) k else .leaf_descendants(ed, k)))
}

.attach_event <- function(pres, target_samples, M) {
  target_samples <- intersect(target_samples, colnames(pres))
  if (!length(target_samples)) return(NA_character_)
  hit <- rowSums(pres[, target_samples, drop = FALSE]) == length(target_samples)
  cand <- rownames(pres)[hit]
  if (length(cand)) {
    other <- setdiff(colnames(pres), target_samples)
    spec <- if (length(other)) rowSums(!pres[cand, other, drop = FALSE]) else rep(0, length(cand))
    best <- cand[spec == max(spec)]
    if (length(best) > 1) best <- best[which.min(rowMeans(M[best, target_samples, drop = FALSE]))]
    return(best[1])
  }
  names(which.max(rowSums(pres[, target_samples, drop = FALSE])))
}

# VAF + local ASCAT CN + purity -> patient-level clonal call (upper 95% CCF
# bound >= clonal_t in every sample). Validated at 99% vs CONIPHER truncal
# calls on this cohort's driver SNVs; NOT validated on indels, which it is
# used to recover (indel VAFs tend to be biased low, so this errs towards
# calling indels subclonal, i.e. under-recovery rather than false recovery).
