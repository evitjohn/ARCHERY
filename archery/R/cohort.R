#' Build an ARCHERY cohort object from two simple, REVOLVER-style dataframes
#'
#' @param mutation_data A data.frame of SNV/indel driver events, with columns:
#'   \describe{
#'     \item{patientID}{Patient identifier}
#'     \item{variantID}{Event identifier -- a gene name, or any custom label.}
#'     \item{cluster}{Subclone/cluster ID within that patient, from whatever
#'       clustering method your pipeline uses (PyClone, PyClone-VI, DPClust,
#'       CONIPHER, or equivalent) -- ARCHERY only needs the resulting
#'       cluster assignment and CCF, not the method that produced them.}
#'     \item{is.driver}{Logical. TRUE for events that should be tracked as
#'       recurrent trajectory nodes.}
#'     \item{CCF}{Per-sample CCF as a single string, "SAMPLE1:0.52;SAMPLE2:0.91"
#'       (same encoding convention as REVOLVER's own CCF_parser).}
#'   }
#' @param cn_data Optional data.frame of copy-number / structural events
#'   (e.g. from MEDICC2), kept separate from `mutation_data` since it
#'   typically comes from a different upstream tool and pipeline. Requires
#'   `patientID`, `variantID`, `cluster`, `is.driver` as in `mutation_data`,
#'   plus **either**:
#'   \describe{
#'     \item{CCF}{Same format as mutation_data, if your CN caller provides
#'       quantitative per-sample CCF.}
#'     \item{timing}{"clonal" or "subclonal", if it doesn't (this is the
#'       typical MEDICC2-style output). The event then inherits its
#'       cluster's CCF profile from whatever other rows already anchor
#'       that (patient, cluster) -- since once `cluster` is known, the CN
#'       event's own CCF doesn't add placement information. A cluster with
#'       no CCF-bearing row anywhere (mutation or CN) to anchor it raises
#'       an error rather than guessing.}
#'   }
#'   Plus optionally `event.type` (e.g. "gain", "loss", "LOH", "WGD") for
#'   plotting. Leave `cn_data` `NULL` entirely for mutation-only cohorts.
#' @param root_rule How to identify each patient's truncal cluster. Default
#'   `"max_mean_ccf"` picks the cluster with the highest mean CCF across
#'   samples. Pass a named character vector (patientID -> cluster) to
#'   specify explicitly instead.
#' @return An object of class `archery_cohort`.
#' @export
archery_cohort <- function(mutation_data, cn_data = NULL, root_rule = "max_mean_ccf") {
  req_core <- c("patientID", "variantID", "cluster", "is.driver")

  .validate <- function(data, label, require_ccf = TRUE) {
    missing_cols <- setdiff(req_core, names(data))
    if (length(missing_cols)) {
      stop("archery_cohort(): ", label, " is missing required column(s): ",
           paste(missing_cols, collapse = ", "), call. = FALSE)
    }
    if (require_ccf && !"CCF" %in% names(data)) {
      stop("archery_cohort(): ", label, " has no CCF column (and no timing ",
           "column as an alternative for cn_data).", call. = FALSE)
    }
    if (is.numeric(data$patientID)) {
      warning("archery_cohort(): patientID in ", label, " was numeric on input. ",
              "If your IDs have leading zeros (e.g. \"005\"), they are likely ",
              "already lost upstream (a common cause: read.csv() without ",
              "colClasses). Re-check your loader.", call. = FALSE)
    }
    data$patientID <- as.character(data$patientID)
    data$variantID <- as.character(data$variantID)
    data$cluster   <- as.character(data$cluster)
    if (!is.logical(data$is.driver)) {
      stop("archery_cohort(): ", label, " is.driver must be logical (TRUE/FALSE), got ",
           class(data$is.driver)[1], call. = FALSE)
    }
    if ("CCF" %in% names(data)) {
      chk <- !is.na(data$CCF)
      bad_ccf <- chk & !grepl("^[^:;]+:[0-9.eE+-]+(;[^:;]+:[0-9.eE+-]+)*$", data$CCF)
      if (any(bad_ccf)) {
        stop("archery_cohort(): malformed CCF string(s) in ", label, " at row(s) ",
             paste(head(which(bad_ccf), 5), collapse = ", "),
             ' -- expected format "SAMPLE1:0.52;SAMPLE2:0.91"', call. = FALSE)
      }
    } else {
      data$CCF <- NA_character_
    }
    data
  }

  mutation_data <- .validate(mutation_data, "mutation_data", require_ccf = TRUE)
  mutation_data$event.source <- "mutation"
  if (!"event.type" %in% names(mutation_data)) mutation_data$event.type <- NA_character_
  if (!"timing" %in% names(mutation_data)) mutation_data$timing <- NA_character_

  if (!is.null(cn_data)) {
    has_ccf <- "CCF" %in% names(cn_data)
    has_timing <- "timing" %in% names(cn_data)
    if (!has_ccf && !has_timing) {
      stop("archery_cohort(): cn_data needs either a CCF column or a timing ",
           '("clonal"/"subclonal") column.', call. = FALSE)
    }
    cn_data <- .validate(cn_data, "cn_data", require_ccf = FALSE)
    cn_data$event.source <- "cn"
    if (!"event.type" %in% names(cn_data)) cn_data$event.type <- NA_character_
    if (!"timing" %in% names(cn_data)) cn_data$timing <- NA_character_

    # inherit CCF from whatever other rows (mutation or CN) already anchor
    # each (patient, cluster) pair, for any cn_data row missing its own CCF
    all_anchors <- rbind(
      mutation_data[!is.na(mutation_data$CCF), c("patientID","cluster","CCF")],
      cn_data[!is.na(cn_data$CCF), c("patientID","cluster","CCF")]
    )
    needs_inherit <- is.na(cn_data$CCF)
    if (any(needs_inherit)) {
      key_needed <- paste(cn_data$patientID[needs_inherit], cn_data$cluster[needs_inherit])
      key_anchor <- paste(all_anchors$patientID, all_anchors$cluster)
      m <- match(key_needed, key_anchor)
      unresolved <- is.na(m)
      if (any(unresolved)) {
        bad <- unique(paste0(cn_data$patientID[needs_inherit][unresolved], ":",
                              cn_data$cluster[needs_inherit][unresolved]))
        stop("archery_cohort(): cn_data row(s) with timing but no CCF, whose ",
             "(patient, cluster) has no CCF anchor anywhere else: ",
             paste(head(bad, 5), collapse = ", "),
             " -- cannot place these events without at least one CCF-bearing ",
             "row for that cluster.", call. = FALSE)
      }
      cn_data$CCF[needs_inherit] <- all_anchors$CCF[m]
    }

    keep_cols <- c(req_core, "CCF", "event.source", "event.type", "timing")
    data <- rbind(mutation_data[, keep_cols], cn_data[, keep_cols])
  } else {
    data <- mutation_data[, c(req_core, "CCF", "event.source", "event.type", "timing")]
  }

  .parse_ccf <- function(s) {
    parts <- strsplit(s, ";")[[1]]
    kv <- strsplit(parts, ":")
    setNames(as.numeric(vapply(kv, `[`, "", 2)), vapply(kv, `[`, "", 1))
  }

  patients <- sort(unique(data$patientID))
  per_patient <- list()
  skipped <- character(0)

  for (p in patients) {
    d <- data[data$patientID == p, ]
    ccf_list <- lapply(d$CCF, .parse_ccf)
    all_samples <- sort(unique(unlist(lapply(ccf_list, names))))
    clusters <- sort(unique(d$cluster))

    if (length(clusters) < 2) { skipped <- c(skipped, p); next }

    M <- matrix(0, length(clusters), length(all_samples),
                dimnames = list(clusters, all_samples))
    for (i in seq_len(nrow(d))) {
      cc <- ccf_list[[i]]
      M[d$cluster[i], names(cc)] <- pmax(M[d$cluster[i], names(cc)], cc)
    }
    M[M < 0] <- 0; M[M > 1] <- 1

    if (is.character(root_rule) && length(root_rule) == 1 && root_rule == "max_mean_ccf") {
      root <- names(which.max(rowMeans(M)))
    } else if (is.character(root_rule) && p %in% names(root_rule)) {
      root <- root_rule[[p]]
    } else {
      root <- names(which.max(rowMeans(M)))
    }

    dd <- d[d$is.driver, ]
    events_by_cluster <- split(dd$variantID, dd$cluster)
    event_source <- setNames(dd$event.source, dd$variantID)
    event_type   <- setNames(dd$event.type, dd$variantID)

    per_patient[[p]] <- list(
      patient = p, M = M, clusters = clusters, samples = all_samples,
      root = root, events_by_cluster = events_by_cluster,
      event_source = event_source, event_type = event_type
    )
  }

  if (length(skipped)) {
    warning("archery_cohort(): skipped ", length(skipped),
            " patient(s) with fewer than 2 clusters (nothing to order): ",
            paste(skipped, collapse = ", "), call. = FALSE)
  }

  driver_alphabet <- sort(unique(data$variantID[data$is.driver]))
  structure(
    list(raw_mutation = mutation_data, raw_cn = cn_data, patients = per_patient,
         driver_alphabet = driver_alphabet, n_patients = length(per_patient),
         skipped = skipped, has_cn = !is.null(cn_data)),
    class = "archery_cohort"
  )
}

#' @export
print.archery_cohort <- function(x, ...) {
  cat("<archery_cohort>\n")
  cat(" ", x$n_patients, "patients,", length(x$driver_alphabet), "driver events",
      if (x$has_cn) "(mutation + CN)" else "(mutation only)", "\n")
  if (length(x$skipped)) cat(" ", length(x$skipped), "patient(s) skipped (< 2 clusters)\n")
}
