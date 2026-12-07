# Internal package cache environment (avoids reloading RDS on repeated calls)
.probeqc_cache <- new.env(parent = emptyenv())

#' @keywords internal
.check_flag <- function(x, arg) {
  if (!is.logical(x) || length(x) != 1L || is.na(x)) {
    stop(sprintf("'%s' must be a single non-NA logical value (TRUE or FALSE).", arg), call. = FALSE)
  }
}

#' @keywords internal
.check_suggests <- function(pkg, feature) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop(
      sprintf(
        "Package '%s' is required for %s.\nInstall it with:\n  BiocManager::install('%s')",
        pkg, feature, pkg
      ),
      call. = FALSE
    )
  }
}

#' Normalize Ancestry Code (Supports gnomAD v4.1 and 1000G Labels)
#' @keywords internal
.normalize_ancestry <- function(ancestry) {
  if (!is.character(ancestry) || length(ancestry) != 1L || is.na(ancestry)) {
    stop("'ancestry' must be a single character string.", call. = FALSE)
  }
  a <- toupper(trimws(ancestry))
  if (a == "NFE") a <- "EUR"
  valid <- c("ALL", "EAS", "EUR", "AFR", "SAS", "AMR", "FIN", "ASJ", "ANY")
  if (!(a %in% valid)) {
    stop(
      sprintf("Invalid ancestry '%s'. Choose one of: %s (note: 'NFE' is aliased to 'EUR').",
              ancestry, paste(valid, collapse = ", ")),
      call. = FALSE
    )
  }
  a
}

#' Detect Infinium Methylation Platform Automatically from Probe IDs
#'
#' Infers whether a probe vector, matrix, or Bioconductor object originates from
#' Illumina \code{"EPICv2"} (935K), \code{"EPICv1"} (850K), or \code{"450K"}.
#'
#' @param x Character vector of probe IDs, matrix/data.frame with probe rownames,
#'   \code{SummarizedExperiment}, or \code{minfi} object.
#' @return Character scalar: \code{"EPICv2"}, \code{"EPICv1"}, or \code{"450K"}.
#' @seealso \code{\link{get_probe_coords}}, \code{\link{run_methyl_qc}}
#' @examples
#' detect_platform(head(get_probe_coords("EPICv2")$probe_id, 100))
#' detect_platform(head(get_probe_coords("450K")$probe_id, 100))
#' @export
detect_platform <- function(x) {
  ids <- .extract_probe_ids(x)
  if (length(ids) == 0L) {
    stop("Cannot detect platform from an empty input; please specify 'platform' explicitly.", call. = FALSE)
  }
  # 1. Explicit EPIC v2 replicate suffixes (_TC11, _BC21, _TC110, etc.) or nv probes
  if (any(grepl("_[A-Z]{2}[0-9]+$", ids, perl = TRUE)) || any(grepl("^nv", ids))) {
    return("EPICv2")
  }
  # 2. Check overlap with platform-unique probe sets from bundled platform map
  pmap <- .load_platform_map()
  # Fast heuristic on sampled IDs if huge
  probe_check <- if (length(ids) > 50000L) ids[seq(1L, length(ids), length.out = 50000L)] else ids
  p450 <- pmap$probe_id[pmap$platform == "450K"]
  pv1  <- pmap$probe_id[pmap$platform == "EPICv1"]
  pv2  <- pmap$cpg[pmap$platform == "EPICv2"]

  n_450     <- sum(probe_check %in% p450)
  n_v1      <- sum(probe_check %in% pv1)
  n_v2_pref <- sum(probe_check %in% pv2)

  v2_strict_only <- sum(probe_check %in% setdiff(pv2, union(pv1, p450)))
  v1_strict_only <- sum(probe_check %in% setdiff(pv1, p450))
  if (v2_strict_only > 20L && v2_strict_only >= v1_strict_only) {
    return("EPICv2")
  }
  if (v1_strict_only > 20L || (n_v1 > n_450 && length(ids) > 500000L)) {
    return("EPICv1")
  }
  if (n_450 >= n_v1 && n_450 >= n_v2_pref) {
    return("450K")
  }
  if (n_v1 >= n_v2_pref) "EPICv1" else "EPICv2"
}

#' @keywords internal
.resolve_platform <- function(platform, x = NULL) {
  if (!is.character(platform) || length(platform) < 1L) {
    stop("'platform' must be one of 'auto', 'EPICv2', 'EPICv1', or '450K'.", call. = FALSE)
  }
  p <- platform[1L]
  p_low <- tolower(trimws(p))
  if (p_low == "auto") {
    if (is.null(x)) return("EPICv2")
    return(detect_platform(x))
  }
  if (p_low %in% c("epicv2", "epic_v2", "epic2", "935k", "900k")) return("EPICv2")
  if (p_low %in% c("epicv1", "epic_v1", "epic1", "epic", "850k")) return("EPICv1")
  if (p_low %in% c("450k", "hm450", "hm450k", "450")) return("450K")
  stop(sprintf("Unsupported platform '%s'. Choose 'auto', 'EPICv2', 'EPICv1', or '450K'.", p), call. = FALSE)
}

#' @keywords internal
.resolve_max_dist <- function(preset = c("zhou_5bp", "full_50bp", "custom"), max_dist = NULL) {
  if (!is.null(max_dist)) {
    if (!is.numeric(max_dist) || length(max_dist) != 1L || is.na(max_dist)) {
      stop("'max_dist' must be a single integer between 0 and 50.", call. = FALSE)
    }
    d <- as.integer(max_dist)
    if (is.na(d) || d < 0L || d > 50L) {
      stop("'max_dist' must be an integer between 0 and 50.", call. = FALSE)
    }
    return(d)
  }
  preset <- match.arg(preset, choices = c("zhou_5bp", "full_50bp", "custom"))
  if (preset == "custom") {
    stop("When preset = 'custom', you must supply an integer 'max_dist' (0 to 50).", call. = FALSE)
  }
  if (preset == "zhou_5bp") 5L else 50L
}

#' @keywords internal
.is_v2_id <- function(ids) {
  grepl("_[A-Z]{2}[0-9]+$", ids, perl = TRUE)
}

#' @keywords internal
.strip_v2_suffix <- function(ids) {
  sub("_[A-Z]{2}[0-9]+$", "", ids, perl = TRUE)
}

#' Extract Probe Identifiers from Supported R / Bioconductor Objects
#' @keywords internal
.extract_probe_ids <- function(x) {
  if (is.character(x)) {
    return(x)
  }
  if (is.matrix(x) || is.data.frame(x)) {
    rn <- rownames(x)
    if (is.null(rn)) {
      stop("Input matrix or data.frame must have probe IDs in rownames(x).", call. = FALSE)
    }
    return(rn)
  }
  rn <- tryCatch(rownames(x), error = function(e) NULL)
  if (!is.null(rn) && is.character(rn)) {
    return(rn)
  }
  stop(
    sprintf("Unsupported input class '%s'. Supply a character vector, matrix, data.frame, SummarizedExperiment, or minfi object.",
            paste(class(x), collapse = "/")),
    call. = FALSE
  )
}

#' Subset Input Object by Logical Keep Vector
#' @keywords internal
.subset_probes <- function(x, keep) {
  if (is.character(x)) {
    return(x[keep])
  }
  x[keep, , drop = FALSE]
}

#' Apply keep_probes Whitelist Protection
#' @keywords internal
.apply_whitelist <- function(ids, keep, keep_probes = NULL) {
  if (is.null(keep_probes) || length(keep_probes) == 0L) {
    return(keep)
  }
  if (!is.character(keep_probes)) {
    stop("'keep_probes' must be a character vector of probe IDs or CpG prefixes.", call. = FALSE)
  }
  prot <- (ids %in% keep_probes) | (.strip_v2_suffix(ids) %in% keep_probes)
  keep | prot
}
