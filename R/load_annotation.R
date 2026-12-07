#' @keywords internal
.load_unique_coords <- function() {
  if (!exists("unique_coords", envir = .probeqc_cache)) {
    p <- system.file("extdata", "all3_unique_coords_hg38.rds", package = "EPICv2ProbeQC")
    if (!nzchar(p) || !file.exists(p)) {
      stop("Bundled file 'all3_unique_coords_hg38.rds' not found. Please reinstall EPICv2ProbeQC.", call. = FALSE)
    }
    .probeqc_cache$unique_coords <- readRDS(p)
  }
  .probeqc_cache$unique_coords
}

#' @keywords internal
.load_platform_map <- function() {
  if (!exists("platform_map", envir = .probeqc_cache)) {
    p <- system.file("extdata", "all3_platform_map.rds", package = "EPICv2ProbeQC")
    if (!nzchar(p) || !file.exists(p)) {
      stop("Bundled file 'all3_platform_map.rds' not found. Please reinstall EPICv2ProbeQC.", call. = FALSE)
    }
    .probeqc_cache$platform_map <- readRDS(p)
  }
  .probeqc_cache$platform_map
}

#' @keywords internal
.load_unique_variants <- function() {
  if (!exists("unique_vars", envir = .probeqc_cache)) {
    p <- system.file("extdata", "all3_variants_gnomad_v41_hg38.rds", package = "EPICv2ProbeQC")
    if (!nzchar(p) || !file.exists(p)) {
      stop("Bundled file 'all3_variants_gnomad_v41_hg38.rds' not found. Please reinstall EPICv2ProbeQC.", call. = FALSE)
    }
    .probeqc_cache$unique_vars <- readRDS(p)
  }
  .probeqc_cache$unique_vars
}

#' Load Sequence-Verified GRCh38 Probe Coordinates for 450K, EPIC v1, or EPIC v2
#'
#' Returns direct bisulfite-aware GRCh38 50-bp alignment coordinates, strand
#' orientation, and integrated Zhou Lab cross-hybridization / titration mask
#' indicators for the requested Illumina Infinium BeadChip platform.
#'
#' @param platform Character. One of \code{"EPICv2"} (935K, default),
#'   \code{"EPICv1"} (850K), or \code{"450K"}.
#' @return A \code{data.frame} of probe coordinates and static QC flags.
#' @export
get_probe_coords <- function(platform = c("EPICv2", "EPICv1", "450K")) {
  plat <- .resolve_platform(platform)
  cache_key <- paste0("coords_", plat)
  if (!exists(cache_key, envir = .probeqc_cache)) {
    pmap <- .load_platform_map()
    uc   <- .load_unique_coords()
    sub  <- pmap[pmap$platform == plat, , drop = FALSE]
    idx  <- match(sub$seq_id, uc$seq_id)
    out  <- data.frame(
      probe_id         = sub$probe_id,
      cpg              = sub$cpg,
      seq_id           = sub$seq_id,
      chr              = uc$chr[idx],
      pos_hg38         = uc$pos_hg38[idx],
      type             = uc$type[idx],
      orig_strand      = sub$orig_strand,
      true_strand_hg38 = uc$true_strand_hg38[idx],
      bs_conv_strand   = uc$bs_conv_strand[idx],
      probe_start      = uc$probe_start[idx],
      probe_end        = uc$probe_end[idx],
      sbe_pos          = uc$sbe_pos[idx],
      align_score      = uc$align_score[idx],
      alt_side_score   = uc$alt_side_score[idx],
      strand_flipped   = sub$strand_flipped,
      probe_class      = sub$probe_class,
      is_sex           = sub$is_sex,
      zhou_nonuniq     = sub$zhou_nonuniq,
      zhou_m_general   = sub$zhou_m_general,
      zhou_titration   = sub$zhou_titration,
      stringsAsFactors = FALSE
    )
    if (plat == "EPICv2") {
      # Preserve backward-compatible column alias v2_id
      out$v2_id <- out$probe_id
    }
    rownames(out) <- NULL
    .probeqc_cache[[cache_key]] <- out
  }
  .probeqc_cache[[cache_key]]
}

#' Load Sequence-Verified GRCh38 Coordinates for EPIC v2.0 (Backward-Compatible Alias)
#'
#' Convenience wrapper around \code{get_probe_coords(platform = "EPICv2")}.
#' @return A \code{data.frame} of EPIC v2.0 probe coordinates.
#' @export
get_epicv2_coords <- function() {
  get_probe_coords(platform = "EPICv2")
}

#' Load gnomAD v4.1 WGS Multi-Ancestry Probe-Body Variants (450K, EPIC v1, EPIC v2)
#'
#' Returns gnomAD v4.1.0 whole-genome sequencing (76,215 WGS; chr1-22, chrX, chrY)
#' SNVs and INDELs overlapping the sequence-verified 0-50 bp probe binding region
#' (including SBE position \code{dist_3prime = 0}) for the specified Infinium platform.
#'
#' @param platform Character. One of \code{"EPICv2"} (default), \code{"EPICv1"}, or \code{"450K"}.
#' @param ancestry Character. Target ancestry: \code{"ALL"}, \code{"EAS"}, \code{"EUR"}
#'   (aliased to gnomAD \code{"NFE"}), \code{"AFR"}, \code{"SAS"}, \code{"AMR"},
#'   \code{"FIN"}, \code{"ASJ"}, or \code{"ANY"} (max MAF across all ancestries).
#' @param maf Numeric. Minimum minor allele frequency threshold (default \code{0.01};
#'   bundled table supports down to \code{0.005}).
#' @param max_dist Integer. Maximum distance from the probe 3' SBE site (0 to 50 bp;
#'   default \code{5L}).
#' @param variant_type Character. Which variant classes to return: \code{"all"} (SNVs + INDELs,
#'   default), \code{"snv"}, or \code{"indel"}.
#' @param include_indel Logical or \code{NULL}. Backward-compatible override; if \code{FALSE},
#'   restricts to SNVs only.
#' @param drop_bs_neutral Logical. If \code{FALSE} (default), bisulfite-conversion-neutral
#'   non-CpG transitions (\code{+ C/T} or \code{- A/G}) are excluded from the returned
#'   artifact table. Set \code{TRUE} to include all SNVs regardless of bisulfite chemistry
#'   (recommended for neural or embryonic tissues with non-CpG methylation).
#' @return A \code{data.frame} of probe-variant annotations.
#' @export
get_probe_variants <- function(platform = c("EPICv2", "EPICv1", "450K"),
                               ancestry = "ALL",
                               maf = 0.01,
                               max_dist = 5L,
                               variant_type = c("all", "snv", "indel"),
                               include_indel = NULL,
                               drop_bs_neutral = FALSE) {
  plat <- .resolve_platform(platform)
  anc  <- .normalize_ancestry(ancestry)
  variant_type <- match.arg(variant_type)
  if (!is.null(include_indel)) {
    .check_flag(include_indel, "include_indel")
    if (!include_indel) variant_type <- "snv"
  }
  if (!is.numeric(maf) || length(maf) != 1L || is.na(maf) || maf < 0 || maf > 0.5) {
    stop("'maf' must be a single non-NA number in [0, 0.5].", call. = FALSE)
  }
  if (!is.numeric(max_dist) || length(max_dist) != 1L || is.na(max_dist)) {
    stop("'max_dist' must be a single integer between 0 and 50.", call. = FALSE)
  }
  max_dist <- as.integer(max_dist)
  if (is.na(max_dist) || max_dist < 0L || max_dist > 50L) {
    stop("'max_dist' must be a single integer between 0 and 50.", call. = FALSE)
  }
  .check_flag(drop_bs_neutral, "drop_bs_neutral")
  if (maf < 0.005) {
    warning("Bundled gnomAD v4.1 variant table stores variants with MAF >= 0.005 in at least one ancestry; variants below 0.005 across all ancestries are not included.", call. = FALSE)
  }

  v <- .load_unique_variants()
  pmap <- .load_platform_map()
  sub_p <- pmap[pmap$platform == plat & pmap$seq_id > 0L, c("probe_id", "cpg", "seq_id"), drop = FALSE]

  # Scale stored as integer ten-thousandths (0..5000, i.e., 0.0001 precision)
  maf_int <- as.integer(round(maf * 10000L))
  if (anc == "ANY") {
    pop_maf <- pmax(v$maf_ALL, v$maf_EAS, v$maf_EUR, v$maf_AFR, v$maf_SAS, v$maf_AMR, v$maf_FIN, v$maf_ASJ)
  } else {
    pop_maf <- v[[paste0("maf_", anc)]]
  }

  maf_pass <- if (maf_int == 0L) (pop_maf > 0L) else (pop_maf >= maf_int)
  keep <- maf_pass & (v$dist_3prime <= max_dist) & (v$seq_id %in% sub_p$seq_id)
  if (variant_type == "snv") {
    keep <- keep & (!v$is_indel)
  } else if (variant_type == "indel") {
    keep <- keep & v$is_indel
  }
  if (!drop_bs_neutral) {
    keep <- keep & (!v$bs_neutral)
  }

  v_sub <- v[keep, c("seq_id", "chr", "var_pos", "ref", "alt", "is_indel", "dist_3prime", "bs_neutral"), drop = FALSE]
  v_sub$maf <- pop_maf[keep] / 10000

  if (nrow(v_sub) == 0L) {
    out <- data.frame(
      probe_id = character(0), cpg = character(0), chr = character(0),
      var_pos = integer(0), ref = character(0), alt = character(0),
      is_indel = logical(0), dist_3prime = integer(0), bs_neutral = logical(0),
      maf = numeric(0), stringsAsFactors = FALSE
    )
    if (plat == "EPICv2") out$v2_id <- character(0)
    return(out)
  }

  # Expand seq_id -> platform probe_id (preserving EPIC v2 multi-copy probes cleanly)
  merged <- merge(sub_p, v_sub, by = "seq_id", sort = FALSE)
  out <- merged[, c("probe_id", "cpg", "chr", "var_pos", "ref", "alt", "is_indel", "dist_3prime", "bs_neutral", "maf"), drop = FALSE]
  if (plat == "EPICv2") {
    out$v2_id <- out$probe_id
  }
  rownames(out) <- NULL
  out
}

#' Load Probe-Body Variants for EPIC v2.0 (Backward-Compatible Wrapper)
#'
#' @inheritParams get_probe_variants
#' @export
get_epicv2_variants <- function(ancestry = "ALL",
                                maf = 0.01,
                                max_dist = 50L,
                                include_indel = TRUE,
                                drop_bs_neutral = FALSE) {
  get_probe_variants(
    platform = "EPICv2",
    ancestry = ancestry,
    maf = maf,
    max_dist = max_dist,
    include_indel = include_indel,
    drop_bs_neutral = drop_bs_neutral
  )
}

#' Summarize Array-Wide Static QC Counts for 450K, EPIC v1, or EPIC v2
#'
#' Prints and invisibly returns a concise QC summary table covering platform alignment,
#' cross-hybridization, titration flags, sex/non-CpG counts, and gnomAD v4.1 SNV/INDEL
#' counts at the requested ancestry, MAF, and 3'-distance threshold.
#'
#' @param platform Character. \code{"EPICv2"} (default), \code{"EPICv1"}, or \code{"450K"}.
#' @param ancestry Character. Target ancestry (default \code{"ALL"}).
#' @param maf Numeric. Minimum MAF threshold (default \code{0.01}).
#' @param max_dist Integer. Distance cutoff from 3' SBE site (default \code{5L}).
#' @return A \code{data.frame} of summary counts (returned invisibly if printed).
#' @export
summarize_probe_qc <- function(platform = c("EPICv2", "EPICv1", "450K"),
                               ancestry = "ALL",
                               maf = 0.01,
                               max_dist = 5L) {
  plat <- .resolve_platform(platform)
  anc  <- .normalize_ancestry(ancestry)
  coords <- get_probe_coords(plat)
  v_all  <- get_probe_variants(plat, ancestry = anc, maf = maf, max_dist = max_dist, drop_bs_neutral = TRUE)
  v_mis  <- v_all[!v_all$bs_neutral, , drop = FALSE]
  v_ind  <- v_all[v_all$is_indel, , drop = FALSE]

  p_all <- unique(v_all$probe_id)
  p_mis <- unique(v_mis$probe_id)
  p_ind <- unique(v_ind$probe_id)
  p_bs_rescued <- setdiff(p_all, p_mis)

  n_tot <- nrow(coords)
  n_nonuniq <- sum(coords$zhou_nonuniq, na.rm = TRUE)
  n_mgen    <- sum(coords$zhou_m_general, na.rm = TRUE)
  n_titr    <- sum(coords$zhou_titration, na.rm = TRUE)
  n_sex     <- sum(coords$is_sex, na.rm = TRUE)
  n_noncpg  <- sum(coords$probe_class != "cg", na.rm = TRUE)
  n_flip    <- sum(coords$strand_flipped, na.rm = TRUE)

  df <- data.frame(
    category = c(
      sprintf("Total %s probes (annotated)", plat),
      "Bioconductor strand-polarity mismatch",
      "Sex chromosome probes (chrX + chrY)",
      "Non-CpG probes (ch / nv / other)",
      "Cross-reactive / non-unique (Zhou M_nonuniq+M_mapping)",
      "Zhou M_general (combined legacy mask)",
      "Zhou M_uncorr_titration (EPIC v2 titration)",
      sprintf("0-%dbp any variant (gnomAD v4.1 %s, MAF>=%.3f)", max_dist, anc, maf),
      sprintf("0-%dbp non-neutral mismatch + INDEL (flagged)", max_dist),
      sprintf("0-%dbp INDEL-overlapping probes", max_dist),
      sprintf("0-%dbp bisulfite-neutral rescued probes", max_dist)
    ),
    n_probes = c(
      n_tot, n_flip, n_sex, n_noncpg, n_nonuniq, n_mgen, n_titr,
      length(p_all), length(p_mis), length(p_ind), length(p_bs_rescued)
    ),
    pct_array = round(100 * c(
      n_tot, n_flip, n_sex, n_noncpg, n_nonuniq, n_mgen, n_titr,
      length(p_all), length(p_mis), length(p_ind), length(p_bs_rescued)
    ) / max(1L, n_tot), 2),
    stringsAsFactors = FALSE
  )
  df
}

#' Backward-Compatible Summary Alias for EPIC v2.0
#' @inheritParams summarize_probe_qc
#' @export
summarize_epicv2_qc <- function(ancestry = "ALL", maf = 0.01, max_dist = 5L) {
  summarize_probe_qc(platform = "EPICv2", ancestry = ancestry, maf = maf, max_dist = max_dist)
}
