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

#' Retrieve Sequence-Verified GRCh38 Probe Coordinates
#'
#' Returns direct bisulfite-aware 50-bp GRCh38 alignment coordinates, strand
#' orientation, and integrated cross-hybridization and titration mask indicators
#' for Illumina Infinium HumanMethylation450K, MethylationEPIC v1.0 (850K), or
#' MethylationEPIC v2.0 (935K) BeadChips.
#'
#' @param platform Character scalar specifying the array platform: one of
#'   \code{"EPICv2"} (default), \code{"EPICv1"}, or \code{"450K"}.
#'
#' @details
#' Probe 50-mer sequences were aligned directly to bisulfite-converted GRCh38
#' reference strands to resolve strand-orientation discrepancies present in
#' downstream annotation packages and to establish exact 3' single-base extension
#' (SBE) coordinates. Results are cached in memory per session for fast repeated
#' access.
#'
#' The returned \code{data.frame} contains the following columns:
#' \describe{
#'   \item{probe_id}{Platform-specific probe identifier (e.g., \code{cg00000029_TC21} on EPIC v2).}
#'   \item{cpg}{Base CpG identifier without EPIC v2 replicate suffixes.}
#'   \item{seq_id}{Internal unique GRCh38 probe-locus index shared across platforms.}
#'   \item{chr, pos_hg38}{GRCh38 chromosome and 1-based target CpG coordinate.}
#'   \item{type}{Infinium assay chemistry (\code{"I"} or \code{"II"}).}
#'   \item{orig_strand, true_strand_hg38, bs_conv_strand}{Original manifest strand,
#'     sequence-verified GRCh38 strand, and bisulfite conversion strand.}
#'   \item{probe_start, probe_end, sbe_pos}{1-based GRCh38 probe binding interval and
#'     3' SBE position.}
#'   \item{align_score, alt_side_score}{Direct 50-bp bisulfite alignment scores.}
#'   \item{strand_flipped}{Logical indicator of strand-polarity discrepancy relative
#'     to the Bioconductor annotation.}
#'   \item{probe_class}{Probe prefix class (\code{"cg"}, \code{"ch"}, \code{"rs"}, \code{"nv"}).}
#'   \item{is_sex}{Logical indicator for sex-chromosome (\code{chrX}/\code{chrY}) probes.}
#'   \item{zhou_nonuniq, zhou_m_general, zhou_titration}{Integrated Zhou Lab mapping,
#'     general, and EPIC v2 titration mask indicators.}
#'   \item{v2_id}{(EPIC v2 only) Backward-compatible alias of \code{probe_id}.}
#' }
#'
#' @return A \code{data.frame} with one row per annotated probe on the selected platform.
#'
#' @seealso \code{\link{get_probe_variants}}, \code{\link{get_probe_mask}},
#'   \code{\link{summarize_probe_qc}}, \code{\link{detect_platform}}
#'
#' @references
#' Zhou W, Laird PW, Shen H (2017). Comprehensive characterization, annotation and
#' innovative use of Infinium DNA methylation BeadChip probes. \emph{Nucleic Acids Research},
#' 45(4):e22.
#'
#' @examples
#' coords <- get_probe_coords("EPICv2")
#' head(coords[, c("probe_id", "chr", "pos_hg38", "type", "is_sex", "zhou_nonuniq")])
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

#' Query gnomAD v4.1 WGS Multi-Ancestry Probe-Body Variants
#'
#' Retrieves single-nucleotide variants (SNVs) and insertions/deletions (INDELs)
#' from gnomAD v4.1.0 whole-genome sequencing (76,215 genomes across \code{chr1-22},
#' \code{chrX}, and \code{chrY}) overlapping sequence-verified 0-50 bp probe binding
#' regions on Illumina 450K, EPIC v1 (850K), or EPIC v2 (935K) arrays.
#'
#' @param platform Character scalar specifying the array platform: \code{"EPICv2"}
#'   (default), \code{"EPICv1"}, or \code{"450K"}.
#' @param ancestry Character scalar specifying the reference population for minor
#'   allele frequency (MAF) filtering: \code{"ALL"} (default), \code{"EAS"},
#'   \code{"EUR"} (aliased to gnomAD \code{"NFE"}), \code{"AFR"}, \code{"SAS"},
#'   \code{"AMR"}, \code{"FIN"}, \code{"ASJ"}, or \code{"ANY"} (maximum MAF across
#'   all bundled ancestries).
#' @param maf Numeric scalar in \code{[0, 0.5]}. Minimum ancestry MAF threshold
#'   (default \code{0.01}; the bundled catalog stores PASS variants with
#'   \code{MAF >= 0.005} in at least one ancestry).
#' @param max_dist Integer scalar in \code{0:50}. Maximum distance in base pairs from
#'   the probe 3' single-base extension (SBE) site (default \code{5L}; \code{0L}
#'   corresponds to the SBE/target CpG base).
#' @param variant_type Character scalar indicating variant class: \code{"all"}
#'   (SNVs and INDELs, default), \code{"snv"}, or \code{"indel"}.
#' @param include_indel Optional logical override retained for backward compatibility;
#'   if \code{FALSE}, restricts output to SNVs only.
#' @param drop_bs_neutral Logical scalar. If \code{FALSE} (default), bisulfite-conversion-neutral
#'   non-CpG transitions (C/T on the bisulfite-converted \code{+} strand or A/G on the
#'   \code{-} strand outside the target CpG) are excluded from the artifact table.
#'   Set to \code{TRUE} to include all variants regardless of bisulfite chemistry
#'   (recommended for neural or embryonic tissues with substantial non-CpG methylation).
#'
#' @details
#' Genetic variants near the 3' SBE site (especially within 0-5 bp) and INDELs
#' within the probe binding footprint can disrupt hybridization or single-base
#' extension, producing genotype-driven bimodal or multimodal beta-value artifacts.
#' Conversely, C/T transitions on the \code{+} strand (or A/G on the \code{-} strand)
#' outside the interrogated CpG site are converted to identical thymine/uracil
#' sequences after bisulfite treatment in somatic tissues and therefore do not alter
#' hybridization chemistry.
#'
#' The returned \code{data.frame} contains the following columns:
#' \describe{
#'   \item{probe_id}{Platform-specific probe identifier.}
#'   \item{cpg}{Base CpG identifier without EPIC v2 replicate suffixes.}
#'   \item{chr, var_pos}{GRCh38 chromosome and 1-based genomic position of the variant.}
#'   \item{ref, alt}{GRCh38 reference and alternate alleles.}
#'   \item{is_indel}{Logical indicator (\code{TRUE} for INDELs, \code{FALSE} for SNVs).}
#'   \item{dist_3prime}{Integer distance (0-50 bp) from the probe 3' SBE site.}
#'   \item{bs_neutral}{Logical indicator for bisulfite-conversion-neutral non-CpG transitions.}
#'   \item{maf}{Minor allele frequency in the requested \code{ancestry}.}
#'   \item{v2_id}{(EPIC v2 only) Backward-compatible alias of \code{probe_id}.}
#' }
#'
#' @return A \code{data.frame} with one row per probe-variant overlap passing the
#'   specified criteria.
#'
#' @seealso \code{\link{get_probe_coords}}, \code{\link{get_probe_mask}},
#'   \code{\link{filter_snp_probes}}, \code{\link{summarize_probe_qc}}
#'
#' @references
#' Chen S, Francioli LC, Goodrich JK, et al. (2024). A genomic mutational constraint
#' map using variation in 76,156 human genomes. \emph{Nature}, 625:92-100.
#'
#' @examples
#' # Query common East Asian SNVs and INDELs within 0-5 bp of the 3' SBE site on EPIC v2
#' vars_eas <- get_probe_variants("EPICv2", ancestry = "EAS", maf = 0.01, max_dist = 5L)
#' head(vars_eas)
#'
#' # Restrict strictly to 0-5 bp INDELs at MAF >= 5%
#' indels <- get_probe_variants("EPICv2", ancestry = "EAS", maf = 0.05,
#'                              max_dist = 5L, variant_type = "indel")
#' nrow(indels)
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

#' Summarize Array-Wide Static Probe Quality Control Counts
#'
#' Computes a summary table of probe counts across alignment, sex-chromosome,
#' non-CpG, cross-hybridization, titration, and gnomAD v4.1 SNV/INDEL categories
#' for the requested platform, ancestry, MAF, and 3'-distance threshold.
#'
#' @param platform Character scalar: \code{"EPICv2"} (default), \code{"EPICv1"}, or \code{"450K"}.
#' @param ancestry Character scalar specifying target ancestry (default \code{"ALL"}).
#' @param maf Numeric scalar specifying minimum MAF threshold (default \code{0.01}).
#' @param max_dist Integer scalar specifying maximum 3'-SBE distance in bp (default \code{5L}).
#' @return A \code{data.frame} with columns \code{category}, \code{n_probes}, and \code{pct_array}.
#' @seealso \code{\link{get_probe_coords}}, \code{\link{get_probe_variants}}, \code{\link{get_probe_mask}}
#' @examples
#' summarize_probe_qc("EPICv2", ancestry = "EAS", maf = 0.01, max_dist = 5L)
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
