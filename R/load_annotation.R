# Internal package cache environment (avoids reloading RDS on repeated calls)
.epicv2_cache <- new.env(parent = emptyenv())

#' Load Sequence-Verified GRCh38 Coordinates for All EPIC v2.0 (935K) Probes
#'
#' Returns a data.frame containing direct GRCh38 50-bp bisulfite-aware alignment
#' coordinates for all ~930,000 Illumina Infinium MethylationEPIC v2.0 probes,
#' resolving the 98.6% strand-polarity mismatch in
#' \code{IlluminaHumanMethylationEPICv2anno.20a1.hg38} (where Illumina's
#' oligo-oriented \code{Strand_FR} column is mapped directly to
#' \code{Locations$strand} without inverting polarity for
#' \code{minfi:::.getProbePositionsDetailed()}).
#'
#' @details
#' \code{true_strand_hg38} follows the \code{minfi} / 450K / EPIC v1 coordinate
#' convention (\code{"+"} = 50-bp probe extends right of the CpG; \code{"-"} =
#' 50-bp probe extends left of the CpG), matching \code{probe_start},
#' \code{probe_end}, and \code{sbe_pos}. \code{strand_flipped} indicates
#' disagreement between \code{true_strand_hg38} and
#' \code{IlluminaHumanMethylationEPICv2anno.20a1.hg38} \code{Locations$strand}
#' (note that Illumina's original \code{Strand_FR} column is internally
#' consistent with Illumina's manifest definition; the inversion arises specifically
#' when \code{createAnno.R} passes \code{Strand_FR} uninverted into \code{minfi}).
#'
#' @return A \code{data.frame} with columns \code{v2_id}, \code{cpg}, \code{chr},
#'   \code{pos_hg38}, \code{type}, \code{v2_strand_orig}, \code{true_strand_hg38},
#'   \code{bs_conv_strand}, \code{probe_start}, \code{probe_end}, \code{sbe_pos},
#'   \code{align_score}, \code{alt_side_score}, \code{strand_flipped},
#'   \code{v1_shared_identical}, and \code{zhou_nonuniq}.
#' @export
#' @examples
#' \dontrun{
#' coords <- get_epicv2_coords()
#' table(coords$strand_flipped)
#' }
get_epicv2_coords <- function() {
  if (!exists("coords", envir = .epicv2_cache)) {
    p <- system.file("extdata", "epicv2_coords_hg38.rds", package = "EPICv2ProbeQC")
    if (!nzchar(p) || !file.exists(p)) {
      stop("Bundled coordinate file 'epicv2_coords_hg38.rds' not found. Please reinstall EPICv2ProbeQC.")
    }
    .epicv2_cache$coords <- readRDS(p)
  }
  .epicv2_cache$coords
}

#' Load 1000 Genomes GRCh38 Five-Ancestry Probe-Body Variants for EPIC v2.0
#'
#' Returns 1000 Genomes GRCh38 SNVs and INDELs overlapping the sequence-verified
#' 0-50 bp probe binding region (including SBE position \code{dist_3prime = 0})
#' of Illumina MethylationEPIC v2.0 probes, filtered by ancestry, MAF, distance,
#' INDEL inclusion, and bisulfite-conversion neutrality.
#'
#' @param ancestry Character. Target 1000 Genomes super-population: one of
#'   \code{"ALL"}, \code{"EAS"}, \code{"EUR"}, \code{"AFR"}, \code{"SAS"},
#'   \code{"AMR"}, or \code{"ANY"} (maximum MAF across all 5 ancestries).
#' @param maf Numeric. Minimum minor allele frequency threshold (default \code{0.01}).
#' @param max_dist Integer. Maximum distance from the probe 3' SBE site (0 to 50 bp;
#'   default \code{50L}).
#' @param include_indel Logical. Whether to include probe-body INDELs (default \code{TRUE}).
#' @param drop_bs_neutral Logical. If \code{FALSE} (default), bisulfite-conversion-neutral
#'   probe-body SNVs (\code{+ C/T} or \code{- A/G} on the bisulfite-converted strand,
#'   which become sequence-identical \code{T/T} after bisulfite treatment) are excluded
#'   from the flagged variant table. Set \code{TRUE} to flag all SNVs regardless of
#'   bisulfite chemistry.
#' @return A filtered \code{data.frame} of probe-variant annotations with exact
#'   \code{dist_3prime}, \code{is_indel}, \code{bs_neutral}, and ancestry \code{maf}.
#' @export
#' @examples
#' \dontrun{
#' v_eas <- get_epicv2_variants(ancestry = "EAS", maf = 0.01, max_dist = 50L)
#' head(v_eas)
#' }
get_epicv2_variants <- function(ancestry = c("ALL", "EAS", "EUR", "AFR", "SAS", "AMR", "ANY"),
                                maf = 0.01,
                                max_dist = 50L,
                                include_indel = TRUE,
                                drop_bs_neutral = FALSE) {
  ancestry <- match.arg(ancestry)
  if (!is.numeric(maf) || length(maf) != 1L || is.na(maf) || maf < 0 || maf > 0.5) {
    stop("'maf' must be a single non-NA number in [0, 0.5].")
  }
  if (!is.numeric(max_dist) || length(max_dist) != 1L || is.na(max_dist)) {
    stop("'max_dist' must be a single integer between 0 and 50.")
  }
  max_dist <- as.integer(max_dist)
  if (is.na(max_dist) || max_dist < 0L || max_dist > 50L) {
    stop("'max_dist' must be a single integer between 0 and 50.")
  }
  .check_flag(include_indel, "include_indel")
  .check_flag(drop_bs_neutral, "drop_bs_neutral")
  if (maf < 0.01) {
    warning("Bundled variant table stores variants with MAF >= 0.01 in at least one super-population; variants below 0.01 across all ancestries are not included.", call. = FALSE)
  }

  if (!exists("vars", envir = .epicv2_cache)) {
    p <- system.file("extdata", "epicv2_variants_1kg_hg38.rds", package = "EPICv2ProbeQC")
    if (!nzchar(p) || !file.exists(p)) {
      stop("Bundled variant file 'epicv2_variants_1kg_hg38.rds' not found. Please reinstall EPICv2ProbeQC.")
    }
    .epicv2_cache$vars <- readRDS(p)
  }
  v <- .epicv2_cache$vars

  maf_int <- as.integer(round(maf * 10000L))
  if (ancestry == "ANY") {
    pop_maf <- pmax(v$maf_ALL, v$maf_EAS, v$maf_EUR, v$maf_AFR, v$maf_SAS, v$maf_AMR)
  } else {
    pop_maf <- v[[paste0("maf_", ancestry)]]
  }

  maf_pass <- if (maf_int == 0L) (pop_maf > 0L) else (pop_maf >= maf_int)
  keep <- maf_pass & (v$dist_3prime <= max_dist)
  if (!include_indel) {
    keep <- keep & (!v$is_indel)
  }
  if (!drop_bs_neutral) {
    keep <- keep & (!v$bs_neutral)
  }

  out <- v[keep, c("v2_id", "chr", "var_pos", "ref", "alt", "is_indel", "dist_3prime", "bs_neutral"), drop = FALSE]
  out$maf <- pop_maf[keep] / 10000
  rownames(out) <- NULL
  out
}
