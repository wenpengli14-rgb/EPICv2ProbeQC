#' @keywords internal
.compute_keep_from_flagged <- function(ids, flagged_ids, keep_probes = NULL) {
  if (length(ids) == 0L) return(logical(0))
  if (length(flagged_ids) == 0L) return(rep(TRUE, length(ids)))

  is_v2_in   <- .is_v2_id(ids)
  is_v2_flag <- .is_v2_id(flagged_ids)
  any_v2_in  <- any(is_v2_in)
  any_pref_in <- any(!is_v2_in)

  if (any_v2_in && !any_pref_in) {
    keep <- !(ids %in% flagged_ids)
  } else if (!any_v2_in && any_pref_in) {
    if (any(is_v2_flag)) {
      flagged_pref <- unique(.strip_v2_suffix(flagged_ids))
      keep <- !(ids %in% flagged_pref)
    } else {
      keep <- !(ids %in% flagged_ids)
    }
  } else {
    flagged_pref <- unique(.strip_v2_suffix(flagged_ids))
    keep <- rep(TRUE, length(ids))
    keep[is_v2_in]  <- !(ids[is_v2_in]  %in% flagged_ids)
    keep[!is_v2_in] <- !(ids[!is_v2_in] %in% flagged_pref)
  }
  .apply_whitelist(ids, keep, keep_probes = keep_probes)
}

#' Build a Combined Static Probe Mask for 450K, EPIC v1, or EPIC v2
#'
#' Returns probe IDs flagged by any combination of gnomAD v4.1 genetic variants
#' (SNVs and/or INDELs), Zhou Lab cross-hybridization/non-unique flags, EPIC v2
#' titration flags, sex chromosomes, and non-CpG probe classes.
#'
#' @param platform Character. \code{"EPICv2"} (default), \code{"EPICv1"}, or \code{"450K"}.
#' @param ancestry Character. Target ancestry (\code{"ALL"}, \code{"EAS"}, \code{"EUR"}/\code{"NFE"},
#'   \code{"AFR"}, \code{"SAS"}, \code{"AMR"}, \code{"FIN"}, \code{"ASJ"}, or \code{"ANY"}).
#' @param maf Numeric. Minimum MAF threshold (default \code{0.01}).
#' @param max_dist Integer. Maximum distance from 3' SBE site (0 to 50 bp; default \code{5L}).
#' @param variant_type Character. \code{"all"} (SNV + INDEL, default), \code{"snv"}, or \code{"indel"}.
#' @param drop_snp Logical. Include genetic variant mask (default \code{TRUE}).
#' @param drop_bs_neutral Logical. Include bisulfite-neutral transitions (default \code{FALSE}).
#' @param drop_nonuniq Logical. Include Zhou Lab non-unique/mapping-artifact probes (default \code{TRUE}).
#' @param drop_m_general Logical. Include full Zhou \code{M_general} legacy mask (default \code{FALSE};
#'   note that \code{zhou_nonuniq} already captures all non-unique/mapping probes without conflating
#'   global 5% SNPs).
#' @param drop_titration Logical. Include Zhou Lab \code{M_uncorr_titration} probes on EPIC v2
#'   (default \code{FALSE}).
#' @param drop_sex Logical. Include \code{chrX} and \code{chrY} probes (default \code{FALSE}).
#' @param drop_non_cpg Logical. Include non-CpG (\code{ch.}, \code{nv}, \code{rs}) probes (default \code{FALSE}).
#' @param return_prefix Logical. For EPIC v2, collapse flagged IDs to unique \code{cgXXXXXXXX}
#'   prefixes (default \code{FALSE}).
#' @return A character vector of flagged probe identifiers.
#' @seealso \code{\link{get_probe_variants}}, \code{\link{filter_probes}},
#'   \code{\link{filter_snp_probes}}
#' @examples
#' mask_eas <- get_probe_mask("EPICv2", ancestry = "EAS", maf = 0.01, max_dist = 5L)
#' length(mask_eas)
#' @export
get_probe_mask <- function(platform = c("EPICv2", "EPICv1", "450K"),
                           ancestry = "ALL",
                           maf = 0.01,
                           max_dist = 5L,
                           variant_type = c("all", "snv", "indel"),
                           drop_snp = TRUE,
                           drop_bs_neutral = FALSE,
                           drop_nonuniq = TRUE,
                           drop_m_general = FALSE,
                           drop_titration = FALSE,
                           drop_sex = FALSE,
                           drop_non_cpg = FALSE,
                           return_prefix = FALSE) {
  plat <- .resolve_platform(platform)
  .check_flag(drop_snp, "drop_snp")
  .check_flag(drop_nonuniq, "drop_nonuniq")
  .check_flag(drop_m_general, "drop_m_general")
  .check_flag(drop_titration, "drop_titration")
  .check_flag(drop_sex, "drop_sex")
  .check_flag(drop_non_cpg, "drop_non_cpg")
  .check_flag(return_prefix, "return_prefix")

  coords <- get_probe_coords(plat)
  flagged <- character(0)

  if (drop_snp) {
    vars <- get_probe_variants(
      platform = plat,
      ancestry = ancestry,
      maf = maf,
      max_dist = max_dist,
      variant_type = variant_type,
      drop_bs_neutral = drop_bs_neutral
    )
    flagged <- union(flagged, unique(vars$probe_id))
  }
  if (drop_nonuniq) {
    flagged <- union(flagged, coords$probe_id[coords$zhou_nonuniq])
  }
  if (drop_m_general) {
    flagged <- union(flagged, coords$probe_id[coords$zhou_m_general])
  }
  if (drop_titration) {
    flagged <- union(flagged, coords$probe_id[coords$zhou_titration])
  }
  if (drop_sex) {
    flagged <- union(flagged, coords$probe_id[coords$is_sex])
  }
  if (drop_non_cpg) {
    flagged <- union(flagged, coords$probe_id[coords$probe_class != "cg"])
  }

  if (return_prefix && plat == "EPICv2") {
    return(unique(.strip_v2_suffix(flagged)))
  }
  flagged
}

#' Build an EPIC v2.0 Probe Mask (Backward-Compatible Wrapper)
#'
#' @param preset Character. One of \code{"zhou_5bp"} (default, 0-5 bp), \code{"full_50bp"},
#'   or \code{"custom"} (requires \code{max_dist}).
#' @param ancestry Character. Target ancestry (default \code{"ALL"}).
#' @param maf Numeric. Minimum MAF threshold (default \code{0.01}).
#' @param max_dist Optional integer (0 to 50). Overrides \code{preset} if supplied.
#' @param include_indel Logical. Flag probe-body INDELs (default \code{TRUE}).
#' @param drop_bs_neutral Logical. Flag bisulfite-neutral transitions (default \code{FALSE}).
#' @param drop_nonuniq Logical. Flag Zhou \code{M_general} cross-hybridization mask (default \code{TRUE}).
#' @param drop_titration Logical. Flag Zhou \code{M_uncorr_titration} probes (default \code{FALSE}).
#' @param drop_sex Logical. Flag \code{chrX}/\code{chrY} probes (default \code{FALSE}).
#' @param drop_non_cpg Logical. Flag non-CpG probes (default \code{FALSE}).
#' @param return_prefix Logical. Return unique \code{cgXXXXXXXX} prefixes (default \code{FALSE}).
#' @return Character vector of flagged EPIC v2.0 probe IDs.
#' @export
get_epicv2_mask <- function(preset = c("zhou_5bp", "full_50bp", "custom"),
                            ancestry = "ALL",
                            maf = 0.01,
                            max_dist = NULL,
                            include_indel = TRUE,
                            drop_bs_neutral = FALSE,
                            drop_nonuniq = TRUE,
                            drop_titration = FALSE,
                            drop_sex = FALSE,
                            drop_non_cpg = FALSE,
                            return_prefix = FALSE) {
  d_max <- .resolve_max_dist(preset, max_dist)
  .check_flag(include_indel, "include_indel")
  get_probe_mask(
    platform = "EPICv2",
    ancestry = ancestry,
    maf = maf,
    max_dist = d_max,
    variant_type = if (include_indel) "all" else "snv",
    drop_snp = TRUE,
    drop_bs_neutral = drop_bs_neutral,
    drop_nonuniq = drop_nonuniq,
    drop_m_general = drop_nonuniq,
    drop_titration = drop_titration,
    drop_sex = drop_sex,
    drop_non_cpg = drop_non_cpg,
    return_prefix = return_prefix
  )
}

# ==============================================================================
# Granular Single-Rule (Atomic) Static Probe Filter Functions
# ==============================================================================

#' Filter Only Genetic Variant (SNP / INDEL) Probes (Single-Step Filter)
#'
#' Removes probes overlapping gnomAD v4.1 SNVs and/or INDELs without touching
#' cross-hybridizing, sex-chromosome, or non-CpG probes.
#'
#' @param x Input object (character vector, matrix, data.frame, \code{SummarizedExperiment},
#'   or \code{minfi} object).
#' @param platform Character. \code{"auto"} (default), \code{"EPICv2"}, \code{"EPICv1"}, or \code{"450K"}.
#' @param ancestry Character. Target ancestry (default \code{"ALL"}).
#' @param maf Numeric. Minimum MAF threshold (default \code{0.01}).
#' @param max_dist Integer. Maximum distance from 3' SBE site (0-50 bp; default \code{5L}).
#' @param variant_type Character. \code{"all"} (SNV + INDEL, default), \code{"snv"}, or \code{"indel"}.
#' @param drop_bs_neutral Logical. Flag bisulfite-neutral transitions (default \code{FALSE}).
#' @param keep_probes Optional character vector of probe IDs (or \code{cg} prefixes) to protect from removal.
#' @param verbose Logical. Print summary message (default \code{TRUE}).
#' @return Filtered object of the same class as \code{x}.
#' @seealso \code{\link{get_probe_variants}}, \code{\link{filter_probes}},
#'   \code{\link{filter_cross_reactive}}, \code{\link{filter_sex_probes}}
#' @examples
#' ids <- head(get_probe_coords("EPICv2")$probe_id, 500)
#' clean_ids <- filter_snp_probes(ids, ancestry = "EAS", maf = 0.01, max_dist = 5L)
#' length(clean_ids)
#' @export
filter_snp_probes <- function(x,
                              platform = "auto",
                              ancestry = "ALL",
                              maf = 0.01,
                              max_dist = 5L,
                              variant_type = c("all", "snv", "indel"),
                              drop_bs_neutral = FALSE,
                              keep_probes = NULL,
                              verbose = TRUE) {
  .check_flag(verbose, "verbose")
  ids  <- .extract_probe_ids(x)
  plat <- .resolve_platform(platform, x)
  variant_type <- match.arg(variant_type)

  flagged <- get_probe_mask(
    platform = plat, ancestry = ancestry, maf = maf, max_dist = max_dist,
    variant_type = variant_type, drop_snp = TRUE, drop_bs_neutral = drop_bs_neutral,
    drop_nonuniq = FALSE, drop_m_general = FALSE, drop_titration = FALSE,
    drop_sex = FALSE, drop_non_cpg = FALSE
  )
  keep <- .compute_keep_from_flagged(ids, flagged, keep_probes = keep_probes)
  if (verbose) {
    message(sprintf(
      "[EPICv2ProbeQC::filter_snp_probes] %s | %s | MAF>=%.3f | dist<=%dbp | type=%s | drop_bs_neutral=%s: removed %d / %d (%.2f%%).",
      plat, .normalize_ancestry(ancestry), maf, as.integer(max_dist), variant_type, drop_bs_neutral,
      sum(!keep), length(ids), 100 * sum(!keep) / max(1L, length(ids))
    ))
  }
  .subset_probes(x, keep)
}

#' Filter Only Cross-Reactive / Non-Unique Mapping Probes (Single-Step Filter)
#'
#' @inheritParams filter_snp_probes
#' @param include_m_general Logical. If \code{FALSE} (default), removes strictly Zhou Lab
#'   \code{M_nonuniq} + \code{M_mapping} probes; if \code{TRUE}, uses full Zhou \code{M_general}.
#' @export
filter_cross_reactive <- function(x,
                                  platform = "auto",
                                  include_m_general = FALSE,
                                  keep_probes = NULL,
                                  verbose = TRUE) {
  .check_flag(include_m_general, "include_m_general")
  .check_flag(verbose, "verbose")
  ids  <- .extract_probe_ids(x)
  plat <- .resolve_platform(platform, x)
  flagged <- get_probe_mask(
    platform = plat, drop_snp = FALSE, drop_nonuniq = TRUE,
    drop_m_general = include_m_general
  )
  keep <- .compute_keep_from_flagged(ids, flagged, keep_probes = keep_probes)
  if (verbose) {
    message(sprintf(
      "[EPICv2ProbeQC::filter_cross_reactive] %s (M_general=%s): removed %d / %d (%.2f%%).",
      plat, include_m_general, sum(!keep), length(ids), 100 * sum(!keep) / max(1L, length(ids))
    ))
  }
  .subset_probes(x, keep)
}

#' Filter Only Titration-Uncorrelated Probes (EPIC v2 Single-Step Filter)
#'
#' Removes Zhou Lab \code{M_uncorr_titration} probes on EPIC v2.0 (no-op on 450K/EPIC v1).
#'
#' @inheritParams filter_snp_probes
#' @export
filter_titration_probes <- function(x,
                                    platform = "auto",
                                    keep_probes = NULL,
                                    verbose = TRUE) {
  .check_flag(verbose, "verbose")
  ids  <- .extract_probe_ids(x)
  plat <- .resolve_platform(platform, x)
  flagged <- get_probe_mask(platform = plat, drop_snp = FALSE, drop_nonuniq = FALSE, drop_titration = TRUE)
  keep <- .compute_keep_from_flagged(ids, flagged, keep_probes = keep_probes)
  if (verbose) {
    message(sprintf(
      "[EPICv2ProbeQC::filter_titration_probes] %s: removed %d / %d (%.2f%%).",
      plat, sum(!keep), length(ids), 100 * sum(!keep) / max(1L, length(ids))
    ))
  }
  .subset_probes(x, keep)
}

#' Filter Only Sex-Chromosome (chrX / chrY) Probes (Single-Step Filter)
#'
#' @inheritParams filter_snp_probes
#' @export
filter_sex_probes <- function(x,
                              platform = "auto",
                              keep_probes = NULL,
                              verbose = TRUE) {
  .check_flag(verbose, "verbose")
  ids  <- .extract_probe_ids(x)
  plat <- .resolve_platform(platform, x)
  flagged <- get_probe_mask(platform = plat, drop_snp = FALSE, drop_nonuniq = FALSE, drop_sex = TRUE)
  keep <- .compute_keep_from_flagged(ids, flagged, keep_probes = keep_probes)
  if (verbose) {
    message(sprintf(
      "[EPICv2ProbeQC::filter_sex_probes] %s: removed %d / %d (%.2f%%).",
      plat, sum(!keep), length(ids), 100 * sum(!keep) / max(1L, length(ids))
    ))
  }
  .subset_probes(x, keep)
}

#' Filter Only Non-CpG / Control Probes (Single-Step Filter)
#'
#' Removes any combination of \code{rs} (SNP genotyping controls), \code{ch}
#' (non-CpG methylation), and \code{nv} (EPIC v2 somatic mutation probes) by ID prefix.
#'
#' @inheritParams filter_snp_probes
#' @param drop Character vector subset of \code{c("rs", "ch", "nv")}. Default removes all three.
#' @export
filter_non_cpg <- function(x,
                           drop = c("rs", "ch", "nv"),
                           keep_probes = NULL,
                           verbose = TRUE) {
  .check_flag(verbose, "verbose")
  if (!is.character(drop) || length(drop) == 0L) {
    stop("'drop' must be a non-empty subset of c('rs', 'ch', 'nv').", call. = FALSE)
  }
  drop <- unique(tolower(drop))
  bad <- setdiff(drop, c("rs", "ch", "nv"))
  if (length(bad) > 0L) {
    stop(sprintf("Invalid 'drop' class(es): %s. Allowed: 'rs', 'ch', 'nv'.", paste(bad, collapse = ", ")), call. = FALSE)
  }
  ids <- .extract_probe_ids(x)
  pat <- paste0("^(", paste(drop, collapse = "|"), ")")
  keep <- !grepl(pat, ids, ignore.case = FALSE)
  keep <- .apply_whitelist(ids, keep, keep_probes = keep_probes)
  if (verbose) {
    message(sprintf(
      "[EPICv2ProbeQC::filter_non_cpg] drop=%s: removed %d / %d (%.2f%%).",
      paste(drop, collapse = "+"), sum(!keep), length(ids), 100 * sum(!keep) / max(1L, length(ids))
    ))
  }
  .subset_probes(x, keep)
}

# ==============================================================================
# Combined Multi-Platform Static Probe Filter
# ==============================================================================

#' Combined Static Probe Quality Control for 450K, EPIC v1, and EPIC v2
#'
#' Flexible one-line static probe filter supporting automatic platform detection,
#' default 0-5 bp gnomAD v4.1 SNV+INDEL masking (customizable 0-50 bp), Zhou Lab
#' cross-hybridization & titration masks, sex-chromosome removal, non-CpG removal,
#' and probe whitelisting.
#'
#' @inheritParams get_probe_mask
#' @param x Input object (character vector, matrix, data.frame, \code{SummarizedExperiment},
#'   or \code{minfi} object).
#' @param platform Character. \code{"auto"} (default), \code{"EPICv2"}, \code{"EPICv1"}, or \code{"450K"}.
#' @param keep_probes Optional character vector of probe IDs or CpG prefixes protected from removal.
#' @param verbose Logical. Print concise summary (default \code{TRUE}).
#' @return Filtered object of the same class as \code{x}.
#' @seealso \code{\link{get_probe_mask}}, \code{\link{run_methyl_qc}},
#'   \code{\link{collapse_replicates}}
#' @examples
#' ids <- head(get_probe_coords("EPICv2")$probe_id, 500)
#' clean_ids <- filter_probes(ids, ancestry = "EAS", maf = 0.01, drop_sex = TRUE)
#' length(clean_ids)
#' @export
filter_probes <- function(x,
                          platform = "auto",
                          ancestry = "ALL",
                          maf = 0.01,
                          max_dist = 5L,
                          variant_type = c("all", "snv", "indel"),
                          drop_snp = TRUE,
                          drop_bs_neutral = FALSE,
                          drop_nonuniq = TRUE,
                          drop_m_general = FALSE,
                          drop_titration = FALSE,
                          drop_sex = FALSE,
                          drop_non_cpg = FALSE,
                          keep_probes = NULL,
                          verbose = TRUE) {
  .check_flag(verbose, "verbose")
  ids  <- .extract_probe_ids(x)
  plat <- .resolve_platform(platform, x)
  variant_type <- match.arg(variant_type)

  flagged <- get_probe_mask(
    platform = plat, ancestry = ancestry, maf = maf, max_dist = max_dist,
    variant_type = variant_type, drop_snp = drop_snp, drop_bs_neutral = drop_bs_neutral,
    drop_nonuniq = drop_nonuniq, drop_m_general = drop_m_general,
    drop_titration = drop_titration, drop_sex = drop_sex, drop_non_cpg = FALSE
  )
  keep <- .compute_keep_from_flagged(ids, flagged, keep_probes = NULL)
  if (drop_non_cpg) {
    keep <- keep & !grepl("^(rs|ch|nv)", ids)
  }
  keep <- .apply_whitelist(ids, keep, keep_probes = keep_probes)

  if (verbose) {
    message(sprintf(
      "[EPICv2ProbeQC] %s | Ancestry=%s | MAF>=%.3f | dist<=%dbp | type=%s | nonuniq=%s | titr=%s | sex=%s | non_cpg=%s: removed %d / %d (%.2f%%), kept %d.",
      plat, .normalize_ancestry(ancestry), maf, as.integer(max_dist), variant_type,
      drop_nonuniq, drop_titration, drop_sex, drop_non_cpg,
      sum(!keep), length(ids), 100 * sum(!keep) / max(1L, length(ids)), sum(keep)
    ))
  }
  .subset_probes(x, keep)
}

#' Filter Illumina EPIC v2.0 Probes (Backward-Compatible Drop-In Wrapper)
#'
#' Drop-in replacement for \code{minfi::dropLociWithSnps()} on EPIC v2.0 arrays,
#' defaulting to \code{preset = "zhou_5bp"} (0-5 bp) with customizable \code{max_dist}.
#'
#' @inheritParams get_epicv2_mask
#' @param x Input object to filter.
#' @param keep_probes Optional character vector of probe IDs/prefixes to retain.
#' @param verbose Logical. Print summary (default \code{TRUE}).
#' @export
filter_epicv2 <- function(x,
                          preset = c("zhou_5bp", "full_50bp", "custom"),
                          ancestry = "ALL",
                          maf = 0.01,
                          max_dist = NULL,
                          include_indel = TRUE,
                          drop_bs_neutral = FALSE,
                          drop_nonuniq = TRUE,
                          drop_titration = FALSE,
                          drop_sex = FALSE,
                          drop_non_cpg = FALSE,
                          keep_probes = NULL,
                          verbose = TRUE) {
  d_max <- .resolve_max_dist(preset, max_dist)
  .check_flag(include_indel, "include_indel")
  filter_probes(
    x = x,
    platform = "EPICv2",
    ancestry = ancestry,
    maf = maf,
    max_dist = d_max,
    variant_type = if (include_indel) "all" else "snv",
    drop_snp = TRUE,
    drop_bs_neutral = drop_bs_neutral,
    drop_nonuniq = drop_nonuniq,
    drop_m_general = drop_nonuniq,
    drop_titration = drop_titration,
    drop_sex = drop_sex,
    drop_non_cpg = drop_non_cpg,
    keep_probes = keep_probes,
    verbose = verbose
  )
}
