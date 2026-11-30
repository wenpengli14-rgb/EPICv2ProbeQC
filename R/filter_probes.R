#' Build an Ancestry-Specific, Sequence-Verified EPIC v2.0 Probe Mask
#'
#' Returns the vector of EPIC v2.0 probe IDs (\code{v2_id}, e.g., \code{"cg03490784_BC21"})
#' flagged for removal under the chosen preset or custom parameters.
#'
#' @param preset Character. One of:
#'   \itemize{
#'     \item \code{"full_50bp"}: Full 0-50 bp sequence-verified probe-body filtering
#'       (replaces \code{minfi::dropLociWithSnps} with corrected GRCh38 strand, 1000G
#'       ancestry MAF, INDELs, and optional bisulfite-neutrality retention).
#'     \item \code{"zhou_5bp"}: 3'-end 0-5 bp filtering (standard EWAS convention,
#'       updated with 1000G GRCh38 SNVs + INDELs across all ~930K EPIC v2 probes).
#'     \item \code{"custom"}: User-specified \code{max_dist} between 0 and 50 bp.
#'   }
#' @param ancestry Character. Target 1000 Genomes super-population
#'   (\code{"ALL"}, \code{"EAS"}, \code{"EUR"}, \code{"AFR"}, \code{"SAS"},
#'   \code{"AMR"}, or \code{"ANY"}). Default \code{"ALL"}.
#' @param maf Numeric. Minimum MAF threshold (default \code{0.01}).
#' @param max_dist Optional integer (0 to 50). Overrides \code{preset} if provided.
#' @param include_indel Logical. Flag probe-body INDELs (default \code{TRUE}).
#' @param drop_bs_neutral Logical. If \code{FALSE} (default), bisulfite-conversion-neutral
#'   non-CpG transitions (\code{+ C/T}, \code{- A/G}) are retained as clean probes.
#' @param drop_nonuniq Logical. Flag Zhou Lab \code{M_general} non-unique /
#'   cross-hybridizing probes (default \code{TRUE}).
#' @param return_prefix Logical. If \code{TRUE}, returns unique \code{cgXXXXXXXX}
#'   prefixes where \emph{at least one} replicate is flagged (conservative prefix-level
#'   mask); if \code{FALSE} (default), returns exact \code{v2_id} names.
#' @return A character vector of flagged probe IDs.
#' @export
#' @examples
#' \dontrun{
#' mask_eas <- get_epicv2_mask(preset = "full_50bp", ancestry = "EAS", maf = 0.01)
#' length(mask_eas)
#' }
get_epicv2_mask <- function(preset = c("full_50bp", "zhou_5bp", "custom"),
                            ancestry = "ALL",
                            maf = 0.01,
                            max_dist = NULL,
                            include_indel = TRUE,
                            drop_bs_neutral = FALSE,
                            drop_nonuniq = TRUE,
                            return_prefix = FALSE) {
  .check_flag(drop_nonuniq, "drop_nonuniq")
  .check_flag(return_prefix, "return_prefix")
  d_max <- .resolve_max_dist(preset, max_dist)
  coords <- get_epicv2_coords()
  vars <- get_epicv2_variants(
    ancestry = ancestry,
    maf = maf,
    max_dist = d_max,
    include_indel = include_indel,
    drop_bs_neutral = drop_bs_neutral
  )

  flagged <- unique(vars$v2_id)
  if (drop_nonuniq) {
    flagged <- union(flagged, coords$v2_id[coords$zhou_nonuniq])
  }

  if (!return_prefix) {
    return(flagged)
  }

  # Prefix-level: flag a prefix if ANY replicate is flagged (conservative)
  unique(sub("_[A-Z]{2}[0-9]+$", "", flagged))
}

#' Filter Illumina EPIC v2.0 (935K) Probes from Matrices, minfi, or SummarizedExperiment Objects
#'
#' Drop-in replacement for \code{minfi::dropLociWithSnps()} on EPIC v2.0 arrays.
#' Accepts character vectors of probe IDs, beta/M-value matrices or data.frames,
#' \code{SummarizedExperiment} objects, and \code{minfi} objects (\code{MethylSet},
#' \code{RatioSet}, \code{GenomicRatioSet}), automatically handling both full
#' \code{v2_id} (\code{cgXXXXXXXX_BC21}) and prefix (\code{cgXXXXXXXX}) identifiers.
#'
#' @param x Input object to filter (character vector, matrix, data.frame,
#'   \code{SummarizedExperiment}, or \code{minfi} object).
#' @inheritParams get_epicv2_mask
#' @param verbose Logical. Print a concise summary of removed probes (default \code{TRUE}).
#' @return Filtered object of the exact same class as \code{x}.
#' @export
#' @examples
#' \dontrun{
#' clean_beta <- filter_epicv2(beta_mat, preset = "full_50bp", ancestry = "EAS", maf = 0.01)
#' }
filter_epicv2 <- function(x,
                          preset = c("full_50bp", "zhou_5bp", "custom"),
                          ancestry = "ALL",
                          maf = 0.01,
                          max_dist = NULL,
                          include_indel = TRUE,
                          drop_bs_neutral = FALSE,
                          drop_nonuniq = TRUE,
                          verbose = TRUE) {
  .check_flag(verbose, "verbose")
  ids <- .extract_probe_ids(x)
  is_v2 <- .is_v2_id(ids)
  any_v2   <- any(is_v2)
  any_pref <- any(!is_v2)

  flagged_v2 <- get_epicv2_mask(
    preset = preset,
    ancestry = ancestry,
    maf = maf,
    max_dist = max_dist,
    include_indel = include_indel,
    drop_bs_neutral = drop_bs_neutral,
    drop_nonuniq = drop_nonuniq,
    return_prefix = FALSE
  )

  if (any_v2 && !any_pref) {
    keep <- !(ids %in% flagged_v2)
  } else if (!any_v2 && any_pref) {
    flagged_pref <- unique(sub("_[A-Z]{2}[0-9]+$", "", flagged_v2, perl = TRUE))
    keep <- !(ids %in% flagged_pref)
  } else if (any_v2 && any_pref) {
    flagged_pref <- unique(sub("_[A-Z]{2}[0-9]+$", "", flagged_v2, perl = TRUE))
    keep <- rep(TRUE, length(ids))
    keep[is_v2]  <- !(ids[is_v2]  %in% flagged_v2)
    keep[!is_v2] <- !(ids[!is_v2] %in% flagged_pref)
  } else {
    keep <- logical(0)
  }
  if (verbose) {
    n_tot <- length(ids)
    n_rm  <- sum(!keep)
    d_max <- .resolve_max_dist(preset, max_dist)
    message(sprintf(
      "[EPICv2ProbeQC] Ancestry=%s | MAF>=%.3f | dist<=%dbp | INDEL=%s | drop_bs_neutral=%s | nonuniq=%s: removed %d / %d probes (%.2f%%), kept %d.",
      ancestry, maf, d_max, include_indel, drop_bs_neutral, drop_nonuniq,
      n_rm, n_tot, 100 * n_rm / max(1L, n_tot), sum(keep)
    ))
  }

  if (is.character(x)) {
    return(x[keep])
  }
  x[keep, , drop = FALSE]
}
