#' Summarize EPIC v2.0 Probe QC Composition and Strand Inversion Impact
#'
#' Produces a structured breakdown of sequence-verified EPIC v2.0 probe QC flags
#' (strand inversion rate, non-unique/cross-hybridizing probes, 0-5 bp vs 6-50 bp
#' variants, INDELs, and rescued bisulfite-conversion-neutral SNVs) across either
#' the entire ~930K array or a user-supplied subset of probe IDs.
#'
#' @param probe_ids Optional character vector of EPIC v2.0 \code{v2_id} names.
#'   If \code{NULL} (default), summarizes the entire EPIC v2.0 array.
#' @param ancestry Character. Target 1000 Genomes super-population (default \code{"ALL"}).
#' @param maf Numeric. Minimum MAF threshold (default \code{0.01}).
#' @param include_indel Logical. Include INDELs (default \code{TRUE}).
#' @return A \code{data.frame} with summary counts and percentages.
#' @export
#' @examples
#' \dontrun{
#' summarize_epicv2_qc(ancestry = "EAS", maf = 0.01)
#' }
summarize_epicv2_qc <- function(probe_ids = NULL,
                                ancestry = "ALL",
                                maf = 0.01,
                                include_indel = TRUE) {
  coords <- get_epicv2_coords()
  if (!is.null(probe_ids)) {
    is_v2 <- .is_v2_id(probe_ids)
    keep_c <- (coords$v2_id %in% probe_ids[is_v2]) | (coords$cpg %in% probe_ids[!is_v2])
    coords <- coords[keep_c, , drop = FALSE]
  }
  n_tot <- nrow(coords)
  ids <- coords$v2_id

  v_all <- get_epicv2_variants(ancestry = ancestry, maf = maf, max_dist = 50L,
                               include_indel = include_indel, drop_bs_neutral = TRUE)
  v_all <- v_all[v_all$v2_id %in% ids, , drop = FALSE]

  p_0_5     <- unique(v_all$v2_id[v_all$dist_3prime <= 5L])
  p_6_50    <- unique(v_all$v2_id[v_all$dist_3prime >= 6L])
  p_mis     <- unique(v_all$v2_id[!v_all$bs_neutral])
  p_bs_only <- setdiff(unique(v_all$v2_id[v_all$bs_neutral]), p_mis)
  p_indel   <- unique(v_all$v2_id[v_all$is_indel])
  p_nonuniq <- coords$v2_id[coords$zhou_nonuniq]

  res <- data.frame(
    category = c(
      "Total EPIC v2.0 probes evaluated",
      "EPICv2anno Locations$strand mismatch vs minfi/GRCh38 probe side",
      "Zhou M_general non-unique / cross-hybridizing",
      "Any variant in 0-5 bp (SBE + 3' end)",
      "Any variant in 6-50 bp probe body",
      "Any probe-body INDEL (0-50 bp)",
      "Thermodynamic mismatch / INDEL (0-50 bp, recommended drop)",
      "Bisulfite-neutral ONLY (+C/T, -A/G in 1-50 bp; rescued)"
    ),
    n_probes = c(
      n_tot,
      sum(coords$strand_flipped),
      length(p_nonuniq),
      length(p_0_5),
      length(p_6_50),
      length(p_indel),
      length(p_mis),
      length(p_bs_only)
    ),
    stringsAsFactors = FALSE
  )
  res$pct <- round(100 * res$n_probes / max(1L, n_tot), 2)
  res
}
