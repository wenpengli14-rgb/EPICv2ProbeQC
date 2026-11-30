#' SNP-Aware Collapsing of EPIC v2.0 Duplicate Replicate Probes (_TC11/_BC21)
#'
#' Illumina MethylationEPIC v2.0 introduces ~7,000+ duplicate replicate probes
#' targeting the same CpG locus (distinguished by 4-character suffixes such as
#' \code{_TC11}, \code{_BC21}). Naive averaging across replicates contaminates a
#' clean replicate whenever another replicate at the same CpG carries a probe-body
#' SNP or INDEL. \code{collapse_epicv2_replicates()} removes contaminated replicates
#' \emph{first} via \code{\link{filter_epicv2}} and then collapses the surviving
#' clean replicates to unique \code{cgXXXXXXXX} CpG identifiers.
#'
#' @param mat Numeric matrix (probes x samples) with EPIC v2.0 \code{v2_id}
#'   rownames (e.g., \code{cg03490784_BC21}).
#' @param method Character. Aggregation method for multiple clean replicates at
#'   the same CpG: \code{"mean"} (default), \code{"median"}, or \code{"first"}.
#' @param filter_first Logical. Whether to apply \code{\link{filter_epicv2}} before
#'   collapsing replicates (default \code{TRUE}).
#' @param ... Additional arguments passed to \code{\link{filter_epicv2}}
#'   (e.g., \code{preset}, \code{ancestry}, \code{maf}, \code{include_indel},
#'   \code{drop_bs_neutral}).
#' @return A numeric matrix with unique CpG prefix rownames (\code{cgXXXXXXXX}).
#' @export
#' @examples
#' \dontrun{
#' collapsed <- collapse_epicv2_replicates(beta_v2, preset = "full_50bp", ancestry = "EAS")
#' }
collapse_epicv2_replicates <- function(mat,
                                       method = c("mean", "median", "first"),
                                       filter_first = TRUE,
                                       ...) {
  method <- match.arg(method)
  .check_flag(filter_first, "filter_first")
  if (!is.matrix(mat)) {
    mat <- as.matrix(mat)
  }
  if (!is.numeric(mat)) {
    stop("'mat' must be a numeric matrix or numeric data.frame.")
  }
  if (is.null(rownames(mat))) {
    stop("'mat' must have EPIC v2.0 probe IDs in rownames(mat).")
  }

  if (filter_first) {
    mat <- filter_epicv2(mat, ...)
  }

  if (nrow(mat) == 0L) {
    return(mat)
  }

  prefixes <- sub("_[A-Z]{2}[0-9]+$", "", rownames(mat))
  dup_flag <- duplicated(prefixes) | duplicated(prefixes, fromLast = TRUE)

  if (!any(dup_flag)) {
    rownames(mat) <- prefixes
    return(mat)
  }

  uniq_mat <- mat[!dup_flag, , drop = FALSE]
  rownames(uniq_mat) <- prefixes[!dup_flag]

  dup_mat <- mat[dup_flag, , drop = FALSE]
  dup_pref <- prefixes[dup_flag]
  split_idx <- split(seq_along(dup_pref), dup_pref)

  agg_list <- lapply(split_idx, function(ii) {
    sub_m <- dup_mat[ii, , drop = FALSE]
    if (method == "first") {
      sub_m[1L, , drop = TRUE]
    } else if (method == "mean") {
      m_vals <- colMeans(sub_m, na.rm = TRUE)
      m_vals[is.nan(m_vals)] <- NA_real_
      m_vals
    } else {
      apply(sub_m, 2L, stats::median, na.rm = TRUE)
    }
  })

  agg_mat <- do.call(rbind, agg_list)
  if (is.null(colnames(agg_mat)) && !is.null(colnames(mat))) {
    colnames(agg_mat) <- colnames(mat)
  }
  rownames(agg_mat) <- names(split_idx)

  out <- rbind(uniq_mat, agg_mat)
  # Preserve original first-seen order of prefixes
  orig_order <- unique(prefixes)
  out[orig_order, , drop = FALSE]
}
