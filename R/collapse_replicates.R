#' Variant-Aware Collapsing of EPIC v2.0 Duplicate Replicate Probes (_TC11/_BC21)
#'
#' Illumina MethylationEPIC v2.0 includes 11,529 multi-copy replicate probes across
#' 5,190 CpG sites (distinguished by suffixes such as \code{_TC11}, \code{_BC21}).
#' Naive prefix averaging contaminates a clean replicate whenever another replicate
#' at the same CpG carries a genetic variant. \code{collapse_replicates()} removes
#' flagged replicates \emph{first} and then collapses surviving clean replicates to
#' unique \code{cgXXXXXXXX} CpG identifiers. On 450K or EPIC v1 matrices (no replicate
#' suffixes), it returns the input matrix unchanged.
#'
#' @param mat Numeric matrix or data.frame (probes x samples).
#' @param method Character. Aggregation across clean replicates: \code{"mean"} (default),
#'   \code{"median"}, or \code{"first"}.
#' @param filter_first Logical. Apply \code{\link{filter_probes}} before collapsing
#'   (default \code{TRUE}).
#' @param ... Additional arguments passed to \code{\link{filter_probes}} (e.g.,
#'   \code{ancestry}, \code{maf}, \code{max_dist}, \code{drop_titration}).
#' @return A numeric matrix with unique CpG prefix rownames (\code{cgXXXXXXXX}).
#' @export
collapse_replicates <- function(mat,
                                method = c("mean", "median", "first"),
                                filter_first = TRUE,
                                ...) {
  method <- match.arg(method)
  .check_flag(filter_first, "filter_first")
  if (!is.matrix(mat)) {
    mat <- as.matrix(mat)
  }
  if (!is.numeric(mat)) {
    stop("'mat' must be a numeric matrix or numeric data.frame.", call. = FALSE)
  }
  if (nrow(mat) == 0L) {
    return(mat)
  }
  if (is.null(rownames(mat))) {
    stop("'mat' must have probe IDs in rownames(mat).", call. = FALSE)
  }

  # No-op if not EPIC v2 suffixed IDs
  if (!any(.is_v2_id(rownames(mat)))) {
    return(mat)
  }

  if (filter_first) {
    args <- list(...)
    # Support legacy 'preset' argument gracefully
    if ("preset" %in% names(args)) {
      args$max_dist <- .resolve_max_dist(args$preset, args$max_dist)
      args$preset <- NULL
    }
    if ("include_indel" %in% names(args)) {
      args$variant_type <- if (isTRUE(args$include_indel)) "all" else "snv"
      args$include_indel <- NULL
    }
    args$x <- mat
    args$platform <- "EPICv2"
    mat <- do.call(filter_probes, args)
  }

  if (nrow(mat) == 0L) {
    return(mat)
  }

  prefixes <- .strip_v2_suffix(rownames(mat))
  dup_flag <- duplicated(prefixes) | duplicated(prefixes, fromLast = TRUE)

  if (!any(dup_flag)) {
    rownames(mat) <- prefixes
    return(mat)
  }

  uniq_mat <- mat[!dup_flag, , drop = FALSE]
  rownames(uniq_mat) <- prefixes[!dup_flag]

  dup_mat  <- mat[dup_flag, , drop = FALSE]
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
  orig_order <- unique(prefixes)
  out[orig_order, , drop = FALSE]
}

#' Backward-Compatible Alias for EPIC v2.0 Replicate Collapsing
#'
#' @inheritParams collapse_replicates
#' @export
collapse_epicv2_replicates <- function(mat,
                                       method = c("mean", "median", "first"),
                                       filter_first = TRUE,
                                       ...) {
  collapse_replicates(mat = mat, method = method, filter_first = filter_first, ...)
}
