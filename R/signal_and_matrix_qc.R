# ==============================================================================
# Stage 1 & Stage 3: Signal-Level QC, Normalization, Matrix Cleaning & Covariates
# ==============================================================================

#' Align a Signal QC Matrix (detP or beadcount) to Methylation Matrix Dimensions
#' @keywords internal
.align_qc_matrix <- function(x, qc_mat, qc_name = "qc_mat") {
  if (!is.null(rownames(x)) && !is.null(rownames(qc_mat))) {
    common_r <- intersect(rownames(x), rownames(qc_mat))
    if (length(common_r) == 0L) {
      stop(sprintf("No overlapping probe rownames between 'x' and '%s'.", qc_name), call. = FALSE)
    }
    x      <- x[common_r, , drop = FALSE]
    qc_mat <- qc_mat[common_r, , drop = FALSE]
  }
  if (!is.null(colnames(x)) && !is.null(colnames(qc_mat))) {
    common_c <- intersect(colnames(x), colnames(qc_mat))
    if (length(common_c) == 0L) {
      # Rescue data.frame(check.names = TRUE) mangled Sentrix IDs (e.g., wateRmelon::beadcount prepending 'X')
      mx <- make.names(colnames(x))
      if (!anyDuplicated(mx)) {
        cand <- match(mx, colnames(qc_mat))
        ok   <- which(!is.na(cand))
        if (length(ok) > 0L) {
          colnames(qc_mat)[cand[ok]] <- colnames(x)[ok]
          common_c <- intersect(colnames(x), colnames(qc_mat))
        }
      }
    }
    if (length(common_c) == 0L) {
      stop(sprintf("No overlapping sample colnames between 'x' and '%s'.", qc_name), call. = FALSE)
    }
    x      <- x[, common_c, drop = FALSE]
    qc_mat <- qc_mat[, common_c, drop = FALSE]
  }
  if (!identical(dim(x), dim(qc_mat))) {
    stop(sprintf("'x' and '%s' must have identical dimensions after aligning names.", qc_name), call. = FALSE)
  }
  list(x = x, qc_mat = qc_mat)
}

#' Extract Exact Per-Probe Integer Bead Counts Directly from an RGChannelSetExtended
#' @keywords internal
.extract_beadcount_minfi <- function(rgset) {
  if (!inherits(rgset, "RGChannelSetExtended")) {
    return(NULL)
  }
  nb  <- minfi::getNBeads(rgset)
  man <- minfi::getManifest(rgset)
  t1  <- minfi::getProbeInfo(man, type = "I")
  t2  <- minfi::getProbeInfo(man, type = "II")

  rn_nb <- rownames(nb)
  cn_nb <- colnames(rgset)

  # Type II: single address
  idx2 <- match(as.character(t2$AddressA), rn_nb)
  bc2  <- nb[idx2, , drop = FALSE]
  rownames(bc2) <- as.character(t2$Name)

  # Type I: minimum of methylated (AddressB) and unmethylated (AddressA) bead counts
  idx1a <- match(as.character(t1$AddressA), rn_nb)
  idx1b <- match(as.character(t1$AddressB), rn_nb)
  m1a   <- nb[idx1a, , drop = FALSE]
  m1b   <- nb[idx1b, , drop = FALSE]
  bc1   <- pmin(m1a, m1b)
  dim(bc1)      <- dim(m1a)
  rownames(bc1) <- as.character(t1$Name)

  out <- rbind(bc2, bc1)
  colnames(out) <- cn_nb
  out
}

#' Filter Methylation Matrix by Detection P-Values (Single-Step Filter)
#'
#' Masks failed probe-sample measurements (\code{detp > cutoff}) to \code{NA} and/or
#' drops probes and samples exceeding missingness thresholds.
#'
#' @param x Numeric matrix (probes x samples) of beta or M-values.
#' @param detp Numeric matrix of detection P-values matching \code{x} (aligned by
#'   row and column names if present).
#' @param cutoff Numeric. Detection P-value failure threshold (default \code{0.01};
#'   stricter workflows often use \code{1e-6} or \code{0.05} for \code{pOOBAH}).
#' @param max_probe_miss Numeric between 0 and 1. Drop probes with fraction of \code{NA}
#'   exceeding this cutoff (default \code{0.05}, i.e., call rate < 95%).
#' @param max_sample_miss Numeric between 0 and 1. Drop samples with fraction of \code{NA}
#'   exceeding this cutoff (default \code{0.05}). Set \code{1} to disable sample dropping.
#' @param action Character. \code{"na_and_drop"} (default), \code{"na_only"}, or
#'   \code{"drop_only"}.
#' @param verbose Logical. Print summary message (default \code{TRUE}).
#' @return Filtered numeric matrix.
#' @export
filter_detp <- function(x,
                        detp,
                        cutoff = 0.01,
                        max_probe_miss = 0.05,
                        max_sample_miss = 0.05,
                        action = c("na_and_drop", "na_only", "drop_only"),
                        verbose = TRUE) {
  action <- match.arg(action)
  .check_flag(verbose, "verbose")
  if (!is.matrix(x)) x <- as.matrix(x)
  if (!is.matrix(detp)) detp <- as.matrix(detp)
  if (!is.numeric(x) || !is.numeric(detp)) {
    stop("'x' and 'detp' must be numeric matrices.", call. = FALSE)
  }
  aligned <- .align_qc_matrix(x, detp, "detp")
  x    <- aligned$x
  detp <- aligned$qc_mat

  n_p0 <- nrow(x); n_s0 <- ncol(x)
  fail <- !is.na(detp) & (detp > cutoff)
  n_masked <- sum(fail)

  if (action %in% c("na_and_drop", "na_only")) {
    x[fail] <- NA_real_
  }

  if (action %in% c("na_and_drop", "drop_only")) {
    miss_mat <- if (action == "drop_only") (is.na(x) | fail) else is.na(x)
    keep_s <- colMeans(miss_mat) <= max_sample_miss
    x <- x[, keep_s, drop = FALSE]
    miss_mat <- miss_mat[, keep_s, drop = FALSE]
    keep_p <- if (ncol(x) > 0L) (rowMeans(miss_mat) <= max_probe_miss) else rep(FALSE, nrow(x))
    x <- x[keep_p, , drop = FALSE]
  }

  if (verbose) {
    message(sprintf(
      "[EPICv2ProbeQC::filter_detp] cutoff=%.2g | action=%s: masked %d cells; probes %d -> %d; samples %d -> %d.",
      cutoff, action, n_masked, n_p0, nrow(x), n_s0, ncol(x)
    ))
  }
  x
}

#' Filter Methylation Matrix by Bead Counts (Single-Step Filter)
#'
#' Masks probe-sample measurements with fewer than \code{min_beads} beads to \code{NA}
#' and/or removes probes failing bead count in more than \code{max_probe_miss} of samples.
#'
#' @param x Numeric matrix (probes x samples).
#' @param beadcount Numeric/integer matrix of bead counts matching \code{x}.
#' @param min_beads Integer. Minimum acceptable bead count (default \code{3L}).
#' @param max_probe_miss Numeric between 0 and 1. Drop probes failing bead count in more than
#'   this fraction of samples (default \code{0.05}).
#' @param action Character. \code{"na_and_drop"} (default), \code{"na_only"}, or \code{"drop_only"}.
#' @param verbose Logical. Print summary message (default \code{TRUE}).
#' @return Filtered numeric matrix.
#' @export
filter_beadcount <- function(x,
                             beadcount,
                             min_beads = 3L,
                             max_probe_miss = 0.05,
                             action = c("na_and_drop", "na_only", "drop_only"),
                             verbose = TRUE) {
  action <- match.arg(action)
  .check_flag(verbose, "verbose")
  if (!is.matrix(x)) x <- as.matrix(x)
  if (!is.matrix(beadcount)) beadcount <- as.matrix(beadcount)
  if (!is.numeric(x) || !is.numeric(beadcount)) {
    stop("'x' and 'beadcount' must be numeric matrices.", call. = FALSE)
  }
  aligned   <- .align_qc_matrix(x, beadcount, "beadcount")
  x         <- aligned$x
  beadcount <- aligned$qc_mat

  n_p0 <- nrow(x)
  fail <- is.na(beadcount) | (beadcount < as.integer(min_beads))
  n_masked <- sum(fail)
  if (action %in% c("na_and_drop", "na_only")) {
    x[fail] <- NA_real_
  }
  if (action %in% c("na_and_drop", "drop_only")) {
    miss_mat <- if (action == "drop_only") (is.na(x) | fail) else is.na(x)
    keep_p <- if (ncol(x) > 0L) (rowMeans(miss_mat) <= max_probe_miss) else rep(FALSE, nrow(x))
    x <- x[keep_p, , drop = FALSE]
  }
  if (verbose) {
    message(sprintf(
      "[EPICv2ProbeQC::filter_beadcount] min_beads=%d | action=%s: masked %d cells; probes %d -> %d.",
      as.integer(min_beads), action, n_masked, n_p0, nrow(x)
    ))
  }
  x
}

#' Convert Beta Values to M-Values
#'
#' Computes \eqn{M = \log_2(\beta / (1 - \beta))} with boundary clamping to prevent
#' \code{-Inf}/\code{Inf} values.
#'
#' @param beta Numeric vector or matrix of beta values between 0 and 1.
#' @param offset Small positive clamp at 0 and 1 (default \code{1e-6}).
#' @return Numeric vector or matrix of M-values (preserving dimensions and dimnames).
#' @export
beta_to_m <- function(beta, offset = 1e-6) {
  if (!is.numeric(beta)) stop("'beta' must be numeric.", call. = FALSE)
  b <- pmin(pmax(beta, offset), 1 - offset)
  b[is.na(beta)] <- NA_real_
  log2(b / (1 - b))
}

#' Convert M-Values to Beta Values
#'
#' Computes \eqn{\beta = 2^M / (2^M + 1)}.
#'
#' @param m Numeric vector or matrix of M-values.
#' @return Numeric vector or matrix of beta values in (0, 1).
#' @export
m_to_beta <- function(m) {
  if (!is.numeric(m)) stop("'m' must be numeric.", call. = FALSE)
  p <- 2^m
  out <- p / (p + 1)
  out[is.na(m)] <- NA_real_
  out
}

#' Trim, Winsorize, or Inverse-Normal-Transform Methylation Matrix Outliers (Single-Step)
#'
#' Implements the three standard outlier/distribution transformations used across EWAS
#' and mQTL studies: IQR trimming to \code{NA} (\code{"iqr_na"}, e.g., 3xIQR in PACE or
#' 5xIQR in mQTL pipelines), IQR winsorization (\code{"winsorize"}), and rank-based
#' inverse normal transformation (\code{"int"}, GoDMC style).
#'
#' @param mat Numeric matrix (probes x samples).
#' @param method Character. One of \code{"iqr_na"} (default), \code{"winsorize"},
#'   \code{"int"}, or \code{"none"}.
#' @param k Numeric. IQR multiplier for \code{"iqr_na"} and \code{"winsorize"}
#'   (default \code{3}; set \code{5} for 5xIQR).
#' @param verbose Logical. Print summary message (default \code{TRUE}).
#' @return Transformed numeric matrix with identical dimensions and dimnames.
#' @export
trim_outliers <- function(mat,
                          method = c("iqr_na", "winsorize", "int", "none"),
                          k = 3,
                          verbose = TRUE) {
  method <- match.arg(method)
  .check_flag(verbose, "verbose")
  if (!is.matrix(mat)) mat <- as.matrix(mat)
  if (!is.numeric(mat)) stop("'mat' must be a numeric matrix.", call. = FALSE)
  if (method == "none" || nrow(mat) == 0L || ncol(mat) == 0L) {
    return(mat)
  }
  if (method == "int") {
    out <- t(apply(mat, 1L, function(v) {
      ok <- !is.na(v)
      n  <- sum(ok)
      if (n < 3L) return(v)
      r <- rank(v[ok], ties.method = "average")
      res <- rep(NA_real_, length(v))
      res[ok] <- stats::qnorm((r - 0.375) / (n + 0.25))
      res
    }))
    dimnames(out) <- dimnames(mat)
    if (verbose) {
      message(sprintf("[EPICv2ProbeQC::trim_outliers] Applied rank-based INT across %d probes x %d samples.", nrow(out), ncol(out)))
    }
    return(out)
  }

  if (!is.numeric(k) || length(k) != 1L || is.na(k) || k <= 0) {
    stop("'k' must be a positive number (e.g., 3 or 5).", call. = FALSE)
  }

  n_mod <- 0L
  out <- mat
  for (i in seq_len(nrow(out))) {
    v <- out[i, ]
    qs <- stats::quantile(v, probs = c(0.25, 0.75), na.rm = TRUE, names = FALSE)
    iqr <- qs[2L] - qs[1L]
    if (is.na(iqr) || iqr <= 0) next
    lo <- qs[1L] - k * iqr
    hi <- qs[2L] + k * iqr
    low_idx  <- !is.na(v) & (v < lo)
    high_idx <- !is.na(v) & (v > hi)
    if (any(low_idx) || any(high_idx)) {
      n_mod <- n_mod + sum(low_idx) + sum(high_idx)
      if (method == "iqr_na") {
        v[low_idx | high_idx] <- NA_real_
      } else {
        v[low_idx]  <- lo
        v[high_idx] <- hi
      }
      out[i, ] <- v
    }
  }
  if (verbose) {
    message(sprintf(
      "[EPICv2ProbeQC::trim_outliers] method=%s (k=%g): adjusted %d / %d entries (%.4f%%).",
      method, k, n_mod, length(out), 100 * n_mod / max(1L, length(out))
    ))
  }
  out
}

#' Read Raw Illumina Methylation IDAT Files from a Directory (450K, EPIC v1, EPIC v2)
#'
#' Recursively discovers matched \code{*_Grn.idat(.gz)} and \code{*_Red.idat(.gz)}
#' pairs inside \code{idat_dir} (no Illumina \code{Sample_Sheet.csv} required) and
#' reads them into a \code{minfi::RGChannelSetExtended} object with platform
#' annotation configured automatically.
#'
#' @param idat_dir Character. Directory containing raw \code{.idat} or \code{.idat.gz} files.
#' @param recursive Logical. Search subdirectories recursively (default \code{TRUE}).
#' @param extended Logical. Read extended bead-count/SD information via
#'   \code{minfi::read.metharray(..., extended = TRUE)} so \code{beadcount} QC is available
#'   (default \code{TRUE}).
#' @param max_samples Optional integer. Limit to the first \code{max_samples} matched IDAT
#'   pairs (handy for fast pilot testing on a large cohort; default \code{NULL} reads all).
#' @param force Logical. Passed to \code{minfi::read.metharray} to tolerate minor array
#'   dimension differences across batches (default \code{TRUE}).
#' @param verbose Logical. Print progress summary (default \code{TRUE}).
#' @return A \code{minfi::RGChannelSet} or \code{RGChannelSetExtended} object.
#' @export
read_idats <- function(idat_dir,
                       recursive = TRUE,
                       extended = TRUE,
                       max_samples = NULL,
                       force = TRUE,
                       verbose = TRUE) {
  .check_suggests("minfi", "reading raw Illumina .idat files")
  .check_flag(recursive, "recursive")
  .check_flag(extended, "extended")
  .check_flag(force, "force")
  .check_flag(verbose, "verbose")
  if (!is.character(idat_dir) || length(idat_dir) != 1L || !dir.exists(idat_dir)) {
    stop(sprintf("Directory not found: '%s'", as.character(idat_dir)[1L]), call. = FALSE)
  }

  grn <- list.files(idat_dir, pattern = "_Grn\\.idat(\\.gz)?$", recursive = recursive, full.names = TRUE, ignore.case = TRUE)
  red <- list.files(idat_dir, pattern = "_Red\\.idat(\\.gz)?$", recursive = recursive, full.names = TRUE, ignore.case = TRUE)
  base_g <- sub("_Grn\\.idat(\\.gz)?$", "", grn, ignore.case = TRUE)
  base_r <- sub("_Red\\.idat(\\.gz)?$", "", red, ignore.case = TRUE)
  basenames <- sort(intersect(base_g, base_r))

  if (length(basenames) == 0L) {
    stop(sprintf("No matched *_Grn.idat / *_Red.idat pairs found under '%s'.", idat_dir), call. = FALSE)
  }
  if (!is.null(max_samples)) {
    max_samples <- as.integer(max_samples)
    if (is.na(max_samples) || max_samples < 1L) stop("'max_samples' must be a positive integer.", call. = FALSE)
    basenames <- utils::head(basenames, max_samples)
  }
  if (verbose) {
    message(sprintf("[EPICv2ProbeQC::read_idats] Found %d matched IDAT pairs under '%s'. Reading...", length(basenames), idat_dir))
  }
  rgset <- minfi::read.metharray(basenames = basenames, extended = extended, force = force, verbose = FALSE)
  # Ensure EPIC v2 annotation is properly attached when minfi detects >= 1.09M raw addresses
  ann <- tryCatch(minfi::annotation(rgset), error = function(e) NULL)
  if (!is.null(ann) && grepl("EPICv2", ann["array"], ignore.case = TRUE)) {
    if (is.na(ann["annotation"]) || !nzchar(ann["annotation"])) {
      minfi::annotation(rgset) <- c(array = "IlluminaHumanMethylationEPICv2", annotation = "20a1.hg38")
    }
  }
  if (verbose) {
    ann_now <- tryCatch(paste(minfi::annotation(rgset), collapse = " / "), error = function(e) "unknown")
    message(sprintf("[EPICv2ProbeQC::read_idats] Loaded %d samples (%s).", ncol(rgset), ann_now))
  }
  rgset
}

#' Sample-Level Quality Control for Raw RGChannelSet Objects (Optional minfi/wateRmelon Backend)
#'
#' Evaluates median log2(M)/log2(U) intensity, bisulfite conversion efficiency,
#' predicted vs. reported sex, and internal \code{rs} SNP probe contamination.
#' Requires \code{minfi} (and \code{wateRmelon} when \code{min_bscon > 0}).
#'
#' @param rgset A \code{minfi::RGChannelSet} object.
#' @param pheno_sex Optional character vector of reported sex (\code{"M"}/\code{"F"})
#'   aligned to \code{colnames(rgset)}.
#' @param min_med_intensity Numeric. Minimum median log2(M) and log2(U) intensity (default \code{10.5}).
#' @param min_bscon Numeric. Minimum bisulfite conversion percentage via \code{wateRmelon::bscon}
#'   (default \code{80}; set \code{0} or \code{NULL} to skip).
#' @param check_sex Logical. Predict sex via \code{minfi::getSex} and flag mismatches when
#'   \code{pheno_sex} is supplied (default \code{TRUE}).
#' @param verbose Logical. Print summary (default \code{TRUE}).
#' @return A list with \code{$summary} (per-sample QC data.frame) and \code{$pass_samples}
#'   (character vector of passing sample IDs).
#' @export
qc_samples <- function(rgset,
                       pheno_sex = NULL,
                       min_med_intensity = 10.5,
                       min_bscon = 80,
                       check_sex = TRUE,
                       verbose = TRUE) {
  .check_suggests("minfi", "sample-level QC on RGChannelSet objects")
  .check_flag(check_sex, "check_sex")
  .check_flag(verbose, "verbose")

  sids <- colnames(rgset)
  if (verbose) {
    message(sprintf("[EPICv2ProbeQC::qc_samples] Evaluating %d samples (intensity, bisulfite conversion, sex)...", length(sids)))
    utils::flush.console()
  }
  mset <- minfi::preprocessRaw(rgset)
  qc   <- minfi::getQC(mset)
  m_med <- as.numeric(qc$mMed)
  u_med <- as.numeric(qc$uMed)
  pass_int <- (m_med >= min_med_intensity) & (u_med >= min_med_intensity)

  bs_pct <- rep(NA_real_, length(sids))
  pass_bs <- rep(TRUE, length(sids))
  if (!is.null(min_bscon) && is.numeric(min_bscon) && min_bscon > 0) {
    if (requireNamespace("wateRmelon", quietly = TRUE)) {
      bs_try <- tryCatch(as.numeric(wateRmelon::bscon(rgset)), error = function(e) NULL)
      if (!is.null(bs_try) && length(bs_try) == length(sids)) {
        bs_pct  <- bs_try
        pass_bs <- !is.na(bs_pct) & (bs_pct >= min_bscon)
      } else if (verbose) {
        message("[EPICv2ProbeQC::qc_samples] wateRmelon::bscon() not supported for this array manifest; skipping bisulfite conversion check.")
      }
    } else if (verbose) {
      message("[EPICv2ProbeQC::qc_samples] Package 'wateRmelon' not installed; skipping bisulfite conversion check.")
    }
  }

  pred_sex <- rep(NA_character_, length(sids))
  pass_sex <- rep(TRUE, length(sids))
  if (check_sex) {
    gmset <- tryCatch(minfi::mapToGenome(mset), error = function(e) NULL)
    if (!is.null(gmset)) {
      sx <- tryCatch(minfi::getSex(gmset), error = function(e) NULL)
      if (!is.null(sx) && !is.null(sx$predictedSex) && length(sx$predictedSex) == length(sids)) {
        pred_sex <- as.character(sx$predictedSex)
        if (!is.null(pheno_sex)) {
          if (length(pheno_sex) != length(sids)) {
            stop("'pheno_sex' must have the same length as ncol(rgset).", call. = FALSE)
          }
          p_norm <- toupper(substr(trimws(as.character(pheno_sex)), 1L, 1L))
          pass_sex <- is.na(p_norm) | (p_norm == pred_sex)
        }
      } else if (verbose) {
        message("[EPICv2ProbeQC::qc_samples] minfi::getSex() requires >= 3 samples with distinct sex signal; skipping sex check for this subset.")
      }
    }
  }

  # Internal SNP control probe ambiguity rate (beta in [0.15, 0.35] or [0.65, 0.85])
  snp_ambig <- rep(NA_real_, length(sids))
  snp_b <- tryCatch(minfi::getSnpBeta(rgset), error = function(e) NULL)
  if (!is.null(snp_b) && nrow(snp_b) > 0L) {
    amb <- ((snp_b > 0.15 & snp_b < 0.35) | (snp_b > 0.65 & snp_b < 0.85))
    snp_ambig <- colMeans(amb, na.rm = TRUE)
  }

  pass_all <- pass_int & pass_bs & pass_sex
  df <- data.frame(
    sample_id   = sids,
    mMed        = round(m_med, 3),
    uMed        = round(u_med, 3),
    pass_int    = pass_int,
    bscon_pct   = round(bs_pct, 2),
    pass_bscon  = pass_bs,
    pred_sex    = pred_sex,
    pass_sex    = pass_sex,
    snp_ambig   = round(snp_ambig, 4),
    pass_all    = pass_all,
    stringsAsFactors = FALSE
  )
  if (verbose) {
    message(sprintf(
      "[EPICv2ProbeQC::qc_samples] %d / %d samples passed QC (low_int=%d, low_bscon=%d, sex_mismatch=%d).",
      sum(pass_all), length(sids), sum(!pass_int), sum(!pass_bs), sum(!pass_sex)
    ))
  }
  list(summary = df, pass_samples = sids[pass_all])
}

#' Normalize Raw RGChannelSet Using Standard Methylation Array Methods
#'
#' Supports \code{"funnorm"} (default: Noob background correction + functional
#' normalization via \code{minfi}, fast and self-contained), \code{"noob_bmiq"}
#' (single-sample independent; requires \code{wateRmelon} and \code{RPMM}),
#' \code{"noob_quantile"}, \code{"dasen"}, and \code{"noob_only"}.
#'
#' @param rgset A \code{minfi::RGChannelSet} object.
#' @param method Character. Normalization method (default \code{"funnorm"}).
#' @param verbose Logical. Print progress (default \code{TRUE}).
#' @return A numeric beta-value matrix (probes x samples).
#' @export
normalize_methyl <- function(rgset,
                             method = c("funnorm", "noob_bmiq", "noob_quantile", "dasen", "noob_only"),
                             verbose = TRUE) {
  method <- match.arg(method)
  .check_suggests("minfi", "normalization of RGChannelSet objects")
  .check_flag(verbose, "verbose")
  if (verbose) message(sprintf("[EPICv2ProbeQC::normalize_methyl] Running %s normalization...", method))

  if (method == "funnorm") {
    grs <- minfi::preprocessFunnorm(rgset, verbose = FALSE)
    return(minfi::getBeta(grs))
  }
  if (method == "noob_quantile") {
    mset <- minfi::preprocessNoob(rgset, verbose = FALSE)
    grs  <- suppressWarnings(minfi::preprocessQuantile(mset, verbose = FALSE))
    return(minfi::getBeta(grs))
  }
  if (method == "dasen") {
    .check_suggests("wateRmelon", "dasen normalization")
    mset <- minfi::preprocessRaw(rgset)
    mn <- minfi::getMeth(mset); un <- minfi::getUnmeth(mset)
    man <- minfi::getManifest(rgset)
    t1  <- minfi::getProbeInfo(man, type = "I")$Name
    onetwo <- ifelse(rownames(mn) %in% t1, "I", "II")
    return(wateRmelon::dasen(mn, un, onetwo = onetwo))
  }

  # noob_only or noob_bmiq
  mset <- minfi::preprocessNoob(rgset, verbose = FALSE)
  beta <- minfi::getBeta(mset)
  if (method == "noob_only") {
    return(beta)
  }

  .check_suggests("wateRmelon", "BMIQ Type I/II normalization")
  if (!nzchar(system.file(package = "RPMM"))) {
    stop(
      "Method 'noob_bmiq' requires the 'RPMM' package (used internally by wateRmelon::BMIQ). ",
      "Install it via install.packages('RPMM'), or use method = 'funnorm' (default), 'noob_quantile', or 'dasen'.",
      call. = FALSE
    )
  }
  man <- minfi::getManifest(rgset)
  t1  <- minfi::getProbeInfo(man, type = "I")$Name
  design_v <- ifelse(rownames(beta) %in% t1, 1L, 2L)
  out <- beta
  for (j in seq_len(ncol(beta))) {
    if (verbose) {
      message(sprintf("[EPICv2ProbeQC::normalize_methyl]   BMIQ sample %d / %d (%s)...", j, ncol(beta), colnames(beta)[j]))
      utils::flush.console()
    }
    v <- beta[, j]
    ok <- !is.na(v)
    if (sum(ok) > 100L) {
      res <- wateRmelon::BMIQ(v[ok], design.v = design_v[ok], plots = FALSE)
      out[ok, j] <- res$nbeta
    }
  }
  out
}

#' Estimate Whole-Blood Cell-Type Proportions via EpiDISH (Optional Backend)
#'
#' Estimates whole-blood immune cell fractions from a beta-value matrix using
#' \code{EpiDISH::epidish()}. Supports three selectable resolutions:
#' \itemize{
#'   \item \code{"blood_6"} (default): Classic 6 major leukocyte lineages
#'     (\code{B, NK, CD4T, CD8T, Mono, Gran}, merging \code{Neutro + Eosino} from
#'     \code{centDHSbloodDMC.m}); recommended for most EWAS and small-to-moderate cohorts.
#'   \item \code{"blood_7"}: Native 7-cell EpiDISH reference (\code{centDHSbloodDMC.m}:
#'     \code{B, NK, CD4T, CD8T, Mono, Neutro, Eosino}).
#'   \item \code{"blood_12"}: Extended 12-subtype reference (\code{cent12CT.m}, Salas et al.
#'     2022) resolving naive/memory T & B cells, Treg, NK, Mono, Neu, Eos, Baso;
#'     recommended for large cohorts (e.g., N >= 300) or aging/immunology EWAS.
#' }
#' Automatically strips EPIC v2 replicate suffixes when matching reference CpGs.
#'
#' @param beta Numeric beta-value matrix (probes x samples).
#' @param ref Character. \code{"blood_6"} (default), \code{"blood_7"}, or \code{"blood_12"}.
#' @param method Character. Deconvolution algorithm: \code{"RPC"} (default), \code{"CBS"}, or \code{"CP"}.
#' @param verbose Logical. Print summary (default \code{TRUE}).
#' @return A numeric matrix of estimated cell fractions (samples x cell types).
#' @export
estimate_cell_counts <- function(beta,
                                 ref = c("blood_6", "blood_7", "blood_12"),
                                 method = c("RPC", "CBS", "CP"),
                                 verbose = TRUE) {
  .check_suggests("EpiDISH", "blood cell-type deconvolution")
  ref    <- match.arg(ref)
  method <- match.arg(method)
  .check_flag(verbose, "verbose")
  if (!is.matrix(beta)) beta <- as.matrix(beta)

  env <- new.env(parent = emptyenv())
  ref_name <- if (ref == "blood_12") "cent12CT.m" else "centDHSbloodDMC.m"
  utils::data(list = ref_name, package = "EpiDISH", envir = env)
  ref_m <- env[[ref_name]]

  # Collapse EPIC v2 suffixes temporarily for matching if needed
  b_use <- beta
  if (any(.is_v2_id(rownames(b_use)))) {
    pref <- .strip_v2_suffix(rownames(b_use))
    keep_first <- !duplicated(pref)
    b_use <- b_use[keep_first, , drop = FALSE]
    rownames(b_use) <- pref[keep_first]
  }

  ov <- intersect(rownames(b_use), rownames(ref_m))
  if (length(ov) < 20L) {
    stop(sprintf("Only %d reference CpGs overlapped with EpiDISH '%s'; cannot estimate cell counts.", length(ov), ref_name), call. = FALSE)
  }
  res <- EpiDISH::epidish(beta.m = b_use[ov, , drop = FALSE], ref.m = ref_m[ov, , drop = FALSE], method = method)
  est <- res$estF
  if (ref == "blood_6" && all(c("Neutro", "Eosino") %in% colnames(est))) {
    gran <- est[, "Neutro"] + est[, "Eosino"]
    keep_cols <- setdiff(colnames(est), c("Neutro", "Eosino"))
    est <- cbind(est[, keep_cols, drop = FALSE], Gran = gran)
  }
  if (verbose) {
    message(sprintf(
      "[EPICv2ProbeQC::estimate_cell_counts] %s (%s): matched %d / %d reference CpGs across %d samples (%d cell types).",
      ref, method, length(ov), nrow(ref_m), ncol(b_use), ncol(est)
    ))
  }
  est
}
