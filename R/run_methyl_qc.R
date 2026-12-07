# ==============================================================================
# Unified End-to-End Customizable Methylation QC Pipeline: run_methyl_qc()
#   - Strictly 80%+ industry-standard defaults (no niche filters forced on!)
#   - Interactive guided wizard + copy-pasteable template for workflow = "custom"
#   - Automatic publication-ready QC summary report & Methods paragraph export
# ==============================================================================

#' Resolve Workflow Preset Defaults (Strictly Industry-Consensus Standards)
#' @keywords internal
.workflow_defaults <- function(workflow = c("ewas", "mqtl", "custom")) {
  workflow <- match.arg(workflow)
  if (workflow == "ewas") {
    # Strictly >=80% consensus defaults for general EWAS:
    # No niche filters forced (drop_titration = FALSE, outlier_method = "none", estimate_cells = FALSE)
    return(list(
      min_med_intensity = 10.5,
      min_bscon         = 80,
      check_sex         = TRUE,
      detp_cutoff       = 0.01,
      min_beads         = 3L,
      max_probe_miss    = 0.05,
      max_sample_miss   = 0.05,
      norm_method       = "funnorm",
      drop_snp          = TRUE,
      snp_max_dist      = 5L,
      maf               = 0.01,
      variant_type      = "all",
      drop_bs_neutral   = FALSE,
      drop_nonuniq      = TRUE,
      drop_m_general    = FALSE,
      drop_titration    = FALSE,
      drop_sex          = TRUE,
      drop_non_cpg      = TRUE,
      collapse_rep      = "mean",
      outlier_method    = "none",
      iqr_k             = 3,
      output_scale      = "beta",
      estimate_cells    = FALSE,
      cell_ref          = "blood_6"
    ))
  }
  if (workflow == "mqtl") {
    # Standard genetic-methylation (mQTL) pipeline:
    # Same consensus probe QC + M-value scale + 5xIQR extreme outlier trimming
    return(list(
      min_med_intensity = 10.5,
      min_bscon         = 80,
      check_sex         = TRUE,
      detp_cutoff       = 0.01,
      min_beads         = 3L,
      max_probe_miss    = 0.05,
      max_sample_miss   = 0.05,
      norm_method       = "funnorm",
      drop_snp          = TRUE,
      snp_max_dist      = 5L,
      maf               = 0.01,
      variant_type      = "all",
      drop_bs_neutral   = FALSE,
      drop_nonuniq      = TRUE,
      drop_m_general    = FALSE,
      drop_titration    = FALSE,
      drop_sex          = TRUE,
      drop_non_cpg      = TRUE,
      collapse_rep      = "mean",
      outlier_method    = "iqr_na",
      iqr_k             = 5,
      output_scale      = "mval",
      estimate_cells    = FALSE,
      cell_ref          = "blood_6"
    ))
  }
  # workflow == "custom": everything OFF by default for exact single-step control
  list(
    min_med_intensity = NULL,
    min_bscon         = NULL,
    check_sex         = FALSE,
    detp_cutoff       = NULL,
    min_beads         = NULL,
    max_probe_miss    = 1.0,
    max_sample_miss   = 1.0,
    norm_method       = "none",
    drop_snp          = FALSE,
    snp_max_dist      = 5L,
    maf               = 0.01,
    variant_type      = "all",
    drop_bs_neutral   = FALSE,
    drop_nonuniq      = FALSE,
    drop_m_general    = FALSE,
    drop_titration    = FALSE,
    drop_sex          = FALSE,
    drop_non_cpg      = FALSE,
    collapse_rep      = "none",
    outlier_method    = "none",
    iqr_k             = 3,
    output_scale      = "beta",
    estimate_cells    = FALSE,
    cell_ref          = "blood_6"
  )
}

#' Display Customizable QC Parameter Guide and Copy-Pasteable Template
#'
#' Prints every customizable filtering option in \code{\link{run_methyl_qc}} along
#' with its recommended industry-standard threshold and valid choices, plus a ready
#' copy-pasteable R command template.
#'
#' @param print_template Logical. Print the formatted guide to the console (default \code{TRUE}).
#' @return Invisibly returns a \code{data.frame} of all customizable parameters and recommended thresholds.
#' @export
show_custom_template <- function(print_template = TRUE) {
  .check_flag(print_template, "print_template")
  guide <- data.frame(
    stage = c(
      "0_General", "0_General",
      "1_SignalQC", "1_SignalQC", "1_SignalQC", "1_SignalQC", "1_SignalQC", "1_SignalQC",
      "2_Normalize",
      "3_ProbeQC", "3_ProbeQC", "3_ProbeQC", "3_ProbeQC", "3_ProbeQC", "3_ProbeQC",
      "3_ProbeQC", "3_ProbeQC", "3_ProbeQC", "3_ProbeQC",
      "4_MatrixQC", "4_MatrixQC", "4_MatrixQC", "4_MatrixQC"
    ),
    parameter = c(
      "platform", "ancestry",
      "min_med_intensity", "min_bscon", "check_sex", "detp_cutoff", "min_beads", "max_probe_miss",
      "norm_method",
      "drop_non_cpg", "drop_sex", "drop_nonuniq", "drop_titration",
      "drop_snp", "snp_max_dist", "maf", "variant_type", "drop_bs_neutral", "collapse_rep",
      "outlier_method", "iqr_k", "output_scale", "estimate_cells"
    ),
    recommended = c(
      "'auto' (EPICv2/EPICv1/450K)", "'EAS' / 'EUR' / 'AFR' / 'SAS' / 'AMR' / 'ALL'",
      "10.5 (IDAT only)", "80% (IDAT only)", "TRUE (IDAT only)", "0.01 (strict: 1e-6)", "3 (beads)", "0.05 (call rate >= 95%)",
      "'funnorm' (or 'noob_bmiq')",
      "TRUE (drop rs/ch/nv)", "TRUE (drop chrX/chrY)", "TRUE (Zhou M_nonuniq+M_mapping)", "FALSE (optional: EPICv2 titration)",
      "TRUE (0-5 bp SNV+INDEL)", "5L (adjustable 0..50 bp)", "0.01 (adjustable >= 0.005)", "'all' ('all'/'snv'/'indel')", "FALSE (TRUE for brain/embryo)", "'mean' (EPICv2 filter-first)",
      "'none' (EWAS) / 'iqr_na' (mQTL)", "3 (PACE EWAS) / 5 (mQTL)", "'beta' (EWAS) / 'mval' (mQTL)", "FALSE (TRUE for whole blood)"
    ),
    stringsAsFactors = FALSE
  )

  if (print_template) {
    cat("\n================ EPICv2ProbeQC Custom QC Parameter Guide ================\n")
    cat("Copy and edit ONLY the steps you want (unset options stay OFF in workflow='custom'):\n\n")
    cat(paste0(
      "res <- run_methyl_qc(\n",
      "  x                 = beta_mat,        # matrix / SummarizedExperiment / RGChannelSet\n",
      "  workflow          = 'custom',        # all steps OFF by default; enable what you need\n",
      "  platform          = 'auto',          # 'auto' | 'EPICv2' | 'EPICv1' | '450K'\n",
      "  ancestry          = 'EAS',           # 'ALL'|'EAS'|'EUR'|'AFR'|'SAS'|'AMR'|'FIN'|'ASJ'|'ANY'\n",
      "  # --- Stage 1: Signal & Sample QC (when RGChannelSet / detp / beadcount provided) ---\n",
      "  detp_cutoff       = 0.01,            # [Rec: 0.01; strict: 1e-6; NULL to skip]\n",
      "  min_beads         = 3L,              # [Rec: 3L; NULL to skip]\n",
      "  max_probe_miss    = 0.05,            # [Rec: 0.05 (call rate >= 95%)]\n",
      "  max_sample_miss   = 0.05,            # [Rec: 0.05]\n",
      "  # --- Stage 2: Normalization (RGChannelSet only) ---\n",
      "  norm_method       = 'none',          # [Rec for IDAT: 'funnorm' | 'noob_bmiq' | 'dasen']\n",
      "  # --- Stage 3: Static Probe Filtering (Sequence-Verified GRCh38) ---\n",
      "  drop_non_cpg      = TRUE,            # [Rec: TRUE  -> remove rs, ch, nv probes]\n",
      "  drop_sex          = TRUE,            # [Rec: TRUE  -> remove chrX, chrY probes]\n",
      "  drop_nonuniq      = TRUE,            # [Rec: TRUE  -> Zhou M_nonuniq + M_mapping]\n",
      "  drop_titration    = FALSE,           # [Rec: FALSE -> optional EPICv2 M_uncorr_titration]\n",
      "  drop_snp          = TRUE,            # [Rec: TRUE  -> genetic variant mask]\n",
      "  snp_max_dist      = 5L,              # [Rec: 5L    -> 0..50 bp from 3' SBE]\n",
      "  maf               = 0.01,            # [Rec: 0.01  -> >= 0.005]\n",
      "  variant_type      = 'all',           # [Rec: 'all' -> 'all' | 'snv' | 'indel']\n",
      "  drop_bs_neutral   = FALSE,           # [Rec: FALSE -> set TRUE for brain/embryo tissues]\n",
      "  collapse_rep      = 'mean',          # [Rec: 'mean' -> EPICv2 replicate collapse | 'none']\n",
      "  # --- Stage 4: Matrix Cleaning, Scale & Report ---\n",
      "  outlier_method    = 'none',          # [Rec: 'none' | 'iqr_na' | 'winsorize' | 'int']\n",
      "  iqr_k             = 3,               # [Rec: 3 (EWAS) | 5 (mQTL)]\n",
      "  output_scale      = 'beta',          # [Rec: 'beta' | 'mval' | 'both']\n",
      "  estimate_cells    = FALSE,           # [Rec: FALSE; set TRUE for whole blood EpiDISH]\n",
      "  cell_ref          = 'blood_6',       # [Rec: 'blood_6' (classic 6) | 'blood_7' | 'blood_12']\n",
      "  report_file       = NULL             # [Optional: e.g. 'methylation_qc_report.md']\n",
      ")\n"
    ))
    cat("=========================================================================\n\n")
  }
  invisible(guide)
}

#' Interactive Console Wizard for workflow = "custom"
#' @keywords internal
.run_custom_wizard <- function(cfg, anc, is_rgset, has_detp, has_bc, plat) {
  cat("\n================ EPICv2ProbeQC Interactive Custom QC Setup ================\n")
  cat(sprintf("Detected platform: %s | Press [Enter] to accept the [Recommended] value.\n\n", plat))
  utils::flush.console()

  ask_val <- function(prompt_txt, default_val) {
    utils::flush.console()
    ans <- trimws(readline(sprintf("  %s [Recommended: %s]: ", prompt_txt, as.character(default_val))))
    if (!nzchar(ans)) return(as.character(default_val))
    ans
  }
  ask_bool <- function(prompt_txt, default_val) {
    utils::flush.console()
    def_str <- if (isTRUE(default_val)) "Y" else "N"
    ans <- toupper(trimws(readline(sprintf("  %s (Y/N) [Recommended: %s]: ", prompt_txt, def_str))))
    if (!nzchar(ans)) return(isTRUE(default_val))
    ans %in% c("Y", "YES", "TRUE", "T", "1")
  }

  anc_in <- ask_val("Target ancestry (ALL/EAS/EUR/AFR/SAS/AMR/FIN/ASJ/ANY)", anc)
  anc_out <- .normalize_ancestry(anc_in)

  if (is_rgset) {
    nm_def <- if (!is.null(cfg$norm_method) && cfg$norm_method != "none") cfg$norm_method else "funnorm"
    cfg$norm_method <- ask_val("Normalization (funnorm/noob_bmiq/noob_quantile/dasen/noob_only/none)", nm_def)
    v_int <- ask_val("Min median log2(M/U) intensity (or 'skip')", if (!is.null(cfg$min_med_intensity)) cfg$min_med_intensity else "10.5")
    cfg$min_med_intensity <- if (tolower(v_int) %in% c("skip", "none")) NULL else as.numeric(v_int)
    v_bs  <- ask_val("Min bisulfite conversion % (0 or 'skip' to skip)", if (!is.null(cfg$min_bscon)) cfg$min_bscon else "80")
    cfg$min_bscon <- if (tolower(v_bs) %in% c("skip", "none", "0")) NULL else as.numeric(v_bs)
    cfg$check_sex <- ask_bool("Check predicted vs reported sex?", TRUE)
  }
  if (is_rgset || has_detp) {
    v <- ask_val("Detection P-value cutoff (or 'skip')", if (!is.null(cfg$detp_cutoff)) cfg$detp_cutoff else "0.01")
    cfg$detp_cutoff <- if (tolower(v) %in% c("skip", "none")) NULL else as.numeric(v)
  }
  if (is_rgset || has_bc) {
    v <- ask_val("Minimum beadcount (or 'skip')", if (!is.null(cfg$min_beads)) cfg$min_beads else "3")
    cfg$min_beads <- if (tolower(v) %in% c("skip", "none")) NULL else as.integer(v)
  }
  if (!is.null(cfg$detp_cutoff) || !is.null(cfg$min_beads)) {
    cfg$max_probe_miss  <- as.numeric(ask_val("Max probe missing fraction (0.05 = call rate >=95%)", "0.05"))
    cfg$max_sample_miss <- as.numeric(ask_val("Max sample missing fraction (0.05 = sample call rate >=95%)", "0.05"))
  }

  cfg$drop_non_cpg <- ask_bool("Remove non-CpG & control probes (rs, ch, nv)?", TRUE)
  cfg$drop_sex     <- ask_bool("Remove sex-chromosome probes (chrX, chrY)?", TRUE)
  cfg$drop_nonuniq <- ask_bool("Remove cross-reactive / non-unique probes (Zhou M_nonuniq+M_mapping)?", TRUE)
  if (plat == "EPICv2") {
    cfg$drop_titration <- ask_bool("Remove EPIC v2 titration-uncorrelated probes (Zhou M_uncorr_titration)?", FALSE)
  }
  cfg$drop_snp <- ask_bool("Remove genetic variant (SNP/INDEL) overlapping probes?", TRUE)
  if (isTRUE(cfg$drop_snp)) {
    cfg$snp_max_dist    <- as.integer(ask_val("Max distance from 3' SBE site (0..50 bp)", "5"))
    cfg$maf             <- as.numeric(ask_val("Minimum ancestry MAF (0.005..0.5)", "0.01"))
    cfg$variant_type    <- tolower(ask_val("Variant class to remove (all/snv/indel)", "all"))
    cfg$drop_bs_neutral <- ask_bool("Also drop bisulfite-neutral transitions (TRUE for brain/embryo)?", FALSE)
  }
  if (plat == "EPICv2") {
    cfg$collapse_rep <- tolower(ask_val("EPIC v2 duplicate replicate collapse (mean/median/first/none)", "mean"))
  }
  cfg$outlier_method <- tolower(ask_val("Outlier handling (none/iqr_na/winsorize/int)", "none"))
  if (cfg$outlier_method %in% c("iqr_na", "winsorize")) {
    cfg$iqr_k <- as.numeric(ask_val("IQR multiplier k (3 for PACE EWAS, 5 for mQTL)", "3"))
  }
  cfg$output_scale   <- tolower(ask_val("Output methylation scale (beta/mval/both)", "beta"))
  cfg$estimate_cells <- ask_bool("Estimate whole-blood cell fractions via EpiDISH?", FALSE)
  if (isTRUE(cfg$estimate_cells)) {
    cfg$cell_ref <- tolower(ask_val("Blood cell reference (blood_6=classic 6 / blood_7 / blood_12=12 subtypes)", "blood_6"))
  }

  cmd_str <- .build_reproducible_cmd(cfg, anc_out, is_rgset, has_detp, has_bc)
  cat("\nReproducible R command for your selections:\n")
  cat(sprintf("  %s\n", cmd_str))
  cat("===========================================================================\n\n")
  utils::flush.console()
  list(cfg = cfg, ancestry = anc_out)
}

#' Build Publication-Ready Filtering Explanation & Methods Summary
#' @keywords internal
.build_qc_report <- function(audit_df, plat, workflow, anc, cfg, var_source, n_cell_types = 0L) {
  norm_idx  <- which(audit_df$step == "02_normalization")
  n_start_p <- if (length(norm_idx) > 0L) audit_df$probes_remaining[norm_idx[1L]] else audit_df$probes_remaining[1L]
  n_end_p   <- audit_df$probes_remaining[nrow(audit_df)]
  n_start_s <- audit_df$samples_remaining[1L]
  n_end_s   <- audit_df$samples_remaining[nrow(audit_df)]
  tot_rm_p  <- n_start_p - n_end_p
  tot_pct_p <- 100 * tot_rm_p / max(1L, n_start_p)

  # 1. Human-readable step-by-step record (Markdown table + parameter ledger)
  lines <- c(
    sprintf("# Methylation Array Quality Control Report (EPICv2ProbeQC v%s)",
            as.character(utils::packageVersion("EPICv2ProbeQC"))),
    "",
    sprintf("- **Timestamp**: %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
    sprintf("- **Platform**: Illumina Infinium `%s` (sequence-verified GRCh38 coordinates)", plat),
    sprintf("- **Workflow preset**: `%s`", workflow),
    sprintf("- **Target ancestry**: `%s` (variant catalog: `%s`)", anc, var_source),
    sprintf("- **Summary**: Probes `%d -> %d` (removed `%d`, `%.2f%%`); Samples `%d -> %d`; Output scale: `%s`",
            n_start_p, n_end_p, tot_rm_p, tot_pct_p, n_start_s, n_end_s, cfg$output_scale),
    "",
    "## Step-by-Step Filtering Funnel",
    "",
    "| Step | Probes Before | Removed | Removed (%) | Probes Remaining | Samples | Details |",
    "| :--- | ---: | ---: | ---: | ---: | ---: | :--- |"
  )
  for (i in seq_len(nrow(audit_df))) {
    r <- audit_df[i, ]
    lines <- c(lines, sprintf(
      "| `%s` | %d | %d | %.2f%% | %d | %d | %s |",
      r$step, r$probes_before, r$probes_removed, r$pct_removed,
      r$probes_remaining, r$samples_remaining, r$note
    ))
  }

  # 2. Concise publication-ready Methods paragraph (English)
  step_clauses <- character(0)
  for (i in seq_len(nrow(audit_df))) {
    st <- audit_df$step[i]
    rm_n <- audit_df$probes_removed[i]
    if (st == "01_sample_qc") {
      n_fail_s <- n_start_s - audit_df$samples_remaining[i]
      if (n_fail_s == 0L) {
        step_clauses <- c(step_clauses, sprintf("sample-level QC retained all %d samples", audit_df$samples_remaining[i]))
      } else {
        step_clauses <- c(step_clauses, sprintf("sample-level QC removed %d failed samples (%d retained)", n_fail_s, audit_df$samples_remaining[i]))
      }
    } else if (st == "02_normalization") {
      step_clauses <- c(step_clauses, sprintf("signal normalization was performed using %s", cfg$norm_method))
    } else if (st == "03_filter_detp") {
      step_clauses <- c(step_clauses, sprintf("detection P-value filtering (P > %.2g; missingness > %.0f%%) removed %d probes", cfg$detp_cutoff, 100 * cfg$max_probe_miss, rm_n))
    } else if (st == "04_filter_beadcount") {
      step_clauses <- c(step_clauses, sprintf("bead-count filtering (< %d beads; missingness > %.0f%%) removed %d probes", as.integer(cfg$min_beads), 100 * cfg$max_probe_miss, rm_n))
    } else if (st == "05_filter_non_cpg") {
      step_clauses <- c(step_clauses, sprintf("%d non-CpG/control probes (rs/ch/nv) were excluded", rm_n))
    } else if (st == "06_filter_sex_probes") {
      step_clauses <- c(step_clauses, sprintf("%d sex-chromosome (chrX/chrY) probes were excluded", rm_n))
    } else if (st == "07_filter_cross_reactive") {
      step_clauses <- c(step_clauses, sprintf("%d cross-reactive/non-unique probes (Zhou Lab %s) were removed", rm_n, if (isTRUE(cfg$drop_m_general)) "M_general" else "M_nonuniq + M_mapping"))
    } else if (st == "08_filter_titration") {
      step_clauses <- c(step_clauses, sprintf("%d titration-uncorrelated EPIC v2 probes (Zhou Lab M_uncorr_titration) were removed", rm_n))
    } else if (st == "09_filter_snp_indel") {
      bs_txt <- if (isTRUE(cfg$drop_bs_neutral)) "including bisulfite-neutral transitions" else "retaining bisulfite-conversion-neutral non-CpG transitions"
      step_clauses <- c(step_clauses, sprintf(
        "%d probes overlapping %s %s variants within 0-%d bp of the 3' SBE site (MAF >= %.3f, %s) were removed",
        rm_n, anc, if (cfg$variant_type == "all") "SNV/INDEL" else toupper(cfg$variant_type),
        as.integer(cfg$snp_max_dist), cfg$maf, bs_txt
      ))
    } else if (st == "10_collapse_replicates") {
      step_clauses <- c(step_clauses, sprintf("surviving EPIC v2 multi-copy replicate probes were collapsed to unique CpG identifiers by %s (net reduction of %d rows)", cfg$collapse_rep, rm_n))
    } else if (st == "11_scale_and_outliers") {
      if (cfg$outlier_method != "none") {
        step_clauses <- c(step_clauses, sprintf("outliers were handled via %s (k = %g) on the %s scale", cfg$outlier_method, cfg$iqr_k, cfg$output_scale))
      } else {
        step_clauses <- c(step_clauses, sprintf("final values were output on the %s scale", cfg$output_scale))
      }
    }
  }
  if (n_cell_types > 0L) {
    step_clauses <- c(step_clauses, sprintf("whole-blood cell-type fractions (%d cell types) were estimated via EpiDISH (RPC)", n_cell_types))
  }

  methods_en <- sprintf(
    "DNA methylation array quality control for the Illumina Infinium %s dataset (%d initial probes across %d samples) was performed using EPICv2ProbeQC (v%s, workflow = '%s', sequence-verified GRCh38 coordinates). Specifically, %s, yielding a final clean matrix of %d probes across %d samples.",
    plat, n_start_p, n_start_s, as.character(utils::packageVersion("EPICv2ProbeQC")), workflow,
    if (length(step_clauses) > 0L) paste(step_clauses, collapse = "; ") else "no filtering steps were applied",
    n_end_p, n_end_s
  )

  lines <- c(lines, "", "## Publication-Ready Methods Summary", "", methods_en, "")
  list(
    report_text  = paste(lines, collapse = "\n"),
    methods_text = methods_en
  )
}

#' Export QC Filtering Report to a Markdown or Text File
#'
#' Writes the full step-by-step filtering funnel, parameter ledger, and
#' publication-ready Methods paragraph generated by \code{\link{run_methyl_qc}}
#' to disk for lab records or manuscript drafting.
#'
#' @param x A \code{methyl_qc_result} object returned by \code{\link{run_methyl_qc}}.
#' @param file Character. Output file path (e.g., \code{"methylation_qc_report.md"}).
#' @return Invisibly returns \code{file}.
#' @export
write_qc_report <- function(x, file) {
  if (!inherits(x, "methyl_qc_result")) {
    stop("'x' must be a 'methyl_qc_result' object returned by run_methyl_qc().", call. = FALSE)
  }
  if (!is.character(file) || length(file) != 1L || !nzchar(file)) {
    stop("'file' must be a single non-empty file path.", call. = FALSE)
  }
  dir_out <- dirname(file)
  if (!dir.exists(dir_out)) dir.create(dir_out, recursive = TRUE, showWarnings = FALSE)
  writeLines(x$report_text, con = file, useBytes = TRUE)
  message(sprintf("[EPICv2ProbeQC] QC report saved to: %s", file))
  invisible(file)
}

#' End-to-End Customizable Methylation Array QC Pipeline (450K, EPIC v1, EPIC v2)
#'
#' Executes a transparent, fully customizable methylation preprocessing and probe
#' quality control workflow with industry-consensus defaults, optional interactive
#' custom guidance, and an automatic step-by-step filtering report.
#'
#' Three clean workflow modes are provided—every individual parameter can be
#' overridden on top of any mode:
#' \itemize{
#'   \item \code{"custom"} (default, recommended): Transparent step-by-step control with
#'     zero hidden filters. When called with no filter arguments (or with explicit
#'     \code{prompt = TRUE}) in an interactive R/RStudio session, launches an interactive
#'     guided wizard displaying industry-consensus \code{[Recommended]} thresholds at each
#'     step and prints the exact reproducible command upon completion (in non-interactive
#'     scripts, prints the copy-pasteable template). When filter arguments are supplied,
#'     executes strictly those selected steps with zero side effects.
#'   \item \code{"ewas"}: One-line batch preset with strictly >=80% consensus EWAS defaults
#'     (\code{detP < 0.01}, \code{beads >= 3}, \code{Noob + BMIQ}, non-CpG/sex/cross-reactive
#'     removal, 0-5 bp ancestry-matched non-neutral SNVs + INDELs, variant-aware EPIC v2
#'     replicate collapse, beta scale; optional niche steps stay OFF unless requested).
#'   \item \code{"mqtl"}: One-line batch preset for genetic-methylation (mQTL)
#'     studies (same core probe QC + 5xIQR outlier trimming to \code{NA} + \code{M-value} scale).
#' }
#'
#' @param x Input data: an IDAT directory path, a \code{minfi::RGChannelSet}, a
#'   \code{SummarizedExperiment} / \code{minfi} object, or a numeric beta/M matrix (probes x samples).
#' @param workflow Character. One of \code{"custom"} (default, recommended), \code{"ewas"}, or \code{"mqtl"}.
#' @param platform Character. \code{"auto"} (default), \code{"EPICv2"}, \code{"EPICv1"}, or \code{"450K"}.
#' @param ancestry Character. Target ancestry: \code{"ALL"} (default), \code{"EAS"},
#'   \code{"EUR"}/\code{"NFE"}, \code{"AFR"}, \code{"SAS"}, \code{"AMR"}, \code{"FIN"},
#'   \code{"ASJ"}, or \code{"ANY"}.
#' @param detp Optional numeric matrix of detection P-values.
#' @param beadcount Optional numeric/integer matrix of bead counts.
#' @param pheno_sex Optional character vector of reported sex (for \code{RGChannelSet}).
#' @param max_samples Optional integer. When \code{x} is an IDAT directory path, read only
#'   the first \code{max_samples} matched IDAT pairs (handy for fast pilot testing; default \code{NULL} reads all).
#' @param min_med_intensity,min_bscon,check_sex Stage 1 sample QC overrides.
#' @param detp_cutoff,min_beads,max_probe_miss,max_sample_miss Stage 1 signal QC overrides.
#' @param norm_method Stage 2 normalization override (\code{"noob_bmiq"}, \code{"funnorm"},
#'   \code{"noob_quantile"}, \code{"dasen"}, \code{"noob_only"}, or \code{"none"}).
#' @param drop_snp,snp_max_dist,maf,variant_type,drop_bs_neutral Stage 3 genetic variant mask overrides
#'   (\code{snp_max_dist} defaults to \code{5L}, adjustable 0-50 bp).
#' @param drop_nonuniq,drop_m_general,drop_titration,drop_sex,drop_non_cpg Stage 3 static probe mask overrides.
#' @param collapse_rep EPIC v2 replicate collapsing method: \code{"mean"}, \code{"median"},
#'   \code{"first"}, or \code{"none"}.
#' @param keep_probes Optional character vector of probe IDs or CpG prefixes protected from removal.
#' @param outlier_method Stage 4 outlier handling: \code{"none"}, \code{"iqr_na"}, \code{"winsorize"}, or \code{"int"}.
#' @param iqr_k Numeric IQR multiplier (default 3 for EWAS, 5 for mQTL).
#' @param output_scale Character. \code{"beta"}, \code{"mval"}, or \code{"both"}.
#' @param estimate_cells Logical. Estimate whole-blood cell fractions via \code{EpiDISH} (default \code{FALSE}).
#' @param cell_ref Character. Blood cell-type reference panel when \code{estimate_cells = TRUE}:
#'   \code{"blood_6"} (default, classic 6 lineages: B, NK, CD4T, CD8T, Mono, Gran),
#'   \code{"blood_7"} (EpiDISH 7 lineages splitting Neutro/Eosino), or
#'   \code{"blood_12"} (12 extended subtypes for large cohorts or aging/immunology EWAS).
#' @param prompt Logical. When \code{workflow = "custom"} and no filter argument is supplied,
#'   show the interactive wizard (if \code{interactive()}) or print the guided template (default \code{TRUE}).
#' @param report_file Optional character file path to automatically write the Markdown QC report.
#' @param verbose Logical. Print step-by-step progress (default \code{TRUE}).
#' @return An object of class \code{"methyl_qc_result"} containing \code{$matrix},
#'   \code{$beta}, \code{$mval}, \code{$audit_log}, \code{$report_text}, \code{$methods_text},
#'   \code{$sample_qc}, \code{$cell_counts}, \code{$platform}, \code{$workflow}, and \code{$params}.
#' @seealso \code{\link{show_custom_template}}, \code{\link{write_qc_report}},
#'   \code{\link{filter_probes}}, \code{\link{collapse_replicates}},
#'   \code{\link{estimate_cell_counts}}
#' @examples
#' \donttest{
#' # Synthetic EPIC v2 beta matrix example
#' ids <- head(get_probe_coords("EPICv2")$probe_id, 200)
#' mat <- matrix(runif(length(ids) * 6, 0.1, 0.9), nrow = length(ids),
#'               dimnames = list(ids, paste0("S", 1:6)))
#' res <- run_methyl_qc(mat, workflow = "ewas", ancestry = "EAS", verbose = FALSE)
#' print(res)
#' }
#' @export
run_methyl_qc <- function(x,
                          workflow = c("custom", "ewas", "mqtl"),
                          platform = "auto",
                          ancestry = "ALL",
                          detp = NULL,
                          beadcount = NULL,
                          pheno_sex = NULL,
                          max_samples = NULL,
                          min_med_intensity = NULL,
                          min_bscon = NULL,
                          check_sex = NULL,
                          detp_cutoff = NULL,
                          min_beads = NULL,
                          max_probe_miss = NULL,
                          max_sample_miss = NULL,
                          norm_method = NULL,
                          drop_snp = NULL,
                          snp_max_dist = NULL,
                          maf = NULL,
                          variant_type = NULL,
                          drop_bs_neutral = NULL,
                          drop_nonuniq = NULL,
                          drop_m_general = NULL,
                          drop_titration = NULL,
                          drop_sex = NULL,
                          drop_non_cpg = NULL,
                          collapse_rep = NULL,
                          keep_probes = NULL,
                          outlier_method = NULL,
                          iqr_k = NULL,
                          output_scale = NULL,
                          estimate_cells = NULL,
                          cell_ref = NULL,
                          prompt = TRUE,
                          report_file = NULL,
                          verbose = TRUE) {
  workflow <- match.arg(workflow)
  .check_flag(prompt, "prompt")
  .check_flag(verbose, "verbose")
  anc <- .normalize_ancestry(ancestry)

  # Merge preset defaults with explicit user overrides
  cfg <- .workflow_defaults(workflow)
  overrides <- list(
    min_med_intensity = min_med_intensity, min_bscon = min_bscon, check_sex = check_sex,
    detp_cutoff = detp_cutoff, min_beads = min_beads,
    max_probe_miss = max_probe_miss, max_sample_miss = max_sample_miss,
    norm_method = norm_method, drop_snp = drop_snp, snp_max_dist = snp_max_dist,
    maf = maf, variant_type = variant_type, drop_bs_neutral = drop_bs_neutral,
    drop_nonuniq = drop_nonuniq, drop_m_general = drop_m_general,
    drop_titration = drop_titration, drop_sex = drop_sex, drop_non_cpg = drop_non_cpg,
    collapse_rep = collapse_rep, outlier_method = outlier_method,
    iqr_k = iqr_k, output_scale = output_scale, estimate_cells = estimate_cells, cell_ref = cell_ref
  )
  any_override <- any(!vapply(overrides, is.null, logical(1)))
  for (nm in names(overrides)) {
    if (!is.null(overrides[[nm]])) cfg[[nm]] <- overrides[[nm]]
  }

  # Allow passing an IDAT directory path directly into run_methyl_qc()!
  if (is.character(x) && length(x) == 1L && dir.exists(x)) {
    x <- read_idats(x, max_samples = max_samples, verbose = verbose)
  }

  is_rgset <- inherits(x, "RGChannelSet")
  # Determine platform early so interactive custom wizard knows whether EPICv2 options apply
  if (is_rgset) {
    ann_rg <- tryCatch(minfi::annotation(x)["array"], error = function(e) "")
    plat_hint <- if (tolower(platform[1L]) != "auto") {
      .resolve_platform(platform, NULL)
    } else if (grepl("EPICv2", ann_rg, ignore.case = TRUE)) {
      "EPICv2"
    } else if (grepl("EPIC", ann_rg, ignore.case = TRUE)) {
      "EPICv1"
    } else if (grepl("450k", ann_rg, ignore.case = TRUE)) {
      "450K"
    } else {
      "EPICv2"
    }
  } else if (is.matrix(x) || is.data.frame(x)) {
    plat_hint <- .resolve_platform(platform, x)
  } else if (inherits(x, "SummarizedExperiment")) {
    plat_hint <- .resolve_platform(platform, x)
  } else {
    stop("For run_methyl_qc(), 'x' must be an IDAT directory path, an RGChannelSet, a SummarizedExperiment/minfi object, or a numeric matrix/data.frame. For probe ID vectors, use filter_probes().", call. = FALSE)
  }

  # Guided prompt / template when workflow == "custom" and either:
  #   (a) user supplied NO filter overrides and prompt = TRUE (default), OR
  #   (b) user explicitly passed prompt = TRUE to open the interactive wizard with pre-filled overrides.
  explicit_prompt <- !missing(prompt) && isTRUE(prompt)
  if (workflow == "custom" && ((!any_override && isTRUE(prompt)) || explicit_prompt)) {
    if (interactive()) {
      n_samp_hint <- tryCatch(as.integer(ncol(x)), error = function(e) NA_integer_)
      use_gui <- requireNamespace("shiny", quietly = TRUE) && requireNamespace("miniUI", quietly = TRUE)
      if (use_gui) {
        wiz <- .run_custom_wizard_gui(cfg, anc, is_rgset, !is.null(detp), !is.null(beadcount), plat_hint, n_samples = n_samp_hint)
      } else {
        wiz <- .run_custom_wizard(cfg, anc, is_rgset, !is.null(detp), !is.null(beadcount), plat_hint)
      }
      cfg <- wiz$cfg
      anc <- wiz$ancestry
    } else {
      if (verbose) {
        message("[EPICv2ProbeQC] workflow = 'custom' called in non-interactive session. Displaying recommended parameter template:")
      }
      show_custom_template(print_template = verbose)
    }
  } else if (workflow == "custom" && any_override && isTRUE(prompt) && verbose) {
    on_steps <- names(overrides)[!vapply(overrides, is.null, logical(1))]
    message(sprintf(
      "[EPICv2ProbeQC] workflow = 'custom' running strictly with your specified options (%s). Tip: pass prompt = TRUE explicitly to open the interactive wizard.",
      paste(on_steps, collapse = ", ")
    ))
  }

  audit <- list()
  prev_p <- NA_integer_
  log_step <- function(step_name, n_p, n_s, note = "") {
    p_bef <- if (is.na(prev_p)) as.integer(n_p) else prev_p
    p_rm  <- max(0L, p_bef - as.integer(n_p))
    audit[[length(audit) + 1L]] <<- data.frame(
      step              = step_name,
      probes_before     = p_bef,
      probes_removed    = p_rm,
      pct_removed       = round(100 * p_rm / max(1L, p_bef), 2),
      probes_remaining  = as.integer(n_p),
      samples_remaining = as.integer(n_s),
      note              = note,
      stringsAsFactors  = FALSE
    )
    prev_p <<- as.integer(n_p)
  }

  sample_qc_df <- NULL
  cell_mat     <- NULL

  # ---- Stage 1 & 2: RGChannelSet sample QC + normalization ----
  if (is_rgset) {
    .check_suggests("minfi", "processing RGChannelSet inputs")
    log_step("00_input_RGChannelSet", nrow(x), ncol(x), "Raw RGChannelSet (bead addresses)")
    if (!is.null(cfg$min_med_intensity) || isTRUE(cfg$check_sex)) {
      sqc <- qc_samples(
        x, pheno_sex = pheno_sex,
        min_med_intensity = if (is.null(cfg$min_med_intensity)) 0 else cfg$min_med_intensity,
        min_bscon = cfg$min_bscon, check_sex = isTRUE(cfg$check_sex), verbose = verbose
      )
      sample_qc_df <- sqc$summary
      x <- x[, sqc$pass_samples, drop = FALSE]
      log_step("01_sample_qc", nrow(x), ncol(x), sprintf("Removed %d failed samples", sum(!sqc$summary$pass_all)))
    }
    if (is.null(detp) && !is.null(cfg$detp_cutoff)) {
      detp <- minfi::detectionP(x)
    }
    if (is.null(beadcount) && !is.null(cfg$min_beads)) {
      beadcount <- tryCatch(.extract_beadcount_minfi(x), error = function(e) NULL)
      if (is.null(beadcount) && verbose) {
        message("[EPICv2ProbeQC::run_methyl_qc] RGChannelSet lacks extended bead-count data (use extended = TRUE in read_idats()); skipping bead-count filter.")
      }
    }
    nm <- if (is.null(cfg$norm_method) || cfg$norm_method == "none") "noob_only" else cfg$norm_method
    mat <- normalize_methyl(x, method = nm, verbose = verbose)
    # Reset baseline from raw bead addresses to mapped CpG probes so normalization is not counted as probe removal
    prev_p <- NA_integer_
    log_step("02_normalization", nrow(mat), ncol(mat), sprintf("method=%s (mapped to CpG probes)", nm))
  } else {
    if (is.matrix(x) || is.data.frame(x)) {
      mat <- as.matrix(x)
    } else {
      .check_suggests("minfi", "extracting beta matrix from Bioconductor methylation objects")
      mat <- minfi::getBeta(x)
    }
    log_step("00_input_matrix", nrow(mat), ncol(mat), "Preprocessed matrix input")
  }

  plat <- .resolve_platform(platform, mat)
  if (verbose) {
    message(sprintf("[EPICv2ProbeQC::run_methyl_qc] Platform=%s | workflow='%s' | ancestry=%s", plat, workflow, anc))
  }

  # ---- Stage 1b: Detection P and Beadcount filtering ----
  if (!is.null(detp) && !is.null(cfg$detp_cutoff)) {
    mat <- filter_detp(mat, detp = detp, cutoff = cfg$detp_cutoff,
                       max_probe_miss = cfg$max_probe_miss, max_sample_miss = cfg$max_sample_miss,
                       verbose = verbose)
    log_step("03_filter_detp", nrow(mat), ncol(mat), sprintf("cutoff=%.2g, miss<=%.2f", cfg$detp_cutoff, cfg$max_probe_miss))
  }
  if (!is.null(beadcount) && !is.null(cfg$min_beads)) {
    mat <- filter_beadcount(mat, beadcount = beadcount, min_beads = cfg$min_beads,
                            max_probe_miss = cfg$max_probe_miss, verbose = verbose)
    log_step("04_filter_beadcount", nrow(mat), ncol(mat), sprintf("min_beads=%d", as.integer(cfg$min_beads)))
  }

  # ---- Stage 3: Granular Static Probe Filtering ----
  if (isTRUE(cfg$drop_non_cpg)) {
    mat <- filter_non_cpg(mat, drop = c("rs", "ch", "nv"), keep_probes = keep_probes, verbose = verbose)
    log_step("05_filter_non_cpg", nrow(mat), ncol(mat), "Dropped rs/ch/nv probes")
  }
  if (isTRUE(cfg$drop_sex)) {
    mat <- filter_sex_probes(mat, platform = plat, keep_probes = keep_probes, verbose = verbose)
    log_step("06_filter_sex_probes", nrow(mat), ncol(mat), "Dropped chrX/chrY probes")
  }
  if (isTRUE(cfg$drop_nonuniq) || isTRUE(cfg$drop_m_general)) {
    mat <- filter_cross_reactive(mat, platform = plat, include_m_general = isTRUE(cfg$drop_m_general),
                                 keep_probes = keep_probes, verbose = verbose)
    log_step("07_filter_cross_reactive", nrow(mat), ncol(mat), sprintf("M_general=%s", isTRUE(cfg$drop_m_general)))
  }
  if (isTRUE(cfg$drop_titration) && plat == "EPICv2") {
    mat <- filter_titration_probes(mat, platform = plat, keep_probes = keep_probes, verbose = verbose)
    log_step("08_filter_titration", nrow(mat), ncol(mat), "Dropped Zhou M_uncorr_titration")
  }
  if (isTRUE(cfg$drop_snp)) {
    mat <- filter_snp_probes(
      mat, platform = plat, ancestry = anc, maf = cfg$maf,
      max_dist = cfg$snp_max_dist, variant_type = cfg$variant_type,
      drop_bs_neutral = isTRUE(cfg$drop_bs_neutral), keep_probes = keep_probes, verbose = verbose
    )
    log_step("09_filter_snp_indel", nrow(mat), ncol(mat),
             sprintf("%s MAF>=%.3f 0-%dbp type=%s bs_neu=%s",
                     anc, cfg$maf, as.integer(cfg$snp_max_dist), cfg$variant_type, isTRUE(cfg$drop_bs_neutral)))
  }

  # ---- Stage 3b: EPIC v2 Replicate Collapsing ----
  if (!is.null(cfg$collapse_rep) && cfg$collapse_rep != "none" && any(.is_v2_id(rownames(mat)))) {
    mat <- collapse_replicates(mat, method = cfg$collapse_rep, filter_first = FALSE)
    log_step("10_collapse_replicates", nrow(mat), ncol(mat), sprintf("EPIC v2 collapse method=%s", cfg$collapse_rep))
  }

  # ---- Stage 4a: Optional Cell-Type Deconvolution ----
  beta_for_cells <- mat
  if (isTRUE(cfg$estimate_cells)) {
    if (requireNamespace("EpiDISH", quietly = TRUE)) {
      cref <- if (!is.null(cfg$cell_ref)) cfg$cell_ref else "blood_6"
      cell_mat <- tryCatch(
        estimate_cell_counts(beta_for_cells, ref = cref, method = "RPC", verbose = verbose),
        error = function(e) {
          if (verbose) message(sprintf("[EPICv2ProbeQC::run_methyl_qc] Cell estimation skipped: %s", e$message))
          NULL
        }
      )
    } else if (verbose) {
      message("[EPICv2ProbeQC::run_methyl_qc] Package 'EpiDISH' not installed; skipping cell-type estimation.")
    }
  }

  # ---- Stage 4b: Scale Conversion & Outlier Handling ----
  os <- match.arg(cfg$output_scale, c("beta", "mval", "both"))
  beta_clean <- NULL
  mval_clean <- NULL

  if (os == "beta") {
    beta_clean <- trim_outliers(mat, method = cfg$outlier_method, k = cfg$iqr_k, verbose = verbose)
    primary_mat <- beta_clean
  } else if (os == "mval") {
    m_raw <- beta_to_m(mat)
    mval_clean <- trim_outliers(m_raw, method = cfg$outlier_method, k = cfg$iqr_k, verbose = verbose)
    primary_mat <- mval_clean
  } else {
    beta_clean <- trim_outliers(mat, method = cfg$outlier_method, k = cfg$iqr_k, verbose = verbose)
    mval_clean <- trim_outliers(beta_to_m(mat), method = cfg$outlier_method, k = cfg$iqr_k, verbose = verbose)
    primary_mat <- beta_clean
  }
  if (cfg$outlier_method != "none" || os != "beta") {
    log_step("11_scale_and_outliers", nrow(primary_mat), ncol(primary_mat),
             sprintf("scale=%s, outlier=%s(k=%g)", os, cfg$outlier_method, cfg$iqr_k))
  }

  audit_df <- do.call(rbind, audit)
  var_src  <- attr(.load_unique_variants(), "variant_source")
  if (is.null(var_src)) var_src <- "bundled_GRCh38_SNV_INDEL"
  rep_obj  <- .build_qc_report(
    audit_df = audit_df, plat = plat, workflow = workflow, anc = anc,
    cfg = cfg, var_source = var_src,
    n_cell_types = if (is.null(cell_mat)) 0L else ncol(cell_mat)
  )

  out <- list(
    matrix       = primary_mat,
    beta         = beta_clean,
    mval         = mval_clean,
    audit_log    = audit_df,
    report_text  = rep_obj$report_text,
    methods_text = rep_obj$methods_text,
    sample_qc    = sample_qc_df,
    cell_counts  = cell_mat,
    platform     = plat,
    workflow     = workflow,
    ancestry     = anc,
    params       = cfg
  )
  class(out) <- "methyl_qc_result"

  if (!is.null(report_file)) {
    write_qc_report(out, report_file)
  }
  out
}

#' Print Method for methyl_qc_result Objects
#' @param x A \code{methyl_qc_result} object returned by \code{\link{run_methyl_qc}}.
#' @param ... Unused.
#' @export
print.methyl_qc_result <- function(x, ...) {
  cat(sprintf("<methyl_qc_result> Platform: %s | Workflow: %s | Ancestry: %s\n",
              x$platform, x$workflow, x$ancestry))
  cat(sprintf("  Final matrix : %d probes x %d samples (scale: %s)\n",
              nrow(x$matrix), ncol(x$matrix), x$params$output_scale))
  if (!is.null(x$cell_counts)) {
    cat(sprintf("  Cell counts  : %d samples x %d cell types\n", nrow(x$cell_counts), ncol(x$cell_counts)))
  }
  cat("\n  QC Filtering Funnel:\n")
  print(x$audit_log, row.names = FALSE)
  cat("\n  Methods Summary:\n  ", x$methods_text, "\n", sep = "")
  cat("  (Tip: call write_qc_report(res, 'qc_report.md') to export full Markdown report.)\n")
  invisible(x)
}
