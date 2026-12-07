# EPICv2ProbeQC 1.0.6

- Polished all Roxygen help pages (`?get_probe_variants`, `?get_probe_coords`, `?get_probe_mask`, `?summarize_probe_qc`, `?filter_snp_probes`, `?filter_probes`, `?detect_platform`, `?run_methyl_qc`) to Bioconductor/CRAN documentation standards with full column descriptions (`@details`), cross-references (`@seealso`), academic `@references`, and checked `@examples`.
- Revised `README.md` and `DESCRIPTION` to standard concise Bioconductor/CRAN style with a complete function reference table and academic references.

# EPICv2ProbeQC 1.0.5

## Major Release: Unified 3-Platform GRCh38 + gnomAD v4.1 WGS Methylation QC Toolkit

### New Features
- **Unified 3-Platform Support (`450K`, `EPICv1`, `EPICv2`)**: Direct 50-bp bisulfite-aware GRCh38 alignment across all 1,076,250 unique Illumina probe loci (99.87% exact 50/50 match; resolves the 98.85% strand-polarity mismatch in Bioconductor's `IlluminaHumanMethylationEPICv2anno.20a1.hg38`) with automatic platform detection (`detect_platform()`).
- **Full 24-Chromosome gnomAD v4.1.0 WGS Reference Atlas (76,215 Genomes)**: Upgraded from 1000 Genomes Phase 3 to 699,072 PASS variant-probe records across `chr1-22`, `chrX`, and `chrY` (including 66,264 INDEL records and 166,331 bisulfite-neutral transitions; `MAF >= 0.005` across `ALL`, `EAS`, `EUR`/`NFE`, `AFR`, `SAS`, `AMR`, `FIN`, `ASJ`; exact 3'-SBE distance 0-50 bp, default `max_dist = 5L`).
- **Transparent Default Custom Mode + RStudio Interactive GUI Wizard**: `run_methyl_qc()` defaults to `workflow = "custom"` with a built-in RStudio Viewer-pane Shiny configuration wizard (showing `[Recommended]` consensus thresholds and auto-generating a copy-pasteable reproducible command), alongside zero-prompt batch presets (`"ewas"`, `"mqtl"`).
- **Granular Single-Step Atomic Filters**: Added `filter_snp_probes()` (`variant_type = "all"/"snv"/"indel"`), `filter_cross_reactive()`, `filter_titration_probes()`, `filter_sex_probes()`, `filter_non_cpg()`, `filter_detp()`, `filter_beadcount()`, `trim_outliers()`, `beta_to_m()`, `m_to_beta()`, and `collapse_replicates()`.
- **End-to-End IDAT Preprocessing & Publication Reports**: Added `read_idats()`, `qc_samples()`, `normalize_methyl()` (`funnorm` default, `noob_quantile`, `dasen`, `noob_only`, `noob_bmiq`), native `minfi::getNBeads()` beadcount extraction (100% agreement with `wateRmelon::beadcount` without numeric Sentrix ID mangling), selectable blood cell deconvolution (`estimate_cell_counts()` with `blood_6`, `blood_7`, and `blood_12`), and automated Markdown QC report + Methods paragraph generation (`write_qc_report()`).
- **Full Backward Compatibility**: All `v0.2.0` functions (`get_epicv2_coords()`, `get_epicv2_variants()`, `get_epicv2_mask()`, `filter_epicv2()`, `collapse_epicv2_replicates()`, `summarize_epicv2_qc()`) remain supported as drop-in wrappers.

### Bug Fixes & Hardening (1.0.1 - 1.0.5)
- Replaced `wateRmelon::beadcount()` in `run_methyl_qc()` with native `minfi::getNBeads()` extraction to prevent `data.frame(check.names = TRUE)` from mangling numeric-starting Illumina Sentrix sample IDs, and added automatic column-name rescue in `filter_beadcount()` / `filter_detp()`.
- Switched RStudio GUI wizard from `dialogViewer()` to `paneViewer()` to prevent RStudio's asynchronous modal-close interrupt from aborting downstream QC execution.
- Removed redundant `wateRmelon::betaqn()` wrapping in `normalize_methyl(method = "dasen")`, switched default `norm_method` to self-contained `"funnorm"`, added clear `RPMM` guidance for `"noob_bmiq"`, and guarded `minfi::getSex()` for tiny (`N <= 2`) datasets.
