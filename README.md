# EPICv2ProbeQC (v1.0.5)

[![R-CMD-check](https://github.com/wenpengli14-rgb/EPICv2ProbeQC/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/wenpengli14-rgb/EPICv2ProbeQC/actions/workflows/R-CMD-check.yaml)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24678413.svg)](https://doi.org/10.5281/zenodo.24678413)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

**Sequence-Verified GRCh38 Probe QC & Customizable Preprocessing Pipeline for Illumina Infinium 450K, EPIC v1 (850K), and EPIC v2 (935K)**

## Highlights

1. **Unified 3-Platform Support (`450K` / `EPICv1` / `EPICv2`)**: Direct bisulfite-aware 50-bp GRCh38 alignment across all **1,076,250** unique probe loci (99.87% exact 50/50 match; resolves the 98.85% strand-polarity mismatch in Bioconductor's `IlluminaHumanMethylationEPICv2anno.20a1.hg38`) with automatic platform detection (`detect_platform()`).
2. **Full 24-Chromosome gnomAD v4.1.0 WGS (76,215 Genomes) Multi-Ancestry SNV + INDEL Atlas**: Bundles **699,072** PASS variant-probe records across `chr1-22`, `chrX`, and `chrY` (including **66,264 INDEL records**; `MAF >= 0.5%` across `ALL`, `EAS`, `EUR`/`NFE`, `AFR`, `SAS`, `AMR`, `FIN`, `ASJ`; exact 3'-SBE distance `0-50 bp`, default `max_dist = 5L`) with configurable bisulfite-neutral rescue (`drop_bs_neutral = FALSE` by default).
   - Recovers **1,432-2,395** (450K), **2,240-3,822** (EPIC v1), and **1,587-2,793** (EPIC v2) 0-5 bp INDEL-overlapping probes missed by Zhou Lab masks across the five major ancestries.
   - Across **6 independent public GEO cohorts (`N = 1,660`, 14 platform x ancestry strata spanning 450K, EPIC v1, and EPIC v2)**, `EPICv2ProbeQC` outperforms Zhou Lab masks on bimodal artifact capture in **14 / 14 strata** (+1.1% to +61.3%), while rescued bisulfite-neutral transitions match or fall below array background (e.g., 0/428 = 0.00% bimodal in Chinese PBMC `GSE302955`).
3. **Integrates Established Best Practices**: Bundles Zhou Lab cross-hybridization/mapping masks (`zhou_nonuniq` and `zhou_m_general`) across all 3 platforms, EPIC v2 titration flags (`zhou_titration`), variant-aware EPIC v2 duplicate replicate collapsing (`collapse_replicates()`), and selectable whole-blood cell-type deconvolution (`blood_6`, `blood_7`, `blood_12`).
4. **Transparent Custom Mode (Default) + RStudio Interactive GUI + Single-Step Filters**:
   - **Interactive RStudio GUI Wizard (Default)**: Calling `run_methyl_qc(x)` in RStudio launches a clean interactive Viewer-pane configuration UI with `[Recommended]` consensus badges, quick-fill buttons, and a live copy-pasteable reproducible R command.
   - **Single-step atomic filters**: `filter_snp_probes()` (`variant_type = "all"/"snv"/"indel"`), `filter_cross_reactive()`, `filter_titration_probes()`, `filter_sex_probes()`, `filter_non_cpg()`, `filter_detp()`, `filter_beadcount()`, `trim_outliers()`, `beta_to_m()`, `m_to_beta()`, `collapse_replicates()`.
   - **Zero-prompt batch presets**: `workflow = "ewas"` and `workflow = "mqtl"` with automatic step-by-step filtering funnel and publication-ready Methods paragraph (`write_qc_report()`).
   - **Minimal dependencies**: Hard `Imports` are Base R (`stats`, `utils`) only (`37.7 MB` installed, 86/86 unit tests passing, `R CMD check Status: OK`); `minfi`, `wateRmelon`, `EpiDISH`, `shiny`, and `miniUI` are optional `Suggests` backends invoked on demand.

## Installation

```r
# Install from GitHub
if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")
remotes::install_github("wenpengli14-rgb/EPICv2ProbeQC")
```

For raw `.idat` preprocessing, normalization, blood cell deconvolution, or the RStudio interactive GUI, install the optional Bioconductor/CRAN backends as needed:

```r
# Optional raw IDAT / cell deconvolution backends
BiocManager::install(c(
  "minfi", "wateRmelon", "EpiDISH",
  "IlluminaHumanMethylationEPICv2manifest",
  "IlluminaHumanMethylationEPICv2anno.20a1.hg38"
))
# Optional RStudio interactive GUI wizard
install.packages(c("shiny", "miniUI", "rstudioapi"))
```

## Quick Start

```r
library(EPICv2ProbeQC)

# 1. Recommended default: transparent guided custom mode (workflow = "custom")
#    In RStudio, launches an interactive configuration panel with [Recommended] defaults
#    and prints the exact reproducible command; accepts raw IDAT folders, RGChannelSet, or beta matrices.
res <- run_methyl_qc(idat_dir, ancestry = "EAS")
print(res)                                       # Step-by-step funnel + Methods paragraph
write_qc_report(res, "methylation_qc_report.md") # Export full Markdown QC report
show_custom_template()                           # View full parameter guide anytime

# 2. Granular single-step filtering (remove ONLY one probe class, zero side effects)
beta_no_indel <- filter_snp_probes(beta_mat, ancestry = "EAS", max_dist = 5L, variant_type = "indel")
beta_no_sex   <- filter_sex_probes(beta_mat)
beta_no_xr    <- filter_cross_reactive(beta_mat)
res_one       <- run_methyl_qc(beta_mat, drop_sex = TRUE)

# 3. Zero-prompt batch presets for HPC / scripted pipelines ("ewas" and "mqtl")
res_ewas <- run_methyl_qc(beta_mat, workflow = "ewas", ancestry = "EAS",
                          report_file = "ewas_qc_report.md")
res_mqtl <- run_methyl_qc(beta_mat, workflow = "mqtl", ancestry = "EAS")

# 4. Selectable whole-blood cell deconvolution (classic 6 / native 7 / extended 12 subtypes)
cells_6  <- estimate_cell_counts(res_ewas$matrix, ref = "blood_6")
cells_12 <- estimate_cell_counts(res_ewas$matrix, ref = "blood_12")
```

## Reproducing the Bundled gnomAD v4.1 WGS Reference Tables

All 3-platform GRCh38 alignment and 24-chromosome gnomAD v4.1.0 WGS extraction scripts are archived under `data-raw/`:

```bash
python3 data-raw/02_extract_gnomad_v41_all3.py --workers 4
Rscript data-raw/03_build_pkg_data_v1.R
```

## Citation

If you use `EPICv2ProbeQC` in your research, please cite:

```r
citation("EPICv2ProbeQC")
```
