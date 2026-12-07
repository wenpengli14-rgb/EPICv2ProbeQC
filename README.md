# EPICv2ProbeQC

[![R-CMD-check](https://github.com/wenpengli14-rgb/EPICv2ProbeQC/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/wenpengli14-rgb/EPICv2ProbeQC/actions/workflows/R-CMD-check.yaml)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24944031.svg)](https://doi.org/10.5281/zenodo.24944031)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

## Overview

`EPICv2ProbeQC` provides sequence-verified GRCh38 probe quality control and
customizable preprocessing workflows for **Illumina Infinium HumanMethylation450K**,
**MethylationEPIC v1.0 (850K)**, and **MethylationEPIC v2.0 (935K)** BeadChips.

The package combines direct 50-bp bisulfite-aware GRCh38 alignment across all
1,076,250 unique Illumina probe loci with a bundled **gnomAD v4.1.0 whole-genome
sequencing (76,215 WGS; `chr1-22`, `chrX`, `chrY`)** multi-ancestry SNV and INDEL
annotation catalog, integrated cross-hybridization and titration masks (Zhou et al.,
2017, 2024), variant-aware EPIC v2 duplicate replicate collapsing, and modular
preprocessing utilities spanning raw `.idat` files through analysis-ready matrices.

Core functionality requires only Base R (`stats`, `utils`); Bioconductor and GUI
backends (`minfi`, `wateRmelon`, `EpiDISH`, `shiny`, `miniUI`) are optional
`Suggests` loaded on demand.

## Key Features

- **Multi-Platform GRCh38 Reference**: Automatic platform detection (`detect_platform()`)
  and sequence-verified 3' single-base extension (SBE) coordinates across 450K,
  EPIC v1, and EPIC v2, resolving strand-orientation discrepancies on EPIC v2.
- **gnomAD v4.1.0 WGS Multi-Ancestry Variant Catalog**: 699,072 PASS variant-probe
  records (`MAF >= 0.005`, 0-50 bp from the 3' SBE site; default 0-5 bp) covering
  SNVs and INDELs across `ALL`, `EAS`, `EUR`/`NFE`, `AFR`, `SAS`, `AMR`, `FIN`,
  and `ASJ`, with configurable bisulfite-neutral transition handling (`drop_bs_neutral`).
- **Modular Single-Step Filters**: Dedicated atomic functions for genetic variants
  (`filter_snp_probes()`), cross-reactive probes (`filter_cross_reactive()`),
  EPIC v2 titration flags (`filter_titration_probes()`), sex chromosomes
  (`filter_sex_probes()`), non-CpG controls (`filter_non_cpg()`), detection
  P-values (`filter_detp()`), bead counts (`filter_beadcount()`), outlier
  handling (`trim_outliers()`), and replicate collapsing (`collapse_replicates()`).
- **Transparent Custom Pipeline & Interactive RStudio Setup**: `run_methyl_qc()`
  defaults to `workflow = "custom"` (launching an interactive RStudio Viewer
  panel with recommended defaults and auto-generated reproducible commands),
  alongside non-interactive presets (`"ewas"`, `"mqtl"`), automated Markdown QC
  reports (`write_qc_report()`), and whole-blood cell-type deconvolution
  (`estimate_cell_counts()`, supporting `blood_6`, `blood_7`, and `blood_12`).

## Installation

```r
if (!requireNamespace("remotes", quietly = TRUE)) {
  install.packages("remotes")
}
remotes::install_github("wenpengli14-rgb/EPICv2ProbeQC")
```

Optional backends for raw `.idat` preprocessing, cell-type deconvolution, or the
RStudio interactive configuration panel can be installed as needed:

```r
# Optional Bioconductor backends (raw IDATs, normalization, cell deconvolution)
BiocManager::install(c(
  "minfi", "wateRmelon", "EpiDISH",
  "IlluminaHumanMethylationEPICv2manifest",
  "IlluminaHumanMethylationEPICv2anno.20a1.hg38"
))

# Optional interactive RStudio setup panel
install.packages(c("shiny", "miniUI", "rstudioapi"))
```

## Quick Start

### 1. Interactive Custom QC (Default)

```r
library(EPICv2ProbeQC)

# Accepts an IDAT directory path, RGChannelSet, SummarizedExperiment, or beta matrix.
# In RStudio, launches an interactive configuration panel with recommended defaults
# and prints the exact reproducible command upon submission.
res <- run_methyl_qc(idat_dir, ancestry = "EAS")

print(res)                                       # Filtering funnel and Methods summary
write_qc_report(res, "methylation_qc_report.md") # Export Markdown QC report
show_custom_template()                           # View full parameter reference
```

### 2. Modular Single-Step Filtering

```r
# Remove only a specific artifact class without altering other probes
beta_no_indel <- filter_snp_probes(beta_mat, ancestry = "EAS",
                                   max_dist = 5L, variant_type = "indel")
beta_no_sex   <- filter_sex_probes(beta_mat)
beta_no_xr    <- filter_cross_reactive(beta_mat)

# Variant-aware collapsing of EPIC v2 replicate probes (_TC11 / _BC21)
beta_unique <- collapse_replicates(beta_mat, method = "mean",
                                   filter_first = TRUE, ancestry = "EAS")
```

### 3. Scripted Batch Presets & Cell Deconvolution

```r
# Non-interactive presets for HPC / batch scripts
res_ewas <- run_methyl_qc(beta_mat, workflow = "ewas", ancestry = "EAS",
                          report_file = "ewas_qc_report.md")
res_mqtl <- run_methyl_qc(beta_mat, workflow = "mqtl", ancestry = "EAS")

# Whole-blood cell-type estimation (classic 6, native EpiDISH 7, or extended 12 subtypes)
cells_6  <- estimate_cell_counts(res_ewas$matrix, ref = "blood_6")
cells_12 <- estimate_cell_counts(res_ewas$matrix, ref = "blood_12")
```

### 4. Querying Probe Coordinates and gnomAD v4.1 Variants

```r
# Array-wide QC summary
summarize_probe_qc("EPICv2", ancestry = "EAS", maf = 0.01, max_dist = 5L)

# Inspect 0-5 bp EAS variants (SNVs and INDELs)
vars_eas <- get_probe_variants("EPICv2", ancestry = "EAS", maf = 0.01, max_dist = 5L)
head(vars_eas)
```

## Function Reference

| Category | Functions |
| :--- | :--- |
| **Annotation & Queries** | `detect_platform()`, `get_probe_coords()`, `get_probe_variants()`, `get_probe_mask()`, `summarize_probe_qc()` |
| **Single-Step Probe Filters** | `filter_snp_probes()`, `filter_cross_reactive()`, `filter_titration_probes()`, `filter_sex_probes()`, `filter_non_cpg()`, `filter_probes()`, `collapse_replicates()` |
| **Raw IDAT & Signal QC** | `read_idats()`, `qc_samples()`, `normalize_methyl()`, `filter_detp()`, `filter_beadcount()` |
| **Matrix & Covariates** | `beta_to_m()`, `m_to_beta()`, `trim_outliers()`, `estimate_cell_counts()` |
| **End-to-End Workflows** | `run_methyl_qc()`, `show_custom_template()`, `write_qc_report()` |
| **v0.2 Compatibility Wrappers** | `get_epicv2_coords()`, `get_epicv2_variants()`, `get_epicv2_mask()`, `filter_epicv2()`, `collapse_epicv2_replicates()`, `summarize_epicv2_qc()` |

## Reference Data & Reproducibility

Scripts to rebuild the bundled GRCh38 alignment and 24-chromosome gnomAD v4.1.0
WGS tables from public releases are provided under `data-raw/`:

```bash
bash data-raw/00b_download_refs.sh
Rscript data-raw/00_export_3platforms.R
python3 data-raw/01_align_3platforms_to_hg38.py
python3 data-raw/02_extract_gnomad_v41_all3.py --workers 4
Rscript data-raw/03_build_pkg_data_v1.R
```

## Citation

```r
citation("EPICv2ProbeQC")
```

## References

- Aryee MJ, Jaffe AE, Corrada-Bravo H, et al. (2014). Minfi: a flexible and comprehensive Bioconductor package for the analysis of Infinium DNA methylation microarrays. *Bioinformatics*, 30(10):1363-1369.
- Chen S, Francioli LC, Goodrich JK, et al. (2024). A genomic mutational constraint map using variation in 76,156 human genomes. *Nature*, 625:92-100.
- Salas LA, Zhang Z, Koestler DC, et al. (2022). Enhanced cell deconvolution of peripheral blood using DNA methylation for high-resolution immune profiling. *Nature Communications*, 13:761.
- Teschendorff AE, Breeze CE, Zheng SC, Beck S (2017). A comparison of reference-based algorithms for correcting cell-type heterogeneity in Epigenome-Wide Association Studies. *BMC Bioinformatics*, 18:105.
- Zhou W, Laird PW, Shen H (2017). Comprehensive characterization, annotation and innovative use of Infinium DNA methylation BeadChip probes. *Nucleic Acids Research*, 45(4):e22.
