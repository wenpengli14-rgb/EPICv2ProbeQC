# EPICv2ProbeQC

[![R-CMD-check](https://github.com/wenpengli14-rgb/EPICv2ProbeQC/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/wenpengli14-rgb/EPICv2ProbeQC/actions/workflows/R-CMD-check.yaml)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24678413.svg)](https://doi.org/10.5281/zenodo.24678413)

**Sequence-Verified GRCh38 Probe Coordinates, 1000 Genomes Five-Ancestry SNV/INDEL, and Bisulfite-Aware QC for Illumina MethylationEPIC v2.0 (935K)**

## Why `EPICv2ProbeQC`?

1. **Resolves the 98.6% Strand-Polarity Mismatch in `IlluminaHumanMethylationEPICv2anno.20a1.hg38`**: Direct bisulfite-aware alignment of all ~930,000 50-bp `ProbeSeqA` oligos (including ~204,000 EPIC v2-novel probes) to GRCh38 certifies exact 1-bp `[probe_start, probe_end]`, `sbe_pos`, and `minfi`-compatible `true_strand_hg38` (`"+"` = right of CpG, `"-"` = left of CpG).
2. **1000 Genomes GRCh38 Five-Ancestry SNVs + INDELs across Full 0–50 bp**: Annotates every `MAF >= 1%` SNV and INDEL across `EAS`, `EUR`, `AFR`, `SAS`, `AMR`, and `ALL` with exact 3'-end distance (`dist_3prime = 0..50 bp`).
3. **Bisulfite-Conversion-Aware Classification (`bs_neutral`)**: Separates bisulfite-neutral transitions (`+ C/T`, `- A/G` on the bisulfite-converted strand, which become sequence-identical `T/T` after bisulfite treatment) from true thermodynamic mismatches, avoiding unnecessary loss of ~30% of SNV-overlapping probes.
4. **Drop-in Filtering & SNP-Aware Replicate Collapsing (`_TC11`/`_BC21`)**: Works directly on `minfi` objects (`MethylSet`, `RatioSet`, `GenomicRatioSet`), `SummarizedExperiment`, beta/M matrices, and character vectors; removes contaminated replicate probes *before* collapsing EPIC v2.0 duplicates to unique `cgXXXXXXXX` IDs.

## Technical Root Cause: Illumina `Strand_FR` vs `minfi` Coordinate Polarity

Illumina's EPIC v2.0 manifest (`EPIC-8v2-0_A1.csv`) replaced EPIC v1's `Strand` column (template strand) with `Strand_FR` (5'→3' genomic strand of the 50-bp probe oligo). **Illumina's `Strand_FR` and `SNPs.Illumina` columns are internally consistent with Illumina's manifest documentation** — for example, a `Strand_FR = "F"` probe runs 5'→3' on the `+` strand into the CpG and therefore physically hybridizes to the **LEFT** (`[pos-48..pos+1]` for Type I; `[pos-49..pos]` for Type II).

However, in Bioconductor's `IlluminaHumanMethylationEPICv2anno.20a1.hg38` (`scripts/createAnno.R`, lines 64 & 115), `Strand_FR` is mapped directly to `Locations$strand` without inverting polarity:

```r
Locations$strand <- ifelse(anno$Strand_FR == "F", "+", "-")
map <- minfi:::.getProbePositionsDetailed(map)
```

Because `minfi:::.getProbePositionsDetailed()` retains the 450K / EPIC v1 coordinate convention (`"+"` searches **RIGHT** `[pos..pos+50]`, `"-"` searches **LEFT** `[pos-50..pos]`), passing uninverted `Strand_FR` into `minfi` causes `SNPs.151CommonSingle` (`Probe_rs` / `SBE_rs`) and `minfi::dropLociWithSnps()` to query the **opposite 50-bp flank** on **98.6%** of probes:

- Across `726,015` EPIC v2.0 probes with 100% identical 50-bp `ProbeSeqA` to EPIC v1 (`IlluminaHumanMethylationEPICanno.ilm10b4.hg19`), `Locations$strand` is opposite on **`715,713` (`98.58%`)**.
- Among `116,413` identical-sequence probes carrying a common probe-body SNP in EPIC v1 (`SNPs.147CommonSingle$Probe_rs`), EPIC v2 `SNPs.151CommonSingle$Probe_rs` matches on only **`1,350` (`1.16%`)** — and directly contradicts Illumina's own `SNPs.Illumina$SNP_ID` table bundled inside the same package (e.g., `cg03614381_BC11`, `cg12550496_TC11`, `cg00970752_BC11`, `cg17736920_TC11`).

In `EPICv2ProbeQC`, `get_epicv2_coords()` aligns every 50-bp `ProbeSeqA` directly to GRCh38 (`99.98%` exact 50/50 match) and reports exact `[probe_start, probe_end]`, `sbe_pos`, and `minfi`-compatible `true_strand_hg38`.

## Installation

```r
# Install directly from GitHub:
devtools::install_github("wenpengli14-rgb/EPICv2ProbeQC")

# Or install locally from a cloned repository:
# devtools::install("/path/to/EPICv2ProbeQC")
```

## Quick Start

```r
library(EPICv2ProbeQC)

# 1. Inspect array-wide QC summary for East Asian (EAS) population
summarize_epicv2_qc(ancestry = "EAS", maf = 0.01)

# 2. One-line filtering of a beta matrix or minfi object
#    Preset A: standard 0-5 bp EWAS mask (updated with 1000G GRCh38 SNV + INDEL)
beta_ewas <- filter_epicv2(beta_mat, preset = "zhou_5bp", ancestry = "EAS", maf = 0.01)

#    Preset B: full 0-50 bp sequence-verified mask (retaining bisulfite-neutral SNVs by default)
beta_full <- filter_epicv2(beta_mat, preset = "full_50bp", ancestry = "EAS", maf = 0.01)

#    Custom distance cutoff (e.g., 0-35 bp)
beta_cust <- filter_epicv2(beta_mat, preset = "custom", max_dist = 35L, ancestry = "EUR", maf = 0.01)

# 3. SNP-aware collapsing of EPIC v2.0 replicate probes (_TC11/_BC21 -> cgXXXXXXXX)
beta_unique <- collapse_epicv2_replicates(beta_mat, method = "mean",
                                          preset = "full_50bp", ancestry = "EAS", maf = 0.01)
```

## Reproducing Bundled Data

All bundled annotation files in `inst/extdata/` are built exclusively from public references (Bioconductor `IlluminaHumanMethylationEPICv2anno.20a1.hg38`, UCSC `hg38.fa.gz`, 1000 Genomes GRCh38 autosomal `chr1–22` SNV+INDEL sites VCF, gnomAD genome GRCh38 `chrX`/`chrY` and multiallelic SNV+INDELs via `myvariant.info`, and Zhou Lab `EPICv2.hg38.mask.tsv.gz`) using the scripts in `data-raw/` (`00` → `01` → `02` → `02b` → `02c` → `03`). Note: the bundled variant table covers `chr1–22`, `chrX`, and `chrY`, storing all variants with `MAF >= 0.01` in at least one super-population (`ALL/EAS/EUR/AFR/SAS/AMR`).

## References

1. Aryee MJ, Jaffe AE, Corrada-Bravo H, et al. Minfi: a flexible and comprehensive Bioconductor package for the analysis of Infinium DNA methylation microarrays. *Bioinformatics*. 2014;30(10):1363–1369.
2. Zhou W, Laird PW, Shen H. Comprehensive characterization, annotation and innovative use of Infinium DNA methylation BeadChip probes. *Nucleic Acids Research*. 2017;45(4):e22.
3. Planterose Jiménez B, Kayser M, Vidaki A. Revisiting genetic artifacts on DNA methylation microarrays exposes novel biological implications. *Genome Biology*. 2021;22:274.
4. Noguera-Castells A, García-Prieto CA, Álvarez-Errico D, Esteller M. Validation of the new EPIC DNA methylation microarray (900K EPIC v2) for high-throughput profiling of the human DNA methylome. *Epigenetics*. 2023;18(1):2185742.
5. Peters TJ, Meyer B, Ryan L, et al. Characterisation and reproducibility of the HumanMethylationEPIC v2.0 BeadChip for DNA methylation profiling. *BMC Genomics*. 2024;25:251.
