#!/usr/bin/env Rscript
# EPICv2ProbeQC data-raw Step 00:
# 100% PUBLIC, SELF-CONTAINED input preparation (zero private/cohort data required!).
# Exports EPIC v1 & v2 probe annotations from public Bioconductor packages and downloads
# UCSC hg38.fa.gz, 1000 Genomes GRCh38 SNV+INDEL sites VCF, and Zhou Lab EPICv2.hg38.mask.tsv.gz
# into data-raw/cache/.

suppressPackageStartupMessages({
  library(S4Vectors)
  library(IlluminaHumanMethylationEPICanno.ilm10b4.hg19)
  library(IlluminaHumanMethylationEPICv2anno.20a1.hg38)
})

cache_dir <- file.path("data-raw", "cache")
dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)

# 1. Export public Bioconductor EPIC v1 annotation (used only for cross-check & multiallelic rsIDs)
e1 <- new.env()
data(Locations, Manifest, SNPs.147CommonSingle, package = "IlluminaHumanMethylationEPICanno.ilm10b4.hg19", envir = e1)
rn1 <- rownames(e1$Locations)
m1_man <- match(rn1, rownames(e1$Manifest))
m1_snp <- match(rn1, rownames(e1$SNPs.147CommonSingle))
df1 <- data.frame(
  cpg = rn1,
  v1_chr = as.character(e1$Locations$chr),
  v1_pos = as.integer(e1$Locations$pos),
  v1_strand = as.character(e1$Locations$strand),
  v1_type = as.character(e1$Manifest$Type[m1_man]),
  v1_ProbeSeqA = as.character(e1$Manifest$ProbeSeqA[m1_man]),
  v1_Probe_rs = as.character(e1$SNPs.147CommonSingle$Probe_rs[m1_snp]),
  v1_Probe_maf = as.numeric(e1$SNPs.147CommonSingle$Probe_maf[m1_snp]),
  v1_CpG_rs = as.character(e1$SNPs.147CommonSingle$CpG_rs[m1_snp]),
  v1_CpG_maf = as.numeric(e1$SNPs.147CommonSingle$CpG_maf[m1_snp]),
  v1_SBE_rs = as.character(e1$SNPs.147CommonSingle$SBE_rs[m1_snp]),
  v1_SBE_maf = as.numeric(e1$SNPs.147CommonSingle$SBE_maf[m1_snp]),
  stringsAsFactors = FALSE
)
gz1 <- gzfile(file.path(cache_dir, "epic_v1_anno_snps.tsv.gz"), "wt")
write.table(df1, gz1, sep = "\t", quote = FALSE, row.names = FALSE)
close(gz1)
cat(sprintf("Exported %d EPIC v1 probes from Bioconductor.\n", nrow(df1)))

# 2. Export public Bioconductor EPIC v2 annotation (all 930,075 primary GRCh38 probes)
e2 <- new.env()
data(Locations, Manifest, SNPs.151CommonSingle, Other, package = "IlluminaHumanMethylationEPICv2anno.20a1.hg38", envir = e2)
rn2 <- rownames(e2$Locations)
m2_man <- match(rn2, rownames(e2$Manifest))
m2_snp <- match(rn2, rownames(e2$SNPs.151CommonSingle))
m2_oth <- match(rn2, rownames(e2$Other))
df2 <- data.frame(
  v2_id = rn2,
  cpg = sub("_[A-Z]{2}[0-9]{2}$", "", rn2),
  v2_chr = as.character(e2$Locations$chr),
  v2_pos = as.integer(e2$Locations$pos),
  v2_strand = as.character(e2$Locations$strand),
  v2_type = as.character(e2$Manifest$Type[m2_man]),
  v2_ProbeSeqA = as.character(e2$Manifest$ProbeSeqA[m2_man]),
  v2_Probe_rs = as.character(e2$SNPs.151CommonSingle$Probe_rs[m2_snp]),
  v2_Probe_maf = as.numeric(e2$SNPs.151CommonSingle$Probe_maf[m2_snp]),
  v2_CpG_rs = as.character(e2$SNPs.151CommonSingle$CpG_rs[m2_snp]),
  v2_CpG_maf = as.numeric(e2$SNPs.151CommonSingle$CpG_maf[m2_snp]),
  v2_SBE_rs = as.character(e2$SNPs.151CommonSingle$SBE_rs[m2_snp]),
  v2_SBE_maf = as.numeric(e2$SNPs.151CommonSingle$SBE_maf[m2_snp]),
  v2_gene = as.character(e2$Other$UCSC_RefGene_Name[m2_oth]),
  stringsAsFactors = FALSE
)
gz2 <- gzfile(file.path(cache_dir, "epic_v2_anno_snps.tsv.gz"), "wt")
write.table(df2, gz2, sep = "\t", quote = FALSE, row.names = FALSE)
close(gz2)
cat(sprintf("Exported %d EPIC v2 probes from Bioconductor.\n", nrow(df2)))

# 3. Download public reference files if not already cached
downloads <- list(
  "hg38.fa.gz" = "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz",
  "1kg_grch38_sites.vcf.gz" = "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000_genomes_project/release/20190312_biallelic_SNV_and_INDEL/ALL.wgs.shapeit2_integrated_snvindels_v2a.GRCh38.27022019.sites.vcf.gz",
  "EPICv2.hg38.mask.tsv.gz" = "https://github.com/zhou-lab/InfiniumAnnotationV1/raw/main/Anno/EPICv2/EPICv2.hg38.mask.tsv.gz"
)
options(timeout = 1800)
for (fn in names(downloads)) {
  dest <- file.path(cache_dir, fn)
  if (!file.exists(dest)) {
    cat(sprintf("Downloading %s...\n", fn))
    utils::download.file(downloads[[fn]], dest, mode = "wb")
  } else {
    cat(sprintf("Already cached: %s\n", dest))
  }
}
cat("Step 00 complete! All public inputs are ready in data-raw/cache/.\n")
