#!/usr/bin/env Rscript
# EPICv2ProbeQC v1.0.0 data-raw Step 00:
# Export ALL probes from Bioconductor 450K (485,512), EPIC v1 (865,859), and EPIC v2 (930,075)
# into compact TSV.GZ files inside data-raw/cache/.

suppressPackageStartupMessages({
  library(S4Vectors)
  library(IlluminaHumanMethylation450kanno.ilmn12.hg19)
  library(IlluminaHumanMethylationEPICanno.ilm10b4.hg19)
  library(IlluminaHumanMethylationEPICv2anno.20a1.hg38)
})

args <- commandArgs(trailingOnly = FALSE)
f_arg <- sub("^--file=", "", args[grepl("^--file=", args)])
script_dir <- if (length(f_arg) > 0L) normalizePath(dirname(f_arg[1]), mustWork = TRUE) else getwd()
cache_dir <- file.path(script_dir, "cache")
dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)

export_pkg <- function(pkg, snp_obj, out_file, is_v2 = FALSE) {
  e <- new.env()
  data(list = c("Locations", "Manifest", snp_obj), package = pkg, envir = e)
  rn <- rownames(e$Locations)
  m_man <- match(rn, rownames(e$Manifest))
  m_snp <- match(rn, rownames(e[[snp_obj]]))
  snp_df <- e[[snp_obj]]
  df <- data.frame(
    probe_id   = rn,
    cpg        = if (is_v2) sub("_[A-Z]{2}[0-9]+$", "", rn) else rn,
    chr        = as.character(e$Locations$chr),
    pos        = as.integer(e$Locations$pos),
    strand     = as.character(e$Locations$strand),
    type       = as.character(e$Manifest$Type[m_man]),
    ProbeSeqA  = as.character(e$Manifest$ProbeSeqA[m_man]),
    Probe_rs   = as.character(snp_df$Probe_rs[m_snp]),
    Probe_maf  = as.numeric(snp_df$Probe_maf[m_snp]),
    CpG_rs     = as.character(snp_df$CpG_rs[m_snp]),
    CpG_maf    = as.numeric(snp_df$CpG_maf[m_snp]),
    SBE_rs     = as.character(snp_df$SBE_rs[m_snp]),
    SBE_maf    = as.numeric(snp_df$SBE_maf[m_snp]),
    stringsAsFactors = FALSE
  )
  gz <- gzfile(file.path(cache_dir, out_file), "wt")
  write.table(df, gz, sep = "\t", quote = FALSE, row.names = FALSE)
  close(gz)
  cat(sprintf("Exported %7d probes from %-44s -> %s\n", nrow(df), pkg, out_file))
}

export_pkg("IlluminaHumanMethylation450kanno.ilmn12.hg19",  "SNPs.137CommonSingle", "hm450_anno.tsv.gz",  is_v2 = FALSE)
export_pkg("IlluminaHumanMethylationEPICanno.ilm10b4.hg19", "SNPs.147CommonSingle", "epicv1_anno.tsv.gz", is_v2 = FALSE)
export_pkg("IlluminaHumanMethylationEPICv2anno.20a1.hg38",  "SNPs.151CommonSingle", "epicv2_anno.tsv.gz", is_v2 = TRUE)
cat("Step 00 local Bioconductor export complete!\n")
