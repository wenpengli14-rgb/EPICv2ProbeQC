#!/usr/bin/env Rscript
# EPICv2ProbeQC v1.0.0 data-raw Step 03:
# Package unified 3-platform (450K, EPIC v1, EPIC v2) GRCh38 coordinates,
# Zhou Lab cross-hybridization & titration masks, and multi-ancestry SNV/INDEL
# catalog into compact xz-compressed RDS files inside inst/extdata/.

suppressPackageStartupMessages(library(data.table))

args <- commandArgs(trailingOnly = FALSE)
f_arg <- sub("^--file=", "", args[grepl("^--file=", args)])
script_dir <- if (length(f_arg) > 0L) normalizePath(dirname(f_arg[1]), mustWork = TRUE) else getwd()
pkg_dir    <- normalizePath(file.path(script_dir, ".."), mustWork = TRUE)
cache_dir  <- file.path(script_dir, "cache")
extd       <- file.path(pkg_dir, "inst", "extdata")
dir.create(extd, recursive = TRUE, showWarnings = FALSE)

t0 <- proc.time()[3]
cat("1. Reading unified 3-platform GRCh38 aligned coordinates...\n")
uc <- fread(file.path(cache_dir, "all3_unique_aligned_hg38.tsv.gz"))
uc <- as.data.frame(uc, stringsAsFactors = FALSE)
uc$seq_id           <- as.integer(uc$seq_id)
uc$chr              <- factor(uc$chr)
uc$pos_hg38         <- as.integer(uc$pos_hg38)
uc$type             <- factor(uc$type)
uc$true_strand_hg38 <- factor(uc$true_strand_hg38)
uc$bs_conv_strand   <- factor(uc$bs_conv_strand)
uc$probe_start      <- as.integer(uc$probe_start)
uc$probe_end        <- as.integer(uc$probe_end)
uc$sbe_pos          <- as.integer(uc$sbe_pos)
uc$align_score      <- as.integer(uc$align_score)
uc$alt_side_score   <- as.integer(uc$alt_side_score)

cat("2. Reading 3-platform map & integrating Zhou Lab masks (450K, EPIC v1, EPIC v2)...\n")
pmap <- fread(file.path(cache_dir, "all3_probe_platform_map.tsv.gz"))

parse_zhou_mask <- function(path) {
  z <- fread(path)
  list(
    nonuniq   = unique(z[grepl("M_nonuniq|M_mapping", maskUniq), Probe_ID]),
    m_general = unique(z[M_general == TRUE | M_general == "TRUE", Probe_ID]),
    titration = unique(z[grepl("M_uncorr_titration", maskUniq), Probe_ID])
  )
}

z450 <- parse_zhou_mask(file.path(cache_dir, "HM450.hg38.mask.tsv.gz"))
zv1  <- parse_zhou_mask(file.path(cache_dir, "EPIC.hg38.mask.tsv.gz"))
zv2  <- parse_zhou_mask(file.path(cache_dir, "EPICv2.hg38.mask.tsv.gz"))

pmap[, zhou_nonuniq   := FALSE]
pmap[, zhou_m_general := FALSE]
pmap[, zhou_titration := FALSE]

pmap[platform == "450K",   `:=`(zhou_nonuniq = probe_id %in% z450$nonuniq, zhou_m_general = probe_id %in% z450$m_general)]
pmap[platform == "EPICv1", `:=`(zhou_nonuniq = probe_id %in% zv1$nonuniq,  zhou_m_general = probe_id %in% zv1$m_general)]
pmap[platform == "EPICv2", `:=`(zhou_nonuniq = probe_id %in% zv2$nonuniq,  zhou_m_general = probe_id %in% zv2$m_general,
                                zhou_titration = probe_id %in% zv2$titration)]

cat("   Platform static mask counts:\n")
print(pmap[, .(
  n_probes = .N,
  strand_flipped = sum(strand_flipped == 1L),
  zhou_nonuniq = sum(zhou_nonuniq),
  zhou_m_general = sum(zhou_m_general),
  zhou_titration = sum(zhou_titration),
  is_sex = sum(is_sex == 1L),
  non_cpg = sum(probe_class != "cg")
), by = platform])

pmap_df <- as.data.frame(pmap, stringsAsFactors = FALSE)
pmap_df$platform       <- factor(pmap_df$platform, levels = c("450K", "EPICv1", "EPICv2"))
pmap_df$seq_id         <- as.integer(pmap_df$seq_id)
pmap_df$orig_strand    <- factor(pmap_df$orig_strand)
pmap_df$strand_flipped <- as.logical(pmap_df$strand_flipped)
pmap_df$probe_class    <- factor(pmap_df$probe_class)
pmap_df$is_sex         <- as.logical(pmap_df$is_sex)
pmap_df$zhou_nonuniq   <- as.logical(pmap_df$zhou_nonuniq)
pmap_df$zhou_m_general <- as.logical(pmap_df$zhou_m_general)
pmap_df$zhou_titration <- as.logical(pmap_df$zhou_titration)

cat("3. Reading multi-ancestry SNV/INDEL variant table...\n")
f_v41  <- file.path(cache_dir, "all3_gnomad_v41_variants.tsv.gz")
f_boot <- file.path(cache_dir, "all3_bootstrap_variants.tsv.gz")
if (file.exists(f_v41)) {
  cat("   Using FULL 24-chr gnomAD v4.1 WGS variant table!\n")
  v <- fread(f_v41)
  var_source <- "gnomAD_v4.1_WGS_24chr"
} else if (file.exists(f_boot)) {
  cat("   Using offline 3-platform bootstrap variant table (swap in full gnomAD v4.1 via 02_extract_gnomad_v41_all3.py).\n")
  v <- fread(f_boot)
  var_source <- "bootstrap_1000G_plus_gnomAD_chrXY"
} else {
  stop("No variant table found in data-raw/cache/. Run Step 02 first.")
}

# Deduplicate & enforce ironclad target-CpG / SBE / INDEL bs_neutral = FALSE rule
v <- unique(v, by = c("seq_id", "var_pos", "ref", "alt"))
m_c <- match(v$seq_id, uc$seq_id)
on_cpg <- (v$var_pos == uc$pos_hg38[m_c]) | (v$var_pos == uc$pos_hg38[m_c] + 1L)
v[, is_indel := as.logical(is_indel)]
v[, bs_neutral := as.logical(bs_neutral)]
v[on_cpg | dist_3prime == 0L | is_indel == TRUE, bs_neutral := FALSE]

v_df <- as.data.frame(v, stringsAsFactors = FALSE)
v_df$seq_id      <- as.integer(v_df$seq_id)
v_df$chr         <- factor(v_df$chr)
v_df$var_pos     <- as.integer(v_df$var_pos)
v_df$dist_3prime <- as.integer(v_df$dist_3prime)
maf_cols <- c("maf_ALL", "maf_EAS", "maf_EUR", "maf_AFR", "maf_SAS", "maf_AMR", "maf_FIN", "maf_ASJ")
for (col in maf_cols) {
  v_df[[col]] <- as.integer(round(v_df[[col]] * 10000L))
}
attr(v_df, "variant_source") <- var_source
rownames(v_df) <- NULL

cat("4. Saving xz-compressed RDS files into inst/extdata/...\n")
f1 <- file.path(extd, "all3_unique_coords_hg38.rds")
f2 <- file.path(extd, "all3_platform_map.rds")
f3 <- file.path(extd, "all3_variants_gnomad_v41_hg38.rds")
saveRDS(uc,      f1, compress = "xz")
saveRDS(pmap_df, f2, compress = "xz")
saveRDS(v_df,    f3, compress = "xz")

cat(sprintf("Saved %s (%.2f MB, %d unique loci)\n", basename(f1), file.size(f1)/1e6, nrow(uc)))
cat(sprintf("Saved %s (%.2f MB, %d platform rows)\n", basename(f2), file.size(f2)/1e6, nrow(pmap_df)))
cat(sprintf("Saved %s (%.2f MB, %d variant rows, source=%s)\n", basename(f3), file.size(f3)/1e6, nrow(v_df), var_source))
cat(sprintf("TOTAL inst/extdata size: %.2f MB (done in %.1fs)\n", (file.size(f1)+file.size(f2)+file.size(f3))/1e6, proc.time()[3] - t0))
