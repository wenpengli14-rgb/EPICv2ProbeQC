#!/usr/bin/env Rscript
# EPICv2ProbeQC data-raw Step 03:
# Package the sequence-verified GRCh38 coordinates + 1000G 5-ancestry SNV/INDEL annotations + Zhou M_general cross-hyb flags
# into compact xz-compressed RDS files inside inst/extdata/ for instant loading in R!

# Run from the EPICv2ProbeQC package root directory
cache_dir <- file.path("data-raw", "cache")
extd <- file.path("inst", "extdata")
dir.create(extd, recursive = TRUE, showWarnings = FALSE)

cat("Reading aligned 930K GRCh38 probe coordinates...\n")
coords <- read.delim(gzfile(file.path(cache_dir, "epicv2_930k_aligned_hg38.tsv.gz")),
                     stringsAsFactors = FALSE)

# Merge Zhou Lab M_general (non-unique / cross-hybridizing / mapping artifacts)
cat("Merging Zhou Lab M_general non-unique/cross-hybridization mask...\n")
zh <- read.delim(gzfile(file.path(cache_dir, "EPICv2.hg38.mask.tsv.gz")), stringsAsFactors = FALSE)
mgen_ids <- unique(zh$Probe_ID[zh$M_general == TRUE | zh$M_general == "TRUE"])
coords$zhou_nonuniq <- coords$v2_id %in% mgen_ids

# Convert low-cardinality strings to compact factors/logicals/integers to minimize RDS size
coords$chr              <- factor(coords$chr)
coords$type             <- factor(coords$type)
coords$v2_strand_orig   <- factor(coords$v2_strand_orig)
coords$true_strand_hg38 <- factor(coords$true_strand_hg38)
coords$bs_conv_strand   <- factor(coords$bs_conv_strand)
coords$strand_flipped   <- as.logical(coords$strand_flipped)
coords$v1_shared_identical <- as.logical(coords$v1_shared_identical)

cat("Reading 1000G GRCh38 5-ancestry SNV/INDEL probe-variant table...\n")
vars <- read.delim(gzfile(file.path(cache_dir, "epicv2_930k_1kg_5pop_variants.tsv.gz")),
                   stringsAsFactors = FALSE)

# Merge full chrX + chrY gnomAD GRCh38 SNV/INDEL table if present (Step 02c)
f_xy <- file.path(cache_dir, "epicv2_chrXY_gnomad_5pop_variants.tsv.gz")
if (file.exists(f_xy)) {
  cat("Merging full chrX + chrY gnomAD GRCh38 SNV/INDEL probe-variant table...\n")
  xy <- read.delim(gzfile(f_xy), stringsAsFactors = FALSE)
  non_xy <- vars[!(vars$chr %in% c("chrX", "chrY")), , drop = FALSE]
  old_xy <- vars[vars$chr %in% c("chrX", "chrY"), , drop = FALSE]
  new_k <- paste(xy$v2_id, xy$var_pos, xy$ref, xy$alt, sep = "|")
  old_k <- paste(old_xy$v2_id, old_xy$var_pos, old_xy$ref, old_xy$alt, sep = "|")
  old_extra <- old_xy[!(old_k %in% new_k), , drop = FALSE]
  vars <- rbind(non_xy, xy, old_extra)
}

# Deduplicate & enforce ironclad target-CpG / SBE bs_neutral = FALSE rule
dkey <- paste(vars$v2_id, vars$var_pos, vars$ref, vars$alt, sep = "|")
vars <- vars[!duplicated(dkey), , drop = FALSE]
vars$chr        <- factor(vars$chr)
vars$is_indel   <- as.logical(vars$is_indel)
vars$bs_neutral <- as.logical(vars$bs_neutral)
vars$dist_3prime <- as.integer(vars$dist_3prime)
m_c <- match(vars$v2_id, coords$v2_id)
on_cpg <- (vars$var_pos == coords$pos_hg38[m_c]) | (vars$var_pos == coords$pos_hg38[m_c] + 1L)
vars$bs_neutral[on_cpg | vars$dist_3prime == 0L | vars$is_indel] <- FALSE
# Store MAFs as integer ten-thousandths (0..5000) -> super compressible!
for (col in c("maf_ALL","maf_EAS","maf_EUR","maf_AFR","maf_SAS","maf_AMR")) {
  vars[[col]] <- as.integer(round(vars[[col]] * 10000L))
}
rownames(vars) <- NULL

# Save compact xz-compressed RDS files
f_coords <- file.path(extd, "epicv2_coords_hg38.rds")
f_vars   <- file.path(extd, "epicv2_variants_1kg_hg38.rds")
saveRDS(coords, f_coords, compress = "xz")
saveRDS(vars,   f_vars,   compress = "xz")

cat(sprintf("Saved %s (%.2f MB, %d probes)\n", basename(f_coords), file.size(f_coords)/1e6, nrow(coords)))
cat(sprintf("Saved %s (%.2f MB, %d probe-variant rows covering %d unique probes)\n",
            basename(f_vars), file.size(f_vars)/1e6, nrow(vars), length(unique(vars$v2_id))))
