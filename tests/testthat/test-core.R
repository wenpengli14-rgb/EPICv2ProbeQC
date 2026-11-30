test_that("GRCh38 coordinates load and resolve EPICv2anno vs minfi strand mismatch", {
  coords <- get_epicv2_coords()
  expect_true(is.data.frame(coords))
  expect_gt(nrow(coords), 900000L)
  expect_gt(mean(coords$strand_flipped), 0.95)
  expect_gt(mean(coords$align_score >= 48L), 0.98)
})

test_that("Known probe-body SNVs and INDELs are accurately captured in EAS", {
  v_eas <- get_epicv2_variants(ancestry = "EAS", maf = 0.01, max_dist = 50L,
                               include_indel = TRUE, drop_bs_neutral = FALSE)
  # ZNF331 cg03490784 (-17bp C/G mismatch) and 14q32 cg25952596 (+21bp INDEL)
  cpgs_hit <- sub("_[A-Z]{2}[0-9]+$", "", v_eas$v2_id)
  expect_true("cg03490784" %in% cpgs_hit)
  expect_true("cg11480267" %in% cpgs_hit)
  expect_true("cg25952596" %in% cpgs_hit)
  expect_true(any(v_eas$is_indel))
})

test_that("Bisulfite-neutral toggle rescues ~30% of SNV probes and NEVER rescues target CpG or SBE SNPs", {
  coords <- get_epicv2_coords()
  v_mis <- get_epicv2_variants(ancestry = "ALL", maf = 0.01, max_dist = 50L, drop_bs_neutral = FALSE)
  v_all <- get_epicv2_variants(ancestry = "ALL", maf = 0.01, max_dist = 50L, drop_bs_neutral = TRUE)
  expect_lt(nrow(v_mis), nrow(v_all))
  expect_gt(sum(v_all$bs_neutral), 50000L)
  # SBE (dist=0) and target CpG dinucleotide [pos_hg38, pos_hg38+1] must NEVER be marked bs_neutral!
  m <- match(v_all$v2_id, coords$v2_id)
  on_cpg <- (v_all$var_pos == coords$pos_hg38[m]) | (v_all$var_pos == coords$pos_hg38[m] + 1L)
  expect_equal(sum(v_all$dist_3prime == 0L & v_all$bs_neutral), 0L)
  expect_equal(sum(on_cpg & v_all$bs_neutral), 0L)
})

test_that("filter_epicv2 works on character vectors, matrices, prefixes, empty inputs, and 3-digit suffixes", {
  coords <- get_epicv2_coords()
  sample_ids <- c(head(coords$v2_id, 500L), "cg06373096_TC110")
  mat <- matrix(runif(length(sample_ids) * 4L), nrow = length(sample_ids), ncol = 4L,
                dimnames = list(sample_ids, paste0("S", 1:4)))
  res_mat <- filter_epicv2(mat, preset = "full_50bp", ancestry = "EAS", verbose = FALSE)
  expect_true(is.matrix(res_mat))
  expect_lte(nrow(res_mat), nrow(mat))

  res_vec <- filter_epicv2(sample_ids, preset = "zhou_5bp", ancestry = "EUR", verbose = FALSE)
  expect_true(is.character(res_vec))
  expect_lte(length(res_vec), length(sample_ids))

  # Empty input should return empty without crashing
  expect_equal(length(filter_epicv2(character(0), verbose = FALSE)), 0L)

  # Mixed format test: >250 prefix IDs followed by contaminated v2_id (and vice versa)
  # Ensures no head(200) heuristic ever misclassifies later rows!
  pref_pad <- paste0("cg_fake_", seq_len(250L))
  mixed_ids <- c(pref_pad, "cg03490784_TC11", "cg11480267")
  res_mix <- filter_epicv2(mixed_ids, preset = "full_50bp", ancestry = "EAS", verbose = FALSE)
  expect_false("cg03490784_TC11" %in% res_mix)
  expect_false("cg11480267" %in% res_mix)
  expect_equal(length(res_mix), 250L)
})

test_that("collapse_epicv2_replicates returns unique CpG prefixes including 3-digit suffixes and 1-col matrices", {
  coords <- get_epicv2_coords()
  dups <- coords$cpg[duplicated(coords$cpg)][1:20]
  sub_ids <- unique(c(coords$v2_id[coords$cpg %in% dups], "cg06373096_TC110"))
  mat <- matrix(runif(length(sub_ids) * 3L), nrow = length(sub_ids), ncol = 3L,
                dimnames = list(sub_ids, paste0("S", 1:3)))
  col_m <- collapse_epicv2_replicates(mat, method = "mean", filter_first = TRUE,
                                      preset = "full_50bp", ancestry = "EAS", verbose = FALSE)
  expect_true(is.matrix(col_m))
  expect_false(any(duplicated(rownames(col_m))))
  expect_false(any(grepl("_[A-Z]{2}[0-9]+$", rownames(col_m))))

  # 1-column matrix with method = "first" must preserve column name and matrix class
  m1 <- mat[, 1, drop = FALSE]
  col_1 <- collapse_epicv2_replicates(m1, method = "first", filter_first = FALSE, verbose = FALSE)
  expect_true(is.matrix(col_1))
  expect_equal(colnames(col_1), "S1")

  # All-NA replicates under method = "mean" must return NA (never NaN)
  m_na <- matrix(NA_real_, nrow = nrow(mat), ncol = 2L, dimnames = list(rownames(mat), c("S1", "S2")))
  col_na <- collapse_epicv2_replicates(m_na, method = "mean", filter_first = FALSE, verbose = FALSE)
  expect_false(any(is.nan(col_na)))
})

test_that("Input validation and maf=0 edge cases behave cleanly", {
  expect_error(get_epicv2_variants(maf = NA_real_), "maf")
  expect_error(get_epicv2_variants(max_dist = c(5, 10)), "max_dist")
  expect_error(get_epicv2_variants(include_indel = NA), "include_indel")
  expect_warning(v0 <- get_epicv2_variants(ancestry = "EAS", maf = 0), "0.01")
  expect_true(all(v0$maf > 0))
})

test_that("Full chrX and chrY sex-chromosome variants (including v2-novel and INDELs) are bundled", {
  coords <- get_epicv2_coords()
  v_any <- get_epicv2_variants(ancestry = "ANY", maf = 0.01, max_dist = 50L, drop_bs_neutral = TRUE)
  vx <- v_any[v_any$chr == "chrX", ]
  vy <- v_any[v_any$chr == "chrY", ]
  expect_gt(nrow(vx), 5000L)
  expect_gt(sum(vx$is_indel), 500L)
  expect_gt(nrow(vy), 30L)
  # Ensure EPIC v2-novel chrX probes are covered!
  novel_x <- coords$v2_id[coords$chr == "chrX" & !coords$v1_shared_identical]
  expect_gt(sum(unique(vx$v2_id) %in% novel_x), 1500L)
})
