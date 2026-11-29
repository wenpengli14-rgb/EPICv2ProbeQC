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
  cpgs_hit <- sub("_[A-Z]{2}[0-9]{2}$", "", v_eas$v2_id)
  expect_true("cg03490784" %in% cpgs_hit)
  expect_true("cg11480267" %in% cpgs_hit)
  expect_true("cg25952596" %in% cpgs_hit)
  expect_true(any(v_eas$is_indel))
})

test_that("Bisulfite-neutral toggle rescues ~30% of SNV probes", {
  v_mis <- get_epicv2_variants(ancestry = "ALL", maf = 0.01, max_dist = 50L, drop_bs_neutral = FALSE)
  v_all <- get_epicv2_variants(ancestry = "ALL", maf = 0.01, max_dist = 50L, drop_bs_neutral = TRUE)
  expect_lt(nrow(v_mis), nrow(v_all))
  expect_gt(sum(v_all$bs_neutral), 50000L)
})

test_that("filter_epicv2 works on character vectors, matrices, and prefixes", {
  coords <- get_epicv2_coords()
  sample_ids <- head(coords$v2_id, 500L)
  mat <- matrix(runif(500L * 4L), nrow = 500L, ncol = 4L,
                dimnames = list(sample_ids, paste0("S", 1:4)))
  res_mat <- filter_epicv2(mat, preset = "full_50bp", ancestry = "EAS", verbose = FALSE)
  expect_true(is.matrix(res_mat))
  expect_lte(nrow(res_mat), nrow(mat))

  res_vec <- filter_epicv2(sample_ids, preset = "zhou_5bp", ancestry = "EUR", verbose = FALSE)
  expect_true(is.character(res_vec))
  expect_lte(length(res_vec), length(sample_ids))
})

test_that("collapse_epicv2_replicates returns unique CpG prefixes", {
  coords <- get_epicv2_coords()
  dups <- coords$cpg[duplicated(coords$cpg)][1:20]
  sub_ids <- coords$v2_id[coords$cpg %in% dups]
  mat <- matrix(runif(length(sub_ids) * 3L), nrow = length(sub_ids), ncol = 3L,
                dimnames = list(sub_ids, paste0("S", 1:3)))
  col_m <- collapse_epicv2_replicates(mat, method = "mean", filter_first = TRUE,
                                      preset = "full_50bp", ancestry = "EAS", verbose = FALSE)
  expect_true(is.matrix(col_m))
  expect_false(any(duplicated(rownames(col_m))))
  expect_false(any(grepl("_[A-Z]{2}[0-9]{2}$", rownames(col_m))))
})
