test_that("All 3 platforms load cleanly with GRCh38 coordinates and Zhou masks", {
  c450 <- get_probe_coords("450K")
  cv1  <- get_probe_coords("EPICv1")
  cv2  <- get_probe_coords("EPICv2")

  expect_gt(nrow(c450), 480000L)
  expect_gt(nrow(cv1),  860000L)
  expect_gt(nrow(cv2),  925000L)

  # EPIC v2 strand-polarity mismatch audit (~98.8%) vs 450K/v1 (<1%)
  expect_gt(mean(cv2$strand_flipped), 0.98)
  expect_lt(mean(cv1$strand_flipped), 0.01)
  expect_lt(mean(c450$strand_flipped), 0.01)

  # Separated Zhou masks: nonuniq, M_general, and EPIC v2 titration
  expect_gt(sum(cv2$zhou_nonuniq), 15000L)
  expect_gt(sum(cv2$zhou_m_general), 25000L)
  expect_gt(sum(cv2$zhou_titration), 18000L)
  expect_equal(sum(c450$zhou_titration), 0L)
  expect_gt(sum(cv1$zhou_nonuniq), 20000L)
  expect_gt(sum(c450$zhou_nonuniq), 15000L)
})

test_that("Automatic platform detection works for 450K, EPICv1, and EPICv2", {
  c450 <- get_probe_coords("450K")
  cv1  <- get_probe_coords("EPICv1")
  cv2  <- get_probe_coords("EPICv2")

  expect_equal(detect_platform(head(cv2$probe_id, 500L)), "EPICv2")
  v1_only <- setdiff(cv1$probe_id, c450$probe_id)
  expect_equal(detect_platform(c(head(c450$probe_id, 200L), head(v1_only, 200L))), "EPICv1")
  expect_equal(detect_platform(head(c450$probe_id, 500L)), "450K")
})

test_that("Default max_dist = 5L and variant_type filtering (all/snv/indel) work across platforms", {
  v_all <- get_probe_variants("EPICv2", ancestry = "EAS", maf = 0.01)
  expect_lte(max(v_all$dist_3prime), 5L)

  v_ind <- get_probe_variants("EPICv2", ancestry = "EAS", maf = 0.01, max_dist = 5L, variant_type = "indel")
  v_snv <- get_probe_variants("EPICv2", ancestry = "EAS", maf = 0.01, max_dist = 5L, variant_type = "snv")
  expect_true(all(v_ind$is_indel))
  expect_true(all(!v_snv$is_indel))
  expect_gt(nrow(v_ind), 800L)
  expect_equal(nrow(v_ind) + nrow(v_snv), nrow(v_all))

  # Cross-platform variant query works on 450K and EPICv1
  v450 <- get_probe_variants("450K", ancestry = "EUR", maf = 0.01, max_dist = 5L)
  vv1  <- get_probe_variants("EPICv1", ancestry = "AFR", maf = 0.01, max_dist = 5L)
  expect_gt(nrow(v450), 5000L)
  expect_gt(nrow(vv1), 20000L)

  # NFE aliases cleanly to EUR
  expect_equal(
    nrow(get_probe_variants("EPICv2", ancestry = "NFE", maf = 0.01, max_dist = 5L)),
    nrow(get_probe_variants("EPICv2", ancestry = "EUR", maf = 0.01, max_dist = 5L))
  )
})

test_that("Granular single-step (atomic) filters remove ONLY their target probe class", {
  cv2 <- get_probe_coords("EPICv2")
  # Construct a small deterministic test set covering every category
  sex_ids  <- head(cv2$probe_id[cv2$is_sex], 10L)
  ch_ids   <- head(cv2$probe_id[cv2$probe_class == "ch"], 5L)
  nv_ids   <- head(cv2$probe_id[cv2$probe_class == "nv"], 5L)
  titr_ids <- head(cv2$probe_id[cv2$zhou_titration & !cv2$is_sex & !cv2$zhou_nonuniq & cv2$probe_class == "cg"], 10L)
  xr_ids   <- head(cv2$probe_id[cv2$zhou_nonuniq & !cv2$is_sex & !cv2$zhou_titration & cv2$probe_class == "cg"], 10L)
  v_ind    <- get_probe_variants("EPICv2", ancestry = "EAS", maf = 0.01, max_dist = 5L, variant_type = "indel")
  ind_ids  <- head(setdiff(unique(v_ind$probe_id), c(sex_ids, ch_ids, nv_ids, titr_ids, xr_ids)), 10L)
  all_flag <- union(
    get_probe_mask("EPICv2", ancestry = "ANY", maf = 0.005, max_dist = 50L, drop_bs_neutral = TRUE,
                   drop_nonuniq = TRUE, drop_m_general = TRUE, drop_titration = TRUE, drop_sex = TRUE, drop_non_cpg = TRUE),
    c(sex_ids, ch_ids, nv_ids, titr_ids, xr_ids, ind_ids)
  )
  clean_ids <- head(setdiff(cv2$probe_id[cv2$probe_class == "cg"], all_flag), 20L)

  pool <- unique(c(clean_ids, sex_ids, ch_ids, nv_ids, "rs12345", titr_ids, xr_ids, ind_ids))

  # 1. Only sex filter
  r_sex <- filter_sex_probes(pool, platform = "EPICv2", verbose = FALSE)
  expect_false(any(sex_ids %in% r_sex))
  expect_true(all(c(clean_ids, ch_ids, nv_ids, "rs12345", titr_ids, xr_ids, ind_ids) %in% r_sex))

  # 2. Only non-CpG filter (single class 'ch' only!)
  r_ch <- filter_non_cpg(pool, drop = "ch", verbose = FALSE)
  expect_false(any(ch_ids %in% r_ch))
  expect_true(all(c(nv_ids, "rs12345", sex_ids, clean_ids) %in% r_ch))

  # 3. Only titration filter
  r_titr <- filter_titration_probes(pool, platform = "EPICv2", verbose = FALSE)
  expect_false(any(titr_ids %in% r_titr))
  expect_true(all(c(clean_ids, xr_ids, sex_ids) %in% r_titr))

  # 4. Only cross-reactive filter
  r_xr <- filter_cross_reactive(pool, platform = "EPICv2", verbose = FALSE)
  expect_false(any(xr_ids %in% r_xr))
  expect_true(all(c(clean_ids, titr_ids) %in% r_xr))

  # 5. Only INDEL filter + keep_probes whitelist protection
  r_ind <- filter_snp_probes(pool, platform = "EPICv2", ancestry = "EAS", maf = 0.01, max_dist = 5L,
                             variant_type = "indel", keep_probes = ind_ids[1L], verbose = FALSE)
  expect_true(ind_ids[1L] %in% r_ind)
  expect_false(any(ind_ids[-1L] %in% r_ind))
  expect_true(all(clean_ids %in% r_ind))
})

test_that("Signal QC (detP, beadcount) and matrix cleaning (IQR, Winsorize, INT, Beta/M) work", {
  set.seed(42)
  mat <- matrix(runif(100 * 20, 0.2, 0.8), nrow = 100, ncol = 20,
                dimnames = list(paste0("cg", sprintf("%08d", 1:100)), paste0("S", 1:20)))
  # Inject known outlier and detP/beadcount failures
  mat[1, 1] <- 0.999
  detp <- matrix(0.0001, nrow = 100, ncol = 20, dimnames = dimnames(mat))
  detp[2, 1:5] <- 0.20  # 25% failed -> probe 2 dropped
  bc <- matrix(10L, nrow = 100, ncol = 20, dimnames = dimnames(mat))
  bc[3, 1:5] <- 1L      # 25% < 3 beads -> probe 3 dropped

  m1 <- filter_detp(mat, detp, cutoff = 0.01, max_probe_miss = 0.05, verbose = FALSE)
  expect_false("cg00000002" %in% rownames(m1))
  expect_equal(nrow(m1), 99L)

  m2 <- filter_beadcount(m1, bc, min_beads = 3L, max_probe_miss = 0.05, verbose = FALSE)
  expect_false("cg00000003" %in% rownames(m2))
  expect_equal(nrow(m2), 98L)

  # Regression test: numeric-starting Illumina Sentrix IDs & data.frame(check.names=TRUE) 'X'-prefixed colnames
  sentrix_ids <- paste0("209632030053_R0", 1:6, "C01")
  m_sentrix <- mat[1:20, 1:6]
  colnames(m_sentrix) <- sentrix_ids
  bc_sentrix <- matrix(10L, nrow = 20, ncol = 6, dimnames = list(rownames(m_sentrix), sentrix_ids))
  bc_sentrix[4, 1:2] <- 1L  # 33% < 3 beads -> probe 4 dropped
  bc_mangled <- data.frame(bc_sentrix, check.names = TRUE)  # prepends 'X' to Sentrix IDs like wateRmelon::beadcount()
  expect_true(all(grepl("^X2096", colnames(bc_mangled))))

  m_ok1 <- filter_beadcount(m_sentrix, bc_sentrix, min_beads = 3L, max_probe_miss = 0.05, verbose = FALSE)
  expect_equal(ncol(m_ok1), 6L)
  expect_equal(nrow(m_ok1), 19L)
  expect_equal(colnames(m_ok1), sentrix_ids)
  expect_false("cg00000004" %in% rownames(m_ok1))

  m_ok2 <- filter_beadcount(m_sentrix, bc_mangled, min_beads = 3L, max_probe_miss = 0.05, verbose = FALSE)
  expect_equal(ncol(m_ok2), 6L)
  expect_equal(nrow(m_ok2), 19L)
  expect_equal(colnames(m_ok2), sentrix_ids)
  expect_false(any(is.na(rownames(m_ok2))))

  # Disjoint colnames must error clearly instead of silently returning 0 columns
  bc_bad <- bc_sentrix
  colnames(bc_bad) <- paste0("UNRELATED_", 1:6)
  expect_error(filter_beadcount(m_sentrix, bc_bad, verbose = FALSE), "No overlapping sample colnames")

  # Beta <-> M round-trip
  mv <- beta_to_m(mat)
  expect_equal(m_to_beta(mv), mat, tolerance = 1e-6)

  # IQR trim to NA vs Winsorize vs INT
  mat_out <- mat
  mat_out[1, ] <- c(0.99, rep(0.50, 19)) + rnorm(20, 0, 0.005)
  mat_out[1, 1] <- 0.99
  t_na   <- trim_outliers(mat_out, method = "iqr_na", k = 3, verbose = FALSE)
  t_win  <- trim_outliers(mat_out, method = "winsorize", k = 3, verbose = FALSE)
  t_int  <- trim_outliers(mat_out, method = "int", verbose = FALSE)
  expect_true(is.na(t_na[1, 1]))
  expect_false(is.na(t_win[1, 1]))
  expect_lt(t_win[1, 1], 0.99)
  expect_lt(abs(mean(t_int[2, ])), 1e-10)
})

test_that("run_methyl_qc() supports all 3 workflows (ewas, mqtl, custom) and overrides", {
  cv2 <- get_probe_coords("EPICv2")
  v_eas <- get_probe_variants("EPICv2", ancestry = "EAS", maf = 0.01, max_dist = 5L)
  snp_eas_all <- unique(v_eas$probe_id)
  snp_ids <- head(snp_eas_all, 15L)
  sex_ids <- head(cv2$probe_id[cv2$is_sex], 10L)
  titr_ids <- head(setdiff(cv2$probe_id[cv2$zhou_titration & !cv2$is_sex & !cv2$zhou_nonuniq & cv2$probe_class == "cg"], snp_eas_all), 10L)
  all_bad <- union(get_probe_mask("EPICv2", ancestry = "ANY", maf = 0.005, max_dist = 50L,
                                  drop_bs_neutral = TRUE, drop_nonuniq = TRUE, drop_m_general = TRUE,
                                  drop_titration = TRUE, drop_sex = TRUE, drop_non_cpg = TRUE),
                   c(snp_ids, sex_ids, titr_ids))
  clean_ids <- head(setdiff(cv2$probe_id[cv2$probe_class == "cg"], all_bad), 40L)
  # Include a replicate pair from clean_ids if possible
  ids <- unique(c(clean_ids, snp_ids, sex_ids, titr_ids))
  set.seed(123)
  mat <- matrix(runif(length(ids) * 12, 0.15, 0.85), nrow = length(ids), ncol = 12,
                dimnames = list(ids, paste0("S", 1:12)))

  # 1. EWAS preset (strictly >=80% consensus defaults): beta scale, outlier='none', drop_titration=FALSE, estimate_cells=FALSE
  r_ewas <- run_methyl_qc(mat, workflow = "ewas", platform = "EPICv2", ancestry = "EAS", verbose = FALSE)
  expect_s3_class(r_ewas, "methyl_qc_result")
  expect_equal(r_ewas$params$output_scale, "beta")
  expect_equal(r_ewas$params$snp_max_dist, 5L)
  expect_equal(r_ewas$params$outlier_method, "none")
  expect_false(r_ewas$params$drop_titration)
  expect_false(r_ewas$params$estimate_cells)
  expect_false(any(sub("_[A-Z]{2}[0-9]+$", "", snp_ids) %in% rownames(r_ewas$matrix)))
  expect_false(any(sub("_[A-Z]{2}[0-9]+$", "", sex_ids) %in% rownames(r_ewas$matrix)))
  expect_true(all(sub("_[A-Z]{2}[0-9]+$", "", titr_ids) %in% rownames(r_ewas$matrix)))
  expect_gt(nrow(r_ewas$audit_log), 3L)
  expect_true(all(r_ewas$audit_log$probes_before - r_ewas$audit_log$probes_removed == r_ewas$audit_log$probes_remaining))
  expect_true(nzchar(r_ewas$report_text))
  expect_true(grepl("EPICv2ProbeQC", r_ewas$methods_text))

  # 2. mQTL preset: 5xIQR + M-value scale, drop_titration=FALSE by default (can override TRUE)
  r_mqtl <- run_methyl_qc(mat, workflow = "mqtl", platform = "EPICv2", ancestry = "EAS", verbose = FALSE)
  expect_equal(r_mqtl$params$output_scale, "mval")
  expect_equal(r_mqtl$params$outlier_method, "iqr_na")
  expect_equal(r_mqtl$params$iqr_k, 5)
  expect_false(r_mqtl$params$drop_titration)
  expect_true(any(r_mqtl$matrix < 0, na.rm = TRUE))

  r_mqtl_titr <- run_methyl_qc(mat, workflow = "mqtl", platform = "EPICv2", ancestry = "EAS",
                               drop_titration = TRUE, verbose = FALSE)
  expect_false(any(sub("_[A-Z]{2}[0-9]+$", "", titr_ids) %in% rownames(r_mqtl_titr$matrix)))

  # 3. Default workflow is 'custom': single-step sex filter ONLY (leaves SNP and titration untouched!)
  r_cust <- run_methyl_qc(mat, platform = "EPICv2",
                          drop_sex = TRUE, verbose = FALSE)
  expect_equal(r_cust$workflow, "custom")
  expect_false(any(sex_ids %in% rownames(r_cust$matrix)))
  expect_true(all(snp_ids %in% rownames(r_cust$matrix)))
  expect_true(all(titr_ids %in% rownames(r_cust$matrix)))

  # 4. Custom preset with NO filter args in non-interactive mode: zero removal + template helper works
  guide <- show_custom_template(print_template = FALSE)
  expect_true(is.data.frame(guide))
  expect_gt(nrow(guide), 15L)
  r_empty <- run_methyl_qc(mat, workflow = "custom", platform = "EPICv2", verbose = FALSE)
  expect_equal(nrow(r_empty$matrix), nrow(mat))

  # 5. Export QC report to file cleanly
  tmp_md <- tempfile(fileext = ".md")
  write_qc_report(r_ewas, tmp_md)
  expect_true(file.exists(tmp_md))
  txt <- paste(readLines(tmp_md), collapse = "\n")
  expect_true(grepl("Step-by-Step Filtering Funnel", txt))
  expect_true(grepl("Publication-Ready Methods Summary", txt))
  unlink(tmp_md)
})

test_that("Backward-compatible v0.2.0 functions still work identically", {
  c2 <- get_epicv2_coords()
  expect_true("v2_id" %in% names(c2))
  s <- summarize_epicv2_qc(ancestry = "EAS", maf = 0.01)
  expect_equal(ncol(s), 3L)
  m5  <- get_epicv2_mask(preset = "zhou_5bp", ancestry = "EAS", maf = 0.01)
  m50 <- get_epicv2_mask(preset = "full_50bp", ancestry = "EAS", maf = 0.01)
  expect_gt(length(m50), length(m5))
  f <- filter_epicv2(head(c2$v2_id, 500L), preset = "zhou_5bp", ancestry = "EAS", verbose = FALSE)
  expect_true(is.character(f))
})
