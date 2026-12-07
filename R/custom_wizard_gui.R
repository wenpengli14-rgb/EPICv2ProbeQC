# ==============================================================================
# Interactive RStudio Pop-Up Dialog Wizard for workflow = "custom"
#   - Uses optional Suggests: shiny + miniUI (+ rstudioapi dialogViewer)
#   - Gracefully falls back to Console readline() wizard if unavailable
# ==============================================================================

#' Build Reproducible One-Line R Command String for Selected Custom Settings
#' @keywords internal
.build_reproducible_cmd <- function(cfg, anc, is_rgset, has_detp, has_bc) {
  fmt_opt <- function(v) if (is.null(v)) "NULL" else as.character(v)
  cmd_parts <- c(
    "x",
    "workflow = 'custom'",
    sprintf("ancestry = '%s'", anc)
  )
  if (is_rgset) {
    cmd_parts <- c(
      cmd_parts,
      sprintf("norm_method = '%s'", cfg$norm_method),
      sprintf("min_med_intensity = %s", fmt_opt(cfg$min_med_intensity)),
      sprintf("min_bscon = %s", fmt_opt(cfg$min_bscon)),
      sprintf("check_sex = %s", isTRUE(cfg$check_sex))
    )
  }
  if (is_rgset || has_detp) {
    cmd_parts <- c(cmd_parts, sprintf("detp_cutoff = %s", fmt_opt(cfg$detp_cutoff)))
  }
  if (is_rgset || has_bc) {
    cmd_parts <- c(cmd_parts, sprintf("min_beads = %s", if (is.null(cfg$min_beads)) "NULL" else paste0(as.integer(cfg$min_beads), "L")))
  }
  if (!is.null(cfg$detp_cutoff) || !is.null(cfg$min_beads)) {
    cmd_parts <- c(
      cmd_parts,
      sprintf("max_probe_miss = %g", cfg$max_probe_miss),
      sprintf("max_sample_miss = %g", cfg$max_sample_miss)
    )
  }
  cmd_parts <- c(
    cmd_parts,
    sprintf("drop_non_cpg = %s", isTRUE(cfg$drop_non_cpg)),
    sprintf("drop_sex = %s", isTRUE(cfg$drop_sex)),
    sprintf("drop_nonuniq = %s", isTRUE(cfg$drop_nonuniq)),
    sprintf("drop_titration = %s", isTRUE(cfg$drop_titration)),
    sprintf("drop_snp = %s", isTRUE(cfg$drop_snp)),
    sprintf("snp_max_dist = %dL", as.integer(cfg$snp_max_dist)),
    sprintf("maf = %g", cfg$maf),
    sprintf("variant_type = '%s'", cfg$variant_type),
    sprintf("drop_bs_neutral = %s", isTRUE(cfg$drop_bs_neutral)),
    sprintf("collapse_rep = '%s'", cfg$collapse_rep),
    sprintf("outlier_method = '%s'", cfg$outlier_method),
    sprintf("iqr_k = %g", cfg$iqr_k),
    sprintf("output_scale = '%s'", cfg$output_scale),
    sprintf("estimate_cells = %s", isTRUE(cfg$estimate_cells))
  )
  if (isTRUE(cfg$estimate_cells)) {
    cmd_parts <- c(cmd_parts, sprintf("cell_ref = '%s'", if (!is.null(cfg$cell_ref)) cfg$cell_ref else "blood_6"))
  }
  cmd_parts <- c(cmd_parts, "prompt = FALSE")
  sprintf("run_methyl_qc(%s)", paste(cmd_parts, collapse = ", "))
}

#' Launch Interactive RStudio / Browser Pop-Up Dialog Wizard for Custom QC
#' @keywords internal
.run_custom_wizard_gui <- function(cfg, anc, is_rgset, has_detp, has_bc, plat, n_samples = NA_integer_) {
  # Initial UI values start at industry-consensus [Recommended] defaults,
  # preserving any explicit pre-filled values (e.g., norm_method = "funnorm").
  def_norm <- if (!is.null(cfg$norm_method) && cfg$norm_method != "none") cfg$norm_method else "funnorm"
  def_int  <- if (!is.null(cfg$min_med_intensity)) cfg$min_med_intensity else 10.5
  def_bs   <- if (!is.null(cfg$min_bscon)) cfg$min_bscon else 80
  def_detp <- if (!is.null(cfg$detp_cutoff)) cfg$detp_cutoff else 0.01
  def_bc   <- if (!is.null(cfg$min_beads)) as.integer(cfg$min_beads) else 3L
  def_pm   <- if (!is.null(cfg$max_probe_miss) && cfg$max_probe_miss < 1) cfg$max_probe_miss else 0.05
  def_sm   <- if (!is.null(cfg$max_sample_miss) && cfg$max_sample_miss < 1) cfg$max_sample_miss else 0.05

  hdr_sub <- sprintf(
    "Platform: %s%s | Pre-selected items reflect >=80%% consensus [Recommended] standards.",
    plat,
    if (!is.na(n_samples)) sprintf(" | Samples: %d", as.integer(n_samples)) else ""
  )

  ui <- miniUI::miniPage(
    shiny::tags$head(shiny::tags$style(shiny::HTML("
      body { font-family: -apple-system, BlinkMacSystemFont, 'Segoe UI', Roboto, sans-serif; font-size: 13px; }
      .qc-banner { background: #f4f7fb; border-left: 4px solid #2563eb; padding: 8px 12px; margin-bottom: 10px; border-radius: 4px; }
      .qc-sec { background: #ffffff; border: 1px solid #e2e8f0; border-radius: 6px; padding: 10px 12px; margin-bottom: 10px; }
      .qc-sec-title { font-weight: 600; color: #1e293b; margin-bottom: 8px; border-bottom: 1px solid #f1f5f9; padding-bottom: 4px; font-size: 13.5px; }
      .rec-tag { display: inline-block; background: #dbeafe; color: #1d4ed8; font-size: 11px; padding: 1px 6px; border-radius: 10px; margin-left: 4px; font-weight: 500; }
      .opt-tag { display: inline-block; background: #f1f5f9; color: #475569; font-size: 11px; padding: 1px 6px; border-radius: 10px; margin-left: 4px; }
      .cmd-box { background: #0f172a; color: #e2e8f0; font-family: ui-monospace, SFMono-Regular, Menlo, monospace; font-size: 11.5px; padding: 8px 10px; border-radius: 5px; white-space: pre-wrap; word-break: break-all; }
      .preset-bar { margin-bottom: 10px; display: flex; gap: 8px; align-items: center; }
    "))),
    miniUI::gadgetTitleBar(
      title = "EPICv2ProbeQC - Custom QC Setup",
      left  = miniUI::miniTitleBarCancelButton("cancel", "Cancel"),
      right = miniUI::miniTitleBarButton("done", "Run QC", primary = TRUE)
    ),
    miniUI::miniContentPanel(
      padding = 12,
      shiny::div(class = "qc-banner", shiny::strong(hdr_sub)),
      shiny::div(
        class = "preset-bar",
        shiny::span(shiny::strong("Quick Fill:")),
        shiny::actionButton("preset_ewas", "EWAS Recommended", class = "btn-xs btn-primary"),
        shiny::actionButton("preset_mqtl", "mQTL Recommended (5xIQR + M-val)", class = "btn-xs btn-info"),
        shiny::actionButton("preset_none", "Clear All (Pick Manually)", class = "btn-xs btn-default")
      ),

      # ---- Section 0: Ancestry ----
      shiny::div(
        class = "qc-sec",
        shiny::div(class = "qc-sec-title", "1. Target Ancestry (gnomAD v4.1 WGS, 76,215 Genomes)"),
        shiny::fluidRow(
          shiny::column(
            6,
            shiny::selectInput(
              "ancestry",
              shiny::HTML("Target Ancestry <span class='rec-tag'>Recommended: match cohort</span>"),
              choices = c("ALL", "EAS", "EUR", "AFR", "SAS", "AMR", "FIN", "ASJ", "ANY"),
              selected = anc
            )
          ),
          shiny::column(
            6,
            shiny::selectInput(
              "output_scale",
              shiny::HTML("Output Scale <span class='rec-tag'>beta (EWAS) / mval (mQTL)</span>"),
              choices = c("beta", "mval", "both"),
              selected = if (!is.null(cfg$output_scale)) cfg$output_scale else "beta"
            )
          )
        )
      ),

      # ---- Section 1 & 2: Signal QC & Normalization (shown for IDAT / detp / bc) ----
      if (is_rgset || has_detp || has_bc) {
        shiny::div(
          class = "qc-sec",
          shiny::div(class = "qc-sec-title", "2. Sample QC, Signal Filtering & Normalization"),
          if (is_rgset) {
            shiny::fluidRow(
              shiny::column(
                4,
                shiny::selectInput(
                  "norm_method",
                  shiny::HTML("Normalization <span class='rec-tag'>noob_bmiq / funnorm</span>"),
                  choices = c("funnorm", "noob_bmiq", "noob_quantile", "dasen", "noob_only", "none"),
                  selected = def_norm
                )
              ),
              shiny::column(
                4,
                shiny::numericInput("min_med_intensity", "Min log2(M/U) Intensity (Rec: 10.5)", value = def_int, min = 0, max = 16, step = 0.5)
              ),
              shiny::column(
                4,
                shiny::numericInput("min_bscon", "Min BS Conversion % (Rec: 80; 0=skip)", value = def_bs, min = 0, max = 100, step = 5)
              )
            )
          },
          shiny::fluidRow(
            if (is_rgset) {
              shiny::column(3, shiny::checkboxInput("check_sex", shiny::HTML("Check Sex <span class='rec-tag'>Rec</span>"), value = TRUE))
            },
            if (is_rgset || has_detp) {
              shiny::column(3, shiny::checkboxInput("use_detp", shiny::HTML("Filter detP <span class='rec-tag'>Rec</span>"), value = TRUE))
            },
            if (is_rgset || has_bc) {
              shiny::column(3, shiny::checkboxInput("use_beads", shiny::HTML("Filter Beads <span class='rec-tag'>Rec</span>"), value = TRUE))
            }
          ),
          shiny::fluidRow(
            if (is_rgset || has_detp) {
              shiny::column(3, shiny::numericInput("detp_cutoff", "detP Cutoff (Rec: 0.01)", value = def_detp, min = 1e-10, max = 0.5, step = 0.005))
            },
            if (is_rgset || has_bc) {
              shiny::column(3, shiny::numericInput("min_beads", "Min Beads (Rec: 3)", value = def_bc, min = 1, max = 10, step = 1))
            },
            shiny::column(3, shiny::numericInput("max_probe_miss", "Max Probe Miss (Rec: 0.05)", value = def_pm, min = 0, max = 1, step = 0.01)),
            shiny::column(3, shiny::numericInput("max_sample_miss", "Max Sample Miss (Rec: 0.05)", value = def_sm, min = 0, max = 1, step = 0.01))
          )
        )
      },

      # ---- Section 3: Static Probe QC ----
      shiny::div(
        class = "qc-sec",
        shiny::div(class = "qc-sec-title", "3. Sequence-Verified GRCh38 Probe Filtering"),
        shiny::fluidRow(
          shiny::column(6, shiny::checkboxInput("drop_non_cpg", shiny::HTML("Drop non-CpG / control probes (rs, ch, nv) <span class='rec-tag'>Rec</span>"), value = TRUE)),
          shiny::column(6, shiny::checkboxInput("drop_sex", shiny::HTML("Drop sex-chromosome probes (chrX, chrY) <span class='rec-tag'>Rec</span>"), value = TRUE))
        ),
        shiny::fluidRow(
          shiny::column(6, shiny::checkboxInput("drop_nonuniq", shiny::HTML("Drop cross-reactive probes (Zhou M_nonuniq+M_mapping) <span class='rec-tag'>Rec</span>"), value = TRUE)),
          shiny::column(6, shiny::checkboxInput("drop_m_general", shiny::HTML("Drop broader Zhou M_general <span class='opt-tag'>Optional</span>"), value = FALSE))
        ),
        shiny::fluidRow(
          if (plat == "EPICv2") {
            shiny::column(6, shiny::checkboxInput("drop_titration", shiny::HTML("Drop EPIC v2 titration-uncorrelated probes <span class='opt-tag'>Optional</span>"), value = FALSE))
          },
          shiny::column(6, shiny::checkboxInput("drop_snp", shiny::HTML("Drop SNP / INDEL probes (gnomAD v4.1) <span class='rec-tag'>Rec</span>"), value = TRUE))
        ),
        shiny::conditionalPanel(
          condition = "input.drop_snp == true",
          shiny::fluidRow(
            shiny::column(3, shiny::numericInput("snp_max_dist", "Max 3' Dist bp (Rec: 5)", value = 5L, min = 0L, max = 50L, step = 1L)),
            shiny::column(3, shiny::numericInput("maf", "Min MAF (Rec: 0.01)", value = 0.01, min = 0.005, max = 0.5, step = 0.005)),
            shiny::column(3, shiny::selectInput("variant_type", "Variant Class", choices = c("all", "snv", "indel"), selected = "all")),
            shiny::column(3, shiny::checkboxInput("drop_bs_neutral", shiny::HTML("Drop BS-neutral <span class='opt-tag'>Brain/Embryo</span>"), value = FALSE))
          )
        ),
        if (plat == "EPICv2") {
          shiny::fluidRow(
            shiny::column(
              6,
              shiny::selectInput(
                "collapse_rep",
                shiny::HTML("EPIC v2 Replicate Collapse <span class='rec-tag'>Rec: mean</span>"),
                choices = c("mean", "median", "first", "none"),
                selected = "mean"
              )
            )
          )
        }
      ),

      # ---- Section 4: Outliers & Cell Deconvolution ----
      shiny::div(
        class = "qc-sec",
        shiny::div(class = "qc-sec-title", "4. Matrix Outliers & Blood Cell Deconvolution"),
        shiny::fluidRow(
          shiny::column(
            4,
            shiny::selectInput(
              "outlier_method",
              shiny::HTML("Outlier Handling <span class='opt-tag'>none / iqr_na</span>"),
              choices = c("none", "iqr_na", "winsorize", "int"),
              selected = "none"
            )
          ),
          shiny::column(
            4,
            shiny::numericInput("iqr_k", "IQR k (3=PACE EWAS, 5=mQTL)", value = 3, min = 1, max = 10, step = 0.5)
          ),
          shiny::column(
            4,
            shiny::checkboxInput("estimate_cells", shiny::HTML("Estimate blood cell fractions (EpiDISH) <span class='opt-tag'>Whole Blood</span>"), value = FALSE),
            shiny::conditionalPanel(
              condition = "input.estimate_cells == true",
              shiny::selectInput(
                "cell_ref",
                shiny::HTML("Cell Panel <span class='rec-tag'>Rec: blood_6</span>"),
                choices = c(
                  "Classic 6 lineages (blood_6, Rec)" = "blood_6",
                  "EpiDISH 7 lineages (blood_7)"      = "blood_7",
                  "Extended 12 subtypes (blood_12, large N)" = "blood_12"
                ),
                selected = if (!is.null(cfg$cell_ref)) cfg$cell_ref else "blood_6"
              )
            )
          )
        )
      ),

      # ---- Live Reproducible Command ----
      shiny::div(
        class = "qc-sec",
        shiny::div(class = "qc-sec-title", "Reproducible R Command (Auto-Generated)"),
        shiny::div(class = "cmd-box", shiny::textOutput("cmd_preview"))
      )
    )
  )

  server <- function(input, output, session) {
    # Quick-fill preset buttons
    shiny::observeEvent(input$preset_ewas, {
      shiny::updateSelectInput(session, "output_scale", selected = "beta")
      if (is_rgset) {
        shiny::updateSelectInput(session, "norm_method", selected = def_norm)
        shiny::updateNumericInput(session, "min_med_intensity", value = 10.5)
        shiny::updateNumericInput(session, "min_bscon", value = 80)
        shiny::updateCheckboxInput(session, "check_sex", value = TRUE)
      }
      if (is_rgset || has_detp) shiny::updateCheckboxInput(session, "use_detp", value = TRUE)
      if (is_rgset || has_bc)   shiny::updateCheckboxInput(session, "use_beads", value = TRUE)
      shiny::updateCheckboxInput(session, "drop_non_cpg", value = TRUE)
      shiny::updateCheckboxInput(session, "drop_sex", value = TRUE)
      shiny::updateCheckboxInput(session, "drop_nonuniq", value = TRUE)
      shiny::updateCheckboxInput(session, "drop_m_general", value = FALSE)
      if (plat == "EPICv2") {
        shiny::updateCheckboxInput(session, "drop_titration", value = FALSE)
        shiny::updateSelectInput(session, "collapse_rep", selected = "mean")
      }
      shiny::updateCheckboxInput(session, "drop_snp", value = TRUE)
      shiny::updateNumericInput(session, "snp_max_dist", value = 5L)
      shiny::updateNumericInput(session, "maf", value = 0.01)
      shiny::updateSelectInput(session, "variant_type", selected = "all")
      shiny::updateCheckboxInput(session, "drop_bs_neutral", value = FALSE)
      shiny::updateSelectInput(session, "outlier_method", selected = "none")
      shiny::updateNumericInput(session, "iqr_k", value = 3)
      shiny::updateCheckboxInput(session, "estimate_cells", value = FALSE)
    })

    shiny::observeEvent(input$preset_mqtl, {
      shiny::updateSelectInput(session, "output_scale", selected = "mval")
      if (is_rgset) {
        shiny::updateSelectInput(session, "norm_method", selected = def_norm)
        shiny::updateCheckboxInput(session, "check_sex", value = TRUE)
      }
      if (is_rgset || has_detp) shiny::updateCheckboxInput(session, "use_detp", value = TRUE)
      if (is_rgset || has_bc)   shiny::updateCheckboxInput(session, "use_beads", value = TRUE)
      shiny::updateCheckboxInput(session, "drop_non_cpg", value = TRUE)
      shiny::updateCheckboxInput(session, "drop_sex", value = TRUE)
      shiny::updateCheckboxInput(session, "drop_nonuniq", value = TRUE)
      shiny::updateCheckboxInput(session, "drop_m_general", value = FALSE)
      if (plat == "EPICv2") {
        shiny::updateCheckboxInput(session, "drop_titration", value = FALSE)
        shiny::updateSelectInput(session, "collapse_rep", selected = "mean")
      }
      shiny::updateCheckboxInput(session, "drop_snp", value = TRUE)
      shiny::updateNumericInput(session, "snp_max_dist", value = 5L)
      shiny::updateNumericInput(session, "maf", value = 0.01)
      shiny::updateSelectInput(session, "variant_type", selected = "all")
      shiny::updateCheckboxInput(session, "drop_bs_neutral", value = FALSE)
      shiny::updateSelectInput(session, "outlier_method", selected = "iqr_na")
      shiny::updateNumericInput(session, "iqr_k", value = 5)
      shiny::updateCheckboxInput(session, "estimate_cells", value = FALSE)
    })

    shiny::observeEvent(input$preset_none, {
      if (is_rgset) {
        shiny::updateCheckboxInput(session, "check_sex", value = FALSE)
        shiny::updateNumericInput(session, "min_med_intensity", value = 0)
        shiny::updateNumericInput(session, "min_bscon", value = 0)
      }
      if (is_rgset || has_detp) shiny::updateCheckboxInput(session, "use_detp", value = FALSE)
      if (is_rgset || has_bc)   shiny::updateCheckboxInput(session, "use_beads", value = FALSE)
      shiny::updateCheckboxInput(session, "drop_non_cpg", value = FALSE)
      shiny::updateCheckboxInput(session, "drop_sex", value = FALSE)
      shiny::updateCheckboxInput(session, "drop_nonuniq", value = FALSE)
      shiny::updateCheckboxInput(session, "drop_m_general", value = FALSE)
      if (plat == "EPICv2") {
        shiny::updateCheckboxInput(session, "drop_titration", value = FALSE)
        shiny::updateSelectInput(session, "collapse_rep", selected = "none")
      }
      shiny::updateCheckboxInput(session, "drop_snp", value = FALSE)
      shiny::updateSelectInput(session, "outlier_method", selected = "none")
      shiny::updateCheckboxInput(session, "estimate_cells", value = FALSE)
    })

    build_cfg <- shiny::reactive({
      c_out <- cfg
      if (is_rgset) {
        c_out$norm_method       <- input$norm_method
        c_out$min_med_intensity <- if (!is.null(input$min_med_intensity) && !is.na(input$min_med_intensity) && input$min_med_intensity > 0) input$min_med_intensity else NULL
        c_out$min_bscon         <- if (!is.null(input$min_bscon) && !is.na(input$min_bscon) && input$min_bscon > 0) input$min_bscon else NULL
        c_out$check_sex         <- isTRUE(input$check_sex)
      }
      if (is_rgset || has_detp) {
        c_out$detp_cutoff <- if (isTRUE(input$use_detp)) as.numeric(input$detp_cutoff) else NULL
      }
      if (is_rgset || has_bc) {
        c_out$min_beads <- if (isTRUE(input$use_beads)) as.integer(input$min_beads) else NULL
      }
      if (is_rgset || has_detp || has_bc) {
        c_out$max_probe_miss  <- as.numeric(input$max_probe_miss)
        c_out$max_sample_miss <- as.numeric(input$max_sample_miss)
      }
      c_out$drop_non_cpg    <- isTRUE(input$drop_non_cpg)
      c_out$drop_sex        <- isTRUE(input$drop_sex)
      c_out$drop_nonuniq    <- isTRUE(input$drop_nonuniq)
      c_out$drop_m_general  <- isTRUE(input$drop_m_general)
      c_out$drop_titration  <- if (plat == "EPICv2") isTRUE(input$drop_titration) else FALSE
      c_out$drop_snp        <- isTRUE(input$drop_snp)
      c_out$snp_max_dist    <- if (!is.null(input$snp_max_dist) && !is.na(input$snp_max_dist)) as.integer(input$snp_max_dist) else 5L
      c_out$maf             <- if (!is.null(input$maf) && !is.na(input$maf)) as.numeric(input$maf) else 0.01
      c_out$variant_type    <- if (!is.null(input$variant_type)) input$variant_type else "all"
      c_out$drop_bs_neutral <- isTRUE(input$drop_bs_neutral)
      c_out$collapse_rep    <- if (plat == "EPICv2" && !is.null(input$collapse_rep)) input$collapse_rep else "none"
      c_out$outlier_method  <- input$outlier_method
      c_out$iqr_k           <- if (!is.null(input$iqr_k) && !is.na(input$iqr_k)) as.numeric(input$iqr_k) else 3
      c_out$output_scale    <- input$output_scale
      c_out$estimate_cells  <- isTRUE(input$estimate_cells)
      c_out$cell_ref        <- if (!is.null(input$cell_ref)) input$cell_ref else "blood_6"
      c_out
    })

    output$cmd_preview <- shiny::renderText({
      .build_reproducible_cmd(build_cfg(), .normalize_ancestry(input$ancestry), is_rgset, has_detp, has_bc)
    })

    shiny::observeEvent(input$done, {
      c_final <- build_cfg()
      a_final <- .normalize_ancestry(input$ancestry)
      cmd_str <- .build_reproducible_cmd(c_final, a_final, is_rgset, has_detp, has_bc)
      shiny::stopApp(list(cfg = c_final, ancestry = a_final, cmd = cmd_str))
    })

    shiny::observeEvent(input$cancel, {
      shiny::stopApp(NULL)
    })
  }

  # NOTE: Use paneViewer() (NOT dialogViewer()) inside RStudio!
  # RStudio's dialogViewer() fires a delayed async interrupt on modal close that can
  # silently abort heavy computation starting right after shiny::runGadget() returns.
  viewer <- if (requireNamespace("rstudioapi", quietly = TRUE) && isTRUE(tryCatch(rstudioapi::isAvailable(), error = function(e) FALSE))) {
    shiny::paneViewer(minHeight = 550)
  } else {
    shiny::browserViewer()
  }

  res <- shiny::runGadget(ui, server, viewer = viewer, stopOnCancel = FALSE)
  if (is.null(res)) {
    stop("Custom QC setup cancelled by user.", call. = FALSE)
  }
  cat("\n[EPICv2ProbeQC] Reproducible R command for your selections:\n  ", res$cmd, "\n\n", sep = "")
  message("[EPICv2ProbeQC] Settings confirmed! Starting QC pipeline (please wait while steps run)...")
  utils::flush.console()
  res
}
