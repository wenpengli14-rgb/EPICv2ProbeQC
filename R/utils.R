# Internal helper: resolve preset to max_dist
.resolve_max_dist <- function(preset, max_dist) {
  preset <- match.arg(preset, choices = c("full_50bp", "zhou_5bp", "custom"))
  if (preset == "custom") {
    if (is.null(max_dist)) {
      stop("When preset = 'custom', you must provide 'max_dist' (0 to 50).")
    }
    return(as.integer(max_dist))
  }
  if (!is.null(max_dist)) {
    return(as.integer(max_dist))
  }
  if (preset == "zhou_5bp") 5L else 50L
}

# Internal helper: detect whether input probe IDs carry EPIC v2 suffixes (_TC11/_BC21)
.has_v2_suffix <- function(ids) {
  mean(grepl("_[A-Z]{2}[0-9]{2}$", utils::head(ids, 200L))) > 0.5
}

# Internal helper: extract probe IDs from supported R objects
.extract_probe_ids <- function(x) {
  if (is.character(x)) return(x)
  if (is.matrix(x) || is.data.frame(x)) {
    rn <- rownames(x)
    if (is.null(rn)) stop("Matrix or data.frame must have probe IDs in rownames(x).")
    return(rn)
  }
  if (inherits(x, "SummarizedExperiment") || methods::is(x, "MethylSet") ||
      methods::is(x, "RatioSet") || methods::is(x, "GenomicRatioSet") ||
      methods::is(x, "GenomicMethylSet")) {
    return(rownames(x))
  }
  stop("Unsupported input class: ", paste(class(x), collapse = ", "),
       ". Supported: character vector, matrix, data.frame, SummarizedExperiment, or minfi MethylSet/RatioSet/GenomicRatioSet.")
}
