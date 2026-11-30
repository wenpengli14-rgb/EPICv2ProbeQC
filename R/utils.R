# Internal helper: validate single non-NA logical flag
.check_flag <- function(val, name) {
  if (!is.logical(val) || length(val) != 1L || is.na(val)) {
    stop("'", name, "' must be TRUE or FALSE.")
  }
  val
}

# Internal helper: resolve preset to max_dist
.resolve_max_dist <- function(preset, max_dist) {
  preset <- match.arg(preset, choices = c("full_50bp", "zhou_5bp", "custom"))
  if (preset == "custom") {
    if (is.null(max_dist)) {
      stop("When preset = 'custom', you must provide 'max_dist' (0 to 50).")
    }
    if (!is.numeric(max_dist) || length(max_dist) != 1L || is.na(max_dist)) {
      stop("'max_dist' must be a single integer between 0 and 50.")
    }
    return(as.integer(max_dist))
  }
  if (!is.null(max_dist)) {
    if (!is.numeric(max_dist) || length(max_dist) != 1L || is.na(max_dist)) {
      stop("'max_dist' must be a single integer between 0 and 50.")
    }
    return(as.integer(max_dist))
  }
  if (preset == "zhou_5bp") 5L else 50L
}

# Internal helper: per-element check for EPIC v2 suffixes (_TC11/_BC21/_TC110) across ALL IDs
.is_v2_id <- function(ids) {
  if (length(ids) == 0L) return(logical(0))
  grepl("_[A-Z]{2}[0-9]+$", ids, perl = TRUE)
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
    rn <- rownames(x)
    if (is.null(rn)) stop("Input object must have probe IDs in rownames(x).")
    return(rn)
  }
  stop("Unsupported input class: ", paste(class(x), collapse = ", "),
       ". Supported: character vector, matrix, data.frame, SummarizedExperiment, or minfi MethylSet/RatioSet/GenomicRatioSet.")
}
