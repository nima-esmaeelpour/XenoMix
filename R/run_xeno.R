#' Run Xeno Mouse Fraction Analysis
#'
#' @description
#' Processes IDAT files from a specified directory to calculate xenograft
#' (mouse) fraction. Automatically detects 450k, EPIC v1, and v2 arrays.
#'
#' @param idat_path Character. Path to the directory containing .idat files
#'   (or .idat.gz, as GEO provides them). Subdirectories, such as one per
#'   chip, are searched too.
#' @param n_cores Integer. Number of cores for parallel processing (default is 1).
#'
#' @return A data frame with one row per sample and these columns:
#'   * `sample`: the IDAT file name without `_Grn.idat` or `_Red.idat`.
#'   * `probes_used`: the number of interspecies probes whose total signal
#'     is above 1000; at most 15 on EPICv2 and 11 on EPIC and 450k.
#'   * `mouse_signal`, `sem_mouse_signal`, `mad_mouse_signal`: median,
#'     standard error and median absolute deviation of the wrong-colour
#'     fraction of these probes.
#'   * `background_signal`, `sem_background`, `mad_background`: the same
#'     for all Type I probes whose total signal is above 1000.
#'   * `mouse_fraction`: the estimated mouse DNA fraction, from 0 to 1. If
#'     `probes_used` is 0 it is set to 1, with a warning: the sample is
#'     either pure mouse or a failed array.
#'
#' @examples
#' \dontrun{
#' # Directory containing *_Grn.idat / *_Red.idat pairs
#' report <- run_xeno("path/to/idat/files")
#'
#' # Process the samples on 4 cores
#' report <- run_xeno("path/to/idat/files", n_cores = 4)
#'
#' report[, c("sample", "probes_used", "mouse_fraction")]
#' }
#' @export
run_xeno <- function(idat_path, n_cores = 1) {

  # ---- INPUT VALIDATION ----

  if (!is.character(idat_path) || length(idat_path) != 1) {
    stop("`idat_path` must be a single character string.", call. = FALSE)
  }
  if (!dir.exists(idat_path)) {
    stop("Directory does not exist: ", idat_path, call. = FALSE)
  }
  if (!is.numeric(n_cores) || length(n_cores) != 1 || !is.finite(n_cores) ||
      n_cores < 1 || n_cores != round(n_cores)) {
    stop("`n_cores` must be a positive integer.", call. = FALSE)
  }

  # ---- FIND SAMPLES ----

  # Pairs of _Grn and _Red files, also in subdirectories; sesame stops
  # with a generic error if there are none
  prefixes <- tryCatch(
    sesame::searchIDATprefixes(idat_path),
    error = function(e) character()
  )
  if (length(prefixes) == 0) {
    stop("No pairs of _Grn and _Red .idat(.gz) files found in: ", idat_path,
         call. = FALSE)
  }

  # ---- PROCESS SAMPLES ----

  # Each sample is read and scored in one step, so only the one-row
  # results are kept in memory
  bp <- if (n_cores == 1) {
    BiocParallel::SerialParam()
  } else {
    BiocParallel::SnowParam(min(n_cores, length(prefixes)))
  }

  message(sprintf("[STARTED] Processing %d samples in %s...",
                  length(prefixes), idat_path))
  results <- BiocParallel::bpmapply(
    xeno_sample,
    prefixes,
    names(prefixes),
    SIMPLIFY = FALSE,
    BPPARAM = bp
  )
  message(sprintf("[FINISHED] Processing %s", idat_path))

  report <- dplyr::bind_rows(results)

  # Warned here, not in add_xeno(): warnings in parallel workers are lost
  no_probes <- report$sample[report$probes_used == 0]
  if (length(no_probes) > 0) {
    warning(
      "No interspecies probe passed the signal filter in ",
      paste(no_probes, collapse = ", "),
      ": mouse_fraction set to 1 (pure mouse sample or failed array).",
      call. = FALSE
    )
  }

  report
}

# sesame preprocessing: quality masking (Q), Type I channel inference (C),
# non-linear dye-bias correction (D) and noob background correction (B).
# This is sesame's default "QCDPB" without detection p-values (P), which
# give the same estimates: P only masks probes, it runs after D, the only
# step that reads the mask, and neither noob nor XenoMix uses the mask.
# The steps are set here so that a change of sesame's default cannot change
# the estimates.
SESAME_PREP <- "QCDB"

#' Read one IDAT pair and compute its contamination metrics
#'
#' @param prefix IDAT prefix, from `sesame::searchIDATprefixes()`.
#' @param sample_name Character scalar identifying the sample.
#' @return Single-row data.frame from `add_xeno()`.
#' @noRd
xeno_sample <- function(prefix, sample_name) {
  sdf <- sesame::openSesame(prefix, prep = SESAME_PREP, func = NULL)
  add_xeno(sdf, sample_name)
}
