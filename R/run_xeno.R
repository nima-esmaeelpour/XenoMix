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
#'     `probes_used` is 0 it is set to 1: the sample is either pure mouse
#'     or a failed array.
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

  dplyr::bind_rows(results)
}

# sesame preprocessing: quality masking (Q), Type I channel inference (C),
# non-linear dye-bias correction (D), detection p-values (P) and noob
# background correction (B). This is sesame's default; the steps are set
# here so that a change of the default cannot change the estimates.
SESAME_PREP <- "QCDPB"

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
