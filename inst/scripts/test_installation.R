# Installation self-test: downloads one IDAT pair (~30 MB) and runs XenoMix.
# Run from an installed package with:
#   source(system.file("scripts", "test_installation.R", package = "XenoMix"))
library(XenoMix)

test_dir <- file.path(tempdir(), "XenoMix_test_data")
dir.create(test_dir, showWarnings = FALSE)

# Test IDAT pair from ArrayExpress E-MTAB-16743: EPICv2, 45% mouse / 55% human
base_url <- paste0(
  "https://ftp.ebi.ac.uk/biostudies/fire/",
  "E-MTAB-/743/E-MTAB-16743/Files/"
)
files <- c(
  "209344100104_R04C01_Grn.idat",
  "209344100104_R04C01_Red.idat"
)

# Download the files, allowing slow connections more than R's default 60 s
message("Downloading test .idat files from ArrayExpress (E-MTAB-16743)...")
op <- options(timeout = max(600, getOption("timeout")))
for (f in files) {
  dest <- file.path(test_dir, f)
  # The server drops connections now and then: retry, keep only complete files
  for (attempt in 1:5) {
    if (file.exists(dest)) break
    tmp <- tempfile()
    ok <- tryCatch(
      download.file(paste0(base_url, f), tmp, mode = "wb") == 0,
      error = function(e) FALSE,
      warning = function(w) FALSE
    )
    if (ok) file.rename(tmp, dest) else Sys.sleep(5)
  }
  if (!file.exists(dest)) {
    options(op)
    stop("Could not download ", f, " from ArrayExpress. Please try again later.")
  }
}
options(op)

# Run XenoMix
message("Running XenoMix on test data...")
results <- run_xeno(test_dir, n_cores = 1)
print(results)

# A 45% mouse sample should yield a fraction between 40 and 50%
if (
  nrow(results) > 0 &&
    results$mouse_fraction[1] > 0.4 &&
    results$mouse_fraction[1] < 0.5
) {
  message(
    "\nTEST PASSED: Detected mouse content is approximately ",
    sprintf("%.2f%%", results$mouse_fraction[1] * 100),
    " in the test sample. Ground Truth: 45% mouse."
  )
} else {
  stop(
    "\nTEST FAILED: The detected mouse fraction was different from what was expected or the run failed."
  )
}
