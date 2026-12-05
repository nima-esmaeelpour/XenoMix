# Ground-truth test on real arrays. It needs about 85 MB of IDAT files,
# so it runs with devtools::check() and on GitHub Actions, but is skipped
# on CRAN and in a plain R CMD check.

# Downloads are kept in a cache folder, so only the first run needs the
# network. GitHub Actions keeps the folder between runs.
download_idats <- function(urls, subdir) {
  dir <- file.path(tools::R_user_dir("XenoMix", "cache"), "test-data", subdir)
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  op <- options(timeout = max(600, getOption("timeout")))
  on.exit(options(op))
  for (url in urls) {
    dest <- file.path(dir, basename(url))
    if (file.exists(dest)) next
    skip_if_offline()
    tmp <- tempfile()
    # The server drops connections now and then: retry, then skip
    for (attempt in 1:5) {
      ok <- tryCatch(
        utils::download.file(url, tmp, mode = "wb", quiet = TRUE) == 0,
        error = function(e) FALSE, warning = function(w) FALSE
      )
      if (ok) break
      Sys.sleep(5)
    }
    if (!ok) skip(paste("Could not download", basename(url)))
    file.copy(tmp, dest)
  }
  dir
}

test_that("XenoMix reproduces ground-truth mixtures (EPICv2, E-MTAB-16743)", {
  skip_on_cran()

  # Known mouse fraction, and the estimate of the published version. 0% and
  # 30% test the background subtraction (floored at 0), 45% the case above
  # the cutoff.
  expected <- data.frame(
    sample = paste0("209344100104_R0", c(1, 3, 4), "C01"),
    truth = c(0, 0.30, 0.45),
    published = c(0, 0.2884, 0.4407)
  )
  ae <- "https://ftp.ebi.ac.uk/biostudies/fire/E-MTAB-/743/E-MTAB-16743/Files/"
  urls <- paste0(
    ae, rep(expected$sample, each = 2), c("_Grn.idat", "_Red.idat")
  )

  res <- suppressMessages(run_xeno(download_idats(urls, "ground-truth")))
  res <- res[match(expected$sample, res$sample), ]

  expect_equal(res$sample, expected$sample)
  expect_lt(max(abs(res$mouse_fraction - expected$truth)), 0.05)
  expect_lt(max(abs(res$mouse_fraction - expected$published)), 0.001)
})
