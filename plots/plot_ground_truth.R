# ---- LIBRARIES ----
library(dplyr)
library(ggplot2)
library(XenoMix)

# ---- DATA PREPARATION ----
OUT_PATH <- "out"
dir.create(OUT_PATH, showWarnings = FALSE)

experiment <- "E-MTAB-16743"
idat_path <- file.path("idat", experiment)
dir.create(idat_path, recursive = TRUE, showWarnings = FALSE)

# Download the sample table and the IDAT files from ArrayExpress, skipping
# files that are already there. The server drops connections now and then,
# so each download is retried.
ae_url <- paste0(
  "https://ftp.ebi.ac.uk/biostudies/fire/E-MTAB-/743/",
  experiment,
  "/Files/"
)
download_ae <- function(file) {
  dest <- file.path(idat_path, file)
  for (attempt in 1:5) {
    if (file.exists(dest)) break
    tmp <- tempfile()
    ok <- tryCatch(
      download.file(paste0(ae_url, file), tmp, mode = "wb", quiet = TRUE) == 0,
      error = function(e) FALSE,
      warning = function(w) FALSE
    )
    if (ok) file.copy(tmp, dest) else Sys.sleep(5)
  }
  if (!file.exists(dest)) stop("Could not download ", file)
}

options(timeout = max(600, getOption("timeout")))
sdrf_file <- paste0(experiment, ".sdrf.txt")
download_ae(sdrf_file)
sdrf <- read.table(file.path(idat_path, sdrf_file), sep = "\t", header = TRUE)
invisible(lapply(sdrf$Array.Data.File, download_ae))

ground_truth_report <- run_xeno(idat_path, 8)

ground_truth_meta <- sdrf |>
  mutate(sample = substring(Assay.Name, 1, 19)) |>
  distinct(sample, .keep_all = TRUE) |>
  left_join(ground_truth_report, by = "sample") |>
  mutate(across(mouse_signal:mouse_fraction, ~ .x * 100))

write.csv(
  ground_truth_meta,
  file.path(OUT_PATH, "ground_truth_meta.csv"),
  row.names = FALSE
)

# ---- SET THEME ----
custom_theme <- theme_bw() +
  theme(
    plot.background = element_rect(fill = "white", color = NA),
    panel.grid = element_blank(),
    plot.title = element_text(face = "bold", size = 16, hjust = 0.5),
    axis.text.x = element_text(size = 10, vjust = 0.5),
    axis.text.y = element_text(size = 10),
    axis.title = element_text(size = 12, face = "bold")
  )

# ---- VALIDATION PLOT ----
# Shown as r, as in the paper, but computed as the square root of the
# adjusted R^2 of a linear fit: 0.9973, just below Pearson's r (0.9977).
r_value <- ground_truth_meta %>%
  lm(mouse_fraction ~ Factor.Value.mouse.fraction., data = .) |>
  summary() |>
  {
    \(x) sqrt(x$adj.r.squared)
  }()

p1 <- ground_truth_meta |>
  ggplot(aes(Factor.Value.mouse.fraction., mouse_fraction)) +
  geom_line() +
  geom_point() +
  geom_errorbar(
    aes(
      ymin = mouse_fraction - sem_mouse_signal,
      ymax = mouse_fraction + sem_mouse_signal
    ),
    width = 5,
    alpha = 0.8
  ) +
  geom_abline(intercept = 0, slope = 1, color = "grey") +
  scale_y_continuous(limits = c(-3, 103), breaks = seq(0, 100, 10)) +
  scale_x_continuous(limits = c(-3, 103), breaks = seq(0, 100, 10)) +
  labs(
    x = "Mouse fraction (ground truth) [%]",
    y = "Mouse fraction (predicted) [%]"
  ) +
  annotate(
    geom = "text",
    x = 10,
    y = 100,
    size = 5,
    label = paste("r == ", round(r_value, 3)),
    parse = TRUE
  ) +
  custom_theme

ggsave(
  file.path(OUT_PATH, "ground_truth_validation.pdf"),
  p1,
  width = 5,
  height = 5
)
ggsave(
  file.path(OUT_PATH, "ground_truth_validation.png"),
  p1,
  width = 5,
  height = 5,
  dpi = 150
)
message("--- Ground truth validation plot saved to 'out/' ---")
