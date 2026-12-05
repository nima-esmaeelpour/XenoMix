# ---- PLATFORM DETECTION ----

# Interspecies probes that are on HM450 and EPICv2 but were dropped from
# EPICv1, so `epic_v1_manifest` lacks them. Values from Illumina's HM450
# manifest (hg19); probe sequences and colour channels are identical to
# the EPICv2 probes.
hm450_interspecies_manifest <- data.frame(
  IlmnID = c("cg18013519", "cg25126456"),
  CHR = c("4", "12"),
  MAPINFO = c(6473964L, 4382105L),
  Next_Base = c("T", "C"),
  Color_Channel = c("Red", "Grn")
)

#' Resolve platform and return manifest and interspecies probes
#'
#' EPICv2 is identified by its unique probe count (937,690) and carries all
#' 15 interspecies probes.
#'
#' EPICv1 (~866k probes) and HM450 (~485k probes) each carry 11 of the 15,
#' but not the same 11: 9 are on both arrays, 2 only on EPICv1 and 2 only
#' on HM450. Both arrays use the EPICv1 Type I manifest, extended by the
#' two HM450-only interspecies probes, as a look-up superset. Shared probes
#' have identical colour-channel assignments, and `filter_type_I_probes()`
#' keeps only the probes present on the actual array.
#'
#' @param df Raw probe-level data frame
#' @param sample_name Character scalar identifying the sample
#' @return List with manifest and interspecies_probes
#' @noRd
resolve_platform <- function(df, sample_name) {
  n <- nrow(df)

  # EPICv2 has a distinct probe set and its own interspecies probes

  if (n == 937690) {
    return(list(
      manifest = epic_v2_manifest,
      interspecies_probes = interspecies_probes_v2
    ))
  }

  # EPICv1 and HM450 — warn if the probe count is outside the
  # expected range for either platform (~485k for HM450, ~866k for EPICv1)
  if (n < 400000 || n > 900000) {
    warning(sprintf(
      "Sample '%s': unexpected probe count (%d). Assuming EPICv1/HM450 probe set.",
      sample_name, n
    ), call. = FALSE)
  }

  list(
    manifest = rbind(epic_v1_manifest, hm450_interspecies_manifest),
    interspecies_probes = interspecies_probes_v1
  )
}
