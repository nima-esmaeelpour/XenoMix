# ---- PLATFORM DETECTION ----

# R/sysdata.rda holds `epic_v1_manifest` and `epic_v2_manifest`, the Type I
# probes taken by hand from Illumina's EPIC v1 and EPICv2 product manifests
# (only IlmnID and Color_Channel are used), and the IDs of the 15
# interspecies probes as each array names them (`interspecies_probes_v1`,
# `interspecies_probes_v2`).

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
#' The platform is the one sesame recorded when it read the IDAT files.
#' EPICv2 carries all 15 interspecies probes.
#'
#' EPICv1 (~866k probes) and HM450 (~485k probes) each carry 11 of the 15,
#' but not the same 11: 9 are on both arrays, 2 only on EPICv1 and 2 only
#' on HM450. Both arrays use the EPICv1 Type I manifest, extended by the
#' two HM450-only interspecies probes, as a look-up superset. Shared probes
#' have identical colour-channel assignments, and `filter_type_I_probes()`
#' keeps only the probes present on the actual array.
#'
#' Other arrays (e.g. MSA, or mouse and mammal arrays) are not supported.
#'
#' @param df Probe-level `SigDF` from sesame
#' @param sample_name Character scalar identifying the sample
#' @return List with manifest and interspecies_probes
#' @noRd
resolve_platform <- function(df, sample_name) {
  platform <- sesame::sdfPlatform(df)

  # EPICv2 has a distinct probe set and its own interspecies probes
  if (identical(platform, "EPICv2")) {
    return(list(
      manifest = epic_v2_manifest,
      interspecies_probes = interspecies_probes_v2
    ))
  }

  if (isTRUE(platform %in% c("EPIC", "HM450"))) {
    return(list(
      manifest = rbind(epic_v1_manifest, hm450_interspecies_manifest),
      interspecies_probes = interspecies_probes_v1
    ))
  }

  stop(sprintf(
    paste(
      "Sample '%s': unsupported array platform '%s'.",
      "XenoMix supports 450k (HM450), EPIC and EPICv2."
    ),
    sample_name, toString(platform)
  ), call. = FALSE)
}
