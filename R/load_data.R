# Data loaders shared by the figure scripts. Requires R/setup.R.

# Only the columns the plots use; the full caches do not fit in memory twice.
COLS <- c("patient_id", "count", "cloneResolved", "vGeneName", "jGeneName",
          "sequenceStatus", "dj_stem")

INFANT_STATUS_FILE <- "AALL23B1-Q Biology Protocol USI list - AALL15P1 iALL samples - KMT2A status.csv"

# ---- 15P1 (infant) ----
# KMT2A status per infant: KMT2A-R or KMT2A-G (germline).
load_sg_infant <- function() {
  i_kmt2a <- fread(file.path(DIR_15P1, INFANT_STATUS_FILE))[
    PatientUSI != "", .(patient_id = PatientUSI, kmt2ar = `KMT2A Status` == "KMT2A-R")]
  sg <- i_kmt2a[, .(patient_id, subgroup = fifelse(kmt2ar, "KMT2A-R", "KMT2A-G"))]
  sg[, subgroup := factor(subgroup, levels = SG_LEVELS_INFANT)]
  sg[]
}

# One infant cache timepoint ("dx", "eoi", "rel"), IgH only (IGH, IGH_D). The
# cache also holds IGK/IGL; dropping them gives DJ fractions and usage features
# the same (IgH-only) denominator as the non-infant data.
read_igh <- function(tp) {
  fread(file.path(DIR_15P1, "cache", paste0(tp, ".csv")), select = c(COLS, "locus"))[
    locus %chin% c("IGH", "IGH_D")][, locus := NULL][]
}

# ---- 0232/0331 (non-infant) ----
# Cytogenetic subgroup: single-lesion assignment; untested markers or iAMP21 ->
# "Incomplete info.", and "Neutral" requires every marker tested negative.
load_cyto_info <- function() {
  p_metadata <- data.table(readxl::read_xlsx(file.path(DIR_0232, "AALL0232_AALL0331_metadata.xlsx")))
  cyto_info <- p_metadata[, .(patient_id = usi, tel_aml1, DT, hypodiploid, mll, bcr_abl1, iAMP21)]
  marker_cols <- c("tel_aml1", "DT", "hypodiploid", "bcr_abl1", "mll")
  cyto_info[, n_lesion   := rowSums(.SD == 1, na.rm = TRUE), .SDcols = marker_cols]
  cyto_info[, n_untested := rowSums(is.na(.SD)),             .SDcols = marker_cols]
  cyto_info[, has_iamp21 := !is.na(iAMP21) & iAMP21 == 1]
  cyto_info[, subgroup := fcase(
    is.na(mll) | has_iamp21,           "Incomplete info.",
    mll         == 1 & n_lesion == 1,  "KMT2A-R",
    tel_aml1    == 1 & n_lesion == 1,  "ETV6::RUNX1",
    DT          == 1 & n_lesion == 1,  "DT",
    hypodiploid == 1 & n_lesion == 1,  "Hypodiploid",
    bcr_abl1    == 1 & n_lesion == 1,  "BCR::ABL1",
    n_lesion == 0 & n_untested == 0,   "Neutral",
    default = "Incomplete info.")]
  cyto_info[, .(patient_id, subgroup)]
}

# Non-infant caches with subgroup attached. Returns list(dx, eoi, sg_ped), where
# sg_ped holds the patients in the four analysed subgroups (SG_LEVELS) at Dx.
load_noninfant <- function(timepoints = c("dx", "eoi")) {
  cyto_info <- load_cyto_info()
  out <- lapply(setNames(timepoints, timepoints), function(tp) {
    d <- fread(file.path(DIR_0232, "cache", paste0(tp, ".csv")), select = COLS)
    d <- merge(d, cyto_info, all.x = TRUE)
    d[, subgroup := factor(subgroup, levels = SG_LEVELS_ALL)]
    d[]
  })
  if (!is.null(out$dx)) out$sg_ped <- unique(out$dx[subgroup %in% SG_LEVELS, .(patient_id, subgroup)])
  out
}
