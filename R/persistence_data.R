# Raw AALL15P1 repertoires (Dx, EOI, relapse) with trackable flags, DJ stems and
# IMGT V positions, for the persistence plots (Fig. 4E). Requires R/setup.R
# (config: DIR_15P1, PATH_TRACKABLE; v_locs: key_v, vorder_lookup).

# Read one Adaptive .tsv (skip the # header, pull a few metadata fields).
parse_adaptive <- function(filepath) {
  lines <- readLines(filepath, n = 50)
  meta_lines <- lines[grepl("^#", lines)]
  meta_str <- paste(meta_lines, collapse = "#")

  metadata <- list()
  for (key in c("entropy", "clonality", "estTotalNucleatedCells")) {
    m <- regmatches(meta_str, regexpr(paste0(key, "=[0-9.eE+-]+"), meta_str))
    if (length(m) == 1) metadata[[key]] <- as.numeric(sub(".*=", "", m))
  }

  dt <- fread(filepath, skip = length(meta_lines))
  setattr(dt, "metadata", metadata)
  dt
}

prep_v_position <- function(dt, pattern, loc, v_pos) {
  dt[, vShortName := gsub(pattern, "", clean_vGeneName)]
  dt[, bestvGeneName := vShortName]
  dt[(bestvGeneName == "") & (vGeneNameTies != ""),
     bestvGeneName := gsub(loc, "", sub(",.*", "", vGeneNameTies))]
  dt[, bestvGeneName := gsub("(?<=[^0-9])0+", "", bestvGeneName, perl = TRUE)]

  dt[, vkey := key_v(vShortName)]

  dt <- as.data.table(merge(dt, v_pos, by = "vkey", all.x = TRUE))
  dt[bestvGeneName == "", v_position := 0]
  dt[vShortName == "", v_position := min(dt$v_position, na.rm = TRUE) - 25]

  dt[, vkey := NULL]
  dt
}

# All three timepoints for one locus ("IGH" = IGH + IGH_D), stacked.
prep_base_data <- function(loc, dx_data, relapse_data, eoi_data, v_pos) {
  if (loc == "IGH") {
    dx_H  <- dx_data[locus %in% c("IGH", "IGH_D")]
    rel_H <- relapse_data[locus %in% c("IGH", "IGH_D")]
    eoi_H <- eoi_data[locus %in% c("IGH", "IGH_D")]
    pattern <- "IGH"
  } else {
    dx_H  <- dx_data[locus == loc]
    rel_H <- relapse_data[locus == loc]
    eoi_H <- eoi_data[locus == loc]
    pattern <- loc
  }

  dx_H  <- prep_v_position(dx_H,  pattern, loc, v_pos)
  rel_H <- prep_v_position(rel_H, pattern, loc, v_pos)
  eoi_H <- prep_v_position(eoi_H, pattern, loc, v_pos)

  dx_H[,  timepoint := "Diagnosis"]
  rel_H[, timepoint := "Relapse"]
  eoi_H[, timepoint := "EOI"]
  combined <- rbindlist(list(dx_H, rel_H, eoi_H), fill = TRUE)
  combined[, timepoint := factor(timepoint, levels = c("Diagnosis", "EOI", "Relapse"))]

  list(combined = combined)
}

load_data <- function() {
  repertoire_dir <- file.path(DIR_15P1, "AALL15P1 Sorted", "Clone ID - Dx")
  relapse_dir    <- file.path(DIR_15P1, "AALL15P1 Sorted", "Relapse")
  eoi_dir        <- file.path(DIR_15P1, "AALL15P1 Sorted", "EOI")

  read_timepoint <- function(dir) {
    files <- list.files(dir, pattern = "\\.tsv$", full.names = TRUE)
    rbindlist(lapply(files, function(f) {
      dt <- parse_adaptive(f); meta <- attr(dt, "metadata")
      dt[, `:=`(
        sample_id                  = tools::file_path_sans_ext(basename(f)),
        file_entropy               = meta[["entropy"]]               %||% NA_real_,
        file_clonality             = meta[["clonality"]]             %||% NA_real_,
        file_total_nucleated_cells = meta[["estTotalNucleatedCells"]] %||% NA_real_
      )]
      dt
    }), fill = TRUE)
  }

  dx_data      <- read_timepoint(repertoire_dir)
  dx_data      <- dx_data[!grepl("CloneID-1", sample_id)]
  dx_data[,      patient_id      := gsub("-CloneID", "", sample_id)]
  dx_data[,      clean_vGeneName := vGeneName]

  relapse_data <- read_timepoint(relapse_dir)
  relapse_data[, patient_id      := gsub("-Relapse", "", sample_id)]
  relapse_data[, clean_vGeneName := vGeneName]

  eoi_data     <- read_timepoint(eoi_dir)
  eoi_data[,     patient_id      := gsub("-MRD", "", sample_id)]
  eoi_data[,     clean_vGeneName := vGeneName]

  # Trackable calls per (patient, sequence, timepoint). Duplicate rows are
  # collapsed with any(), so any TRUE call for that triple marks it trackable.
  trackable_list <- fread(PATH_TRACKABLE)
  simple.trackable_list <- trackable_list[, .(trackable = any(Trackable == TRUE)),
                                          by = .(patient_id = CustomerSubjectId,
                                                 nucleotide = DominantSequence,
                                                 timepoint  = substring(CustomerSpecimenId, 8))]
  simple.trackable_list <- simple.trackable_list[trackable == TRUE]

  dx_data      <- merge(dx_data,      simple.trackable_list[timepoint == "CloneID", ], all.x = TRUE, by = c("patient_id", "nucleotide"))
  dx_data[is.na(trackable),      trackable := FALSE]
  relapse_data <- merge(relapse_data, simple.trackable_list[timepoint == "Relapse", ], all.x = TRUE, by = c("patient_id", "nucleotide"))
  relapse_data[is.na(trackable), trackable := FALSE]
  eoi_data     <- merge(eoi_data,     simple.trackable_list[timepoint == "MRD", ], all.x = TRUE, by = c("patient_id", "nucleotide"))
  eoi_data[is.na(trackable),     trackable := FALSE]

  add_dj_stem <- function(dt) {
    dt[, dj_stem := paste0(substr(nucleotide, jIndex + 1 - 6, jIndex), "_", jGeneName)]
    invisible(dt)
  }
  add_dj_stem(dx_data)
  add_dj_stem(relapse_data)
  add_dj_stem(eoi_data)

  list(dx = dx_data, relapse = relapse_data, eoi = eoi_data, v_pos = vorder_lookup)
}
