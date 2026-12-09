# Build the AALL15P1 (infant) repertoire cache used by the figure scripts:
# <DIR_15P1>/cache/{dx,eoi,rel}.csv, one row per sequence, all loci, with
# patient_id, sample metadata and the DJ stem. EOI is bone marrow only (PB files
# are skipped). Run once, from paper_code/.

library(data.table)

source("config.R")   # DIR_15P1

dir.create(file.path(DIR_15P1, "cache"), showWarnings = FALSE)
WRITE.LOC.DX  <- file.path(DIR_15P1, "cache/dx.csv")
WRITE.LOC.EOI <- file.path(DIR_15P1, "cache/eoi.csv")
WRITE.LOC.REL <- file.path(DIR_15P1, "cache/rel.csv")

base_dir <- file.path(DIR_15P1, "AALL15P1 Sorted")
dx_dir   <- file.path(base_dir, "Clone ID - Dx")
eoi_dir  <- file.path(base_dir, "EOI")
rel_dir  <- file.path(base_dir, "Relapse")

keep_cols <- c("nucleotide", "aminoAcid",
               "vGeneName", "vGeneNameTies",
               "jGeneName", "jIndex",
               "n1Index", "n1Insertion",
               "n2Index", "n2Insertion",
               "locus",
               "sequenceStatus", "cloneResolved", "count")

# ---- read one Adaptive .tsv (skip # header, pull a few metadata fields) ----
parse_adaptive <- function(filepath, select = NULL) {
  lines      <- readLines(filepath, n = 50)
  meta_lines <- lines[grepl("^#", lines)]
  meta_str   <- paste(meta_lines, collapse = "#")
  metadata   <- list()
  for (key in c("entropy", "clonality", "estTotalNucleatedCells")) {
    m <- regmatches(meta_str, regexpr(paste0(key, "=[0-9.eE+-]+"), meta_str))
    if (length(m) == 1) metadata[[key]] <- as.numeric(sub(".*=", "", m))
  }
  dt <- if (is.null(select)) fread(filepath, skip = length(meta_lines))
  else                 fread(filepath, skip = length(meta_lines), select = select)
  setattr(dt, "metadata", metadata)
  dt
}

# ---- derived junction features ----
# DJ stem: the 6 nt immediately 5' of IGHJ, plus the IGHJ call.
add_dj_stem <- function(dt) {
  dt[, dj_stem := paste0(substr(nucleotide, jIndex + 1 - 6, jIndex), "_", jGeneName)]
  invisible(dt)
}

write_streamed <- function(files, out, derive = FALSE) {
  if (file.exists(out)) file.remove(out)
  ord <- c(keep_cols, "sample_id",
           "file_entropy", "file_clonality", "file_total_nucleated_cells",
           "patient_id")
  if (derive) ord <- c(ord, "dj_stem")
  for (f in files) {
    dt   <- parse_adaptive(f, select = keep_cols)
    meta <- attr(dt, "metadata")
    dt[, `:=`(
      sample_id                  = tools::file_path_sans_ext(basename(f)),
      file_entropy               = meta[["entropy"]]                %||% NA_real_,
      file_clonality             = meta[["clonality"]]              %||% NA_real_,
      file_total_nucleated_cells = meta[["estTotalNucleatedCells"]] %||% NA_real_,
      patient_id                 = sub("-.*", "", tools::file_path_sans_ext(basename(f)))
    )]
    if (derive) add_dj_stem(dt)
    setcolorder(dt, ord)
    fwrite(dt, out, append = file.exists(out))
    rm(dt)
  }
}

write_streamed(list.files(dx_dir,  pattern = "\\.tsv$", full.names = TRUE), WRITE.LOC.DX,  derive = TRUE)
print("DX DONE")
write_streamed(grep("-PB\\.tsv$", list.files(eoi_dir, pattern = "\\.tsv$", full.names = TRUE),
                    invert = TRUE, value = TRUE), WRITE.LOC.EOI, derive = TRUE)
print("EOI DONE")
write_streamed(list.files(rel_dir, pattern = "\\.tsv$", full.names = TRUE), WRITE.LOC.REL, derive = TRUE)
print("REL DONE")
