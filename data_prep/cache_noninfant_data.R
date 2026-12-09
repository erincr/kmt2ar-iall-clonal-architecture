# Build the AALL0232/AALL0331 (non-infant) repertoire cache used by the figure
# scripts: <DIR_0232>/cache/{dx,eoi}.csv, one row per sequence, with patient_id,
# sample metadata and the DJ stem. These exports are IgH only.
# Reads the Adaptive exports in <DIR_0232>/Sorted/ (top-level .tsv files only).
# Run once, from paper_code/:  Rscript data_prep/cache_noninfant_data.R
# An optional argument writes the cache to another folder instead.

library(data.table)

source("config.R")   # DIR_0232

args    <- commandArgs(trailingOnly = TRUE)
out_dir <- if (length(args)) args[1] else file.path(DIR_0232, "cache")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
WRITE.LOC.DX  <- file.path(out_dir, "dx.csv")
WRITE.LOC.EOI <- file.path(out_dir, "eoi.csv")

base_dir <- file.path(DIR_0232, "Sorted")
dx_dir   <- file.path(base_dir, "Dx - clonality D0")
eoi_dir  <- file.path(base_dir, "EOI - MRD tracking D28")

keep_cols <- c("nucleotide", "aminoAcid",
               "vGeneName", "vGeneNameTies",
               "jGeneName", "jIndex",
               "n1Index", "n1Insertion",
               "n2Index", "n2Insertion",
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

write_streamed <- function(files, out) {
  if (file.exists(out)) file.remove(out)
  ord <- c(keep_cols, "sample_id",
           "file_entropy", "file_clonality", "file_total_nucleated_cells",
           "patient_id", "dj_stem")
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
    add_dj_stem(dt)
    setcolorder(dt, ord)
    fwrite(dt, out, append = file.exists(out))
    rm(dt)
  }
}

write_streamed(list.files(dx_dir,  pattern = "\\.tsv$", full.names = TRUE), WRITE.LOC.DX)
print("DX DONE")
write_streamed(list.files(eoi_dir, pattern = "\\.tsv$", full.names = TRUE), WRITE.LOC.EOI)
print("EOI DONE")
