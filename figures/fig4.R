# Figure 4E: DJ-stem persistence plots with event times, 6 KMT2A-R infants with
# matched Dx / EOI / R/R samples, grouped by clonal-dynamics pattern.
# Also writes Fig. S8B: the same layout for the 3 KMT2A-R infants with Dx and R/R
# samples but no EOI.
# Run from paper_code/.

source("R/setup.R")
source("R/persistence_data.R")
source("R/persistence_plot.R")
library(readxl)

library(showtext)
PLOT_FONT <- ""
if (!is.null(FONT_FILE) && file.exists(FONT_FILE)) {
  font_add("PlotFont", regular = FONT_FILE)
  PLOT_FONT <- "PlotFont"
}
showtext_auto()
showtext_opts(dpi = 300)

# ── Inputs (KMT2A status / outcome metadata) ─────────────────────────────────
status_file  <- file.path(DIR_15P1, "AALL23B1-Q Biology Protocol USI list - AALL15P1 iALL samples - KMT2A status.csv")
outcome_file <- file.path(DIR_15P1, "AALL23B1_Q_data.xlsx")

dat <- load_data()

kmt2a_status     <- fread(status_file)
kmt2a_r_patients <- kmt2a_status[`KMT2A Status` == "KMT2A-R", PatientUSI]

oc <- data.table(read_excel(outcome_file))
patient_outcome <- oc[, .(patient_id = usi, outcomes = event)]

kmt2a_labels <- unique(dat$dx[, .(patient_id,
                                  kmt2a = fifelse(patient_id %in% kmt2a_r_patients, "KMT2A-R", "KMT2A-G"))])

# ── Fig. 4E: 6 patients, 3 clonal-dynamics patterns ──────────────────────────
category_order <- c(PAYPED = "Persistence",
                    PAZBSZ = "Evolution",  PAYWJZ = "Evolution",
                    PAYNPZ = "Replacement", PAYZWN = "Replacement", PAZAVL = "Replacement")

p_4e <- plot_persistence_with_events(
  dat             = dat,
  event_dt        = oc[usi %in% names(category_order), .(usi, event, EFSX1)],
  kmt2a_labels    = kmt2a_labels,
  patient_outcome = patient_outcome,
  patient_ids     = names(category_order),
  patient_order   = names(category_order),
  pattern_labels  = category_order,
  show_patient_metadata = FALSE,
  font_family     = PLOT_FONT,
  width = 13,
  outfile         = file.path(DIR_OUT, "fig4e.pdf")
)

# ── Fig. S8B: same layout, 3 KMT2A-R patients with Dx and R/R samples but no EOI ──
pts <- c("PAYUPK", "PAZVLS", "PAYYBG")
p_dxrr <- plot_persistence_from_dx(
  dat             = dat,
  kmt2a_labels    = kmt2a_labels,
  patient_outcome = patient_outcome,
  patient_ids     = pts,
  patient_order   = pts,
  timepoints      = c("Diagnosis", "Relapse"),
  show_patient_metadata = FALSE,
  font_family     = PLOT_FONT,
  width  = 9,
  height = 2.5 + 0.85 * length(pts),
  outfile = file.path(DIR_OUT, "figS8b.pdf")
)
