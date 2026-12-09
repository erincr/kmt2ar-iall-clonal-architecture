# Shared setup for every figure script: config, libraries, constants, plot style,
# and plotting helpers. Scripts are run from the repository root (paper_code/).

source("config.R")   # DIR_15P1, DIR_0232, PATH_TRACKABLE, TABPFN_PYTHON, FONT_FILE

library(data.table)
library(ggplot2)

source("R/v_locs.R")   # provides key_v() and vorder_lookup (vkey, v_position)

DIR_OUT <- "output"
dir.create(DIR_OUT, showWarnings = FALSE, recursive = TRUE)

# ============================================================================
# Global configuration & style
# ============================================================================
FDR_SCOPE        <- "all_pairs"  # "all_pairs" (BH over every pair) or "ref_only"
BRACKET_ANCHOR_Q <- 0.95
STAR_ANNOTATE    <- TRUE
STAR_BREAKS      <- c(`***` = 0.001, `**` = 0.01, `*` = 0.05)
STAR_CAPTION     <- "significance: * < 0.05   ** < 0.01   *** < 0.001"
SEED             <- 12345
set.seed(SEED)

SG_LEVELS        <- c("KMT2A-R", "ETV6::RUNX1", "DT", "Neutral")
SG_LEVELS_ALL    <- c(SG_LEVELS, "Hypodiploid", "BCR::ABL1", "Incomplete info.")
SG_LEVELS_INFANT <- c("KMT2A-R", "KMT2A-G")
REF_GROUP        <- "KMT2A-R"

TP_LEVELS_INFANT <- c("Dx", "EOI", "Relapse")
TP_LEVELS_PED    <- c("Dx", "EOI")
TP_FILL          <- c("Dx" = "grey85", "EOI" = "grey55", "Relapse" = "grey30")

MODEL_COLOURS <- c(
  "Lasso"              = "#0072B2",
  "Elastic-net (0.75)" = "#D55E00",
  "Random forest"      = "#009E73",
  "XGBoost"            = "#CC79A7",
  "TabPFN"             = "#E69F00"
)

STYLE <- list(
  base_size     = 11,
  point_alpha   = 0.22,
  point_size    = 0.9,
  jitter_width  = 0.20,
  jitter_colour = "grey25",
  box_colour    = "grey15",
  box_linewidth = 0.45,
  box_fatten    = 1.60,
  box_width     = 0.50,
  signif_colour = "grey30",
  signif_text   = 2.7,
  signif_step   = 0.06,
  signif_tip    = 0.30,
  border_colour = "grey70"
)

theme_kmt2a <- function(base_size = STYLE$base_size) {
  theme_minimal(base_size = base_size) +
    theme(
      panel.grid.minor   = element_blank(),
      panel.grid.major.x = element_blank(),
      panel.border       = element_rect(colour = STYLE$border_colour, fill = NA),
      plot.title         = element_text(face = "plain", size = base_size + 1),
      plot.subtitle      = element_text(size = base_size - 2, colour = "grey40"),
      strip.text         = element_text(size = base_size - 1),
      axis.text.x        = element_text(size = base_size - 2),
      legend.position    = "right"
    )
}
theme_set(theme_kmt2a())

# ============================================================================
# Shared helpers
# ============================================================================
# Both DJ weightings in one table: read-weighted and per-sequence.
dj_fraction_both <- function(dt, by = "patient_id") {
  dt[, .(frac_dj_reads = sum(count[cloneResolved == "DJ"]) / sum(count),
         frac_dj_seq   = mean(cloneResolved == "DJ")),
     by = by]
}

# Named vector mapping each subgroup -> "subgroup\nn=<# patients>".
label_map <- function(subgroup, patient_id, levels) {
  f   <- droplevels(factor(subgroup, levels = levels))
  d   <- data.table(g = f, pid = patient_id)
  cnt <- d[, .(n = uniqueN(pid)), by = g]
  n   <- cnt$n[match(levels(f), cnt$g)]
  setNames(sprintf("%s\nn=%d", levels(f), n), levels(f))
}

# Attach a labelled x-axis factor (`xlab`) + raw name (`base`) to a table.
attach_xlab <- function(dt, levels, subgroup_col = "subgroup") {
  dt <- copy(dt)
  dt[, base := as.character(get(subgroup_col))]
  lm <- label_map(dt[[subgroup_col]], dt$patient_id, levels)
  dt[, xlab := factor(lm[base], levels = lm)]
  dt[]
}

# base subgroup name -> x-axis index (strips the "\nn=" suffix from levels).
x_index_map <- function(f) setNames(seq_along(levels(f)), sub("\n.*$", "", levels(f)))
