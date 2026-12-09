# Figure 3A-D: KMT2A-R repertoire features after therapy.
#   3A  DJ-only fraction by timepoint, infants (KMT2A-R vs KMT2A-G within timepoint)
#   3B  DJ-only fraction, non-infant Dx vs EOI (paired, within subgroup)
#   3C  mean IGHV gene distance rank at EOI, infants (read-weighted; with/without IGHV6-1)
#   3D  IgH repertoire entropy, Dx vs R/R, KMT2A-R infants (paired)
# Run from paper_code/.

source("R/setup.R")
source("R/load_data.R")
source("R/v_rank.R")

# ============================================================================
# DJ-only fraction plot helpers (3A, 3B)
# Grouped DJ boxplot: x = subgroup, fill = timepoint, faceted by DJ weighting.
# brackets = "paired_tp":     Dx vs later timepoint within each subgroup (paired Wilcoxon)
# brackets = "across_groups": KMT2A-R vs other subgroup within each timepoint (rank-sum)
plot_dj_grouped <- function(dj_tbl, levels, title, y_free = FALSE,
                            brackets = c("paired_tp", "across_groups")) {
  brackets <- match.arg(brackets)
  d    <- attach_xlab(dj_tbl, levels)
  long <- melt(d, measure.vars = c("frac_dj_reads", "frac_dj_seq"),
               variable.name = "weighting", value.name = "frac_dj")
  long[, weighting := factor(weighting,
                             levels = c("frac_dj_reads", "frac_dj_seq"),
                             labels = c("read-weighted DJ", "per-sequence DJ"))]

  if (brackets == "across_groups") {
    ann <- dj_group_brackets(long)
    cat("\n", title, ": Wilcoxon rank-sum, KMT2A-R vs other, within timepoint (BH within each weighting)\n", sep = "")
    if (nrow(ann)) print(ann[, .(weighting, tp = tp_c, cmp = paste("KMT2A-R vs", group),
                                 n_ref, n_oth, p = signif(p, 2), q = signif(q, 2), label)])
    cap <- paste("Wilcoxon rank-sum, KMT2A-R vs KMT2A-G within each timepoint, BH-adjusted within each panel.",
                 "Relapse not tested (one KMT2A-G sample).",
                 " * <0.05  ** <0.01  *** <0.001  **** <0.0001")
  } else {
    ann <- dj_paired_brackets(long)
    cat("\n", title, ": paired Wilcoxon, Dx vs later timepoint (BH across the plot)\n", sep = "")
    if (nrow(ann)) print(ann[, .(weighting, subgroup = sub("\n.*", "", xlab), cmp = paste("Dx vs", t2),
                                 n_pairs, p = signif(p, 2), q = signif(q, 2), label)])
    cap <- paste("Paired Wilcoxon signed-rank vs diagnosis (patients sampled at both),",
                 "BH-adjusted.  * <0.05  ** <0.01  *** <0.001  **** <0.0001")
  }

  tip  <- 0.015
  ytop <- 1 + 0.08 * (max(c(0, ann$level)) + 0.6)
  # Every patient drawn behind the boxes; boxes are semi-transparent so the points show through.
  ggplot(long, aes(xlab, frac_dj, fill = tp)) +
    geom_point(position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.8, seed = SEED),
               alpha = 0.5, size = STYLE$point_size, colour = STYLE$jitter_colour,
               show.legend = FALSE) +
    geom_boxplot(outlier.shape = NA, position = position_dodge(width = 0.8),
                 width = 0.7, alpha = 0.6, colour = STYLE$box_colour,
                 linewidth = STYLE$box_linewidth) +
    geom_segment(data = ann, inherit.aes = FALSE, aes(x = xmin, xend = xmax, y = y, yend = y),
                 colour = STYLE$signif_colour, linewidth = 0.3) +
    geom_segment(data = ann, inherit.aes = FALSE, aes(x = xmin, xend = xmin, y = y, yend = y - tip),
                 colour = STYLE$signif_colour, linewidth = 0.3) +
    geom_segment(data = ann, inherit.aes = FALSE, aes(x = xmax, xend = xmax, y = y, yend = y - tip),
                 colour = STYLE$signif_colour, linewidth = 0.3) +
    geom_text(data = ann, inherit.aes = FALSE, aes(x = (xmin + xmax) / 2, y = y, label = label),
              vjust = -0.3, size = STYLE$signif_text, colour = STYLE$signif_colour) +
    scale_fill_manual(values = TP_FILL) +
    facet_wrap(~ weighting, scales = if (y_free) "free_y" else "fixed") +
    coord_cartesian(ylim = c(0, ytop), clip = "off") +
    labs(x = NULL, y = "DJ-only fraction", fill = "Timepoint", title = title, caption = cap) +
    theme(axis.text.x  = element_text(size = STYLE$base_size - 3),
          plot.caption = element_text(hjust = 0, colour = "grey30", size = 7))
}

# Within each subgroup and weighting: Dx vs each later timepoint, paired
# Wilcoxon signed-rank on patients sampled at both (>= min_pairs). Returns one
# row per bracket with x positions matching position_dodge(width = 0.8).
dj_paired_brackets <- function(long, min_pairs = 3, dodge = 0.8) {
  later <- setdiff(levels(droplevels(long$tp)), "Dx")
  ann <- rbindlist(lapply(later, function(t2) long[, {
    w <- dcast(.SD[tp %in% c("Dx", t2)], patient_id ~ tp, value.var = "frac_dj")
    if (!all(c("Dx", t2) %in% names(w))) NULL else {
      w <- w[!is.na(Dx) & !is.na(get(t2))]
      if (nrow(w) < min_pairs) NULL else
        .(t2 = t2, n_pairs = nrow(w),
          p = wilcox.test(w$Dx, w[[t2]], paired = TRUE, exact = FALSE)$p.value)
    }
  }, by = .(weighting, xlab)]))
  if (!nrow(ann)) return(data.table(weighting = factor(), xlab = factor(), xmin = numeric(),
                                    xmax = numeric(), y = numeric(), level = integer(),
                                    label = character()))
  ann[, q := p.adjust(p, method = "BH")]
  ann[, label := fifelse(q < 1e-4, "****", fifelse(q < 1e-3, "***",
                 fifelse(q < 1e-2, "**", fifelse(q < 0.05, "*", "ns"))))]

  # dodge offsets: boxes at each x are spread over the timepoints present there
  present <- unique(long[!is.na(frac_dj), .(xlab, tp)])[order(xlab, tp)]
  present[, `:=`(j = seq_len(.N), k = .N), by = xlab]
  present[, off := (j - (k + 1) / 2) * dodge / k]
  pos <- function(x, t) as.integer(x) + present[data.table(xlab = x, tp = t), on = .(xlab, tp), off]
  ann[, `:=`(xmin = pos(xlab, "Dx"), xmax = pos(xlab, t2), level = match(t2, later))]
  ann[, y := 1 + 0.08 * level]
  ann[]
}

# KMT2A-R vs each other subgroup, within timepoint and weighting. Unpaired Wilcoxon
# rank-sum; BH within each weighting (facet). Groups with < min_n patients (e.g.
# KMT2A-G at relapse, n=1) are not tested.
dj_group_brackets <- function(long, ref = "KMT2A-R", min_n = 3, dodge = 0.8) {
  tps    <- levels(droplevels(long$tp))
  others <- setdiff(unique(as.character(long$base)), ref)

  ann <- rbindlist(lapply(others, function(o) rbindlist(lapply(tps, function(tpk)
    long[tp == tpk & base %chin% c(ref, o) & !is.na(frac_dj), {
      a <- frac_dj[base == ref]; b <- frac_dj[base == o]
      if (length(a) < min_n || length(b) < min_n) NULL else
        .(group = o, tp_c = tpk, n_ref = length(a), n_oth = length(b),
          p = wilcox.test(a, b, exact = FALSE)$p.value)
    }, by = weighting]), fill = TRUE)), fill = TRUE)
  if (!nrow(ann)) return(data.table(weighting = factor(), xmin = numeric(), xmax = numeric(),
                                    y = numeric(), level = integer(), label = character()))

  ann[, q := p.adjust(p, method = "BH"), by = weighting]
  ann[, label := fifelse(q < 1e-4, "****", fifelse(q < 1e-3, "***",
                                                   fifelse(q < 1e-2, "**", fifelse(q < 0.05, "*", "ns"))))]

  # box centres: category index + dodge offset among the timepoints present there
  present <- unique(long[!is.na(frac_dj), .(xlab, base, tp)])[order(xlab, tp)]
  present[, `:=`(j = seq_len(.N), k = .N), by = xlab]
  P <- present[, .(base, tp = as.character(tp),
                   x = as.integer(xlab) + (j - (k + 1) / 2) * dodge / k)]
  ann[, xmin := P[data.table(base = ref,   tp = tp_c), on = .(base, tp), x]]
  ann[, xmax := P[data.table(base = group, tp = tp_c), on = .(base, tp), x]]
  ann[, level := match(tp_c, tps)]
  ann[, y := 1 + 0.08 * level]
  ann[]
}

# ============================================================================
# Figure 3A: infants, DJ-only fraction by timepoint
# PAYMDR is excluded at relapse: their sample is not from a relapse.
# ============================================================================
sg_infant <- load_sg_infant()
dx_i_data <- read_igh("dx")
eo_i_data <- read_igh("eoi")
re_i_data <- read_igh("rel")[patient_id != "PAYMDR"]

dj_i <- rbindlist(list(
  dj_fraction_both(dx_i_data)[, tp := "Dx"],
  dj_fraction_both(eo_i_data)[, tp := "EOI"],
  dj_fraction_both(re_i_data)[, tp := "Relapse"]
))
dj_i <- merge(dj_i, sg_infant, by = "patient_id")
dj_i[, tp := factor(tp, levels = TP_LEVELS_INFANT)]

p_3a <- plot_dj_grouped(dj_i, SG_LEVELS_INFANT, "15P1: DJ-only fraction by timepoint",
                        brackets = "across_groups")
ggsave(file.path(DIR_OUT, "fig3a.pdf"), p_3a, width = 7, height = 4)

# ============================================================================
# Figure 3C: infants, mean IGHV rank at EOI (read-weighted)
# ============================================================================
vt_3c <- v_rank_tables(eo_i_data, sg_infant, SG_LEVELS_INFANT, weighted = TRUE)
tests_3c <- v_rank_tests(vt_3c)
cat("\nFig 3C: infant EOI mean IGHV rank (read-weighted), Wilcoxon\n"); print(tests_3c)
dir.create(file.path(DIR_OUT, "stats"), showWarnings = FALSE)
fwrite(tests_3c, file.path(DIR_OUT, "stats", "fig3c_tests.csv"))

p_3c <- plot_v_rank(vt_3c$with61, vt_3c$no61,
                    title = "Infant KMT2A: End of induction",
                    subtitle = "Usage measured by read count")
set.seed(SEED)
ggsave(file.path(DIR_OUT, "fig3c.pdf"), p_3c, width = 8, height = 5)

rm(dx_i_data, eo_i_data, re_i_data); invisible(gc())

# ============================================================================
# Figure 3B: non-infants, DJ-only fraction at Dx vs EOI
# ============================================================================
p_data <- load_noninfant(c("dx", "eoi"))
dj_p <- rbindlist(list(
  dj_fraction_both(p_data$dx)[,  tp := "Dx"],
  dj_fraction_both(p_data$eoi)[, tp := "EOI"]
))
p_pinfo <- unique(p_data$dx[, .(patient_id, subgroup)])
dj_p <- merge(dj_p, p_pinfo, by = "patient_id", all.x = TRUE)
dj_p[, `:=`(tp       = factor(tp, levels = TP_LEVELS_PED),
            subgroup = factor(subgroup, levels = SG_LEVELS_ALL))]

p_3b <- plot_dj_grouped(dj_p[subgroup %in% SG_LEVELS], SG_LEVELS,
                        "0232/0331: DJ-only fraction by timepoint")
ggsave(file.path(DIR_OUT, "fig3b.pdf"), p_3b, width = 11, height = 5)

rm(p_data); invisible(gc())

# ============================================================================
# Figure 3D: KMT2A-R infants, repertoire entropy at Dx vs relapse
# Only KMT2A-R infants with both a Dx and a relapse sample. One patient is excluded:
# their "relapse" sample is not from a relapse (the patient did not relapse),
# leaving 9 pairs.
# ============================================================================
shannon <- function(x) { p <- x / sum(x); -sum(p * log2(p)) }

# Clone-level (nucleotide) counts, IgH only, KMT2A-R infants only
kr_inf <- setdiff(sg_infant[subgroup == "KMT2A-R", patient_id], "PAYMDR")
read_clones <- function(f, keep) {
  d <- fread(f, select = c("patient_id", "nucleotide", "count", "locus"))
  d <- d[patient_id %in% keep & locus %chin% c("IGH", "IGH_D")]
  d[count > 0, .(count = sum(count)), by = .(patient_id, nucleotide)]
}
ent_3d <- rbindlist(lapply(c(Dx = "dx.csv", Relapse = "rel.csv"), function(f)
  read_clones(file.path(DIR_15P1, "cache", f), kr_inf)[, .(H = shannon(count)), by = patient_id]),
  idcol = "tp")

w_3d <- dcast(ent_3d, patient_id ~ tp, value.var = "H")[complete.cases(Dx, Relapse)]
pval_3d <- wilcox.test(w_3d$Dx, w_3d$Relapse, paired = TRUE, exact = FALSE)$p.value
cat("\nFig 3D: KMT2A-R paired Dx/relapse entropy\n"); print(w_3d)
cat(sprintf("n = %d pairs; declined in %d; paired Wilcoxon p = %.2g\n",
            nrow(w_3d), sum(w_3d$Relapse < w_3d$Dx), pval_3d))

pw_3d <- melt(w_3d, id.vars = "patient_id", variable.name = "tp", value.name = "H")
pw_3d[, tp := factor(tp, levels = c("Dx", "Relapse"))]

p_3d <- ggplot(pw_3d, aes(tp, H)) +
  geom_line(aes(group = patient_id), colour = "grey60", linewidth = 0.35, alpha = 0.5) +
  geom_point(colour = "grey30", size = 1.6, alpha = 0.5) +
  geom_boxplot(outlier.shape = NA, fill = "grey90", alpha = 0.6, colour = "grey15",
               width = 0.45, linewidth = 0.5) +
  labs(x = NULL, y = "Shannon entropy (bits)",
       title = "KMT2A-R infants: repertoire entropy",
       subtitle = sprintf("n = %d paired patients; paired Wilcoxon p = %.2g",
                          nrow(w_3d), pval_3d))
ggsave(file.path(DIR_OUT, "fig3d.pdf"), p_3d, width = 3.5, height = 4)
