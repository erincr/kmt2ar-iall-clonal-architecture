# Mean IGHV gene distance rank (IMGT gene order; higher = more D-proximal) and
# the two-panel (with / without IGHV6-1) plot used for Figs. 3C, S5 and S7.
# Requires R/setup.R.

V_RANK_YLAB <- "mean IGHV rank\n(5' distal to 3' proximal)"

# Per-patient V-gene usage fractions (+ ranked locus position via v_locs.R).
#   weighted = TRUE  -> weight by read count
#   weighted = FALSE -> weight each unique sequence equally
v_usage <- function(dat, sg, weighted) {
  keep <- dat[patient_id %in% sg$patient_id & !vGeneName %chin% c("unresolved", "")]
  agg  <- if (weighted)
            keep[, .(w = sum(count)), by = .(vGeneName, patient_id)]
          else
            keep[, .(w = .N),         by = .(vGeneName, patient_id)]
  agg[, frac := w / sum(w), by = patient_id]
  agg[, vkey := key_v(vGeneName)]
  merge(agg, vorder_lookup, by = "vkey", all.x = TRUE)
}

# Usage-weighted mean IGHV rank per patient. drop_v61 = TRUE excludes IGHV6-1.
mean_v_pos <- function(u, sg, levels, drop_v61 = FALSE) {
  d <- u[!is.na(v_position)]
  if (drop_v61) d <- d[vkey != "6-1"]
  s <- d[, .(mean_v_pos = sum(frac * v_position) / sum(frac)), by = patient_id]
  merge(s, sg, by = "patient_id")[, subgroup := factor(subgroup, levels = levels)][]
}

# Both with/without-IGHV6-1 tables in one call.
v_rank_tables <- function(dat, sg, levels, weighted) {
  u <- v_usage(dat, sg, weighted = weighted)
  list(with61 = mean_v_pos(u, sg, levels, drop_v61 = FALSE),
       no61   = mean_v_pos(u, sg, levels, drop_v61 = TRUE))
}

# Significance stars for a vector of q- (or p-) values.
sig_stars <- function(q) {
  vapply(q, function(v) {
    if (is.na(v)) return("")
    hit <- names(STAR_BREAKS)[v < STAR_BREAKS]
    if (length(hit)) hit[which.min(STAR_BREAKS[hit])] else ""
  }, character(1))
}

# Pairwise BH-adjusted Wilcoxon vs a reference group. Returns g1 (== ref), g2, qval, label.
#   fdr = "all_pairs": BH over every pair, then keep the reference comparisons.
#   fdr = "ref_only" : BH over just the reference-vs-other tests.
annot_vs_ref <- function(value, group, ref = REF_GROUP, fdr = FDR_SCOPE, label_fmt = NULL) {
  g <- droplevels(factor(group))
  if (fdr == "all_pairs") {
    pw <- pairwise.wilcox.test(value, g, p.adjust.method = "BH")
    a  <- as.data.table(as.table(pw$p.value))
    setnames(a, 1:3, c("g2", "g1", "qval"))
    a  <- na.omit(a)
    a  <- a[g1 == ref | g2 == ref]
    a[g2 == ref, c("g1", "g2") := .(g2, g1)]     # orient so g1 == ref
    a  <- a[g1 == ref]
  } else {
    others <- setdiff(levels(g), ref)
    a <- rbindlist(lapply(others, function(o) data.table(
      g1 = ref, g2 = o,
      qval = wilcox.test(value[g == ref], value[g == o], exact = FALSE)$p.value)))
    a[, qval := p.adjust(qval, method = "BH")]
  }
  # One comparison => BH is a no-op, so it's a plain p-value; >1 => a q-value.
  prefix <- if (nrow(a) > 1) "q" else "p"
  if (is.null(label_fmt))
    a[, label := sprintf("%s = %s", prefix, formatC(qval, format = "g", digits = 2))]
  else
    a[, label := sprintf(label_fmt, qval)]
  if (STAR_ANNOTATE) a[, label := trimws(paste(label, sig_stars(qval)))]
  a[]
}

# Nested bracket y-positions: shortest span lowest so brackets never cross.
place_brackets <- function(ann, xmap, y_top, y_range, step_frac = STYLE$signif_step) {
  a <- copy(ann)
  a[, `:=`(xmin = pmin(xmap[g1], xmap[g2]),
           xmax = pmax(xmap[g1], xmap[g2]))]
  comps <- unique(a[, .(g1, g2, xmin, xmax)])
  comps[, span := xmax - xmin]
  setorder(comps, span)
  comps[, y := y_top + step_frac * y_range * seq_len(.N)]
  merge(a, comps[, .(g1, g2, y)], by = c("g1", "g2"))
}

# Bracket + label layers. `ann` needs columns xmin, xmax, y, label.
signif_layers <- function(ann, y_range, step_frac = STYLE$signif_step,
                          tip_frac = STYLE$signif_tip,
                          colour = STYLE$signif_colour, text_size = STYLE$signif_text) {
  tip <- tip_frac * step_frac * y_range
  list(
    geom_segment(data = ann, inherit.aes = FALSE,
                 aes(x = xmin, xend = xmax, y = y, yend = y),
                 colour = colour, linewidth = 0.3),
    geom_segment(data = ann, inherit.aes = FALSE,
                 aes(x = xmin, xend = xmin, y = y, yend = y - tip),
                 colour = colour, linewidth = 0.3),
    geom_segment(data = ann, inherit.aes = FALSE,
                 aes(x = xmax, xend = xmax, y = y, yend = y - tip),
                 colour = colour, linewidth = 0.3),
    geom_text(data = ann, inherit.aes = FALSE,
              aes(x = (xmin + xmax) / 2, y = y, label = label),
              vjust = -0.4, size = text_size, colour = colour)
  )
}

# Tests shown on a v-rank plot, as a table (printed and saved by the figure scripts).
v_rank_tests <- function(vt, ref = REF_GROUP, fdr = FDR_SCOPE) {
  rbind(annot_vs_ref(vt$with61$mean_v_pos, vt$with61$subgroup, ref, fdr)[, panel := "With IGHV6-1"],
        annot_vs_ref(vt$no61$mean_v_pos,   vt$no61$subgroup,   ref, fdr)[, panel := "Without IGHV6-1"]
  )[, .(panel, g1, g2, qval)]
}

# Two-panel (With / Without IGHV6-1) mean-rank plot from with61 / no61 tables.
# P-values computed per panel; bracket heights shared across panels.
plot_v_rank <- function(with61, no61, ref = REF_GROUP, fdr = FDR_SCOPE,
                        title = NULL, subtitle = NULL, y_label = V_RANK_YLAB) {
  box <- rbindlist(list(
    with61[, .(patient_id, subgroup, value = mean_v_pos, panel = "With IGHV6-1")],
    no61[,   .(patient_id, subgroup, value = mean_v_pos, panel = "Without IGHV6-1")]
  ))
  box[, panel := factor(panel, levels = c("With IGHV6-1", "Without IGHV6-1"))]

  # n labels come from the with61 table (both panels share them), so a patient
  # dropped from no61 (used only IGHV6-1) does not change the axis.
  lv <- levels(droplevels(factor(with61$subgroup)))
  lm <- label_map(with61$subgroup, with61$patient_id, lv)
  box[, base := as.character(subgroup)]
  box[, xlab := factor(lm[base], levels = lm)]
  xmap <- x_index_map(box$xlab)

  yr   <- diff(range(box$value, na.rm = TRUE))
  # Anchor above the tallest group's bulk, so brackets clear the boxes.
  ytop <- box[, .(q = quantile(value, BRACKET_ANCHOR_Q, na.rm = TRUE)),
              by = .(panel, base)][, max(q)]

  mk  <- function(d, p) annot_vs_ref(d$mean_v_pos, d$subgroup, ref = ref, fdr = fdr)[, panel := p]
  ann <- rbind(mk(with61, "With IGHV6-1"), mk(no61, "Without IGHV6-1"))
  ann[, panel := factor(panel, levels = c("With IGHV6-1", "Without IGHV6-1"))]
  ann <- place_brackets(ann, xmap, ytop, yr)

  upper <- max(max(ann$y), max(box$value, na.rm = TRUE)) + 0.5 * STYLE$signif_step * yr
  lower <- min(box$value, na.rm = TRUE) - 0.5 * STYLE$signif_step * yr
  ggplot(box, aes(xlab, value)) +
    geom_jitter(width = STYLE$jitter_width, height = 0, alpha = STYLE$point_alpha,
                size = STYLE$point_size, colour = STYLE$jitter_colour) +
    geom_boxplot(outlier.shape = NA, width = STYLE$box_width, fill = NA,
                 colour = STYLE$box_colour, linewidth = STYLE$box_linewidth,
                 fatten = STYLE$box_fatten) +
    signif_layers(ann, y_range = yr) +
    facet_wrap(~ panel) +
    coord_cartesian(ylim = c(lower, upper), clip = "off") +
    labs(x = NULL, y = y_label, title = title, subtitle = subtitle,
         caption = if (STAR_ANNOTATE) STAR_CAPTION else NULL)
}
