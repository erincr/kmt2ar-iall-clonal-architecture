library(patchwork)

make_event_strip <- function(event_dt, patient_order, pattern_labels = NULL,
                             font_family = "") {
  ev <- copy(event_dt)[usi %chin% patient_order]
  lab <- if (is.null(pattern_labels)) setNames(patient_order, patient_order) else
    setNames(trimws(paste0(patient_order, "\n", pattern_labels[patient_order])),
             patient_order)
  ev[, patient_lab := factor(lab[usi], levels = lab[patient_order])]
  ev[, col_head := "Event"]
  
  ggplot(ev, aes(x = EFSX1, y = 0)) +
    geom_point(aes(shape = event), size = 2.2, color = "grey25", stroke = 0.8) +
    scale_shape_manual(values = c("Relapse" = 16, "Treatment failure" = 5),
                       name = NULL,
                       guide = guide_legend(order = 2, nrow = 2)) +
    scale_x_continuous(limits = c(0, NA), breaks = c(0, 500, 1000),
                       name = "days") +
    scale_y_continuous(breaks = NULL, limits = c(-1, 1), name = NULL) +
    facet_grid(patient_lab ~ col_head, switch = "y", drop = FALSE) +
    theme_minimal(base_size = 12, base_family = font_family) +
    theme(panel.grid = element_blank(),
          axis.line.x = element_line(color = "grey75", linewidth = 0.3),
          axis.text.x = element_text(size = 6.5, color = "grey45"),
          panel.spacing.y = unit(6, "pt"),
          axis.line.y.left = element_line(color = "grey75", linewidth = 0.3),
          strip.text.y.left = element_blank(),       # main plot owns row labels
          strip.text.x = element_text(size = 10, face = "bold", color = "grey25"),
          legend.position = "bottom", legend.text = element_text(size = 8))
}


make_persistence_plot <- function(loc, base,
                                  anchor             = "Diagnosis",
                                  patient_ids        = NULL,
                                  freq_threshold     = 0.05,
                                  include_no_j       = FALSE,
                                  kmt2a_labels       = NULL,
                                  patient_outcomes   = NULL,
                                  patient_order      = NULL,
                                  pattern_labels     = NULL,
                                  relapse_own_anchor = TRUE,
                                  require_anchor     = TRUE,
                                  max_bg_points      = 4000,
                                  size_range         = c(0.05, 4),
                                  frac_limits        = c(1e-4, 0.5),
                                  show_patient_metadata = TRUE,
                                  font_family        = "",
                                  timepoints         = NULL,   # e.g. c("Diagnosis", "Relapse"); NULL = all
                                  seed               = 1) {
  
  set.seed(seed)
  
  # --- Palette (change colors here only please!!) ---
  # Inspired by Van Gogh's Irises
  col_stem      <- "#3E7C6F"   
  col_stem_new  <- "#8FC4B4"   
  col_seq       <- "#4A3A75"   
  col_seq_lost  <- "#4A3A75"   
  col_seq_new   <- "#B7A6D9"   
  
  combined <- copy(base$combined)
  if (!is.null(patient_ids)) combined <- combined[patient_id %in% patient_ids]
  if (!is.null(timepoints)) {
    combined <- combined[timepoint %in% timepoints]
    combined[, timepoint := factor(as.character(timepoint), levels = timepoints)]
  }
  combined[, patient_id_raw := as.character(patient_id)]
  
  true_totals <- combined[, .(locus_total = sum(count)), by = .(patient_id_raw, timepoint)]
  combined <- merge(combined, true_totals, by = c("patient_id_raw", "timepoint"))
  
  if (!include_no_j) combined <- combined[!grepl("_$", as.character(dj_stem))]
  if (require_anchor) {
    combined <- combined[patient_id_raw %in% combined[timepoint == anchor, unique(patient_id_raw)]]
  }
  
  # --- V position flip + sentinel row ---
  real_mask  <- combined$vShortName != "" & !is.na(combined$v_position)
  v_real_max <- max(combined$v_position[real_mask], na.rm = TRUE)
  v_real_min <- min(combined$v_position[real_mask], na.rm = TRUE)
  combined[real_mask, v_position := v_real_max + v_real_min - v_position]
  v_span <- v_real_max - v_real_min
  y_sent <- v_real_min - 0.08 * v_span   # sentinel row, clearly below IGHV6-1
  y_freq <- y_sent - 0.06 * v_span       # stem-call row
  combined[!real_mask, v_position := y_sent]
  
  # --- Anchor flags ---
  anchor_flags <- function(at) {
    key  <- combined[timepoint == at & trackable == TRUE,
                     unique(paste(patient_id_raw, nucleotide))]
    freq <- combined[timepoint == at, .(stem_count = sum(count)),
                     by = .(patient_id_raw, dj_stem)]
    freq <- merge(freq, true_totals[timepoint == at], by = "patient_id_raw")
    list(seq_key = key,
         stems   = freq[stem_count / locus_total >= freq_threshold,
                        unique(paste(patient_id_raw, dj_stem))])
  }
  dx  <- anchor_flags(anchor)
  rel <- if (relapse_own_anchor && "Relapse" %in% as.character(combined$timepoint))
    anchor_flags("Relapse") else list(seq_key = character(0), stems = character(0))
  
  combined[, seq_id  := paste(patient_id_raw, nucleotide)]
  combined[, stem_id := paste(patient_id_raw, dj_stem)]
  
  # --- Patient labels / order ---
  pt_info <- data.table(patient_id = unique(combined$patient_id_raw))
  if (!is.null(kmt2a_labels))  pt_info <- merge(pt_info, kmt2a_labels, by = "patient_id", all.x = TRUE)
  else pt_info[, kmt2a := "Unknown"]
  pt_info[is.na(kmt2a), kmt2a := "Unknown"]
  pt_info[, kmt2a := factor(kmt2a, levels = c("KMT2A-R", "KMT2A-G", "Unknown"))]
  if (!is.null(patient_outcomes)) pt_info <- merge(pt_info, patient_outcomes, by = "patient_id", all.x = TRUE)
  else pt_info[, outcomes := "Unknown"]
  pt_info[is.na(outcomes), outcomes := "Unknown"]
  pt_info[, pattern := if (!is.null(pattern_labels)) pattern_labels[patient_id] else ""]
  pt_info[is.na(pattern), pattern := ""]
  if (!is.null(patient_order)) {
    ord <- c(intersect(patient_order, pt_info$patient_id),
             setdiff(pt_info$patient_id, patient_order))
    pt_info <- pt_info[match(ord, patient_id)]
  } else setorder(pt_info, kmt2a, outcomes, patient_id)
  pt_labels <- if (show_patient_metadata) {
    setNames(
      trimws(gsub("\n+", "\n", sprintf("%s\n%s\n%s\n%s",
                                       pt_info$patient_id, pt_info$pattern,
                                       pt_info$outcomes, pt_info$kmt2a))),
      pt_info$patient_id)
  } else {
    setNames(pt_info$patient_id, pt_info$patient_id)
  }
  combined[, patient_lab := factor(pt_labels[patient_id_raw], levels = pt_labels[pt_info$patient_id])]
  
  # --- Stem x positions, J bands ---
  stem_dt <- unique(combined[, .(dj_stem = as.character(dj_stem))])
  stem_dt[, c("nt6", "jgene") := tstrsplit(dj_stem, "_", fixed = TRUE)[1:2]]
  setorder(stem_dt, jgene, nt6)
  stem_dt[, pos := seq_len(.N)]
  combined[, dj_stem := factor(as.character(dj_stem), levels = stem_dt$dj_stem)]
  combined[, xpos := stem_dt$pos[match(as.character(dj_stem), stem_dt$dj_stem)]]
  
  jbands <- stem_dt[, .(xmin = min(pos) - 0.5, xmax = max(pos) + 0.5), by = jgene]
  setorder(jbands, xmin)
  jbands[, shade := seq_len(.N) %% 2 == 1]
  # IGHJ04-01 -> J4, pseudogene IGHJ01P-01 -> J1P, Adaptive "unresolved" -> J unresolved
  jbands[, jlab := fifelse(jgene == "unresolved", "J unresolved",
                           sub("^IGHJ0*(\\d+P?).*", "J\\1", jgene))]
  
  # --- Persistent stem guide lines (per stem x timepoint, with detection) ---
  detected_key <- unique(combined[, paste(stem_id, timepoint)])
  tp_levels    <- levels(combined$timepoint)
  sampled_tp   <- unique(combined[, .(patient_id_raw, timepoint)])
  
  guide_lines <- function(ids, tps) {
    if (length(ids) == 0) {
      return(data.table(stem_id = character(0), timepoint = factor(character(0), levels = tp_levels),
                        patient_id_raw = character(0), dj_stem = character(0),
                        xpos = numeric(0),
                        patient_lab = factor(character(0), levels = levels(combined$patient_lab)),
                        detected = logical(0)))
    }
    dt <- CJ(stem_id = ids, timepoint = factor(tps, levels = tp_levels))
    dt[, patient_id_raw := sub(" .*$", "", stem_id)]
    dt[, dj_stem        := sub("^[^ ]+ ", "", stem_id)]
    dt[, xpos := stem_dt$pos[match(dj_stem, stem_dt$dj_stem)]]
    dt[, patient_lab := factor(pt_labels[patient_id_raw],
                               levels = levels(combined$patient_lab))]
    dt <- merge(dt, sampled_tp, by = c("patient_id_raw", "timepoint"))  # only sampled timepoints
    dt[, detected := paste(stem_id, timepoint) %chin% detected_key]
    dt[!is.na(xpos) & !is.na(patient_lab)]
  }
  
  bands_dx  <- guide_lines(dx$stems, tp_levels)
  bands_rel <- guide_lines(setdiff(rel$stems, dx$stems), "Relapse")
  
  # --- Cloud layers: aggregate to one point per rearrangement type ---
  # (patient x timepoint x stem x V position). Distinct nucleotides of the same
  # type overprint at identical (x, y); summing their counts draws each type
  # once, sized by total fraction -- the same aggregation the stem test uses.
  agg <- combined[, .(count = sum(count), n_seqs = .N,
                      locus_total = locus_total[1]),
                  by = .(patient_id_raw, patient_lab, timepoint,
                         stem_id, xpos, v_position)]
  agg[, frac := pmin(pmax(count / locus_total, frac_limits[1]), frac_limits[2])]
  
  bg <- agg[!(stem_id %chin% dx$stems) & !(stem_id %chin% rel$stems)]
  bg <- bg[, if (.N > max_bg_points) .SD[sample(.N, max_bg_points)] else .SD,
           by = .(patient_id_raw, timepoint)]
  
  orange_dx  <- agg[stem_id %chin% dx$stems]
  orange_rel <- agg[timepoint == "Relapse" &
                      stem_id %chin% setdiff(rel$stems, dx$stems)]
  
  tri <- unique(combined[stem_id %chin% union(dx$stems, rel$stems),
                         .(patient_lab, timepoint, xpos, stem_id)])
  tri <- tri[stem_id %chin% dx$stems |
               (timepoint == "Relapse" & stem_id %chin% rel$stems)]
  tri[, marker := fifelse(stem_id %chin% dx$stems,
                          "Trackable stem", "New trackable stem at relapse")]
  
  # Trackable (anchor-timepoint) sequences: filled circle where detected,
  # X where not detected in that sample. Markers are sized by the sequence's
  # clone fraction AT THE ANCHOR, at every timepoint.
  anchor_frac <- combined[timepoint == anchor,
                          .(frac_anchor = sum(count) / locus_total[1]),
                          by = seq_id]
  anchor_frac[, frac_anchor := pmin(pmax(frac_anchor, frac_limits[1]), frac_limits[2])]
  
  dx_seqs <- unique(combined[timepoint == anchor & trackable == TRUE,
                             .(patient_id_raw, patient_lab, seq_id, xpos, v_position)])
  dx_seqs <- merge(dx_seqs, anchor_frac, by = "seq_id")
  ghost   <- merge(dx_seqs, sampled_tp, by = "patient_id_raw", allow.cartesian = TRUE)
  present <- unique(combined[, .(seq_id, timepoint, present = TRUE)])
  ghost   <- merge(ghost, present, by = c("seq_id", "timepoint"), all.x = TRUE)
  ghost[, marker := fifelse(is.na(present),
                            "Trackable sequence: not detected",
                            "Trackable sequence: detected")]
  
  # Size of a detected trackable sequence follows ITS OWN abundance at that
  # timepoint, so circles shrink and grow across the row. Undetected sequences
  # have no current abundance, so the X keeps the anchor-timepoint size.
  seq_frac_tp <- combined[, .(frac_tp = sum(count) / locus_total[1]),
                          by = .(seq_id, timepoint)]
  seq_frac_tp[, frac_tp := pmin(pmax(frac_tp, frac_limits[1]), frac_limits[2])]
  ghost <- merge(ghost, seq_frac_tp, by = c("seq_id", "timepoint"), all.x = TRUE)
  ghost[is.na(frac_tp), frac_tp := frac_anchor]
  
  new_seq <- combined[timepoint == "Relapse" &
                        seq_id %chin% setdiff(rel$seq_key, dx$seq_key) &
                        trackable == TRUE]
  new_seq[, frac_anchor := pmin(pmax(count / locus_total, frac_limits[1]), frac_limits[2])]
  new_seq[, marker := "New trackable sequence at relapse"]
  
  # Legend order 
  marker_levels <- c("Trackable sequence: detected", "Trackable sequence: not detected",
                     "New trackable sequence at relapse",
                     "Trackable stem", "Trackable stem: not detected",
                     "New trackable stem at relapse")
  for (d in list(tri, ghost, new_seq)) d[, marker := factor(marker, levels = marker_levels)]
  
  # Marker styles
  # New-at-relapse markers are light-filled with a dark rim of their family
  # lty drives ONLY the legend line drawn by the dummy key layer below:
  # "blank" for sequence entries (no line behind the circles), solid/dashed
  # for the stem entries.
  style <- data.table(
    marker = c("Trackable sequence: detected", "Trackable sequence: not detected",
               "Trackable stem", "Trackable stem: not detected",
               "New trackable sequence at relapse", "New trackable stem at relapse"),
    col    = c(col_seq, col_seq_lost, col_stem, col_stem, col_seq, col_stem),
    shape  = c(21, 4, 17, NA, 21, 24),   # NA: line-only legend key; 24: rimmed triangle
    fill   = c(col_seq, NA, col_stem, NA, col_seq_new, col_stem_new),
    lty    = c("blank", "blank", "solid", "42", "blank", "solid")
  )
  cols   <- setNames(style$col,   style$marker)
  shapes <- setNames(style$shape, style$marker)
  fills  <- setNames(style$fill,  style$marker)
  ltys   <- setNames(style$lty,   style$marker)
  
  # Invisible layer whose only job is the legend line glyphs 
  seg_keys <- data.table(marker = factor(marker_levels, levels = marker_levels),
                         xk = NA_real_, yk = NA_real_)
  
  # Callouts: once, in the first patient's anchor-timepoint panel.
  x_max <- max(stem_dt$pos)
  y_v61 <- combined[vGeneName == "IGHV06-01", v_position]
  y_v61 <- if (length(y_v61)) y_v61[1] else NA_real_
  
  # Both texts sit in the empty left region at different heights; arrows
  # drop to the row left of the tracked-stem dots (IGHV6-1 above, band below).
  callouts <- data.table(
    lab    = c("incomplete (D-J)", "IGHV6-1"),
    side   = c("left", "right"),
    x_txt  = c(0.03, 0.15) * x_max,
    y_txt  = c(y_sent + 0.62 * v_span, y_sent + 0.30 * v_span),
    x_from = c(0.04, 0.28) * x_max,
    y_from = c(y_sent + 0.55 * v_span, y_sent + 0.28 * v_span),
    x_to   = c(0.03, 0.30) * x_max,
    y_to   = c(y_sent + 0.01 * v_span, y_v61 + 0.02 * v_span),
    patient_lab = factor(levels(combined$patient_lab)[1],
                         levels = levels(combined$patient_lab)),
    timepoint   = factor(anchor, levels = tp_levels)
  )
  callouts <- callouts[!is.na(y_to)]
  
  ggplot(combined, aes(x = xpos, y = v_position)) +
    geom_rect(data = jbands[shade == TRUE],
              aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
              inherit.aes = FALSE, fill = "#F2EFEA") +
    geom_rect(data = jbands[shade == FALSE],
              aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
              inherit.aes = FALSE, fill = "#FBFAF8") +
    geom_vline(data = bands_dx[detected == TRUE],  aes(xintercept = xpos),
               color = col_stem, alpha = 0.45, linewidth = 0.8) +
    geom_vline(data = bands_dx[detected == FALSE], aes(xintercept = xpos),
               color = col_stem, alpha = 0.35, linewidth = 0.45, linetype = "42") +
    geom_vline(data = bands_rel[detected == TRUE],  aes(xintercept = xpos),
               color = col_stem_new, alpha = 0.55, linewidth = 0.55) +
    geom_vline(data = bands_rel[detected == FALSE], aes(xintercept = xpos),
               color = col_stem_new, alpha = 0.20, linewidth = 0.45, linetype = "22") +
    geom_point(data = bg,         aes(size = frac), shape = 16, color = "#BDB8B1", alpha = 0.35, na.rm = TRUE) +
    geom_point(data = orange_dx,  aes(size = frac), shape = 16, color = col_stem, alpha = 0.55, na.rm = TRUE) +
    geom_point(data = orange_rel, aes(size = frac), shape = 16, color = col_stem_new, alpha = 0.55, na.rm = TRUE) +
    geom_point(data = tri,     aes(y = y_freq, color = marker, shape = marker, fill = marker),
               size = 2.1, stroke = 0.7) +
    geom_point(data = ghost[marker == "Trackable sequence: detected"],
               aes(color = marker, shape = marker, fill = marker, size = frac_tp),
               stroke = 0.9) +
    geom_point(data = ghost[marker == "Trackable sequence: not detected"],
               aes(color = marker, shape = marker,
                   size = 0.25 * frac_anchor),
               stroke = 0.8, alpha = 1) +
    geom_point(data = new_seq,
               aes(color = marker, shape = marker, fill = marker, size = frac_anchor),
               stroke = 0.7) +
    geom_segment(data = seg_keys,
                 aes(x = xk, y = yk, xend = xk, yend = yk,
                     color = marker, linetype = marker),
                 linewidth = 0.55, na.rm = TRUE, key_glyph = "vline") +
    geom_curve(data = callouts[side == "left"],
               aes(x = x_from, y = y_from, xend = x_to, yend = y_to),
               inherit.aes = FALSE, curvature = 0.25,
               linewidth = 0.3, color = "grey45",
               arrow = arrow(length = unit(3, "pt"), type = "closed")) +
    geom_curve(data = callouts[side == "right"],
               aes(x = x_from, y = y_from, xend = x_to, yend = y_to),
               inherit.aes = FALSE, curvature = -0.25,
               linewidth = 0.3, color = "grey45",
               arrow = arrow(length = unit(3, "pt"), type = "closed")) +
    geom_text(data = callouts, aes(x = x_txt, y = y_txt, label = lab),
              inherit.aes = FALSE, hjust = 0, vjust = 0,
              size = 2.8, color = "grey45") +
    scale_size_continuous(
      trans = "log10", range = size_range, limits = frac_limits,
      breaks = c(1e-4, 1e-3, 1e-2, 1e-1),
      labels = c("0.01%", "0.1%", "1%", "10%"),
      name = "clone size (% of locus)",
      guide = guide_legend(
        order = 3, nrow = 1, title.position = "top",
        override.aes = list(shape = 16, colour = "#8A857E",
                            fill = NA, linetype = "blank"))) +
    scale_color_manual(values = cols,   drop = FALSE, name = NULL) +
    scale_shape_manual(values = shapes, drop = FALSE, name = NULL, na.translate = FALSE) +
    scale_fill_manual(values = fills,   drop = FALSE, name = NULL) +
    scale_linetype_manual(values = ltys, drop = FALSE, name = NULL) +
    scale_y_continuous(breaks = NULL,
                       expand = expansion(mult = c(0.06, 0.02))) +
    scale_x_continuous(breaks = (jbands$xmin + jbands$xmax) / 2,
                       labels = jbands$jlab,
                       expand = expansion(add = 2)) +
    facet_grid(patient_lab ~ timepoint, switch = "y", drop = FALSE) +
    coord_cartesian(clip = "off") +
    guides(color    = guide_legend(nrow = 2, byrow = TRUE, order = 1,
                                   override.aes = list(size = 2.8)),
           shape    = guide_legend(nrow = 2, byrow = TRUE, order = 1),
           fill     = guide_legend(nrow = 2, byrow = TRUE, order = 1),
           linetype = guide_legend(nrow = 2, byrow = TRUE, order = 1)) +
    labs(
      x = "DJ stem (grouped by J gene)",
      y = "V gene position (D-proximal to D-distal)",
      title = sprintf("DJ-stem anchors persist to relapse despite sequence turnover (%s)", loc)
    ) +
    theme_minimal(base_size = 12, base_family = font_family) +
    theme(
      panel.grid          = element_blank(),
      panel.border        = element_blank(),
      axis.line.x         = element_line(color = "grey75", linewidth = 0.3),
      panel.spacing.y     = unit(6, "pt"),
      panel.spacing.x     = unit(10, "pt"),
      axis.text.x         = element_text(size = 6.5, color = "grey45"),
      axis.text.y         = element_text(size = 6, color = "grey45"),
      axis.ticks          = element_blank(),
      strip.background    = element_blank(),
      strip.text.y.left   = element_text(angle = 0, hjust = 1, size = 8, color = "grey25"),
      strip.text.x        = element_text(size = 10, face = "bold", color = "grey25"),
      legend.position     = "bottom",
      legend.box          = "vertical",
      legend.box.just     = "left",
      legend.key.height   = unit(10, "pt"),
      legend.text         = element_text(size = 8),
      legend.title        = element_text(size = 8, color = "grey35"),
      legend.spacing.x    = unit(6, "pt"),
      plot.title          = element_text(face = "bold", size = 13, color = "grey15"),
      plot.subtitle       = element_text(color = "grey40", size = 8.5, lineheight = 1.15),
      plot.title.position = "plot",
      plot.margin         = margin(10, 14, 8, 10)
    )
}

plot_persistence_from_dx <- function(dat,
                                     kmt2a_labels,
                                     patient_outcome,
                                     locus            = "IGH",
                                     freq_threshold   = 0.05,
                                     include_no_j     = FALSE,
                                     patient_ids      = NULL,
                                     exclude_patients = "PAYMDR",
                                     patient_order    = NULL,
                                     pattern_labels   = NULL,
                                     show_patient_metadata = TRUE,
                                     font_family      = "",
                                     timepoints       = NULL,
                                     outfile          = NULL,
                                     width            = 10,
                                     height           = 8) {
  base <- prep_base_data(locus, dat$dx, dat$relapse, dat$eoi, dat$v_pos)
  
  if (is.null(patient_ids)) {
    patient_ids <- Reduce(union, list(unique(dat$dx$patient_id),
                                      unique(dat$eoi$patient_id),
                                      unique(dat$relapse$patient_id)))
  }
  patient_ids <- setdiff(patient_ids, exclude_patients)
  
  p <- make_persistence_plot(
    locus, base,
    patient_ids           = patient_ids,
    freq_threshold        = freq_threshold,
    include_no_j          = include_no_j,
    kmt2a_labels          = kmt2a_labels,
    patient_outcomes      = patient_outcome,
    patient_order         = patient_order,
    pattern_labels        = pattern_labels,
    show_patient_metadata = show_patient_metadata,
    font_family           = font_family,
    timepoints            = timepoints
  )
  
  if (!is.null(outfile)) {
    ggsave(outfile, plot = p, width = width, height = height)
  }
  p
}

plot_persistence_with_events <- function(dat, event_dt, ...,
                                         strip_width = 0.14,
                                         outfile = NULL,
                                         width = 10.5, height = 6) {
  args <- list(...)
  p_main  <- plot_persistence_from_dx(dat = dat, ..., outfile = NULL)
  p_event <- make_event_strip(event_dt,
                              patient_order  = args$patient_order,
                              pattern_labels = args$pattern_labels,
                              font_family    = args$font_family %||% "")
  # Legends are collected into one bottom area, laid out left to right:
  # markers (order 1), clone size (order 2), event shapes (order 3).
  p <- p_main + p_event +
    patchwork::plot_layout(widths = c(1, strip_width), guides = "collect") &
    theme(legend.position = "bottom",
          legend.box      = "horizontal",
          legend.box.just = "bottom")
  if (!is.null(outfile)) ggsave(outfile, p, width = width, height = height)
  p
}