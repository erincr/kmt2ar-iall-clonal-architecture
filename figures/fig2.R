# Figure 2A-C: KMT2A-R repertoire features across age groups.
#   2A  DJ-only fraction of IgH reads, non-infant (AALL0232/0331) Dx
#   2B  mean IGHV gene distance rank, infant + non-infant Dx (unique sequences)
#   2C  non-infant KMT2A-R vs Neutral classifiers applied to infants (ROC)
# Run from paper_code/. Fig. 2C calls TabPFN (TABPFN_PYTHON in config.R).

source("R/setup.R")
source("R/load_data.R")
source("R/ml.R")
library(ggh4x)

p_data    <- load_noninfant("dx")
dx_p_data <- p_data$dx
sg_ped    <- p_data$sg_ped

# ============================================================================
# Figure 2A: DJ-only fraction, count-weighted
p_2a <- local({
  STYLE <- modifyList(STYLE, list(signif_step = 0.08, star_text = 4.6))
  STAR_CAPTION <- "significance: * < 0.05   ** < 0.01"

  sig_stars <- function(q) vapply(q, function(v) {
    if (is.na(v)) return("")
    hit <- names(STAR_BREAKS)[v < STAR_BREAKS]
    if (length(hit)) hit[which.min(STAR_BREAKS[hit])] else ""
  }, character(1))

  annot_vs_ref <- function(value, group, ref = REF_GROUP, fdr = FDR_SCOPE) {
    g <- droplevels(factor(group))
    if (fdr == "all_pairs") {
      a <- as.data.table(as.table(pairwise.wilcox.test(value, g, p.adjust.method = "BH")$p.value))
      setnames(a, 1:3, c("g2", "g1", "qval"))
      a <- na.omit(a)[g1 == ref | g2 == ref]
      a[g2 == ref, c("g1", "g2") := .(g2, g1)]
      a <- a[g1 == ref]
    } else {
      a <- rbindlist(lapply(setdiff(levels(g), ref), function(o) data.table(
        g1 = ref, g2 = o,
        qval = wilcox.test(value[g == ref], value[g == o], exact = FALSE)$p.value)))
      a[, qval := p.adjust(qval, method = "BH")]
    }
    a[, label := sig_stars(qval)]
    a[]
  }

  place_brackets <- function(ann, xmap, y_top, y_range, step_frac = STYLE$signif_step) {
    a <- copy(ann)
    a[, `:=`(xmin = pmin(xmap[g1], xmap[g2]), xmax = pmax(xmap[g1], xmap[g2]))]
    comps <- unique(a[, .(g1, g2, xmin, xmax)])[, span := xmax - xmin][]
    setorder(comps, span)
    comps[, y := y_top + step_frac * y_range * seq_len(.N)]
    merge(a, comps[, .(g1, g2, y)], by = c("g1", "g2"))
  }

  signif_layers <- function(ann, y_range) {
    tip <- STYLE$signif_tip * STYLE$signif_step * y_range
    list(
      geom_segment(data = ann, inherit.aes = FALSE, aes(x = xmin, xend = xmax, y = y, yend = y),
                   colour = STYLE$signif_colour, linewidth = 0.3),
      geom_segment(data = ann, inherit.aes = FALSE, aes(x = xmin, xend = xmin, y = y, yend = y - tip),
                   colour = STYLE$signif_colour, linewidth = 0.3),
      geom_segment(data = ann, inherit.aes = FALSE, aes(x = xmax, xend = xmax, y = y, yend = y - tip),
                   colour = STYLE$signif_colour, linewidth = 0.3),
      geom_text(data = ann, inherit.aes = FALSE, aes(x = (xmin + xmax) / 2, y = y, label = label),
                vjust = 0.1, size = STYLE$star_text, colour = STYLE$signif_colour))
  }

  boxplot_signif <- function(dt, ref = REF_GROUP, fdr = FDR_SCOPE,
                             y_label = NULL, title = NULL, y_min = NULL) {
    xmap <- x_index_map(dt$xlab)
    yr   <- diff(range(dt$value, na.rm = TRUE))
    ytop <- dt[, .(q = quantile(value, BRACKET_ANCHOR_Q, na.rm = TRUE)), by = base][, max(q)]
    ann  <- annot_vs_ref(dt$value, dt$base, ref, fdr)[label != ""]
    ann  <- if (nrow(ann)) place_brackets(ann, xmap, ytop, yr) else ann[, y := numeric()]

    lower <- if (is.null(y_min)) min(0, min(dt$value, na.rm = TRUE)) else y_min
    upper <- max(c(ann$y, max(dt$value, na.rm = TRUE))) + STYLE$signif_step * yr

    ggplot(dt, aes(xlab, value)) +
      geom_jitter(width = STYLE$jitter_width, height = 0, alpha = STYLE$point_alpha,
                  size = STYLE$point_size, colour = STYLE$jitter_colour) +
      geom_boxplot(outlier.shape = NA, width = STYLE$box_width, fill = NA,
                   colour = STYLE$box_colour, linewidth = STYLE$box_linewidth,
                   fatten = STYLE$box_fatten) +
      (if (nrow(ann)) signif_layers(ann, y_range = yr)) +
      coord_cartesian(ylim = c(lower, upper), clip = "off") +
      labs(x = NULL, y = y_label, title = title,
           caption = if (STAR_ANNOTATE) STAR_CAPTION else NULL)
  }

  d <- dx_p_data[patient_id %in% sg_ped$patient_id,
                 .(value = sum(count[cloneResolved == "DJ"]) / sum(count)), by = patient_id]
  d <- attach_xlab(merge(d, sg_ped, by = "patient_id"), SG_LEVELS)

  boxplot_signif(d, y_min = 0, y_label = "DJ-Only fraction of IgH reads\n(Count-weighted)",
                 title = "")
})
set.seed(SEED)
ggsave(file.path(DIR_OUT, "fig2a.pdf"), p_2a, width = 6, height = 3)

d2a <- dx_p_data[patient_id %in% sg_ped$patient_id,
                 .(value = sum(count[cloneResolved == "DJ"]) / sum(count)), by = patient_id]
d2a <- merge(d2a, sg_ped, by = "patient_id")
cat("\nFig 2A: n per group\n"); print(d2a[, .N, by = subgroup])
cat("Fig 2A: BH-adjusted Wilcoxon p, all pairs\n")
print(signif(pairwise.wilcox.test(d2a$value, droplevels(d2a$subgroup), p.adjust.method = "BH")$p.value, 3))

# ============================================================================
# Figure 2B: mean IGHV rank, infant + non-infant
# Non-infant subgroups use sg_ped (untested markers or iAMP21 -> excluded).
# The infant repertoire is parsed from the raw Adaptive exports.

p_2b <- local({
  ROW_ORDER <- c("KMT2A-R (infant)", "KMT2A-G (infant)",
                 "KMT2A-R", "ETV6::RUNX1", "DT", "Neutral")

  # V usage weighted by unique sequence (not read count)
  v_usage <- function(dat, keep_ids) {
    u <- unique(dat[patient_id %in% keep_ids &
                      !vGeneName %chin% c("unresolved", ""),
                    .N, by = .(vGeneName, patient_id)])
    u[, frac := N / sum(N), by = patient_id]
    u[, vkey := key_v(vGeneName)]
    merge(u, vorder_lookup, by = "vkey", all.x = TRUE)
  }

  mean_v_pos <- function(u, sg) {
    d <- u[!is.na(v_position)]
    s <- d[, .(mean_v_pos = sum(frac * v_position) / sum(frac)), by = patient_id]
    merge(s, sg, by = "patient_id")
  }

  # ---- non-infant: AALL0232 / AALL0331 ----
  sg_p   <- sg_ped[, .(patient_id, subgroup = as.character(subgroup))]
  noninf <- mean_v_pos(v_usage(dx_p_data, sg_p$patient_id), sg_p)

  # ---- infant: AALL15P1, Dx only, parsed from the raw exports ----
  parse_adaptive <- function(filepath) {
    lines      <- readLines(filepath, n = 50)
    meta_lines <- lines[grepl("^#", lines)]
    fread(filepath, skip = length(meta_lines))
  }
  repertoire_dir <- file.path(DIR_15P1, "AALL15P1 Sorted/Clone ID - Dx")
  files <- list.files(repertoire_dir, pattern = "\\.tsv$", full.names = TRUE)
  dx_i_raw <- rbindlist(lapply(files, function(f)
    parse_adaptive(f)[, sample_id := tools::file_path_sans_ext(basename(f))]), fill = TRUE)
  dx_i_raw <- dx_i_raw[!grepl("CloneID-1", sample_id)]
  dx_i_raw[, patient_id := gsub("-CloneID", "", sample_id)]

  i_status <- fread(file.path(DIR_15P1, INFANT_STATUS_FILE))
  sg_i <- i_status[, .(patient_id = PatientUSI,
                       subgroup = fifelse(`KMT2A Status` == "KMT2A-R",
                                          "KMT2A-R (infant)", "KMT2A-G (infant)"))]

  inf <- mean_v_pos(v_usage(dx_i_raw[locus %chin% c("IGH", "IGH_D")], sg_i$patient_id), sg_i)

  # ---- combine ----
  comb <- rbindlist(list(
    inf[,    .(patient_id, mean_v_pos, subgroup, cohort = "Infant")],
    noninf[, .(patient_id, mean_v_pos, subgroup, cohort = "Non-infant")]
  ))
  comb[, subgroup := factor(subgroup, levels = ROW_ORDER)]
  comb[, cohort   := factor(cohort, levels = c("Infant", "Non-infant"))]

  # ---- tests: infant is one Wilcoxon; non-infant is BH vs KMT2A-R ----
  q_inf <- wilcox.test(mean_v_pos ~ subgroup, data = comb[cohort == "Infant"])$p.value
  sub_p <- droplevels(comb[cohort == "Non-infant"]$subgroup)
  pw <- pairwise.wilcox.test(comb[cohort == "Non-infant"]$mean_v_pos, sub_p,
                             p.adjust.method = "BH")$p.value

  stars <- function(q) fifelse(q < 1e-4, "****",
                       fifelse(q < 1e-3, "***",
                       fifelse(q < 1e-2, "**",
                       fifelse(q < 0.05, "*", "ns"))))

  others <- c("ETV6::RUNX1", "DT", "Neutral")
  ann <- rbind(
    data.table(g1 = "KMT2A-R (infant)", g2 = "KMT2A-G (infant)", q = q_inf),
    data.table(g1 = "KMT2A-R", g2 = others,
               q = pw[cbind(match(others, rownames(pw)), match("KMT2A-R", colnames(pw)))])
  )
  ann[, label := stars(q)]
  cat("\nFig 2B tests:\n"); print(ann)
  cat("\nFig 2B: n per group\n"); print(comb[, .N, by = .(cohort, subgroup)])
  cat("\nFig 2B: infant Wilcoxon p (unadjusted):", signif(q_inf, 3), "\n")
  cat("\nFig 2B: non-infant BH-adjusted p, all pairs\n"); print(signif(pw, 3))

  # ---- count-weighted sensitivity: V usage weighted by reads, not unique sequences ----
  # Same patients, subgroups and tests as the plotted panel; prints p-values only.
  v_usage_reads <- function(dat, keep_ids) {
    d <- dat[patient_id %in% keep_ids & !vGeneName %chin% c("unresolved", "")]
    if ("nucleotide" %in% names(d))
      d <- unique(d[, .(patient_id, nucleotide, vGeneName, count)])
    u <- d[, .(N = sum(count)), by = .(vGeneName, patient_id)]
    u[, frac := N / sum(N), by = patient_id]
    u[, vkey := key_v(vGeneName)]
    merge(u, vorder_lookup, by = "vkey", all.x = TRUE)
  }
  inf_w    <- mean_v_pos(v_usage_reads(dx_i_raw[locus %chin% c("IGH", "IGH_D")], sg_i$patient_id), sg_i)
  noninf_w <- mean_v_pos(v_usage_reads(dx_p_data, sg_p$patient_id), sg_p)

  cat("\nFig 2B COUNT-WEIGHTED: infant Wilcoxon p (unadjusted):",
      signif(wilcox.test(mean_v_pos ~ subgroup, data = inf_w)$p.value, 3), "\n")
  cat("Fig 2B COUNT-WEIGHTED: non-infant BH-adjusted p, all pairs\n")
  print(signif(pairwise.wilcox.test(noninf_w$mean_v_pos, droplevels(factor(noninf_w$subgroup)),
                                    p.adjust.method = "BH")$p.value, 3))

  # ---- plot ----
  comb[, is_kmt2a := grepl("^KMT2A-R", subgroup)]

  # strip the "(infant)" suffix - the facet strip carries the cohort
  lab_n <- comb[, .N, by = .(cohort, subgroup)][order(subgroup)]
  lab_n[, lab := sprintf("%s\n(n=%d)", sub(" \\(infant\\)", "", subgroup), N)]
  comb <- merge(comb, lab_n[, .(subgroup, lab)], by = "subgroup")
  comb[, subgroup_lab := factor(lab, levels = rev(lab_n$lab))]   # rows draw bottom-up

  ann[, cohort := factor(fifelse(grepl("infant", g1), "Infant", "Non-infant"),
                         levels = c("Infant", "Non-infant"))]
  ann[, g1_lab := lab_n$lab[match(g1, lab_n$subgroup)]]
  ann[, g2_lab := lab_n$lab[match(g2, lab_n$subgroup)]]

  # y positions are per-panel under scales = "free_y"
  lab_inf <- rev(lab_n[cohort == "Infant"]$lab)
  lab_non <- rev(lab_n[cohort == "Non-infant"]$lab)
  ann[cohort == "Infant",     `:=`(y1 = match(g1_lab, lab_inf), y2 = match(g2_lab, lab_inf))]
  ann[cohort == "Non-infant", `:=`(y1 = match(g1_lab, lab_non), y2 = match(g2_lab, lab_non))]
  stopifnot(!anyNA(comb$cohort), !anyNA(ann$y1), !anyNA(ann$y2))

  rng  <- range(comb$mean_v_pos, na.rm = TRUE)
  step <- diff(rng) * 0.045
  ann[, x := max(rng) + step * rowid(cohort)]

  ggplot(comb, aes(mean_v_pos, subgroup_lab)) +
    facet_grid2(cohort ~ ., scales = "free_y", space = "free_y", switch = "y") +
    geom_jitter(aes(colour = is_kmt2a), height = 0.18, width = 0, alpha = 0.3, size = 0.9) +
    geom_boxplot(aes(fill = is_kmt2a), outlier.shape = NA, width = 0.5,
                 colour = "grey15", linewidth = 0.45, fatten = 1.6) +
    scale_fill_manual(values = c(`TRUE` = "#E8B77A", `FALSE` = "grey92"), guide = "none") +
    scale_colour_manual(values = c(`TRUE` = "#8A4B0A", `FALSE` = "grey45"), guide = "none") +
    geom_segment(data = ann, aes(x = x, xend = x, y = y1, yend = y2),
                 inherit.aes = FALSE, linewidth = 0.3, colour = "grey30") +
    geom_segment(data = ann, aes(x = x - step * 0.3, xend = x, y = y1, yend = y1),
                 inherit.aes = FALSE, linewidth = 0.3, colour = "grey30") +
    geom_segment(data = ann, aes(x = x - step * 0.3, xend = x, y = y2, yend = y2),
                 inherit.aes = FALSE, linewidth = 0.3, colour = "grey30") +
    geom_text(data = ann, aes(x = x, y = (y1 + y2) / 2, label = label),
              inherit.aes = FALSE, angle = -90, vjust = -0.3, size = 3.4) +
    coord_cartesian(clip = "off") +
    labs(y = NULL, x = "mean IGHV rank\n5' (D-distal) to 3' (D-proximal)",
         title = "D-proximal IGHV usage at diagnosis",
         subtitle = "Infant AALL15P1 and non-infant AALL0232/0331",
         caption = paste("Infant: Wilcoxon. Non-infant: BH-adjusted Wilcoxon vs KMT2A-R.",
                         "* <0.05  ** <0.01  *** <0.001  **** <0.0001")) +
    theme_bw(base_size = 11) +
    theme(panel.grid.minor   = element_blank(),
          panel.grid.major.y = element_blank(),
          strip.placement    = "outside",
          strip.background   = element_blank(),
          strip.text.y.left  = element_text(angle = 90, size = 9),
          plot.caption       = element_text(hjust = 0, colour = "grey30", size = 7))
})
set.seed(SEED)
ggsave(file.path(DIR_OUT, "fig2b.pdf"), p_2b, width = 6, height = 4)

# ============================================================================
# Figure 2C: non-infant KMT2A-R vs Neutral models applied to infants (ROC)
feats        <- build_noninfant_features(dx_p_data)
for.modeling <- feats$for.modeling
X            <- feats$X

set.seed(SEED)
bin.ss <- for.modeling$y %in% c("KMT2A-R", "Neutral")
bin.y  <- 1 * (for.modeling$y[bin.ss] == "KMT2A-R")
Xb     <- X[bin.ss, ]

folds  <- make_folds(bin.y, k = 10, seed = SEED)
foldid <- integer(length(bin.y))
for (i in seq_along(folds)) foldid[folds[[i]]] <- i

fit_lasso <- cv.glmnet(Xb, bin.y, family = "binomial",
                       foldid = foldid, alpha = 1,
                       type.measure = "auc", keep = TRUE)

set.seed(SEED)
grf4 <- probability_forest(Xb, as.factor(bin.y),
                           num.trees = 450, honesty = FALSE, ci.group.size = 1)

dtrain <- xgb.DMatrix(Xb, label = bin.y)
params <- list(
  objective        = "binary:logistic",
  eval_metric      = "logloss",
  eta              = 0.05,
  max_depth        = 3,
  min_child_weight = 1,
  subsample        = 0.8,
  colsample_bytree = 0.8,
  scale_pos_weight = sum(bin.y == 0) / sum(bin.y == 1)
)
# xgb.cv keeps no reusable model, so refit on all data at the CV-chosen rounds.
cv <- xgb.cv(params, dtrain, nrounds = 2000, folds = folds,
             early_stopping_rounds = 50, prediction = TRUE, verbose = 0)
el     <- cv$evaluation_log
best_n <- which.min(el[[grep("^test_.*_mean$", names(el))[1]]])
cat("\nFig 2C: XGBoost rounds chosen by CV:", best_n, "\n")
xgb_full <- xgb.train(params, dtrain, nrounds = best_n, verbose = 0)

# Infant Dx features (IgH only), aligned to the trained columns.
sg_infant <- load_sg_infant()
dx_i_sg   <- merge(read_igh("dx"), sg_infant, by = "patient_id")
fm_i      <- merge(assemble_features(dx_i_sg), sg_infant, by = "patient_id")
Xi        <- align_to_training(fm_i, X)
lab_i     <- 1 * (fm_i$subgroup == "KMT2A-R")

# TabPFN: whole non-infant training set + infant test set in one call.
stopifnot(identical(colnames(Xb), colnames(Xi)))
score_tabpfn_i <- tabpfn_predict(list(list(Xtr = Xb, ytr = bin.y, Xte = Xi)))[[1]]
stopifnot(length(score_tabpfn_i) == nrow(Xi), !anyNA(score_tabpfn_i))

scores_i <- list(
  Lasso           = as.numeric(predict(fit_lasso, newx = Xi, s = "lambda.min",
                                       type = "response")),
  `Random forest` = predict(grf4, Xi)$predictions[, "1"],
  XGBoost         = predict(xgb_full, xgb.DMatrix(Xi)),
  TabPFN          = score_tabpfn_i
)

rocs_i <- lapply(scores_i, function(s)
  roc(lab_i, s, levels = c(0, 1), direction = "<", quiet = TRUE))

transfer_auc <- rbindlist(lapply(names(rocs_i), function(nm) {
  ci <- ci.auc(rocs_i[[nm]])
  data.table(model = nm, AUROC = round(ci[2], 3),
             `95% CI` = sprintf("%.2f-%.2f", ci[1], ci[3]))
}))[order(-AUROC)]
cat(sprintf("\nFig 2C: non-infant -> infant transfer.  n=%d (%d KMT2A-R, %d KMT2A-G)\n",
            length(lab_i), sum(lab_i == 1), sum(lab_i == 0)))
print(transfer_auc, row.names = FALSE)

# Lasso features kept at lambda.min: raw (per unit, features are 0-1 fractions)
# and per-SD coefficients on the log-odds scale
b  <- as.matrix(coef(fit_lasso, s = "lambda.min"))
nz <- setdiff(rownames(b)[b[, 1] != 0], "(Intercept)")
lasso_coefs <- data.table(
  feature    = nz,
  coef_raw   = b[nz, 1],
  sd_train   = apply(Xb[, nz, drop = FALSE], 2, sd),
  coef_perSD = b[nz, 1] * apply(Xb[, nz, drop = FALSE], 2, sd))
cat("\nFig 2C: lasso non-zero coefficients (lambda.min)\n"); print(lasso_coefs)
cat("lambda.min =", signif(fit_lasso$lambda.min, 3), "\n")
cat(sprintf("Training: %d KMT2A-R, %d Neutral\n", sum(bin.y == 1), sum(bin.y == 0)))

labs_i <- vapply(names(rocs_i), function(nm) {
  ci <- ci.auc(rocs_i[[nm]])
  sprintf("%s  %.3f  (%.2f–%.2f)", nm, ci[2], ci[1], ci[3])
}, character(1))

# Legend ordered by decreasing AUC
rocs_i <- rocs_i[transfer_auc$model]

p_2c <- ggroc(rocs_i, legacy.axes = TRUE, linewidth = 0.9, alpha = 0.9) +
  geom_abline(slope = 1, intercept = 0, linetype = "dotted", colour = "grey70") +
  scale_colour_manual(values = MODEL_COLOURS, labels = labs_i, name = NULL) +
  coord_equal(clip = "off") +
  labs(x = "1 − Specificity", y = "Sensitivity",
       title = "Pediatric KMT2A-R models applied to infants",
       subtitle = "Trained on KMT2A-R vs Neutral (0232/0331); tested on KMT2A-R vs KMT2A-G (15P1)") +
  theme_minimal(base_size = 13) +
  theme(panel.grid.minor = element_blank(),
        plot.subtitle    = element_text(colour = "grey40", size = 9),
        legend.position  = c(0.985, 0.03), legend.justification = c(1, 0),
        legend.background = element_rect(fill = alpha("white", 0.85),
                                         colour = "grey85", linewidth = 0.3))
ggsave(file.path(DIR_OUT, "fig2c.pdf"), p_2c, width = 6, height = 6)
