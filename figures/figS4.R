# Supplemental Figure 4: IGHV gene usage at Dx in KMT2A-R vs KMT2A-germline infants
# (AALL15P1), genes ordered by IGH locus position (IMGT gene order, R/v_locs.R;
# 5' D-distal -> 3' D-proximal), as in Figs. 2B, 3C, S5 and S7.
#
# Each patient's usage of a gene = that gene's share of the patient's IgH reads
# (IGH + IGH_D) with a V gene call; DJ rows have no V call, so this is the same
# denominator as Fig. 1D. 
# Shown: every IGHV gene with an IMGT locus position whose median usage is above
# 0 in at least one group. IGHV06-01 is drawn in its own panel with its own y-axis.
# Per-gene medians and Wilcoxon tests (all genes with a locus position) are
# written to output/stats/figS4_genes.csv.
# Run from paper_code/.

source("R/setup.R")
source("R/load_data.R")   # load_sg_infant()
library(ggh4x)

# ---- patients with KMT2A status and Dx data ----
dx <- fread(file.path(DIR_15P1, "cache/dx.csv"),
            select = c("patient_id", "count", "locus", "vGeneName"))
sg <- load_sg_infant()[patient_id %in% dx$patient_id]

# ---- per-patient, read-weighted IGHV usage ----
vdj <- dx[patient_id %in% sg$patient_id & count > 0 & locus %chin% c("IGH", "IGH_D") &
            !vGeneName %chin% c("", "unresolved")]
use <- vdj[, .(reads = sum(count)), by = .(patient_id, vGeneName)]
use[, frac := reads / sum(reads), by = patient_id]
use[, vkey := key_v(vGeneName)]
use <- merge(use, vorder_lookup, by = "vkey")        # drops genes with no locus position

# one row per patient x gene, 0 where the patient does not use the gene
genes <- unique(use[, .(vGeneName, v_position)])[order(v_position)]
full  <- CJ(patient_id = sg$patient_id, vGeneName = genes$vGeneName)
full  <- merge(full, use[, .(patient_id, vGeneName, frac)],
               by = c("patient_id", "vGeneName"), all.x = TRUE)
full[is.na(frac), frac := 0]
full  <- merge(full, sg, by = "patient_id")
full[, grp := factor(fifelse(subgroup == "KMT2A-R", "KMT2A-R", "KMT2A-germline"),
                     levels = c("KMT2A-germline", "KMT2A-R"))]

# ---- per-gene summary, all genes with a locus position (not drawn) ----
stats <- full[, .(n_R = sum(grp == "KMT2A-R"), n_G = sum(grp == "KMT2A-germline"),
                  median_R = median(frac[grp == "KMT2A-R"]),
                  median_G = median(frac[grp == "KMT2A-germline"]),
                  p = suppressWarnings(wilcox.test(frac ~ grp)$p.value)),
              by = vGeneName]
stats <- stats[match(genes$vGeneName, vGeneName)]
stats[, q_bh := p.adjust(p, method = "BH")]
dir.create(file.path(DIR_OUT, "stats"), showWarnings = FALSE)
fwrite(stats, file.path(DIR_OUT, "stats", "figS4_genes.csv"))

# ---- draw if median usage > 0 in at least one group ----
shown <- stats[median_R > 0 | median_G > 0, vGeneName]
full  <- full[vGeneName %chin% shown]
full[, vGeneName := factor(vGeneName, levels = genes[vGeneName %chin% shown, vGeneName])]
full[, panel := factor(fifelse(vGeneName == "IGHV06-01", "IGHV06-01", "other"),
                       levels = c("other", "IGHV06-01"))]

cat(sprintf("\nFig S4: %d KMT2A-R, %d KMT2A-G patients; %d IGHV genes with a locus position, %d shown\n",
            stats$n_R[1], stats$n_G[1], nrow(stats), length(shown)))
print(stats[, .(vGeneName, shown = vGeneName %chin% shown,
                median_R = signif(median_R, 2), median_G = signif(median_G, 2),
                p = signif(p, 2), q_bh = signif(q_bh, 2))], nrows = 200)

# ---- plot ----
p_s4 <- ggplot(full, aes(vGeneName, frac, fill = grp)) +
  geom_boxplot(outliers = FALSE, width = 0.75, colour = "grey15", linewidth = 0.3,
               position = position_dodge(width = 0.8)) +
  scale_fill_manual(values = c("KMT2A-germline" = "#1F3A68", "KMT2A-R" = "#9B2335"),
                    labels = c(expression(italic(KMT2A) * "-germline"),
                               expression(italic(KMT2A) * "-R")),
                    name = NULL) +
  facet_grid2(. ~ panel, scales = "free", space = "free_x", independent = "y") +
  labs(x = quote("IGHV gene usage (D-distal" %->% "D-proximal)"), y = "Fraction of IgH Seq") +
  theme_minimal(base_size = 12) +
  theme(legend.position  = "top",
        legend.text      = element_text(size = 12, face = "bold"),
        strip.text       = element_blank(),
        axis.title       = element_text(face = "bold"),
        axis.text.x      = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 8),
        panel.grid.minor = element_blank())

ggsave(file.path(DIR_OUT, "figS4.pdf"), p_s4, width = 12, height = 4)
