# Figure 1C, 1D: diagnostic BCR repertoire in KMT2A-R vs KMT2A-germline infants (AALL15P1).
#
# 1C: each patient's fraction of all Ig reads (IgH + Igk + Igl) from each locus,
#     two-sided exact Wilcoxon rank-sum test, BH-adjusted across the four loci.
#     Same recipe as figS3.R, on all infants instead of the age-matched subset.
# 1D: each patient's fraction of IgH VDJ reads using IGHV6-1, two-sided
#     Wilcoxon rank-sum test.
# Run from paper_code/.

source("R/setup.R")
source("R/load_data.R")   # INFANT_STATUS_FILE

# ---- patients with KMT2A status and Dx data ----
status <- fread(file.path(DIR_15P1, INFANT_STATUS_FILE))[
  PatientUSI != "", .(patient_id = PatientUSI, kmt2a = `KMT2A Status`)]
dx  <- fread(file.path(DIR_15P1, "cache/dx.csv"), select = c("patient_id", "count", "locus", "vGeneName"))
pts <- status[patient_id %in% dx$patient_id]
pts[, kmt2a := factor(kmt2a, levels = c("KMT2A-G", "KMT2A-R"))]

# ---- locus fractions at Dx, both weightings ----
d <- dx[patient_id %in% pts$patient_id & count > 0]
frac <- rbind(
  d[, .(n = sum(count), weighting = "reads"),            by = .(patient_id, locus)],
  d[, .(n = .N,         weighting = "unique sequences"), by = .(patient_id, locus)]
)
frac[, frac := n / sum(n), by = .(patient_id, weighting)]
# patients with no reads at a locus get 0, not missing
frac <- frac[CJ(patient_id = pts$patient_id, locus = c("IGH", "IGH_D", "IGK", "IGL"),
                weighting = c("reads", "unique sequences")),
             on = .(patient_id, locus, weighting)]
frac[is.na(frac), frac := 0]
frac <- merge(frac, pts, by = "patient_id")

# ---- two-sided Wilcoxon per locus (exact and normal approximation), BH across loci ----
res <- frac[, .(n_R = sum(kmt2a == "KMT2A-R"), n_G = sum(kmt2a == "KMT2A-G"),
                median_R = median(frac[kmt2a == "KMT2A-R"]),
                median_G = median(frac[kmt2a == "KMT2A-G"]),
                p_exact  = wilcox.test(frac ~ kmt2a, exact = TRUE)$p.value,
                p_approx = wilcox.test(frac ~ kmt2a, exact = FALSE)$p.value),
            by = .(weighting, locus)][order(weighting, locus)]
res[, `:=`(p_exact_bh  = p.adjust(p_exact,  method = "BH"),
           p_approx_bh = p.adjust(p_approx, method = "BH")), by = weighting]
cat("\nFig 1C: locus composition at Dx\n")
print(res[, .(weighting, locus, n_R, n_G, median_R = round(median_R, 3), median_G = round(median_G, 3),
              p_exact = signif(p_exact, 3), p_exact_bh = signif(p_exact_bh, 3),
              p_approx = signif(p_approx, 3), p_approx_bh = signif(p_approx_bh, 3))])

# ---- Fig. 1C: read-weighted, BH-adjusted exact P ----
LOCI <- c(IGH = "IGH", IGH_D = "IGH DJ only", IGK = "IGK", IGL = "IGL")
pd <- frac[weighting == "reads"]
pd[, locus_lab := factor(LOCI[locus], levels = LOCI)]
pd[, grp := factor(fifelse(kmt2a == "KMT2A-R", "KMT2A-R", "KMT2A-germline"),
                   levels = c("KMT2A-germline", "KMT2A-R"))]

lab <- res[weighting == "reads"]
lab[, locus_lab := factor(LOCI[locus], levels = LOCI)]
lab <- merge(lab, pd[, .(y = max(frac) * 1.12), by = locus_lab], by = "locus_lab")
lab[, label := sprintf("italic(P) == '%s'", sapply(signif(p_exact_bh, 3), format))]

set.seed(1)
p_1c <- ggplot(pd, aes(grp, frac, fill = grp)) +
  geom_boxplot(outlier.shape = NA, width = 0.6, colour = "grey20") +
  geom_jitter(width = 0.12, height = 0, colour = "grey30", alpha = 0.6, size = 1.8) +
  geom_text(data = lab, aes(x = 1.5, y = y, label = label), parse = TRUE,
            inherit.aes = FALSE, size = 4) +
  scale_fill_manual(values = c("KMT2A-germline" = "#1F3A68", "KMT2A-R" = "#9B2335"),
                    guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.15))) +
  facet_wrap(~ locus_lab, scales = "free_y") +
  labs(x = NULL, y = "Fraction of reads") +
  theme_minimal(base_size = 12) +
  theme(strip.background = element_rect(fill = "grey85", colour = NA),
        strip.text       = element_text(face = "bold", size = 12),
        axis.title.y     = element_text(face = "bold"),
        axis.text.x      = element_text(angle = 45, hjust = 1, face = "italic"),
        panel.grid.minor = element_blank())

ggsave(file.path(DIR_OUT, "fig1c.pdf"), p_1c, width = 6, height = 6)

# ---- Fig. 1D: IGHV6-1 usage, fraction of IgH VDJ reads ----
vdj <- dx[patient_id %in% pts$patient_id & count > 0 & locus %chin% c("IGH", "IGH_D") &
            !vGeneName %chin% c("", "unresolved")]
v61 <- vdj[, .(frac = sum(count[grepl("IGHV0?6-0?1$", vGeneName)]) / sum(count)), by = patient_id]
v61 <- merge(pts, v61, by = "patient_id", all.x = TRUE)
v61[is.na(frac), frac := 0]
v61[, grp := factor(fifelse(kmt2a == "KMT2A-R", "KMT2A-R", "KMT2A-germline"),
                    levels = c("KMT2A-germline", "KMT2A-R"))]

p_1d_val <- wilcox.test(frac ~ kmt2a, data = v61)$p.value
cat(sprintf("\nFig 1D: IGHV6-1 fraction of IgH VDJ reads, n = %d KMT2A-R, %d KMT2A-G; median %.3f vs %.3f; Wilcoxon P = %.2g\n",
            v61[kmt2a == "KMT2A-R", .N], v61[kmt2a == "KMT2A-G", .N],
            v61[kmt2a == "KMT2A-R", median(frac)], v61[kmt2a == "KMT2A-G", median(frac)], p_1d_val))

set.seed(1)
p_1d <- ggplot(v61, aes(grp, frac, fill = grp)) +
  geom_boxplot(outlier.shape = NA, width = 0.6, colour = "grey20") +
  geom_jitter(width = 0.12, height = 0, colour = "grey30", alpha = 0.6, size = 1.8) +
  annotate("text", x = 1.5, y = max(v61$frac) * 1.1, parse = TRUE,
           label = sprintf("italic(P) == '%s'", format(signif(p_1d_val, 2)))) +
  scale_fill_manual(values = c("KMT2A-germline" = "#1F3A68", "KMT2A-R" = "#9B2335"), guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.15))) +
  labs(x = NULL, y = "IGHV06-01 fraction of IgH VDJ reads") +
  theme_minimal(base_size = 12) +
  theme(axis.title.y     = element_text(face = "bold"),
        axis.text.x      = element_text(angle = 45, hjust = 1, face = "italic"),
        panel.grid.minor = element_blank())

ggsave(file.path(DIR_OUT, "fig1d.pdf"), p_1d, width = 3.5, height = 4)
