# Supplemental Figure 3B: locus composition (IGH, IGH_D, IGK, IGL) at diagnosis in
# age-matched KMT2A-R vs KMT2A-germline infants (AALL15P1).
#
# Matching: greedy 1:1 nearest-neighbour on age at diagnosis, without replacement,
# within CALIPER_YEARS. Locus fractions are computed both read-weighted and per
# unique sequence; the figure shows read-weighted, BH-adjusted across the four loci.
# Run from paper_code/.

source("R/setup.R")
source("R/load_data.R")   # INFANT_STATUS_FILE
library(readxl)

CALIPER_YEARS <- 4 / 52   # 4 weeks; every infant is < 1 year

# ---- patients: KMT2A status + age at diagnosis ----
status <- fread(file.path(DIR_15P1, INFANT_STATUS_FILE))[
  PatientUSI != "", .(patient_id = PatientUSI, kmt2a = `KMT2A Status`)]
meta <- data.table(read_excel(file.path(DIR_15P1, "AALL23B1_Q_data.xlsx")))[
  , .(patient_id = usi, age_dx)]

dx <- fread(file.path(DIR_15P1, "cache/dx.csv"), select = c("patient_id", "count", "locus"))

# Matching pool: patients with Dx data and a recorded age, since the comparison is at Dx.
pts <- merge(status, meta, by = "patient_id")
pts <- pts[!is.na(age_dx) & patient_id %in% dx$patient_id]
pts[, kmt2a := factor(kmt2a, levels = c("KMT2A-G", "KMT2A-R"))]

# ---- age matching: each KMT2A-R case (youngest first) takes the closest
# still-unused KMT2A-G control within the caliper; cases with none are dropped ----
cases <- pts[kmt2a == "KMT2A-R"][order(age_dx)]
avail <- pts[kmt2a == "KMT2A-G"]
pairs <- list()
for (i in seq_len(nrow(cases))) {
  if (nrow(avail) == 0) break
  d_age <- abs(avail$age_dx - cases$age_dx[i]); j <- which.min(d_age)
  if (d_age[j] > CALIPER_YEARS) next
  pairs[[length(pairs) + 1]] <- data.table(pair = length(pairs) + 1,
    case = cases$patient_id[i], control = avail$patient_id[j], age_diff = d_age[j])
  avail <- avail[-j]
}
pairs <- rbindlist(pairs)
matched <- rbind(pairs[, .(pair, patient_id = case)], pairs[, .(pair, patient_id = control)])
matched <- merge(matched, pts, by = "patient_id")
cat(sprintf("\nPool: %d KMT2A-R, %d KMT2A-G. Matched %d pairs (caliper %.2f years).\n",
            nrow(cases), nrow(pts[kmt2a == "KMT2A-G"]), nrow(pairs), CALIPER_YEARS))
cat("Age difference within pairs (years):\n"); print(summary(pairs$age_diff))

# ---- locus fractions at Dx, both weightings ----
d <- dx[patient_id %in% matched$patient_id & count > 0]
frac <- rbind(
  d[, .(n = sum(count), weighting = "reads"),            by = .(patient_id, locus)],
  d[, .(n = .N,         weighting = "unique sequences"), by = .(patient_id, locus)]
)
frac[, frac := n / sum(n), by = .(patient_id, weighting)]
# patients with no reads at a locus get 0, not missing
frac <- frac[CJ(patient_id = matched$patient_id, locus = c("IGH", "IGH_D", "IGK", "IGL"),
                weighting = c("reads", "unique sequences")),
             on = .(patient_id, locus, weighting)]
frac[is.na(frac), frac := 0]
frac <- merge(frac, matched[, .(patient_id, kmt2a)], by = "patient_id")

# ---- exact two-sided Wilcoxon per locus, BH-adjusted across the four loci ----
res <- frac[, .(n_R = sum(kmt2a == "KMT2A-R"), n_G = sum(kmt2a == "KMT2A-G"),
                median_R = median(frac[kmt2a == "KMT2A-R"]),
                median_G = median(frac[kmt2a == "KMT2A-G"]),
                p = wilcox.test(frac ~ kmt2a, exact = TRUE)$p.value),
            by = .(weighting, locus)][order(weighting, locus)]
res[, p_bh := p.adjust(p, method = "BH"), by = weighting]
cat("\nFig S3B: locus composition, age-matched subset\n")
print(res[, .(weighting, locus, n_R, n_G, median_R = round(median_R, 3),
              median_G = round(median_G, 3), p = signif(p, 3), p_bh = signif(p_bh, 3))])

# ---- Fig. S3B: read-weighted IGH DJ-only and IGK, BH-adjusted P ----
LOCI <- c(IGH_D = "IGH DJ only", IGK = "IGK")
pd <- frac[weighting == "reads" & locus %in% names(LOCI)]
pd[, locus_lab := factor(LOCI[locus], levels = LOCI)]
pd[, grp := factor(fifelse(kmt2a == "KMT2A-R", "KMT2A-R", "KMT2A-germline"),
                   levels = c("KMT2A-germline", "KMT2A-R"))]

lab <- res[weighting == "reads" & locus %in% names(LOCI)]
lab[, locus_lab := factor(LOCI[locus], levels = LOCI)]
lab <- merge(lab, pd[, .(y = max(frac) * 1.12), by = locus_lab], by = "locus_lab")
lab[, label := sprintf("italic(P) == '%s'", sapply(signif(p_bh, 3), format))]   # format each separately: no shared padding

set.seed(1)
p_s3b <- ggplot(pd, aes(grp, frac, fill = grp)) +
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

ggsave(file.path(DIR_OUT, "figS3b.pdf"), p_s3b, width = 5, height = 4)
