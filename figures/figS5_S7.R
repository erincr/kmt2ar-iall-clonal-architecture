# Supplemental Figures 5 and 7: mean IGHV gene distance rank, non-infant (AALL0232/0331).
#   S5  Dx, each unique IgH sequence counted once; the paper panel is "Without IGHV6-1"
#   S7  EOI, weighted by read count; the paper panel is "With IGHV6-1"
# Each plot shows both panels (with / without IGHV6-1). Non-infant subgroups are
# taken from Dx (sg_ped). BH adjustment over all six subgroup pairs, per panel.
# Run from paper_code/.

source("R/setup.R")
source("R/load_data.R")
source("R/v_rank.R")

p_data <- load_noninfant(c("dx", "eoi"))
dir.create(file.path(DIR_OUT, "stats"), showWarnings = FALSE)

# ---- Fig. S5: Dx, unique sequences ----
vt_s5 <- v_rank_tables(p_data$dx, p_data$sg_ped, SG_LEVELS, weighted = FALSE)
tests_s5 <- v_rank_tests(vt_s5)
cat("\nFig S5: non-infant Dx mean IGHV rank (unique sequences), BH-adjusted\n"); print(tests_s5)
fwrite(tests_s5, file.path(DIR_OUT, "stats", "figS5_tests.csv"))

p_s5 <- plot_v_rank(vt_s5$with61, vt_s5$no61,
                    title = "0232/0331: Diagnosis",
                    subtitle = "Usage measured by unique sequences")
set.seed(SEED)
ggsave(file.path(DIR_OUT, "figS5.pdf"), p_s5, width = 10, height = 6)

# ---- Fig. S7: EOI, read-weighted ----
vt_s7 <- v_rank_tables(p_data$eoi, p_data$sg_ped, SG_LEVELS, weighted = TRUE)
tests_s7 <- v_rank_tests(vt_s7)
cat("\nFig S7: non-infant EOI mean IGHV rank (read count), BH-adjusted\n"); print(tests_s7)
fwrite(tests_s7, file.path(DIR_OUT, "stats", "figS7_tests.csv"))

p_s7 <- plot_v_rank(vt_s7$with61, vt_s7$no61,
                    title = "0232/0331: End of induction",
                    subtitle = "Usage measured by read count")
set.seed(SEED)
ggsave(file.path(DIR_OUT, "figS7.pdf"), p_s7, width = 10, height = 6)
