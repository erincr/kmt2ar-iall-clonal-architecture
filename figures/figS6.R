# Supplemental Figure 6: pairwise subgroup separability, non-infant (AALL0232/0331) Dx.
# One two-class model per pair of subgroups: lasso, probability forest, XGBoost, TabPFN.
# Lasso, XGBoost and TabPFN use 10-fold cross-validated predictions; the probability
# forest uses out-of-bag predictions.
# Run from paper_code/. Slow: 4 models x 6 pairs, TabPFN out-of-process.

source("R/setup.R")
source("R/load_data.R")
source("R/ml.R")

p_data       <- load_noninfant("dx")
feats        <- build_noninfant_features(p_data$dx)
for.modeling <- feats$for.modeling
X            <- feats$X
rm(p_data); invisible(gc())

# One-pair binary pipeline: lasso, probability forest, XGBoost, TabPFN.
run_pair <- function(pos, neg) {
  ss <- for.modeling$y %in% c(pos, neg)
  yb <- 1 * (for.modeling$y[ss] == pos)
  Xp <- X[ss, , drop = FALSE]

  set.seed(SEED)
  fl  <- make_folds(yb, k = 10, seed = SEED)
  fid <- integer(length(yb)); for (i in seq_along(fl)) fid[fl[[i]]] <- i

  fit   <- cv.glmnet(Xp, yb, family = "binomial", type.measure = "auc",
                     foldid = fid, alpha = 1, keep = TRUE)
  p_las <- fit$fit.preval[, fit$lambda == fit$lambda.min]

  set.seed(SEED)
  g     <- probability_forest(Xp, as.factor(yb), num.trees = 450,
                              honesty = FALSE, ci.group.size = 1)
  p_grf <- predict(g)$predictions[, "1"]   # out-of-bag

  dtr   <- xgb.DMatrix(Xp, label = yb)
  par   <- list(objective = "binary:logistic", eval_metric = "logloss",
                eta = 0.05, max_depth = 3, min_child_weight = 1,
                subsample = 0.8, colsample_bytree = 0.8,
                scale_pos_weight = sum(yb == 0) / sum(yb == 1))
  cvx    <- xgb.cv(par, dtr, nrounds = 2000, folds = fl,
                   early_stopping_rounds = 50, verbose = 0)
  el     <- cvx$evaluation_log
  best_n <- which.min(el[[grep("^test_.*_mean$", names(el))[1]]])
  p_xgb  <- numeric(length(yb))
  for (i in seq_along(fl)) {
    te <- fl[[i]]
    m  <- xgb.train(par, xgb.DMatrix(Xp[-te, , drop = FALSE], label = yb[-te]),
                    nrounds = best_n, verbose = 0)
    p_xgb[te] <- predict(m, xgb.DMatrix(Xp[te, , drop = FALSE]))
  }

  # TabPFN out-of-fold: one job per fold, all in one subprocess.
  jobs  <- lapply(fl, function(te) list(Xtr = Xp[-te, , drop = FALSE], ytr = yb[-te],
                                        Xte = Xp[te, , drop = FALSE]))
  out   <- tabpfn_predict(jobs)
  p_tab <- numeric(length(yb))
  for (i in seq_along(fl)) p_tab[fl[[i]]] <- out[[i]]

  preds <- list(Lasso = p_las, `Prob. forest` = p_grf, XGBoost = p_xgb, TabPFN = p_tab)

  print(c(n = length(yb), lengths(preds), na = sum(is.na(unlist(preds)))))
  vapply(preds, function(pp)
    as.numeric(pROC::auc(pROC::roc(yb, pp, levels = c(0, 1),
                                   direction = "<", quiet = TRUE))),
    numeric(1))
}

pairwise_auc <- rbindlist(lapply(combn(SG_LEVELS, 2, simplify = FALSE), function(pr) {
  data.table(pos = pr[1], neg = pr[2], t(round(run_pair(pr[1], pr[2]), 3)))
}))
cat("\nFig S6: pairwise AUROC\n"); print(pairwise_auc)
dir.create(file.path(DIR_OUT, "stats"), showWarnings = FALSE)
fwrite(pairwise_auc, file.path(DIR_OUT, "stats", "figS6_pairwise_auc.csv"))

# AUROC is symmetric in the pair, so show each pair once: upper triangle, with
# KMT2A-R's comparisons across the top row. All four subgroups stay on both axes
# (drop = FALSE), so rows and columns match and the diagonal/lower triangle are blank.
pw <- melt(pairwise_auc, id.vars = c("pos", "neg"),
           variable.name = "model", value.name = "auc")
pw <- pw[, .(pos = neg, neg = pos, model, auc)]
pw[, `:=`(pos = factor(pos, levels = SG_LEVELS),
          neg = factor(neg, levels = rev(SG_LEVELS)))]
pw[, txt := fifelse(auc > 0.80, "white", "grey15")]

# Fill limits anchored at c(0.5, 1): 0.5 is chance, so pale = uninformative.
p_s6 <- ggplot(pw, aes(pos, neg, fill = auc)) +
  geom_tile(colour = "white", linewidth = 0.8) +
  geom_text(aes(label = sprintf("%.2f", auc), colour = txt),
            size = 3.1, show.legend = FALSE) +
  scale_colour_identity() +
  scale_fill_gradient(low = "grey96", high = "#0072B2",
                      limits = c(0.5, 1), breaks = seq(0.5, 1, 0.1),
                      name = "AUROC") +
  scale_x_discrete(drop = FALSE) +
  scale_y_discrete(drop = FALSE) +
  facet_wrap(~ model) +
  coord_equal() +
  labs(x = NULL, y = NULL,
       title = "0232/0331: pairwise subgroup separability",
       subtitle = "10-fold cross-validated AUROC; 0.50 is chance.") +
  theme(axis.text.x     = element_text(angle = 45, hjust = 1),
        panel.grid      = element_blank(),
        panel.border    = element_blank(),
        legend.key.height = unit(1.4, "lines"))
ggsave(file.path(DIR_OUT, "figS6.pdf"), p_s6, width = 9, height = 8)
