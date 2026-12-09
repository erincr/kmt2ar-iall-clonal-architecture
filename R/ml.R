# Classifier features and model helpers (Fig. 2C, Fig. S6). Requires R/setup.R.

library(glmnet)
library(xgboost)
library(grf)
library(pROC)
library(callr)

# TabPFN through a Python environment (TABPFN_PYTHON, from config.R). Runs in a
# separate R process: torch and xgboost/grf both load OpenMP, and loading both
# in one process crashes. `jobs` is a list of list(Xtr, ytr, Xte); returns
# P(y = 1) for each job's Xte.
tabpfn_predict <- function(jobs, seed = SEED) callr::r(
  function(jobs, seed, python) {
    reticulate::use_python(python, required = TRUE)
    tabpfn <- reticulate::import("tabpfn")
    lapply(jobs, function(j) {
      clf <- tabpfn$TabPFNClassifier(device = "cpu", random_state = as.integer(seed))
      clf$fit(unname(j$Xtr), as.integer(j$ytr))
      p <- clf$predict_proba(unname(j$Xte))
      stopifnot(identical(as.integer(clf$classes_), 0:1))
      as.numeric(p[, 2])
    })
  },
  args = list(jobs = jobs, seed = seed, python = TABPFN_PYTHON))

# Stratified fold assignment.
make_folds <- function(y, k, seed) {
  set.seed(seed)
  folds <- vector("list", k)
  for (cls in unique(y)) {
    idx    <- sample(which(y == cls))
    chunks <- split(idx, cut(seq_along(idx), k, labels = FALSE))
    for (i in seq_len(k)) folds[[i]] <- c(folds[[i]], chunks[[i]])
  }
  folds
}

# Non-infant (0232/0331) Dx feature matrix for the four analysed subgroups.
# Returns list(for.modeling, X).
build_noninfant_features <- function(dx_p_data) {
  sgs <- SG_LEVELS

  # V-gene usage (proportions by unique sequence), wide
  v.usage <- unique(dx_p_data[subgroup %in% sgs, .N, by = .(vGeneName, patient_id)])
  v.usage[, frac := N / sum(N), by = patient_id]
  v.usage <- dcast(v.usage, patient_id ~ vGeneName, value.var = "frac")
  v.usage[is.na(v.usage)] <- 0
  keep.cols <- colnames(v.usage)[!grepl("I-|unresolved|-f|-c", colnames(v.usage))]
  v.usage <- v.usage[, ..keep.cols]

  # J-gene usage (proportions), wide
  j.usage <- unique(dx_p_data[subgroup %in% sgs, .N, by = .(jGeneName, patient_id)])
  j.usage[, frac := N / sum(N), by = patient_id]
  j.usage <- dcast(j.usage, patient_id ~ jGeneName, value.var = "frac")
  j.usage[is.na(j.usage)] <- 0

  # Fraction in-frame
  seqstats.freq <- unique(dx_p_data[subgroup %in% sgs,
                                    .(mn.prod = mean(sequenceStatus == "In")), by = patient_id])

  # Max DJ-stem entropy per patient
  stem_entropy <- dx_p_data[
    subgroup %in% sgs & vGeneName != "unresolved" & vGeneName != "",
    .(count = sum(count)), by = .(patient_id, dj_stem, vGeneName)
  ][, {
      p <- count / sum(count); p <- p[p > 0]
      .(entropy = -sum(p * log2(p)))
    }, by = .(patient_id, dj_stem)
  ][, .(max_entropy = max(entropy)), by = patient_id]

  # Fraction VDJ-resolved (read-weighted and unweighted)
  frac_reads <- dx_p_data[subgroup %in% sgs,
    .(frac_vdj       = sum(count[cloneResolved == "VDJ"]) / sum(count),
      frac_vdj_unwtd = mean(cloneResolved == "VDJ")),
    by = patient_id]

  # DJ-only fraction, both weightings
  dj_feats <- dx_p_data[subgroup %in% sgs,
    .(dj_reads = sum(count[cloneResolved == "DJ"]) / sum(count),
      dj_seq   = mean(cloneResolved == "DJ")),
    by = patient_id]

  for.modeling <- Reduce(function(a, b) merge(a, b, all.x = TRUE), list(
    v.usage, j.usage,
    unique(dx_p_data[subgroup %in% sgs, .(patient_id, subgroup)]),
    seqstats.freq, stem_entropy, frac_reads, dj_feats
  ))
  for.modeling[, y := factor(subgroup, levels = sgs)]

  drop  <- c("y", "patient_id", "subgroup")
  model.cols <- setdiff(colnames(for.modeling), drop)
  model.cols <- model.cols[!grepl("-or", model.cols)]
  list(for.modeling = for.modeling, X = makeX(for.modeling[, ..model.cols]))
}

# Infant features, built with the same recipe as the non-infant ones.
assemble_features <- function(dat) {
  v <- unique(dat[, .N, by = .(vGeneName, patient_id)])
  v[, frac := N / sum(N), by = patient_id]
  v <- dcast(v, patient_id ~ vGeneName, value.var = "frac"); v[is.na(v)] <- 0
  vk <- colnames(v)[!grepl("I-|unresolved|-f|-c", colnames(v))]; v <- v[, ..vk]

  j <- unique(dat[, .N, by = .(jGeneName, patient_id)])
  j[, frac := N / sum(N), by = patient_id]
  j <- dcast(j, patient_id ~ jGeneName, value.var = "frac"); j[is.na(j)] <- 0

  prod <- unique(dat[, .(mn.prod = mean(sequenceStatus == "In")), by = patient_id])

  ent <- if ("dj_stem" %in% names(dat)) {
    dat[vGeneName != "unresolved" & vGeneName != "",
        .(count = sum(count)), by = .(patient_id, dj_stem, vGeneName)
    ][, { p <- count / sum(count); p <- p[p > 0]; .(entropy = -sum(p * log2(p))) },
      by = .(patient_id, dj_stem)
    ][, .(max_entropy = max(entropy)), by = patient_id]
  } else data.table(patient_id = unique(dat$patient_id))

  fr <- dat[, .(frac_vdj = sum(count[cloneResolved == "VDJ"]) / sum(count),
                frac_vdj_unwtd = mean(cloneResolved == "VDJ")), by = patient_id]
  dj <- dat[, .(dj_reads = sum(count[cloneResolved == "DJ"]) / sum(count),
                dj_seq   = mean(cloneResolved == "DJ")), by = patient_id]

  Reduce(function(a, b) merge(a, b, all.x = TRUE), list(v, j, prod, ent, fr, dj))
}

# Align an infant feature table to the TRAINED columns of X; unseen genes stay 0.
align_to_training <- function(fm_i, X) {
  feat_i <- setdiff(colnames(fm_i), c("patient_id", "subgroup"))
  newX   <- as.matrix(fm_i[, ..feat_i])

  canon <- function(z) gsub("`", "", gsub("(\\D)0+(\\d)", "\\1\\2", z))  # strip backticks + leading zeros
  inf_pos <- setNames(seq_len(ncol(newX)), canon(colnames(newX)))
  tgt     <- canon(colnames(X))

  Xi <- matrix(0, nrow(newX), ncol(X), dimnames = list(NULL, colnames(X)))
  hit <- tgt %in% names(inf_pos)
  Xi[, hit] <- newX[, inf_pos[tgt[hit]]]
  Xi[is.na(Xi)] <- 0
  Xi
}
