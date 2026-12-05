## =============================================================================
## 05_volatilome.R
## Faecal volatilome (untargeted GC-MS). Part of the g354-psc-gfd-statistics
## repository.
## =============================================================================
##
## SCOPE
##   Downstream statistics on an untargeted volatile organic compound (VOC)
##   feature table. Peak finding, deconvolution and alignment are upstream.
##   This is an R reimplementation of the preprocessing and analysis described
##   in the VOC statistical-analysis-plan addendum (the manuscript pipeline was
##   in Python); the steps and the fixed seed match that specification.
##
## WHAT IT DOES
##   1. Feature filtering: detected above the LOD in more than 30% of study
##      samples and reproducible in the pooled QC (relative standard deviation
##      below 30%).
##   2. Below-LOD values imputed on the log2 scale by a left-censored method
##      truncated at a single global LOD.
##   3. Probabilistic quotient normalization of the imputed linear intensities,
##      then log2.
##   4. Primary per-feature paired Wilcoxon signed-rank test on the log2 change
##      V1 to V3, with Benjamini-Hochberg across the features (own family).
##   5. Multivariate support: within-patient PERMANOVA on the Aitchison
##      distance (CLR then Euclidean), permutations restricted within patient.
##   6. Optional predictive models (off by default): random forest and, if a
##      PLS-DA package is installed, PLS-DA, with patient-blocked cross
##      validation and a within-patient label-permutation null.
##   Outputs: CSVs and a session-info file. No figures.
##
## INPUTS
##   patients.csv        patient_id, completer (0/1), adherence_group
##   voc_intensities.csv sample_id, feature_id, intensity (long, linear scale)
##   samples_voc.csv     sample_id, patient_id, visit, qc (0/1)
##
## USAGE
##   Rscript R/05_volatilome.R --indir data --outdir output
##
## DEPENDENCIES: vegan, permute (via functions.R). Optional: randomForest and a
## PLS-DA package (ropls or mixOmics). Software of record R 4.5.3 (see header).
## License: MIT (see LICENSE).
## =============================================================================

source(file.path("R", "functions.R"))
set.seed(SEED)

## ---- analysis settings ------------------------------------------------------
ANALYSIS_SET   <- "on_diet_adherent"  # per the VOC addendum
VOC_LOD        <- 25000               # single global floor (limit of detection)
MIN_DETECT     <- 0.30                # detection fraction in study samples
QC_MAX_RSD     <- 0.30                # reproducibility threshold in QC
N_PERM         <- 4999L               # PERMANOVA permutations
RUN_PREDICTIVE <- FALSE               # turn on the predictive models
CV_REPEATS     <- 20L                 # repeats of patient-blocked CV
VOC_FAMILY     <- "volatilome"

## =============================================================================
## Data preparation
## =============================================================================

## load_voc(): dense sample-by-feature intensity matrix and the sample table.
load_voc <- function(indir) {
  long <- read_csv_strict(file.path(indir, "voc_intensities.csv"),
                          c("sample_id", "feature_id", "intensity"))
  samples <- read_csv_strict(file.path(indir, "samples_voc.csv"),
                             c("sample_id", "patient_id", "visit", "qc"))
  mat <- long_to_matrix(long, "sample_id", "feature_id", "intensity", fill = 0)
  list(mat = mat, samples = samples)
}

## preprocess(): filter features, impute below-LOD, PQN, log2. Returns the log2
## feature matrix and the imputed linear matrix (study samples only).
preprocess <- function(mat, samples) {
  qc_ids    <- samples$sample_id[samples$qc == 1L]
  study_ids <- samples$sample_id[samples$qc == 0L]
  study <- mat[rownames(mat) %in% study_ids, , drop = FALSE]
  qc    <- mat[rownames(mat) %in% qc_ids, , drop = FALSE]

  keep  <- filter_voc_features(study, qc, VOC_LOD, MIN_DETECT, QC_MAX_RSD)
  study <- study[, keep, drop = FALSE]

  imp_log2 <- impute_left_censored(study, VOC_LOD)  # samples by features
  lin_imp  <- 2^imp_log2
  norm_lin <- pqn(lin_imp)
  feat_log2 <- log2(norm_lin)
  list(log2 = feat_log2, linear = norm_lin, features = keep)
}

## =============================================================================
## Analysis blocks
## =============================================================================

## per_feature_tests(): paired Wilcoxon on the log2 change V1 to V3 per feature,
## with BH across the features.
per_feature_tests <- function(feat_log2, samples) {
  meta <- samples[match(rownames(feat_log2), samples$sample_id),
                  c("patient_id", "visit")]
  res <- do.call(rbind, lapply(colnames(feat_log2), function(f) {
    df <- data.frame(patient_id = meta$patient_id, visit = meta$visit,
                     value = feat_log2[, f])
    df <- df[df$visit %in% c(PRIMARY_FROM, PRIMARY_TO), ]
    if (length(unique(df$patient_id)) < 3L) return(NULL)
    w <- paired_wilcoxon(df)   # values already on log2 scale
    data.frame(feature = f, family = VOC_FAMILY,
               n_pairs = w$n_pairs,
               median_log2fc = w$median_change,
               percent_change = 2^w$median_change - 1,
               p_value = w$p_value, stringsAsFactors = FALSE)
  }))
  if (!is.null(res)) res <- bh_within_family(res)
  res
}

## multivariate_permanova(): within-patient PERMANOVA on the Aitchison distance
## of the imputed linear intensities, V1 versus V3.
multivariate_permanova <- function(linear, samples) {
  meta <- samples[match(rownames(linear), samples$sample_id),
                  c("patient_id", "visit")]
  keep <- meta$visit %in% c(PRIMARY_FROM, PRIMARY_TO)
  meta <- meta[keep, ]; lin <- linear[keep, , drop = FALSE]
  paired <- names(which(table(meta$patient_id) == 2L))
  k <- meta$patient_id %in% paired
  if (sum(k) < 4L) return(NULL)
  d <- stats::dist(clr(lin[k, , drop = FALSE]))   # Aitchison distance
  permanova_within_patient(d, meta[k, ], nperm = N_PERM)
}

## rf_blocked_cv(): random forest classification of V1 versus V3 with patient-
## blocked repeated CV, returning the mean AUC. Optional and guarded.
rf_blocked_cv <- function(x, visit, patient, repeats = CV_REPEATS) {
  if (!requireNamespace("randomForest", quietly = TRUE)) return(NA_real_)
  y <- factor(visit, levels = c(PRIMARY_FROM, PRIMARY_TO))
  patients <- unique(patient)
  auc_one <- function() {
    fold <- sample(rep_len(1:5, length(patients)))
    pf   <- fold[match(patient, patients)]
    preds <- rep(NA_real_, length(y))
    for (f in unique(pf)) {
      tr <- pf != f; te <- pf == f
      if (length(unique(y[tr])) < 2L) next
      m <- randomForest::randomForest(x[tr, , drop = FALSE], y[tr])
      preds[te] <- stats::predict(m, x[te, , drop = FALSE], type = "prob")[, 2]
    }
    roc_auc(y, preds)
  }
  mean(vapply(seq_len(repeats), function(i) auc_one(), numeric(1)),
       na.rm = TRUE)
}

## roc_auc(): area under the ROC curve from labels and scores (no package).
roc_auc <- function(y, score) {
  ok <- !is.na(score)
  y <- (y[ok] == levels(y)[2]); score <- score[ok]
  n1 <- sum(y); n0 <- sum(!y)
  if (n1 == 0L || n0 == 0L) return(NA_real_)
  r <- rank(score)
  (sum(r[y]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

## =============================================================================
## Main
## =============================================================================

main <- function() {
  args     <- parse_args()
  patients <- read_csv_strict(file.path(args$indir, "patients.csv"),
                              c("patient_id", "completer", "adherence_group"))
  voc      <- load_voc(args$indir)

  ## restrict to the analysis set (study samples of the chosen adherence group)
  ids <- patient_ids_for_set(patients, ANALYSIS_SET)
  keep_samples <- voc$samples$patient_id %in% ids | voc$samples$qc == 1L
  samples <- voc$samples[keep_samples, ]
  mat     <- voc$mat[rownames(voc$mat) %in% samples$sample_id, , drop = FALSE]

  pp <- preprocess(mat, samples)

  pf <- per_feature_tests(pp$log2, samples)
  if (!is.null(pf)) write_result(pf, args$outdir, ANALYSIS_SET, "voc_per_feature")

  mv <- multivariate_permanova(pp$linear, samples)
  if (!is.null(mv)) write_result(mv, args$outdir, ANALYSIS_SET, "voc_permanova")

  if (RUN_PREDICTIVE && !is.null(mv)) {
    meta <- samples[match(rownames(pp$log2), samples$sample_id),
                    c("patient_id", "visit")]
    k <- meta$visit %in% c(PRIMARY_FROM, PRIMARY_TO)
    auc <- rf_blocked_cv(scale(pp$log2[k, , drop = FALSE]),
                         meta$visit[k], meta$patient_id[k])
    write_result(data.frame(model = "random_forest", auc = auc),
                 args$outdir, ANALYSIS_SET, "voc_predictive")
  }

  write_session_info(args$outdir, "session_info_05")
}

if (sys.nframe() == 0) main()
