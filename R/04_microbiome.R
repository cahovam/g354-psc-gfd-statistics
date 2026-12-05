## =============================================================================
## 04_microbiome.R
## Faecal 16S microbiome: alpha, beta and whole-community analyses. Part of the
## g354-psc-gfd-statistics repository.
## =============================================================================
##
## SCOPE
##   Downstream statistics on a feature (ASV) count table from short-read 16S
##   rRNA sequencing. DNA extraction, read processing, denoising and taxonomic
##   assignment are upstream and are not included here.
##
## WHAT IT DOES
##   1. Alpha diversity (confirmatory): observed richness, Shannon and inverse
##      Simpson, from averaged rarefaction to a fixed depth. Model A (V1 to V3,
##      log scale, percent change) and Model B (segmented run-in) on each
##      analysis set. Benjamini-Hochberg within the three measures, applied to
##      Model A and to Model B separately.
##   2. Beta diversity (confirmatory readout): paired within-patient PERMANOVA
##      on Aitchison distances (centred log-ratio, then Euclidean), with
##      permutations restricted within patient, reporting the marginal visit
##      effect (R2 and p). The first three principal components of the CLR
##      genus table are analysed with Model A and Model B as supportive and
##      unadjusted.
##   3. Whole-community composition (supportive, unadjusted): a sign-flip test
##      on the mean within-patient V1 to V3 shift (test A) and on the shift
##      after subtracting the V0 to V2 change (test B).
##   Outputs: CSVs per analysis set and a session-info file. No figures.
##
## INPUTS
##   patients.csv            patient_id, completer (0/1), adherence_group
##   asv_counts.csv          sample_id, feature_id, count (long)
##   samples_microbiome.csv  sample_id, patient_id, visit, reads
##   taxonomy.csv (optional) feature_id, genus  (for the genus-level steps)
##
## USAGE
##   Rscript R/04_microbiome.R --indir data --outdir output
##
## DEPENDENCIES: vegan, permute, lme4, lmerTest (via functions.R).
## Software of record R 4.6.1. License: MIT (see LICENSE).
## =============================================================================

source(file.path("R", "functions.R"))
set.seed(SEED)

## ---- analysis settings ------------------------------------------------------
ANALYSIS_SETS  <- c("fas", "completers", "on_diet_adherent", "non_adherent")
ALPHA_DEPTH    <- 10000L   # rarefaction depth; samples below this are excluded
ALPHA_REPS     <- 100L     # rarefaction repetitions, then averaged
MIN_PREVALENCE <- 0.10     # genus kept if present in at least 10% of samples
N_PERM         <- 4999L    # permutations for PERMANOVA and sign-flip tests
ALPHA_MEASURES <- c("observed", "shannon", "invsimpson")

## =============================================================================
## Data preparation
## =============================================================================

## load_counts(): dense sample-by-feature count matrix from the long table.
load_counts <- function(indir) {
  long <- read_csv_strict(file.path(indir, "asv_counts.csv"),
                          c("sample_id", "feature_id", "count"))
  long_to_matrix(long, "sample_id", "feature_id", "count", fill = 0)
}

## collapse_to_genus(): sum feature counts within genus using the taxonomy, or
## return the feature matrix unchanged if no taxonomy is supplied.
collapse_to_genus <- function(counts, indir) {
  tax_path <- file.path(indir, "taxonomy.csv")
  if (!file.exists(tax_path)) return(counts)
  tax <- read_csv_strict(tax_path, c("feature_id", "genus"))
  genus <- tax$genus[match(colnames(counts), tax$feature_id)]
  genus[is.na(genus)] <- "unassigned"
  t(rowsum(t(counts), group = genus))
}

## alpha_table(): averaged rarefied alpha diversity joined to the metadata as a
## long table with one row per sample and measure.
alpha_table <- function(counts, samples) {
  a <- rarefied_alpha(counts, depth = ALPHA_DEPTH, reps = ALPHA_REPS)
  a$sample_id <- rownames(a)
  m <- merge(a, samples, by = "sample_id")
  long <- stats::reshape(m[, c("patient_id", "visit", ALPHA_MEASURES)],
                         varying = ALPHA_MEASURES, v.names = "value",
                         timevar = "measure", times = ALPHA_MEASURES,
                         direction = "long")
  long[, c("patient_id", "visit", "measure", "value")]
}

## clr_by_sample(): prevalence-filtered CLR matrix (samples by genus).
clr_by_sample <- function(counts) {
  filt <- prevalence_filter(counts, MIN_PREVALENCE)
  clr(filt)
}

## patient_visit_matrix(): CLR rows for one visit, indexed by patient.
patient_visit_matrix <- function(clr_mat, samples, visit) {
  s <- samples[samples$visit == visit, ]
  idx <- match(s$sample_id, rownames(clr_mat))
  ok <- !is.na(idx)
  m <- clr_mat[idx[ok], , drop = FALSE]
  rownames(m) <- s$patient_id[ok]
  m
}

## =============================================================================
## Analysis blocks
## =============================================================================

## run_alpha(): Model A and Model B per measure on one analysis set, with BH
## within the three measures for each model.
run_alpha <- function(alpha_long, patients, set) {
  ids <- patient_ids_for_set(patients, set)
  d   <- alpha_long[alpha_long$patient_id %in% ids, ]

  res <- do.call(rbind, lapply(ALPHA_MEASURES, function(ms) {
    df <- d[d$measure == ms, c("patient_id", "visit", "value")]
    if (length(unique(df$patient_id)) < 3L) return(NULL)
    a <- model_A(df, log_scale = TRUE)
    b <- model_B(df, log_scale = TRUE)
    cbind(data.frame(measure = ms, family = "alpha_diversity",
                     stringsAsFactors = FALSE), rbind(a, b))
  }))
  if (is.null(res)) return(NULL)
  res$q_value <- NA_real_
  for (mdl in c("A", "B")) {
    i <- res$model == mdl
    res$q_value[i] <- stats::p.adjust(res$p_value[i], method = "BH")
  }
  res
}

## run_beta_permanova(): paired within-patient PERMANOVA on Aitchison distance.
run_beta_permanova <- function(clr_mat, samples, patients, set) {
  ids  <- patient_ids_for_set(patients, set)
  s    <- samples[samples$patient_id %in% ids &
                    samples$visit %in% c(PRIMARY_FROM, PRIMARY_TO), ]
  idx  <- match(s$sample_id, rownames(clr_mat))
  ok   <- !is.na(idx)
  m    <- clr_mat[idx[ok], , drop = FALSE]
  meta <- s[ok, c("patient_id", "visit")]
  ## keep only patients with both visits (a defined pair)
  paired <- names(which(table(meta$patient_id) == 2L))
  keep   <- meta$patient_id %in% paired
  if (sum(keep) < 4L) return(NULL)
  d <- stats::dist(m[keep, , drop = FALSE])   # Aitchison = Euclidean on CLR
  out <- permanova_within_patient(d, meta[keep, ], nperm = N_PERM)
  cbind(data.frame(set = set, stringsAsFactors = FALSE), out)
}

## run_pcs(): first three CLR principal components, Model A and Model B.
run_pcs <- function(clr_mat, samples, patients, set, n_pc = 3L) {
  pc <- stats::prcomp(clr_mat, center = TRUE, scale. = FALSE)
  scores <- as.data.frame(pc$x[, seq_len(n_pc), drop = FALSE])
  scores$sample_id <- rownames(scores)
  m  <- merge(scores, samples, by = "sample_id")
  ids <- patient_ids_for_set(patients, set)
  m  <- m[m$patient_id %in% ids, ]

  do.call(rbind, lapply(seq_len(n_pc), function(k) {
    df <- data.frame(patient_id = m$patient_id, visit = m$visit,
                     value = m[[paste0("PC", k)]])
    if (length(unique(df$patient_id)) < 3L) return(NULL)
    a <- model_A(df, log_scale = FALSE)   # PC scores in native units
    b <- model_B(df, log_scale = FALSE)
    cbind(data.frame(component = paste0("PC", k), set = set,
                     stringsAsFactors = FALSE), rbind(a, b))
  }))
}

## run_signflip(): whole-community sign-flip tests A and B on CLR shifts.
run_signflip <- function(clr_mat, samples, patients, set) {
  ids <- patient_ids_for_set(patients, set)
  s   <- samples[samples$patient_id %in% ids, ]
  v0 <- patient_visit_matrix(clr_mat, s, "V0")
  v1 <- patient_visit_matrix(clr_mat, s, "V1")
  v2 <- patient_visit_matrix(clr_mat, s, "V2")
  v3 <- patient_visit_matrix(clr_mat, s, "V3")

  ## test A: V1 to V3 shift, patients with both V1 and V3
  pa <- intersect(rownames(v1), rownames(v3))
  resA <- if (length(pa) >= 3L)
    cbind(test = "A", signflip_test(v3[pa, , drop = FALSE] -
                                      v1[pa, , drop = FALSE], N_PERM))
  else NULL

  ## test B: (V1 to V3) minus (V0 to V2), patients with all four visits
  pb <- Reduce(intersect, list(rownames(v0), rownames(v1),
                               rownames(v2), rownames(v3)))
  resB <- if (length(pb) >= 3L) {
    shift <- (v3[pb, , drop = FALSE] - v1[pb, , drop = FALSE]) -
             (v2[pb, , drop = FALSE] - v0[pb, , drop = FALSE])
    cbind(test = "B", signflip_test(shift, N_PERM))
  } else NULL

  out <- rbind(resA, resB)
  if (is.null(out)) return(NULL)
  cbind(data.frame(set = set, stringsAsFactors = FALSE), out)
}

## =============================================================================
## Main
## =============================================================================

main <- function() {
  args     <- parse_args()
  patients <- read_csv_strict(file.path(args$indir, "patients.csv"),
                              c("patient_id", "completer", "adherence_group"))
  samples  <- read_csv_strict(file.path(args$indir, "samples_microbiome.csv"),
                              c("sample_id", "patient_id", "visit"))
  counts   <- load_counts(args$indir)

  ## alpha at feature (ASV) level
  alpha_long <- alpha_table(counts, samples)

  ## beta and whole community at genus level
  genus   <- collapse_to_genus(counts, args$indir)
  clr_mat <- clr_by_sample(genus)

  perm_all <- list(); pc_all <- list(); flip_all <- list()
  for (set in ANALYSIS_SETS) {
    ra <- run_alpha(alpha_long, patients, set)
    if (!is.null(ra)) write_result(ra, args$outdir, set, "alpha_diversity")

    perm_all[[set]] <- run_beta_permanova(clr_mat, samples, patients, set)
    pc_all[[set]]   <- run_pcs(clr_mat, samples, patients, set)
    flip_all[[set]] <- run_signflip(clr_mat, samples, patients, set)
  }

  perm <- do.call(rbind, perm_all)
  pc   <- do.call(rbind, pc_all)
  flip <- do.call(rbind, flip_all)
  if (!is.null(perm)) write_result(perm, args$outdir, "beta", "permanova")
  if (!is.null(pc))   write_result(pc,   args$outdir, "beta", "pc_models")
  if (!is.null(flip)) write_result(flip, args$outdir, "beta", "signflip")

  write_session_info(args$outdir, "session_info_04")
}

if (sys.nframe() == 0) main()
