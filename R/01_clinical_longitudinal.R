## =============================================================================
## 01_clinical_longitudinal.R
## Primary endpoint and longitudinal clinical outcomes. Part of the
## g354-psc-gfd-statistics repository.
## =============================================================================
##
## SCOPE
##   Registered primary endpoint (ALP responder) and the longitudinal clinical
##   outcomes (hepatic measured, intestinal, derived liver scores). Serum bile
##   acids and patient-reported outcomes are in their own scripts.
##
## WHAT IT DOES
##   1. ALP responder proportion at V3 (decline >= 25% from V1), no correction,
##      with Cohen kappa for V2 versus V3 responder agreement (completers).
##   2. Model A (change V1 to V3) and Model B (segmented run-in) for every
##      continuous outcome, on each analysis set.
##   3. Ordinal outcomes by the exact sign test on the direction of change.
##   4. Benjamini-Hochberg within each outcome family (never pooled).
##   5. V0 versus V2 routine-visit sensitivity contrast (Model A on V0, V2).
##   Outputs: one CSV per analysis set, plus the primary-endpoint CSV and a
##   session-info file.
##
## INPUTS
##   patients.csv          patient_id, completer (0/1), adherence_group
##   clinical_long.csv     patient_id, visit, outcome, value
##   clinical_outcomes.csv outcome, family, scale (native/log),
##                         type (continuous/ordinal)
##
## USAGE
##   Rscript R/01_clinical_longitudinal.R --indir data --outdir output
##
## DEPENDENCIES: lme4, lmerTest (via functions.R). Software of record R 4.5.3.
## License: MIT (see LICENSE).
## =============================================================================

source(file.path("R", "functions.R"))
set.seed(SEED)

## ---- analysis settings ------------------------------------------------------
ANALYSIS_SETS   <- c("fas", "completers", "on_diet_adherent", "non_adherent")
RESPONDER_DROP  <- 0.25   # ALP decline defining a responder
PRIMARY_OUTCOME <- "ALP"

## =============================================================================
## Analysis blocks
## =============================================================================

## run_primary(): registered ALP responder and the V2 vs V3 agreement.
run_primary <- function(clin, patients) {
  completers <- patient_ids_for_set(patients, "completers")
  alp <- clin[clin$outcome == PRIMARY_OUTCOME &
                clin$patient_id %in% completers, ]

  resp_v3 <- responder_at(alp, "V3", ref = "V1", drop = RESPONDER_DROP)
  resp_v2 <- responder_at(alp, "V2", ref = "V1", drop = RESPONDER_DROP)
  common  <- intersect(names(resp_v2), names(resp_v3))
  kappa   <- if (length(common) > 1L)
    cohen_kappa(resp_v2[common], resp_v3[common]) else NA_real_

  data.frame(
    outcome        = PRIMARY_OUTCOME,
    n_completers   = length(resp_v3),
    n_responder_v3 = sum(resp_v3),
    responder_prop = mean(resp_v3),
    kappa_v2_v3    = kappa,
    stringsAsFactors = FALSE
  )
}

## run_continuous(): Model A and Model B for one continuous outcome.
run_continuous <- function(df, outcome, family, log_scale) {
  a <- model_A(df, log_scale = log_scale)
  b <- model_B(df, log_scale = log_scale)
  common <- data.frame(outcome = outcome, family = family,
                       stringsAsFactors = FALSE)
  rbind(cbind(common, a), cbind(common, b))
}

## run_ordinal(): exact sign test on the direction of change for one outcome.
run_ordinal <- function(df, outcome, family) {
  st <- paired_sign_test(df)
  data.frame(outcome = outcome, family = family, model = "sign_test",
             st, stringsAsFactors = FALSE)
}

## run_set(): all outcomes on one analysis set, with BH inside each family.
run_set <- function(clin, meta, patients, set) {
  ids <- patient_ids_for_set(patients, set)
  cl  <- clin[clin$patient_id %in% ids, ]

  cont <- meta[meta$type == "continuous", ]
  ord  <- meta[meta$type == "ordinal", ]

  res_cont <- do.call(rbind, lapply(seq_len(nrow(cont)), function(i) {
    o <- cont$outcome[i]
    df <- cl[cl$outcome == o, ]
    if (length(unique(df$patient_id)) < 3L) return(NULL)
    run_continuous(df, o, cont$family[i], cont$scale[i] == "log")
  }))
  res_ord <- do.call(rbind, lapply(seq_len(nrow(ord)), function(i) {
    o <- ord$outcome[i]
    df <- cl[cl$outcome == o, ]
    if (length(unique(df$patient_id)) < 3L) return(NULL)
    run_ordinal(df, o, ord$family[i])
  }))

  ## BH within family, applied to Model A estimates and to the sign tests
  ## separately (each is a distinct read-out), matching the plan.
  if (!is.null(res_cont)) {
    a_only <- res_cont[res_cont$model == "A", ]
    a_only <- bh_within_family(a_only)
    res_cont$q_value <- NA_real_
    res_cont$q_value[res_cont$model == "A"] <- a_only$q_value
  }
  if (!is.null(res_ord)) res_ord <- bh_within_family(res_ord)

  list(continuous = res_cont, ordinal = res_ord)
}

## run_sensitivity_v0v2(): routine-visit contrast V0 versus V2 (Model A), for
## outcomes measured at every visit. A preparation-free check.
run_sensitivity_v0v2 <- function(clin, meta, patients) {
  ids <- patient_ids_for_set(patients, "fas")
  cl  <- clin[clin$patient_id %in% ids, ]
  cont <- meta[meta$type == "continuous", ]
  do.call(rbind, lapply(seq_len(nrow(cont)), function(i) {
    o <- cont$outcome[i]
    df <- cl[cl$outcome == o & cl$visit %in% c("V0", "V2"), ]
    if (length(unique(df$patient_id)) < 3L) return(NULL)
    a <- model_A(df, from = "V0", to = "V2", log_scale = cont$scale[i] == "log")
    cbind(data.frame(outcome = o, family = cont$family[i],
                     stringsAsFactors = FALSE), a)
  }))
}

## =============================================================================
## Main
## =============================================================================

main <- function() {
  args     <- parse_args()
  patients <- read_csv_strict(file.path(args$indir, "patients.csv"),
                              c("patient_id", "completer", "adherence_group"))
  clin     <- read_csv_strict(file.path(args$indir, "clinical_long.csv"),
                              c("patient_id", "visit", "outcome", "value"))
  meta     <- read_csv_strict(file.path(args$indir, "clinical_outcomes.csv"),
                              c("outcome", "family", "scale", "type"))

  write_result(run_primary(clin, patients), args$outdir,
               "primary", "alp_responder")

  for (set in ANALYSIS_SETS) {
    r <- run_set(clin, meta, patients, set)
    if (!is.null(r$continuous))
      write_result(r$continuous, args$outdir, set, "continuous_models")
    if (!is.null(r$ordinal))
      write_result(r$ordinal, args$outdir, set, "ordinal_sign_tests")
  }

  sv <- run_sensitivity_v0v2(clin, meta, patients)
  if (!is.null(sv)) write_result(sv, args$outdir, "sensitivity", "v0_vs_v2")

  write_session_info(args$outdir, "session_info_01")
}

if (sys.nframe() == 0) main()
