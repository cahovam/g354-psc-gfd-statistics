## =============================================================================
## 02_patient_reported.R
## Patient-reported outcomes (PSC-PRO modules and SIBDQ). Part of the
## g354-psc-gfd-statistics repository.
## =============================================================================
##
## SCOPE
##   The patient-reported instruments, each analysed as a total or module
##   score. Scoring of the raw item responses (recall windows, prorating
##   rules) is done upstream; this script reads the scored totals.
##
## WHAT IT DOES
##   1. Model A (change V1 to V3) per instrument on each analysis set.
##   2. Benjamini-Hochberg across the instruments (their own family).
##   Outputs: one CSV per analysis set and a session-info file.
##
## INPUTS
##   patients.csv   patient_id, completer (0/1), adherence_group
##   pro_long.csv   patient_id, visit, instrument, score
##
## USAGE
##   Rscript R/02_patient_reported.R --indir data --outdir output
##
## DEPENDENCIES: lme4, lmerTest (via functions.R). Software of record R 4.5.3.
## License: MIT (see LICENSE).
## =============================================================================

source(file.path("R", "functions.R"))
set.seed(SEED)

## ---- analysis settings ------------------------------------------------------
ANALYSIS_SETS <- c("fas", "completers", "on_diet_adherent", "non_adherent")
PRO_FAMILY    <- "patient_reported"
PRO_SCALE_LOG <- FALSE   # instrument totals analysed in native units

## =============================================================================
## Analysis block
## =============================================================================

## run_set(): Model A per instrument on one analysis set, BH across instruments.
run_set <- function(pro, patients, set) {
  ids <- patient_ids_for_set(patients, set)
  d   <- pro[pro$patient_id %in% ids, ]
  instruments <- sort(unique(d$instrument))

  res <- do.call(rbind, lapply(instruments, function(ins) {
    df <- d[d$instrument == ins, c("patient_id", "visit", "score")]
    names(df)[names(df) == "score"] <- "value"
    if (length(unique(df$patient_id)) < 3L) return(NULL)
    a <- model_A(df, log_scale = PRO_SCALE_LOG)
    cbind(data.frame(instrument = ins, family = PRO_FAMILY,
                     stringsAsFactors = FALSE), a)
  }))
  if (!is.null(res)) res <- bh_within_family(res)
  res
}

## =============================================================================
## Main
## =============================================================================

main <- function() {
  args     <- parse_args()
  patients <- read_csv_strict(file.path(args$indir, "patients.csv"),
                              c("patient_id", "completer", "adherence_group"))
  pro      <- read_csv_strict(file.path(args$indir, "pro_long.csv"),
                              c("patient_id", "visit", "instrument", "score"))

  for (set in ANALYSIS_SETS) {
    r <- run_set(pro, patients, set)
    if (!is.null(r)) write_result(r, args$outdir, set, "patient_reported")
  }
  write_session_info(args$outdir, "session_info_02")
}

if (sys.nframe() == 0) main()
