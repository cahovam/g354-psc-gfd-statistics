## =============================================================================
## 03_serum_bile_acids.R
## Serum bile acids, tiered censored analysis. Part of the
## g354-psc-gfd-statistics repository.
## =============================================================================
##
## SCOPE
##   The serum bile acid panel. Each species has a lower and an upper limit of
##   quantification, so values can be left- or right-censored. Only the
##   endogenous species flagged "tested" are tested for within-patient change;
##   the administered drug and its conjugates are quantified but not tested.
##   The paired contrast is the baseline visit versus V3.
##
## WHAT IT DOES (per tested analyte, on the paired baseline vs V3 samples)
##   1. Primary: exact sign test that uses the censoring bounds.
##   2. Confirmatory: doubly censored multiple imputation on the log scale with
##      Rubin pooling, reported as geometric percent change.
##   3. Conservative: sign test with censored values held at their limits.
##   4. Benjamini-Hochberg across the tested panel (its own family).
##   Outputs: a CSV of the three tiers and a session-info file.
##
## INPUTS
##   bile_acids_long.csv  patient_id, visit, analyte, value, lloq, uloq,
##                        tested (0/1). The baseline visit is coded V1 so it
##                        pairs with V3; set value to NA (or at/below lloq) for
##                        a left-censored measurement.
##
## USAGE
##   Rscript R/03_serum_bile_acids.R --indir data --outdir output
##
## DEPENDENCIES: survival (via functions.R). Software of record R 4.5.3.
## License: MIT (see LICENSE).
## =============================================================================

source(file.path("R", "functions.R"))
set.seed(SEED)

## ---- analysis settings ------------------------------------------------------
BA_FAMILY   <- "serum_bile_acids"
N_IMP       <- 100L           # imputations for the confirmatory tier
FROM_VISIT  <- "V1"           # baseline coded as V1
TO_VISIT    <- "V3"

## =============================================================================
## Analysis blocks
## =============================================================================

## conservative_sign(): sign test with censored values held at their limits.
## A left-censored value is set to its LLOQ, a right-censored to its ULOQ.
conservative_sign <- function(df) {
  df$status <- censor_status(df$value, df$lloq, df$uloq)
  df$value  <- with(df, ifelse(status == "left", lloq,
                        ifelse(status == "right", uloq, value)))
  paired_sign_test(df, from = FROM_VISIT, to = TO_VISIT)
}

## run_analyte(): the three tiers for one tested analyte.
run_analyte <- function(df, analyte) {
  prim <- sign_test_censored(df, from = FROM_VISIT, to = TO_VISIT)
  conf <- censored_mi(df, from = FROM_VISIT, to = TO_VISIT, n_imp = N_IMP)
  cons <- conservative_sign(df)
  data.frame(
    analyte = analyte, family = BA_FAMILY,
    primary_n_pairs    = prim$n_pairs,
    primary_n_increase = prim$n_increase,
    primary_p          = prim$p_value,
    confirm_geo_pct    = conf$geo_percent_change,
    confirm_ci_low     = conf$ci_low,
    confirm_ci_high    = conf$ci_high,
    conservative_p     = cons$p_value,
    stringsAsFactors = FALSE
  )
}

## =============================================================================
## Main
## =============================================================================

main <- function() {
  args <- parse_args()
  ba   <- read_csv_strict(file.path(args$indir, "bile_acids_long.csv"),
                          c("patient_id", "visit", "analyte",
                            "value", "lloq", "uloq", "tested"))

  tested <- sort(unique(ba$analyte[ba$tested == 1L]))
  res <- do.call(rbind, lapply(tested, function(a) {
    df <- ba[ba$analyte == a & ba$visit %in% c(FROM_VISIT, TO_VISIT), ]
    if (length(unique(df$patient_id)) < 3L) return(NULL)
    run_analyte(df, a)
  }))

  if (!is.null(res)) {
    res <- bh_within_family(res, p_col = "primary_p", q_col = "primary_q")
    write_result(res, args$outdir, "serum", "bile_acids_tiered")
  }
  write_session_info(args$outdir, "session_info_03")
}

if (sys.nframe() == 0) main()
