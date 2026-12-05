# g354-psc-gfd-statistics

Analysis code for a single-arm interventional study of a 12-month gluten-free
diet (GFD) in patients with primary sclerosing cholangitis (PSC)
(ClinicalTrials.gov NCT06026449).

The scripts are a cleaned, generic version of the code used for the
manuscript. They are released so that the statistical approach can be
inspected and reused. Sample preprocessing, 16S read processing and the GC-MS
peak extraction are done upstream and are not included here. The scripts read
tidy input tables with generic column names and write result tables. No
patient-level data are shipped in this repository.

## Study design in one paragraph

Each patient first completes a run-in period on a habitual diet (visit `V0` to
`V1`) and then follows the gluten-free diet (`V1` to `V3`), with visits at six
month intervals. The run-in period is the internal control, so every patient
serves as her own control. Visits `V1` and `V3` are procedure visits (bowel
preparation and fasting for colonoscopy); `V0` and `V2` are routine. Visit
type is a structural feature of the schedule and enters every longitudinal
model. The primary within-patient contrast is always `V1` versus `V3`, which
is matched for preparation and fasting.

## Repository structure

```
R/
  functions.R                shared statistical core (no analysis is run here)
  01_clinical_longitudinal.R primary endpoint, hepatic, intestinal, derived scores
  02_patient_reported.R      PSC-PRO modules and SIBDQ
  03_serum_bile_acids.R      censored serum bile acids
  04_microbiome.R            faecal 16S (alpha, beta, whole community)
  05_volatilome.R            faecal volatilome (per feature and multivariate)
```

The `data/` and `output/` folders are not part of the repository. Create a
`data/` folder with the input tables before running; the `output/` folder is
created automatically when a script writes its results.

## Common analytical approach

Two linear mixed models are the backbone of the longitudinal clinical
analysis, both with a patient-level random intercept.

- Model A estimates the change between `V1` and `V3` on these two visits only.
  Right-skewed outcomes are fitted on the log scale and reported as percent
  change, the others in native units. All available records are used, so a
  patient with a single visit is retained.
- Model B is a segmented model over `V0` to `V3` with a change of slope at
  `V1` and an indicator of visit type. The intervention effect is the
  difference between the on-diet slope and the run-in slope, reported as
  relative change per year with a 95% confidence interval.

Multiplicity is controlled by Benjamini-Hochberg within each outcome family
and is never pooled across families. The registered primary endpoint (the ALP
responder) stands alone and is not corrected.

Censored outcomes (serum bile acids, below-detection volatilome features) are
handled explicitly: a sign test that uses the censoring bounds, a doubly
censored multiple imputation with Rubin pooling, and a left-censored
imputation for the volatilome. Fixed random seeds make the imputations and
the permutation tests reproducible.

Analysis sets follow the plan: full analysis set, completers, on-diet adherent
and non-adherent. They are passed to the scripts as a column in the patient
table, so the same code runs on each set.

## How to run

Run each script with `Rscript` from the repository root, after creating a
`data/` folder with the input tables:

```
Rscript R/01_clinical_longitudinal.R
Rscript R/04_microbiome.R --indir data --outdir output
```

Each script reads its inputs from `--indir` (default `data`), writes result
CSVs to `--outdir` (default `output`), and appends a session-info file. The
scripts do not depend on each other and can be run in any order.

## Expected inputs

All tables are tidy CSV with a header row. Column names below are the defaults
and can be changed at the top of each script. Visit codes are `V0`, `V1`,
`V2`, `V3`; adherence groups are `on_diet_adherent`, `non_adherent`,
`unclassified`.

- `patients.csv`: `patient_id`, `completer` (0/1), `adherence_group`.
- `clinical_long.csv`: `patient_id`, `visit`, `outcome`, `value`. An optional
  numeric `time_years` column (time from V1) is used by Model B if present,
  otherwise the scheduled six-month visit times are used.
- `clinical_outcomes.csv`: `outcome`, `family`, `scale` (`native`/`log`),
  `type` (`continuous`/`ordinal`).
- `pro_long.csv`: `patient_id`, `visit`, `instrument`, `score`.
- `bile_acids_long.csv`: `patient_id`, `visit`, `analyte`, `value`, `lloq`,
  `uloq`, `tested` (0/1).
- `asv_counts.csv`: `sample_id`, `feature_id`, `count` (long).
  `samples_microbiome.csv`: `sample_id`, `patient_id`, `visit`, `reads`.
  `taxonomy.csv` (optional): `feature_id`, `genus`.
- `voc_intensities.csv`: `sample_id`, `feature_id`, `intensity` (long).
  `samples_voc.csv`: `sample_id`, `patient_id`, `visit`, `qc` (0/1).

A pair of small example tables with this layout and simulated values can be
placed in `data/` for a dry run; they are not part of the study.

## Software

Developed under R 4.5.3 (microbiome analysis under R 4.6.1). Packages:
`lme4`, `lmerTest`, `survival`, `vegan`, `permute`. Optional for the
volatilome predictive models: `randomForest` and one PLS-DA package
(`ropls` or `mixOmics`); these steps are off by default. Exact versions are
written to the session-info file in `output/`.

## Data availability

Raw and patient-level data are available from the corresponding author on
reasonable request, subject to the ethics approval and data protection rules
of the study.

## License

MIT. See `LICENSE`.
