#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Primary endpoint and longitudinal clinical outcomes.

Covers the registered primary endpoint (ALP responder) and the longitudinal
clinical outcomes (hepatic measured, intestinal, derived liver scores). Serum
bile acids and patient-reported outcomes have their own scripts.

Steps:
  1. ALP responder proportion at V3 (decline >= 25% from V1), no correction,
     with Cohen kappa for V2 versus V3 responder agreement (completers).
  2. Model A (change V1 to V3) and Model B (segmented run-in) for each
     continuous outcome, on every analysis set.
  3. Ordinal outcomes by the exact sign test on the direction of change.
  4. Benjamini-Hochberg within each outcome family.
  5. V0 versus V2 routine-visit sensitivity contrast (Model A).

Inputs (tidy CSV in --indir):
  patients.csv          patient_id, completer (0/1), adherence_group
  clinical_long.csv     patient_id, visit, outcome, value [, time_years]
  clinical_outcomes.csv outcome, family, scale (native/log),
                        type (continuous/ordinal)

Usage:
  python 01_clinical_longitudinal.py --indir data --outdir output
"""

__author__ = "Monika Cahova"
__email__ = "moca@ikem.cz"
__date__ = "2026-12-15"
__license__ = "MIT"

import argparse
import numpy as np
import pandas as pd

import functions as fn

ANALYSIS_SETS = ["fas", "completers", "on_diet_adherent", "non_adherent"]
RESPONDER_DROP = 0.25
PRIMARY_OUTCOME = "ALP"


def run_primary(clin, patients):
    """Registered ALP responder and the V2 vs V3 agreement (completers)."""
    completers = fn.patient_ids_for_set(patients, "completers")
    alp = clin[(clin["outcome"] == PRIMARY_OUTCOME) &
               (clin["patient_id"].isin(completers))]

    resp_v3 = fn.responder_at(alp, "V3", ref="V1", drop=RESPONDER_DROP)
    resp_v2 = fn.responder_at(alp, "V2", ref="V1", drop=RESPONDER_DROP)
    common = resp_v2.index.intersection(resp_v3.index)
    kappa = (fn.cohen_kappa(resp_v2[common], resp_v3[common])
             if len(common) > 1 else np.nan)

    return pd.DataFrame([{
        "outcome": PRIMARY_OUTCOME,
        "n_completers": int(resp_v3.shape[0]),
        "n_responder_v3": int(resp_v3.sum()),
        "responder_prop": float(resp_v3.mean()),
        "kappa_v2_v3": kappa,
    }])


def run_continuous(df, outcome, family, log_scale):
    a = fn.model_A(df, log_scale=log_scale)
    b = fn.model_B(df, log_scale=log_scale)
    res = pd.concat([a, b], ignore_index=True)
    res.insert(0, "family", family)
    res.insert(0, "outcome", outcome)
    return res


def run_ordinal(df, outcome, family):
    st = fn.paired_sign_test(df)
    st.insert(0, "model", "sign_test")
    st.insert(0, "family", family)
    st.insert(0, "outcome", outcome)
    return st


def run_set(clin, meta, patients, analysis_set):
    ids = fn.patient_ids_for_set(patients, analysis_set)
    cl = clin[clin["patient_id"].isin(ids)]

    cont, ordi = [], []
    for _, row in meta[meta["type"] == "continuous"].iterrows():
        df = cl[cl["outcome"] == row["outcome"]]
        if df["patient_id"].nunique() >= 3:
            cont.append(run_continuous(df, row["outcome"], row["family"],
                                       row["scale"] == "log"))
    for _, row in meta[meta["type"] == "ordinal"].iterrows():
        df = cl[cl["outcome"] == row["outcome"]]
        if df["patient_id"].nunique() >= 3:
            ordi.append(run_ordinal(df, row["outcome"], row["family"]))

    res_cont = pd.concat(cont, ignore_index=True) if cont else None
    res_ord = pd.concat(ordi, ignore_index=True) if ordi else None

    # BH within family, on the Model A estimates (primary read-out)
    if res_cont is not None:
        a_only = res_cont[res_cont["model"] == "A"].copy()
        a_only = fn.bh_within_family(a_only)
        res_cont["q_value"] = np.nan
        res_cont.loc[res_cont["model"] == "A", "q_value"] = a_only["q_value"].values
    if res_ord is not None:
        res_ord = fn.bh_within_family(res_ord)
    return res_cont, res_ord


def run_sensitivity_v0v2(clin, meta, patients):
    ids = fn.patient_ids_for_set(patients, "fas")
    cl = clin[clin["patient_id"].isin(ids)]
    out = []
    for _, row in meta[meta["type"] == "continuous"].iterrows():
        df = cl[(cl["outcome"] == row["outcome"]) &
                (cl["visit"].isin(["V0", "V2"]))]
        if df["patient_id"].nunique() >= 3:
            a = fn.model_A(df, from_="V0", to="V2", log_scale=row["scale"] == "log")
            a.insert(0, "family", row["family"])
            a.insert(0, "outcome", row["outcome"])
            out.append(a)
    return pd.concat(out, ignore_index=True) if out else None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--indir", default="data")
    ap.add_argument("--outdir", default="output")
    args = ap.parse_args()

    patients = fn.read_csv_strict(f"{args.indir}/patients.csv",
                                  ["patient_id", "completer", "adherence_group"])
    clin = fn.read_csv_strict(f"{args.indir}/clinical_long.csv",
                              ["patient_id", "visit", "outcome", "value"])
    meta = fn.read_csv_strict(f"{args.indir}/clinical_outcomes.csv",
                              ["outcome", "family", "scale", "type"])

    fn.write_result(run_primary(clin, patients), args.outdir,
                    "primary", "alp_responder")

    for s in ANALYSIS_SETS:
        cont, ordi = run_set(clin, meta, patients, s)
        if cont is not None:
            fn.write_result(cont, args.outdir, s, "continuous_models")
        if ordi is not None:
            fn.write_result(ordi, args.outdir, s, "ordinal_sign_tests")

    sv = run_sensitivity_v0v2(clin, meta, patients)
    if sv is not None:
        fn.write_result(sv, args.outdir, "sensitivity", "v0_vs_v2")

    fn.write_session_info(args.outdir, "session_info_01")


if __name__ == "__main__":
    main()
