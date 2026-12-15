#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Reproduces the patient-reported analysis (SIBDQ and the two PSC-PRO modules)
from tidy inputs. 

Required inputs (indir/):
  patients.csv : patient_id, completer, adherence_group
  long.csv     : patient_id, visit, outcome, value, time_years
  meta.csv     : outcome, family, scale, type
                 outcomes of family "patient_reported" are analysed here.

What it computes:
  Model A : change V1 vs V3 (linear mixed model, patient random intercept, REML)
            on FAS, Completers, On-diet adherent, Non-adherent; and the
            V0 vs V2 routine-visit sensitivity on FAS. SIBDQ in points,
            the two PSC-PRO modules on the log scale (percentage change).
  Multiplicity : Benjamini-Hochberg across the instruments within Model A FAS.
  Model B : segmented run-in model on V0-V3 with a change of slope at V1 and a
            visit-type indicator; run-in and on-diet slopes and their difference.
  Descriptives : median (IQR) by visit, FAS and Completers.

Outputs (outdir/): model_a.csv, model_b.csv, descriptives.csv

Run:
  python 01_patient_reported.py --indir indir --outdir outdir
"""

__author__ = "Monika Cahova"
__email__ = "moca@ikem.cz"
__date__ = "2026-12-15"
__license__ = "MIT"

import argparse
import os
import pandas as pd
import functions as fn


def main(indir, outdir):
    os.makedirs(outdir, exist_ok=True)
    patients, long, meta = fn.load_inputs(indir)
    pops = fn.population_ids(patients)
    outcomes = meta.loc[meta.family == "patient_reported", "outcome"].tolist()
    scale = dict(zip(meta.outcome, meta.scale))

    # ---- Model A: V1 vs V3 on four populations, plus V0 vs V2 sensitivity ----
    rows = []
    for oc in outcomes:
        for pop in ["FAS", "Completers", "On-diet adherent", "Non-adherent"]:
            r = fn.model_a(long, oc, scale[oc], pops[pop], visits=("V1", "V3"))
            r["analysis"] = f"Model A, {pop}"
            rows.append(r)
        s = fn.model_a(long, oc, scale[oc], pops["FAS"], visits=("V0", "V2"))
        s["analysis"] = "Sensitivity, V0 vs V2 (FAS)"
        rows.append(s)
    model_a = pd.DataFrame(rows)

    # Benjamini-Hochberg across instruments within Model A FAS
    fas = model_a[model_a.analysis == "Model A, FAS"].copy()
    fas["p_BH"] = fn.bh(fas["p"].values)
    model_a = model_a.merge(fas[["outcome", "p_BH"]], on="outcome", how="left")
    model_a.loc[model_a.analysis != "Model A, FAS", "p_BH"] = pd.NA
    model_a.to_csv(f"{outdir}/model_a.csv", index=False)

    # ---- Model B: segmented run-in slopes ----
    mb = []
    for oc in outcomes:
        mb.extend(fn.model_b(long, oc, scale[oc]))
    pd.DataFrame(mb).to_csv(f"{outdir}/model_b.csv", index=False)

    # ---- Descriptives ----
    desc = []
    for oc in outcomes:
        for label, ids in [("FAS", pops["FAS"]), ("Completers", pops["Completers"])]:
            d = fn.descriptives(long, oc, ids)
            d["population"] = label
            desc.append(d)
    pd.concat(desc, ignore_index=True).to_csv(f"{outdir}/descriptives.csv", index=False)

    print(f"wrote {outdir}/model_a.csv, model_b.csv, descriptives.csv")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--indir", default="indir")
    ap.add_argument("--outdir", default="outdir")
    a = ap.parse_args()
    main(a.indir, a.outdir)
