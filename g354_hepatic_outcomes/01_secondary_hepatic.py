#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Longitudinal analysis of secondary liver parameters:
measured (bilirubin, AST, ALT, albumin, platelets, liver_stiffness, ELF) and
derived scores (FIB4, APRI). For each outcome:
  - Model A (V1 vs V3) on the FAS, completers, on_diet_adherent and non_adherent sets
  - sensitivity analysis V0 vs V2 (both routine visits)
  - Model B (segmented run-in, breakpoint at V1, visit-type indicator) on the FAS
  - Benjamini-Hochberg within each family (hepatic_measured and derived_scores separately)

INPUTS (directory --indir, default ./indir):
  patients.csv  patient_id, completer (0/1), adherence_group
                {on_diet_adherent, non_adherent, unclassified}
  long.csv      patient_id, visit (V0-V3), outcome, value, time_years
                (years from V1, V1 = 0, run-in negative; value in native units)
  meta.csv      outcome, family, scale (native/log), type (continuous/ordinal)

Procedural visits = V1, V3; routine visits = V0, V2.
The script only prints results to stdout and saves nothing.

USAGE:
  python 01_secondary_hepatic.py --indir indir
"""

__author__ = "Monika Cahova"
__email__ = "moca@ikem.cz"
__date__ = "2026-12-15"
__license__ = "MIT"

import argparse
import numpy as np
import functions as fn

DATASETS = ["FAS", "completers", "on_diet_adherent", "non_adherent"]


def main(indir):
    patients, long, meta = fn.load_inputs(indir)
    outcomes = list(meta.outcome)

    for family in meta.family.unique():
        fam_out = meta.loc[meta.family == family, "outcome"].tolist()
        print("\n" + "=" * 70)
        print("FAMILY:", family)
        print("=" * 70)

        # Model A FAS p-values for BH within family
        pvals = []
        results = {}
        for o in fam_out:
            res = {ds: fn.model_A(long, meta, o, patients, dataset=ds) for ds in DATASETS}
            res["V0_vs_V2"] = fn.model_A(long, meta, o, patients, dataset="FAS", v1_v3=("V0", "V2"))
            res["modelB"] = fn.model_B(long, meta, o, patients, dataset="FAS")
            results[o] = res
            pvals.append(res["FAS"]["p"])
        q = fn.bh(pvals)

        for o, qq in zip(fam_out, q):
            a = results[o]["FAS"]
            b = results[o]["modelB"]
            iv = b["intervention"]
            iv_txt = "na" if iv is None or (isinstance(iv, float) and np.isnan(iv)) else "%.2f [%.2f, %.2f]" % iv
            print("\n%-16s scale=%s" % (o, fn._scale_of(meta, o)))
            print("  Model A FAS:      est=%6.2f [%6.2f, %6.2f]  p=%.3f  q=%.3f  n=%d"
                  % (a["est"], a["lo"], a["hi"], a["p"], qq, a["n"]))
            for ds in ["completers", "on_diet_adherent", "non_adherent", "V0_vs_V2"]:
                r = results[o][ds]
                print("  %-16s est=%6.2f [%6.2f, %6.2f]  p=%.3f  n=%d"
                      % (ds + ":", r["est"], r["lo"], r["hi"], r["p"], r["n"]))
            print("  Model B interv.:  %s  p=%.3f" % (iv_txt, b["p"]))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--indir", default="indir")
    main(ap.parse_args().indir)
