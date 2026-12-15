#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Tiered censored analysis of serum bile acid change from V1 to V3.

Required inputs (in indir/):
  patients.csv : patient_id, completer (0/1), adherence_group
                 in {on_diet_adherent, non_adherent, unclassified}
  long.csv     : patient_id, visit (V0-V3), outcome, value (native units, nmol/L),
                 time_years (years from V1; V1 = 0; run-in negative)
  meta.csv     : outcome, family, scale, type, lloq, uloq, tested (1/0)

Only measured values are present in long.csv; a below-limit sample is recorded as
value 0 and a sample that was not taken has no row. Censoring is derived from the
value and the lloq/uloq in meta (see functions.py). Procedure visits are V1 and V3.

Design (serum bile acids):
  Only the 13 endogenous bile acids (meta.tested == 1) are analysed. UDCA and its
  conjugates (UDCA, gUDCA, tUDCA) are the administered drug and are not tested.
  Primary set      : strict V1 to V3 (both procedure visits); patients need both
                     V1 and V3. V0 is not used as a substitute baseline.
  Adherence sets   : on-diet adherent and non-adherent, within the primary set.
  Output files     : ba_primary.csv, ba_adherent.csv, ba_nonadherent.csv

Each set is analysed by the tiered censored approach:
  primary sign test (direction, censoring bounds) with Benjamini-Hochberg across the
  13-acid panel, doubly censored multiple imputation (confirmatory, geometric percent
  change), and the conservative sign test with values held at their limits.

Run:
  python 01_serum_bile_acids.py            # reads ./indir, writes ./outdir
"""

__author__ = "Monika Cahova"
__email__ = "moca@ikem.cz"
__date__ = "2026-12-15"
__license__ = "MIT"

import csv
import os
import sys

import functions as fn


def main(indir="indir", outdir="outdir"):
    patients = fn.load_patients(os.path.join(indir, "patients.csv"))
    meta = fn.load_meta(os.path.join(indir, "meta.csv"))
    rec = fn.load_long(os.path.join(indir, "long.csv"))

    acids = [o for o, m in meta.items()
             if m["family"] == "bile_acids" and m["tested"] == 1]
    sets = fn.analysis_sets(patients, rec, set(meta))

    os.makedirs(outdir, exist_ok=True)
    for name, (pats, base) in sets.items():
        res = fn.run_tiered(acids, pats, base, rec, meta)
        path = os.path.join(outdir, f"ba_{name}.csv")
        with open(path, "w", newline="") as f:
            w = csv.writer(f)
            w.writerow(["outcome", "n", "baseline_quantified", "v3_quantified",
                        "up", "down", "ties", "sign_p", "sign_bh_q", "conservative_p",
                        "imputation_pct", "imputation_lo", "imputation_hi", "imputation_p"])
            for a in acids:
                r = res[a]
                mi = r["mi"]
                w.writerow([a, r["n"], r["nobs_b"], r["nobs3"], r["up"], r["dn"], r["tie"],
                            _f(r["p_sign"]), _f(r.get("q_sign")), _f(r["p_cons"]),
                            _f(mi["pct"]) if mi else "", _f(mi["lo"]) if mi else "",
                            _f(mi["hi"]) if mi else "", _f(mi["p"]) if mi else ""])
        print(f"{name:12s} n={len(pats):2d} -> {path}")


def _f(x):
    return "" if x is None or x != x else round(float(x), 4)


if __name__ == "__main__":
    args = sys.argv[1:]
    main(*(args if args else ()))
