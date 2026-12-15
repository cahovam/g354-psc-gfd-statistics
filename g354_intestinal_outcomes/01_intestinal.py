#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Reproduces the intestinal outcome family: faecal calprotectin (continuous,
log scale) and the endoscopic Mayo score and Nancy histological index
(ordinal). Uses the shared module functions.py.

Required inputs (in --indir, default "indir"):
  patients.csv : patient_id, completer (0/1),
                 adherence_group in {on_diet_adherent, non_adherent, unclassified}
  long.csv     : patient_id, visit (V0-V3), outcome, value, time_years
                 outcome in {calprotectin, mayo, nancy}; value in native units;
                 time_years = years from V1 (V1 = 0, run-in negative)
  meta.csv     : outcome, family, scale (native/log), type (continuous/ordinal)

Analyses:
  calprotectin : Model A on FAS, completers, on_diet_adherent, non_adherent;
                 Model B (segmented run-in); V0 vs V2 routine-visit sensitivity.
  mayo, nancy  : exact sign test on the V1 to V3 direction (completers).
  Benjamini-Hochberg across the intestinal family (main test per outcome:
  Model A FAS for calprotectin, sign test for mayo and nancy).

Run:
  python 01_intestinal.py --indir indir
"""

__author__ = "Monika Cahova"
__email__ = "moca@ikem.cz"
__date__ = "2026-12-15"
__license__ = "MIT"

import argparse
import functions as fn


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--indir", default="indir")
    args = ap.parse_args()

    patients, long, meta = fn.load_inputs(args.indir)
    sets = fn.analysis_sets(patients)

    print("=== Calprotectin (continuous, log scale) ===")
    cal_fas = fn.model_A(long, meta, "calprotectin", sets["FAS"])
    for label, ids in [("FAS", sets["FAS"]), ("completers", sets["completers"]),
                       ("on_diet_adherent", sets["on_diet_adherent"]),
                       ("non_adherent", sets["non_adherent"])]:
        r = fn.model_A(long, meta, "calprotectin", ids)
        print(f"  Model A [{label:17s}] n={r['n_ref']}/{r['n_alt']}  "
              f"{r['effect']:+.1f}% [{r['ci_low']:.1f}, {r['ci_high']:.1f}]  p={r['p']:.4f}")
    sens = fn.model_A(long, meta, "calprotectin", sets["FAS"], ref="V0", alt="V2")
    print(f"  Sensitivity V0 vs V2 [FAS] n={sens['n_ref']}/{sens['n_alt']}  "
          f"{sens['effect']:+.1f}% [{sens['ci_low']:.1f}, {sens['ci_high']:.1f}]  p={sens['p']:.4f}")
    mb = fn.model_B(long, meta, "calprotectin", sets["FAS"])
    print(f"  Model B n={mb['n']}  run-in {mb['run_in']['effect']:+.1f}%/yr  "
          f"on-diet {mb['on_diet']['effect']:+.1f}%/yr  "
          f"intervention {mb['intervention']['effect']:+.1f}%/yr "
          f"[{mb['intervention']['ci_low']:.1f}, {mb['intervention']['ci_high']:.1f}] "
          f"p={mb['intervention']['p']:.4f}")

    print("\n=== Mayo and Nancy (ordinal, exact sign test V1->V3, completers) ===")
    signs = {}
    for oc in ["mayo", "nancy"]:
        r = fn.sign_test(long, meta, oc, sets["completers"])
        signs[oc] = r
        print(f"  {oc:5s} pairs={r['n_pairs']} improved={r['improved']} "
              f"worsened={r['worsened']} unchanged={r['unchanged']} p={r['p']:.4f}")

    print("\n=== Benjamini-Hochberg within intestinal family ===")
    members = [("calprotectin (Model A FAS)", cal_fas["p"]),
               ("mayo (sign test)", signs["mayo"]["p"]),
               ("nancy (sign test)", signs["nancy"]["p"])]
    q = fn.bh_within_family([p for _, p in members])
    for (name, p), qq in zip(members, q):
        print(f"  {name:28s} p={p:.4f}  q={qq:.4f}")


if __name__ == "__main__":
    main()
