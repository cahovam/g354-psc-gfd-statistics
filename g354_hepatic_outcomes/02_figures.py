#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Draws a three-panel figure that follows the figure guidelines (several
parameters on the y-axis, Okabe-Ito palette):
  A = forest plot of Model A on the analysis sets (FAS, completers,
      on_diet_adherent, non_adherent), plus the V0 vs V2 sensitivity analysis
  B = Model B slopes (run-in vs on-diet)
  C = ELF (Model A on the analysis sets only, in score points; Model B and
      V0 vs V2 are not available)

Estimates are computed with functions.py (the same module the analysis script
uses), so the numbers match. On the axis, albumin and platelets are shown as
% of the V1 median, and ELF in points.


INPUTS: indir/ (patients.csv, long.csv, meta.csv), see 01_secondary_hepatic.py.
USAGE:
  python 02_figures.py --indir indir --out G354_fig_secondary_hepatic
"""

__author__ = "Monika Cahova"
__email__ = "moca@ikem.cz"
__date__ = "2026-12-15"
__license__ = "MIT"

import argparse
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.transforms as mt
from matplotlib.lines import Line2D
import functions as fn

plt.rcParams.update({"font.family": "Liberation Sans", "font.size": 8,
                     "pdf.fonttype": 42, "svg.fonttype": "none"})
BLUE = "#0072B2"; SKY = "#56B4E9"; GREEN = "#009E73"; VERM = "#D55E00"
GREY = "#666666"; GREYC = "#888888"

MEASURED = ["bilirubin", "AST", "ALT", "albumin", "platelets", "liver_stiffness"]
DERIVED = ["FIB4", "APRI"]
PARAMS = MEASURED + DERIVED          # panels A and B (ELF separate)
PCT_MEDIAN = {"albumin", "platelets"}
LABEL = {"liver_stiffness": "Liver stiffness", "bilirubin": "Bilirubin",
         "albumin": "Albumin", "platelets": "Platelets"}
def nm(o): return LABEL.get(o, o)

DSETS = [("FAS", "o", BLUE), ("completers", "s", SKY),
         ("on_diet_adherent", "^", GREEN), ("non_adherent", "v", VERM)]


def rescale(outcome, est, lo, hi, medV1):
    """Albumin a platelets z nativnich jednotek na % medianu V1."""
    if outcome in PCT_MEDIAN:
        f = 100.0 / medV1[outcome]
        return est * f, lo * f, hi * f
    return est, lo, hi


def main(indir, out):
    patients, long, meta = fn.load_inputs(indir)
    medV1 = {o: long[(long.outcome == o) & (long.visit == "V1")]["value"].median() for o in PARAMS + ["ELF"]}

    BLOCK = 1.0; GAP = 0.95; step = BLOCK / 4
    def yc(i, n): return (n - 1 - i) * (BLOCK + GAP)
    def mk(ax, x, lo, hi, yy, m, c, ms=6):
        ax.plot([lo, hi], [yy, yy], color=c, lw=1.2, zorder=2)
        ax.plot([x], [yy], marker=m, ms=ms, mec=c, mfc=c, color=c, zorder=3)

    fig = plt.figure(figsize=(7.09, 8.4))
    gs = fig.add_gridspec(2, 2, width_ratios=[2.25, 1.0], height_ratios=[len(PARAMS), 1.25],
                          wspace=0.32, hspace=0.22)
    axA = fig.add_subplot(gs[0, 0]); axB = fig.add_subplot(gs[0, 1], sharey=axA)
    axC = fig.add_subplot(gs[1, 0])

    # Panel A: forest Model A datasets + sensitivity
    for i, o in enumerate(PARAMS):
        c = yc(i, len(PARAMS)); offs = [2, 1, 0, -1]
        for k, (ds, m, col) in enumerate(DSETS):
            r = fn.model_A(long, meta, o, patients, dataset=ds)
            if np.isnan(r["est"]): continue
            e, lo, hi = rescale(o, r["est"], r["lo"], r["hi"], medV1)
            mk(axA, e, lo, hi, c + offs[k] * step * 0.9, m, col)
        r = fn.model_A(long, meta, o, patients, dataset="FAS", v1_v3=("V0", "V2"))
        if not np.isnan(r["est"]):
            e, lo, hi = rescale(o, r["est"], r["lo"], r["hi"], medV1)
            mk(axA, e, lo, hi, c - 2.4 * step * 0.9, "D", GREY, 5)
    axA.axvline(0, color="k", lw=0.8, ls="--", zorder=1)
    axA.set_yticks([yc(i, len(PARAMS)) for i in range(len(PARAMS))])
    axA.set_yticklabels([nm(o) for o in PARAMS])
    axA.set_xlim(-55, 55); axA.set_xlabel("Change (%)")
    div = (yc(5, len(PARAMS)) + yc(6, len(PARAMS))) / 2
    axA.axhline(div, color="0.6", lw=0.9, ls=":")
    axA.set_ylim(-GAP - 0.3, yc(0, len(PARAMS)) + BLOCK + 0.3)
    for sp in ["top", "right"]: axA.spines[sp].set_visible(False)
    axA.text(0.01, 1.012, "A", transform=axA.transAxes, fontsize=14, fontweight="bold", va="bottom")

    # Panel B: Model B slopes
    for i, o in enumerate(PARAMS):
        c = yc(i, len(PARAMS)); b = fn.model_B(long, meta, o, patients)
        if b["runin"] is None or (isinstance(b["runin"], float) and np.isnan(b["runin"])): continue
        e, lo, hi = rescale(o, *b["runin"], medV1); mk(axB, e, lo, hi, c + 0.9 * step, "s", GREYC)
        e, lo, hi = rescale(o, *b["ondiet"], medV1); mk(axB, e, lo, hi, c - 0.9 * step, "o", BLUE)
    axB.axvline(0, color="k", lw=0.8, ls="--", zorder=1)
    axB.set_yticks([yc(i, len(PARAMS)) for i in range(len(PARAMS))])
    axB.set_yticklabels([nm(o) for o in PARAMS])
    axB.set_xlim(-55, 35); axB.set_xlabel("Relative change per year (%)")
    axB.axhline(div, color="0.6", lw=0.9, ls=":")
    for sp in ["top", "right"]: axB.spines[sp].set_visible(False)
    axB.text(0.03, 1.012, "B", transform=axB.transAxes, fontsize=14, fontweight="bold", va="bottom")

    # Panel C: ELF (score points), Model A datasets only
    for k, (ds, m, col) in enumerate(DSETS):
        r = fn.model_A(long, meta, "ELF", patients, dataset=ds)
        if np.isnan(r["est"]): continue
        mk(axC, r["est"], r["lo"], r["hi"], (1.5 - k) * 0.9, m, col)
    axC.axvline(0, color="k", lw=0.8, ls="--", zorder=1)
    axC.set_yticks([0.6]); axC.set_yticklabels(["ELF"]); axC.set_ylim(-2, 2.2)
    axC.set_xlabel("Change in score points (V1 to V3)")
    for sp in ["top", "right"]: axC.spines[sp].set_visible(False)
    axC.text(0.01, 1.04, "C", transform=axC.transAxes, fontsize=14, fontweight="bold", va="bottom")

    tr = mt.blended_transform_factory(axA.transAxes, axA.transData)
    axA.text(-0.27, (yc(0, len(PARAMS)) + yc(5, len(PARAMS))) / 2, "Measured", rotation=90,
             va="center", ha="center", transform=tr, clip_on=False, color="0.35")
    axA.text(-0.27, (yc(6, len(PARAMS)) + yc(7, len(PARAMS))) / 2, "Derived", rotation=90,
             va="center", ha="center", transform=tr, clip_on=False, color="0.35")

    legA = [Line2D([0], [0], color=BLUE, marker="o", mfc=BLUE, ms=6, lw=1.2, label="Model A, FAS"),
            Line2D([0], [0], color=SKY, marker="s", mfc=SKY, ms=6, lw=1.2, label="Model A, Completers"),
            Line2D([0], [0], color=GREEN, marker="^", mfc=GREEN, ms=6, lw=1.2, label="Model A, On-diet adherent"),
            Line2D([0], [0], color=VERM, marker="v", mfc=VERM, ms=6, lw=1.2, label="Model A, Non-adherent"),
            Line2D([0], [0], color=GREY, marker="D", mfc=GREY, ms=5, lw=1.2, label="Sensitivity V0 to V2")]
    legB = [Line2D([0], [0], color=GREYC, marker="s", mfc=GREYC, ms=6, lw=1.2, label="Run-in slope"),
            Line2D([0], [0], color=BLUE, marker="o", mfc=BLUE, ms=6, lw=1.2, label="On-diet slope")]
    l1 = fig.legend(handles=legA, loc="lower center", bbox_to_anchor=(0.37, -0.085), ncol=3,
                    fontsize=8, frameon=True, title="Panels A and C: Model A on datasets + sensitivity",
                    title_fontsize=8)
    fig.legend(handles=legB, loc="lower center", bbox_to_anchor=(0.84, -0.085), ncol=1,
               fontsize=8, frameon=True, title="Panel B: Model B slopes", title_fontsize=8)
    fig.add_artist(l1)

    for ext in ["pdf", "svg"]:
        fig.savefig(f"{out}.{ext}", dpi=300, bbox_inches="tight")
    fig.savefig(f"{out}.png", dpi=300, bbox_inches="tight")
    print("saved", out, "png/pdf/svg")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--indir", default="indir")
    ap.add_argument("--out", default="G354_fig_secondary_hepatic")
    a = ap.parse_args()
    main(a.indir, a.out)
