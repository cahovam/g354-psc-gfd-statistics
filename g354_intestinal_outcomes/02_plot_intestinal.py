#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Rebuilds the three-panel model-outcomes figure from the package inputs, using
functions.py for the estimates. Follows figure rules v1.3:
  A  forest of Model A (calprotectin) on the analysis sets plus V0 vs V2
  B  Model B run-in and on-diet slopes (per year)
  C  Mayo and Nancy within-patient V1 to V3 direction, 100% stacked

Run:
  python 02_plot_intestinal.py --indir indir --outdir .
"""

__author__ = "Monika Cahova"
__email__ = "moca@ikem.cz"
__date__ = "2026-12-15"
__license__ = "MIT"

import argparse
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
import functions as fn

# figure rules v1.3: JHEP formatting, standard palette
plt.rcParams.update({
    "font.family": "Liberation Sans",
    "font.size": 8, "axes.titlesize": 8, "axes.labelsize": 8,
    "xtick.labelsize": 8, "ytick.labelsize": 8,
    "axes.edgecolor": "#222222", "axes.linewidth": 0.8,
    "pdf.fonttype": 42, "ps.fonttype": 42,
})
BLUE = "#2B5C8A"; GREY = "#888888"; RED = "#C0392B"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--indir", default="indir")
    ap.add_argument("--outdir", default=".")
    args = ap.parse_args()

    patients, long, meta = fn.load_inputs(args.indir)
    sets = fn.analysis_sets(patients)

    # Panel A rows: (line1, population, n, colour, estimate dict)
    rows = [
        ("Model A", "FAS", 51, BLUE, fn.model_A(long, meta, "calprotectin", sets["FAS"])),
        ("Model A", "Completers", 43, BLUE, fn.model_A(long, meta, "calprotectin", sets["completers"])),
        ("Model A", "On-diet adherent", 38, BLUE, fn.model_A(long, meta, "calprotectin", sets["on_diet_adherent"])),
        ("Model A", "Non-adherent", 5, BLUE, fn.model_A(long, meta, "calprotectin", sets["non_adherent"])),
        ("V0 to V2", "FAS", 51, GREY, fn.model_A(long, meta, "calprotectin", sets["FAS"], ref="V0", alt="V2")),
    ]
    mb = fn.model_B(long, meta, "calprotectin", sets["FAS"])
    slopes = [("Run-in", mb["run_in"], GREY), ("On-diet", mb["on_diet"], BLUE)]
    scores = [("mayo", "Mayo endoscopic score", 1), ("nancy", "Nancy index", 0)]
    sign = {oc: fn.sign_test(long, meta, oc, sets["completers"]) for oc, _, _ in scores}

    fig = plt.figure(figsize=(7.2, 5.1))
    gs = GridSpec(2, 2, width_ratios=[2.35, 1.0], height_ratios=[1.55, 1.0], wspace=0.30, hspace=0.6)
    axA = fig.add_subplot(gs[0, 0]); axB = fig.add_subplot(gs[0, 1]); axC = fig.add_subplot(gs[1, :])

    # A: forest
    ypos = [5, 4, 3, 2, 0]
    for y, (l1, pop, n, col, est) in zip(ypos, rows):
        axA.plot([est["ci_low"], est["ci_high"]], [y, y], color=col, lw=1.3, zorder=2)
        axA.scatter([est["effect"]], [y], s=30, marker="o", facecolor=col, edgecolor="white", lw=0.5, zorder=3)
    axA.axvline(0, color="#222222", lw=0.8, ls=(0, (4, 3)), zorder=1)
    axA.axhline(1, color="#cccccc", lw=0.7, zorder=0)
    axA.set_yticks(ypos)
    axA.set_yticklabels(["%s\n(%s, n=%d)" % (l1, pop, n) for (l1, pop, n, c, e) in rows])
    axA.set_ylim(-0.7, 5.7); axA.set_xlabel("Faecal calprotectin change (%)")
    axA.tick_params(axis="y", length=0); axA.spines[["top", "right"]].set_visible(False)
    axA.text(-0.42, 1.08, "A", transform=axA.transAxes, fontsize=14, fontweight="bold", va="bottom")

    # B: Model B slopes
    for xp, (nm, s, col) in enumerate(slopes):
        axB.plot([xp, xp], [s["ci_low"], s["ci_high"]], color=col, lw=1.3, zorder=2)
        axB.scatter([xp], [s["effect"]], s=32, marker="o", facecolor=col, edgecolor="white", lw=0.5, zorder=3)
    axB.axhline(0, color="#222222", lw=0.8, ls=(0, (4, 3)), zorder=1)
    axB.set_xticks([0, 1]); axB.set_xticklabels(["Run-in", "On-diet"]); axB.set_xlim(-0.6, 1.6)
    axB.set_ylabel("Relative change per year (%)"); axB.spines[["top", "right"]].set_visible(False)
    axB.text(-0.40, 1.08, "B", transform=axB.transAxes, fontsize=14, fontweight="bold", va="bottom")

    # C: Mayo + Nancy 100% stacked (improved | unchanged | worsened)
    for oc, lab, y in scores:
        r = sign[oc]; n = r["n_pairs"]
        imp, unc, wor = r["improved"] / n * 100, r["unchanged"] / n * 100, r["worsened"] / n * 100
        axC.barh(y, imp, left=0, height=0.5, color=BLUE, edgecolor="white", lw=0.4, zorder=2)
        axC.barh(y, unc, left=imp, height=0.5, color=GREY, edgecolor="white", lw=0.4, zorder=2)
        axC.barh(y, wor, left=imp + unc, height=0.5, color=RED, edgecolor="white", lw=0.4, zorder=2)
    axC.set_yticks([1, 0]); axC.set_yticklabels(["Mayo endoscopic score", "Nancy index"])
    axC.set_ylim(-0.6, 1.6); axC.set_xlim(0, 100); axC.set_xticks([0, 25, 50, 75, 100])
    axC.set_xlabel("Percent of patients (%)")
    axC.tick_params(axis="y", length=0); axC.spines[["top", "right"]].set_visible(False)
    axC.text(-0.165, 1.12, "C", transform=axC.transAxes, fontsize=14, fontweight="bold", va="bottom")
    from matplotlib.patches import Patch
    axC.legend(handles=[Patch(fc=BLUE, label="Improved (score down)"),
                        Patch(fc=GREY, label="Unchanged"),
                        Patch(fc=RED, label="Worsened (score up)")],
               loc="upper center", bbox_to_anchor=(0.5, -0.32), ncol=3, frameon=False, fontsize=8)

    import os
    os.makedirs(args.outdir, exist_ok=True)
    base = os.path.join(args.outdir, "G354_intestinal_model_outcomes")
    for ext in ("pdf", "png", "svg"):
        fig.savefig(f"{base}.{ext}", dpi=300, bbox_inches="tight")
    print(f"wrote {base}.pdf/.png/.svg")


if __name__ == "__main__":
    main()
