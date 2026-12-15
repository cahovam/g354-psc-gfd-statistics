#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Reads the result tables written by 01_patient_reported.py (model_a.csv and
model_b.csv) and draws the forest figure. It does not recompute anything.

Run:
  python 02_patient_reported_figure.py --resultsdir outdir --outdir outdir
"""

__author__ = "Monika Cahova"
__email__ = "moca@ikem.cz"
__date__ = "2026-12-15"
__license__ = "MIT"

import argparse
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.font_manager as fm
from matplotlib.gridspec import GridSpec
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

PRETTY = {"sibdq": "SIBDQ", "pscpro_symptoms": "PSC-PRO\nSymptoms", "pscpro_impact": "PSC-PRO\nImpact"}
POINTS = ["sibdq"]
PCT = ["pscpro_symptoms", "pscpro_impact"]
ANALYSES = ["Model A, FAS", "Model A, Completers", "Model A, On-diet adherent",
            "Model A, Non-adherent", "Sensitivity, V0 vs V2 (FAS)"]
PAL = {"Model A, FAS": ("#0072B2", "o"), "Model A, Completers": ("#56B4E9", "s"),
       "Model A, On-diet adherent": ("#009E73", "^"), "Model A, Non-adherent": ("#D55E00", "v"),
       "Sensitivity, V0 vs V2 (FAS)": ("#666666", "D")}
SLOPE = {"Run-in slope": ("#888888", "s"), "On-diet slope": ("#0072B2", "o")}
LEG_LABEL = {"Model A, FAS": "FAS", "Model A, Completers": "Completers",
             "Model A, On-diet adherent": "On-diet adherent", "Model A, Non-adherent": "Non-adherent",
             "Sensitivity, V0 vs V2 (FAS)": "Sens. V0 vs V2"}


def main(resultsdir, outdir):
    A = pd.read_csv(f"{resultsdir}/model_a.csv")
    B = pd.read_csv(f"{resultsdir}/model_b.csv")
    font = "Liberation Sans" if "Liberation Sans" in {f.name for f in fm.fontManager.ttflist} else "DejaVu Sans"
    plt.rcParams.update({"font.family": font, "font.size": 8, "axes.labelsize": 8,
                         "xtick.labelsize": 8, "ytick.labelsize": 8,
                         "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none"})

    def a_row(oc, an):
        r = A[(A.outcome == oc) & (A.analysis == an)].iloc[0]
        return r.estimate, r.ci_low, r.ci_high

    def b_row(oc, q):
        r = B[(B.outcome == oc) & (B.quantity == q)].iloc[0]
        return r.estimate, r.ci_low, r.ci_high

    mm = 1 / 25.4
    fig = plt.figure(figsize=(180 * mm, 182 * mm))
    gs = GridSpec(2, 2, height_ratios=[1.0, 1.7], width_ratios=[1.55, 1.0],
                  hspace=0.5, wspace=0.32, left=0.16, right=0.97, top=0.93, bottom=0.24)
    axBs, axCs = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1])
    axBm, axCm = fig.add_subplot(gs[1, 0]), fig.add_subplot(gs[1, 1])

    def forest(ax, insts, unit):
        ymap, y = {}, 0.0
        for oc in insts:
            for an in ANALYSES:
                ymap[(oc, an)] = y
                y -= 1.0
                if an == "Model A, Non-adherent":
                    y -= 0.55
            y -= 1.1
        for oc in insts:
            for an in ANALYSES:
                est, lo, hi = a_row(oc, an)
                col, mk = PAL[an]
                yy = ymap[(oc, an)]
                ax.plot([lo, hi], [yy, yy], color=col, lw=1.4, zorder=2)
                ax.plot(est, yy, mk, color=col, ms=5, zorder=3)
        ax.axvline(0, color="#888", ls="--", lw=0.8, zorder=1)
        ax.set_yticks([np.mean([ymap[(oc, an)] for an in ANALYSES]) for oc in insts])
        ax.set_yticklabels([PRETTY[oc] for oc in insts])
        ax.set_xlabel(f"Change ({unit})")
        ax.spines[["top", "right"]].set_visible(False)
        ax.set_ylim(y + 0.6, 0.8)

    def slopes(ax, insts, unit):
        ymap, y = {}, 0.0
        for oc in insts:
            for q in ["Run-in slope", "On-diet slope"]:
                ymap[(oc, q)] = y
                y -= 1.0
            y -= 0.9
        for oc in insts:
            for q in ["Run-in slope", "On-diet slope"]:
                est, lo, hi = b_row(oc, q)
                col, mk = SLOPE[q]
                yy = ymap[(oc, q)]
                ax.plot([lo, hi], [yy, yy], color=col, lw=1.4, zorder=2)
                ax.plot(est, yy, mk, color=col, ms=5, zorder=3)
        ax.axvline(0, color="#888", ls="--", lw=0.8, zorder=1)
        ax.set_yticks([])
        ax.set_xlabel(f"Relative change per year ({unit})")
        ax.spines[["top", "right", "left"]].set_visible(False)
        ax.set_ylim(y + 0.6, 0.8)

    forest(axBs, POINTS, "points")
    slopes(axCs, POINTS, "points")
    forest(axBm, PCT, "%")
    slopes(axCm, PCT, "%")

    for ax, L in [(axBs, "A"), (axCs, "B")]:
        ax.annotate(L, xy=(0, 1), xycoords="axes fraction", xytext=(-52, 14),
                    textcoords="offset points", fontsize=14, fontweight="bold", va="bottom", ha="left")

    legA = [Line2D([0], [0], color=PAL[a][0], marker=PAL[a][1], lw=1.4, ms=5, label=LEG_LABEL[a]) for a in ANALYSES]
    legB = [Line2D([0], [0], color=SLOPE[q][0], marker=SLOPE[q][1], lw=1.4, ms=5, label=q) for q in ["Run-in slope", "On-diet slope"]]
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    xs = [lab.get_window_extent(renderer=r).x0 for ax in (axBs, axBm) for lab in ax.get_yticklabels()]
    x_fig = fig.transFigure.inverted().transform((min(xs), 0))[0]
    x_right = axCm.get_position().x0
    la = fig.legend(handles=legA, loc="upper left", bbox_to_anchor=(x_fig, 0.185), ncol=1,
                    frameon=False, fontsize=7, title="Panel A  Model A and sensitivity", title_fontsize=7, alignment="left")
    la._legend_box.align = "left"
    fig.add_artist(la)
    lb = fig.legend(handles=legB, loc="upper left", bbox_to_anchor=(x_right, 0.185), ncol=1,
                    frameon=False, fontsize=7, title="Panel B  Model B", title_fontsize=7, alignment="left")
    lb._legend_box.align = "left"

    for ext, kw in [("pdf", dict(dpi=300)), ("svg", {}), ("png", dict(dpi=300))]:
        fig.savefig(f"{outdir}/Figure2_patient_reported.{ext}", **kw)
    print(f"wrote {outdir}/Figure2_patient_reported.pdf, .svg, .png (180 mm, text as text)")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--resultsdir", default="outdir")
    ap.add_argument("--outdir", default="outdir")
    a = ap.parse_args()
    main(a.resultsdir, a.outdir)
