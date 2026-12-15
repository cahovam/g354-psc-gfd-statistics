#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
figures for the VOC section, G354.

Reads outdir/_figdata.npz (created by 01_volatilome_analysis.py) and draws the
figures per the figure guidelines v1.6 (JHEP Reports): Liberation Sans, axes 8 pt,
panel letters 14 pt bold, no box (x and y axes only), palette #2B5C8A / #C0392B,
main figure and boxplots ~180 mm wide, PCA ~90 mm, exported as png (300 dpi) +
pdf + svg, with text kept as editable text.

  Figure_main_VOC      A = ROC curves of the predictive models,
                       B = volcano plot (per-feature change, Wilcoxon)
  FigureS_VOC_PCA      Aitchison PCA, V1 vs V3, with paired samples connected
  FigureS_VOC_drivers  boxplots of the 9 main driver compounds (RF importance)

USAGE:
  python 02_volatilome_figures.py --outdir outdir
"""

__author__ = "Monika Cahova"
__email__ = "moca@ikem.cz"
__date__ = "2026-12-15"
__license__ = "MIT"


import argparse, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from sklearn.metrics import roc_curve
from functions import PALETTE

BLUE, RED, GREY = PALETTE["blue"], PALETTE["red"], PALETTE["grey"]


def _style():
    plt.rcParams.update({"svg.fonttype": "none", "pdf.fonttype": 42,
                         "font.family": "sans-serif",
                         "font.sans-serif": ["Liberation Sans", "Arial", "DejaVu Sans"],
                         "font.size": 8, "axes.labelsize": 8, "axes.titlesize": 8,
                         "xtick.labelsize": 8, "ytick.labelsize": 8, "legend.fontsize": 8})


def _spine(a):
    a.spines["top"].set_visible(False); a.spines["right"].set_visible(False)


def _save(fig, outdir, stem):
    for e in ("png", "pdf", "svg"):
        fig.savefig(os.path.join(outdir, stem + "." + e), dpi=300, bbox_inches="tight")


def main(outdir):
    _style()
    d = np.load(os.path.join(outdir, "_figdata.npz"), allow_pickle=True)
    fc, q, sig = d["median_log2FC"], d["q_BH"], d["significant"]
    y, oof = d["y"], {"pls": d["oof_pls"], "rf": d["oof_rf"]}
    auc = {"pls": float(d["auc_pls"]), "rf": float(d["auc_rf"])}
    nl = -np.log10(np.clip(q, 1e-12, None))
    up, dn = sig & (fc > 0), sig & (fc < 0)

    # MAIN
    fig, ax = plt.subplots(1, 2, figsize=(7.09, 3.1))
    ax[1].scatter(fc[~sig], nl[~sig], s=10, c=GREY, label="ns")
    ax[1].scatter(fc[up], nl[up], s=16, c=RED, label="up on diet")
    ax[1].scatter(fc[dn], nl[dn], s=16, c=BLUE, label="down on diet")
    ax[1].axhline(-np.log10(0.05), ls="--", c="0.5", lw=0.7); ax[1].axvline(0, c="0.5", lw=0.5)
    ax[1].set_xlabel("Median within-patient log2 FC (V3 vs V1)"); ax[1].set_ylabel("-log10 BH q")
    ax[1].legend(frameon=False, loc="upper left", handletextpad=0.2, borderpad=0.1)
    for kind, col in [("pls", BLUE), ("rf", RED)]:
        fpr, tpr, _ = roc_curve(y, oof[kind])
        ax[0].plot(fpr, tpr, color=col, lw=1.3,
                   label=("PLS-DA" if kind == "pls" else "Random forest") + " (AUC %.2f)" % auc[kind])
    ax[0].plot([0, 1], [0, 1], "k--", lw=0.6); ax[0].set_xlabel("False positive rate"); ax[0].set_ylabel("True positive rate")
    ax[0].legend(frameon=False, loc="lower right")
    for a, lab in zip(ax, ["A", "B"]):
        _spine(a); a.text(-0.17, 1.06, lab, transform=a.transAxes, fontsize=14, fontweight="bold", va="top")
    fig.tight_layout(); _save(fig, outdir, "Figure_main_VOC"); plt.close(fig)

    # PCA
    pc, ev = d["pc"], d["ev"]; n = pc.shape[0] // 2
    fig, a = plt.subplots(figsize=(3.54, 3.3))
    for k in range(n):
        a.plot([pc[k, 0], pc[k + n, 0]], [pc[k, 1], pc[k + n, 1]], "-", color="0.82", lw=0.5)
    a.scatter(pc[:n, 0], pc[:n, 1], c=BLUE, s=16, label="V1")
    a.scatter(pc[n:, 0], pc[n:, 1], c=RED, s=16, label="V3")
    a.set_xlabel("PC1 (%.1f%%)" % ev[0]); a.set_ylabel("PC2 (%.1f%%)" % ev[1]); a.legend(frameon=False); _spine(a)
    fig.tight_layout(); _save(fig, outdir, "FigureS_VOC_PCA"); plt.close(fig)

    # driver boxplots
    names, v1, v3, dq = d["driver_names"], d["driver_v1"], d["driver_v3"], d["driver_q"]
    fig, axs = plt.subplots(3, 3, figsize=(7.09, 6.3))
    for ax2, j in zip(axs.ravel(), range(len(names))):
        m = v1.shape[1]
        for k in range(m):
            ax2.plot([0, 1], [v1[j, k], v3[j, k]], "-", color="0.8", lw=0.4)
        ax2.scatter(np.zeros(m), v1[j], c=BLUE, s=10); ax2.scatter(np.ones(m), v3[j], c=RED, s=10)
        ax2.set_xticks([0, 1]); ax2.set_xticklabels(["V1", "V3"])
        ax2.set_title("%s\nq=%.1e" % (str(names[j])[:28], dq[j]), fontsize=8); ax2.set_ylabel("log2 PQN"); _spine(ax2)
    fig.tight_layout(); _save(fig, outdir, "FigureS_VOC_drivers"); plt.close(fig)
    print("figures written to", outdir)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", default="outdir")
    a = ap.parse_args()
    main(a.outdir)