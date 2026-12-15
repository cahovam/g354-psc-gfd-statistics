#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
VOC analysis for G354.

Reads indir/ (long, meta, qc, patients) and writes to outdir/:
  wilcoxon_adherent_93.csv   per-feature paired Wilcoxon test (median log2FC, %, p, q_BH)
  summary_93.csv             PERMANOVA + predictive metrics (AUC, bal_acc, perm p)
  _figdata.npz               input data for 02_volatilome_figures.py

QRILC imputation is stochastic (values <= LOD are drawn at random). The default is
--n-imputations 1 (a single deterministic imputation). To get a stable number of
significant features that doesn't depend on the seed, use --n-imputations 25 or
more: a feature counts as significant if q < 0.05 in more than half of the
imputations, and the median q across imputations is reported. PERMANOVA and the
models run on the first imputation (they are robust to the imputation).

USAGE:
  python 01_volatilome_analysis.py --indir indir --outdir outdir
  python 01_volatilome_analysis.py --indir indir --outdir outdir --n-imputations 25
"""

__author__ = "Monika Cahova"
__email__ = "moca@ikem.cz"
__date__ = "2026-12-15"
__license__ = "MIT"

import argparse, os
import numpy as np, pandas as pd
from sklearn.metrics import roc_auc_score, balanced_accuracy_score
import functions as fn


def main(indir, outdir, n_imp, do_perm, nperm):
    os.makedirs(outdir, exist_ok=True)
    meta, feats, X, sid, Q, pat = fn.load_inputs(indir)
    lod = int(meta["lod"].iloc[0])
    keep94, keep93 = fn.filter_features(meta, X, Q, lod)
    Xk = X[keep93]
    names = [feats[i] for i, k in enumerate(keep93) if k]
    pats, i1, i3 = fn.adherent_pairs(sid, pat)

    # ---- per-feature Wilcoxon over n_imp imputations (figures use the first) ----
    qmat, pmat, Xlog0 = [], [], None
    for m in range(n_imp):
        Xlin = fn.impute(Xk, lod, imput_index=m)
        Xlog = fn.pqn_log2(Xlin)
        if m == 0:
            Xlog0, Xlin0 = Xlog, Xlin
        tab = fn.wilcoxon_table(Xlog, i1, i3, names)
        qmat.append(tab["q_BH"].values); pmat.append(tab["p"].values)
    qmat = np.array(qmat)
    base = fn.wilcoxon_table(Xlog0, i1, i3, names)       # first imputation = reported effect
    if n_imp > 1:
        base["sig_fraction"] = (qmat < 0.05).mean(axis=0)
        base["q_BH_median"] = np.median(qmat, axis=0)
        base["significant"] = base["sig_fraction"] > 0.5
    else:
        base["significant"] = base["q_BH"] < 0.05
    w = base.sort_values("q_BH").reset_index(drop=True)
    w.to_csv(os.path.join(outdir, "wilcoxon_adherent_93.csv"), index=False)
    nsig = int(w["significant"].sum())

    # ---- multivariate + predictive on first imputation ----
    Xclr = fn.clr_samples(Xlin0)
    npair, F, R2, pp = fn.permanova_paired(Xclr, i1, i3, nperm=nperm)
    idx = np.concatenate([i1, i3]); Xp = Xlog0[:, idx].T
    y = np.array([0] * len(i1) + [1] * len(i3)); groups = np.array(list(pats) * 2)
    oof = {k: fn.cv_oof(Xp, y, groups, k) for k in ("pls", "rf")}
    auc = {k: float(roc_auc_score(y, oof[k])) for k in oof}
    bacc = {k: float(balanced_accuracy_score(y, (oof[k] > np.median(oof[k])).astype(int))) for k in oof}
    perm = {k: fn.perm_auc(Xp, y, groups, k, auc[k], len(pats)) for k in ("pls", "rf")} if do_perm else {}

    pd.DataFrame({
        "analysis": ["PERMANOVA_adherent", "PLS_DA_adherent", "RF_adherent"],
        "metric_1": ["pseudo_F=%.3f" % F, "AUC=%.3f" % auc["pls"], "AUC=%.3f" % auc["rf"]],
        "metric_2": ["R2=%.4f" % R2, "bal_acc=%.3f" % bacc["pls"], "bal_acc=%.3f" % bacc["rf"]],
        "p_value": ["%.4f" % pp,
                    "%.3f" % perm["pls"][0] if do_perm else "NA",
                    "%.3f" % perm["rf"][0] if do_perm else "NA"],
        "n_pairs": [npair, npair, npair],
    }).to_csv(os.path.join(outdir, "summary_93.csv"), index=False)

    # ---- figure data (first imputation) ----
    imp = fn.rf_importance(Xp, y)
    order = np.argsort(imp)[::-1][:9]
    qmap = dict(zip(w["feature"], w["q_BH"]))
    Z = Xclr[idx]; Zc = Z - Z.mean(0); U, S, Vt = np.linalg.svd(Zc, full_matrices=False)
    pc = U[:, :2] * S[:2]; ev = (S ** 2 / (S ** 2).sum())[:2] * 100
    np.savez(os.path.join(outdir, "_figdata.npz"),
             feature=np.array(w["feature"], dtype=object), median_log2FC=w["median_log2FC"].values,
             q_BH=w["q_BH"].values, significant=w["significant"].values,
             y=y, oof_pls=oof["pls"], oof_rf=oof["rf"], auc_pls=auc["pls"], auc_rf=auc["rf"],
             pc=pc, ev=ev,
             driver_names=np.array([names[j] for j in order], dtype=object),
             driver_v1=np.array([Xlog0[j, i1] for j in order]),
             driver_v3=np.array([Xlog0[j, i3] for j in order]),
             driver_q=np.array([qmap[names[j]] for j in order]))

    print("features: filter 94 ->", int(keep94.sum()), "| after contaminant drop:", len(names))
    print("adherent pairs:", npair, "| imputations:", n_imp, "| significant:", nsig, "/", len(names))
    print("PERMANOVA pseudo-F=%.3f R2=%.4f p=%.4f" % (F, R2, pp))
    print("PLS-DA AUC=%.3f bal_acc=%.3f | RF AUC=%.3f bal_acc=%.3f" % (auc["pls"], bacc["pls"], auc["rf"], bacc["rf"]))
    if do_perm:
        print("perm p: PLS=%.3f RF=%.3f" % (perm["pls"][0], perm["rf"][0]))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--indir", default="indir")
    ap.add_argument("--outdir", default="outdir")
    ap.add_argument("--n-imputations", type=int, default=1, dest="n_imp")
    ap.add_argument("--nperm", type=int, default=9999)
    ap.add_argument("--no-perm", action="store_true")
    a = ap.parse_args()
    main(a.indir, a.outdir, a.n_imp, do_perm=not a.no_perm, nperm=a.nperm)
