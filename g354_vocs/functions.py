#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Shared functions for the VOC (faecal volatilome) analysis, G354.

Covers loading the tidy CSVs from indir/, QC filtering, left-censored imputation
(QRILC truncated at the LOD, deterministic and independent of row order),
PQN + log2, CLR (Aitchison), paired Wilcoxon tests with BH correction, paired
PERMANOVA, and predictive models with patient-blocked CV.

Used by 01_volatilome_analysis.py and 02_volatilome_figures.py.
"""


__author__ = "Monika Cahova"
__email__ = "moca@ikem.cz"
__date__ = "2026-12-15"
__license__ = "MIT"


import os
import numpy as np
import pandas as pd
from scipy.stats import norm, truncnorm, wilcoxon
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.ensemble import RandomForestClassifier
from sklearn.cross_decomposition import PLSRegression
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import roc_auc_score, balanced_accuracy_score

BASE_SEED = 20261112
DET_MIN, RSD_MAX, QC_MIN_DET = 0.30, 30.0, 0.80
VISIT_RANK = {"V1": 0, "V2": 1, "V3": 2, "V4": 3, "V5": 4}
PALETTE = {"blue": "#2B5C8A", "red": "#C0392B", "grey": "#888888"}


# ---------- load / reshape ----------
def load_inputs(indir):
    """Return meta, feats(order), X(features x samples), sid(list of (pid,visit)), Q(features x QC), patients."""
    long = pd.read_csv(os.path.join(indir, "long.csv"))
    meta = pd.read_csv(os.path.join(indir, "meta.csv"))
    qc = pd.read_csv(os.path.join(indir, "qc.csv"))
    pat = pd.read_csv(os.path.join(indir, "patients.csv"))
    feats = list(meta["outcome"])
    samp = long[["patient_id", "visit"]].drop_duplicates()
    samp = samp.sort_values(by=["visit", "patient_id"],
                            key=lambda s: s.map(VISIT_RANK) if s.name == "visit" else s).reset_index(drop=True)
    sid = list(zip(samp["patient_id"], samp["visit"]))
    piv = long.pivot_table(index="outcome", columns=["patient_id", "visit"], values="value", aggfunc="first")
    X = piv.reindex(index=feats, columns=pd.MultiIndex.from_tuples(sid)).values
    qpv = qc.pivot_table(index="outcome", columns="qc_sample", values="value", aggfunc="first")
    Q = qpv.reindex(index=feats).values
    return meta, feats, X, sid, Q, pat


# ---------- filtering ----------
def filter_features(meta, X, Q, lod):
    """Return (keep94 boolean, keep_after_contaminant boolean)."""
    det = (X > lod).mean(axis=1)
    rsd = np.full(len(meta), np.nan)
    for i in range(len(meta)):
        q = Q[i]
        if (q > lod).mean() >= QC_MIN_DET and q.mean() > 0:
            rsd[i] = 100 * q.std(ddof=1) / q.mean()
    keep = (det > DET_MIN) & (rsd < RSD_MAX)
    keep_final = keep & ~meta["contaminant"].values.astype(bool)
    return keep, keep_final


# ---------- imputation (QRILC, left-censored, truncated at LOD) ----------
def _qrilc_row(xlog, lod_log, seed):
    x = xlog.astype(float).copy()
    na = np.isnan(x)
    if not na.any():
        return x
    pNA = na.mean(); upper = 0.99; L = int(round(100 * upper))
    qn = norm.ppf(np.linspace(pNA, upper, L))
    qs = np.quantile(x[~na], np.linspace(0.0, upper, L))
    coef = np.linalg.lstsq(np.vstack([np.ones_like(qn), qn]).T, qs, rcond=None)[0]
    mu, sd = coef[0], abs(coef[1])
    x[na] = truncnorm.rvs(a=-np.inf, b=(lod_log - mu) / sd, loc=mu, scale=sd,
                          size=int(na.sum()), random_state=np.random.default_rng(seed))
    return x


def impute(Xk, lod, imput_index=0):
    """Deterministic per-feature QRILC. imput_index selects an independent draw (for multiple imputation)."""
    lod_log = np.log2(lod)
    Xlog = np.log2(Xk); Xlog[Xk <= lod] = np.nan
    out = np.vstack([_qrilc_row(Xlog[i], lod_log, BASE_SEED + 10000 * imput_index + i)
                     for i in range(Xlog.shape[0])])
    return np.power(2.0, out)


# ---------- normalization / transforms ----------
def pqn_log2(Xlin):
    ref = np.median(Xlin, axis=0)
    dil = np.median(Xlin / ref, axis=1)
    return np.log2(Xlin / dil[:, None])


def clr_samples(Xlin):
    lx = np.log(Xlin)
    return (lx - lx.mean(axis=0, keepdims=True)).T   # samples x features


# ---------- stats ----------
def bh(p):
    p = np.asarray(p, float); n = p.size; order = np.argsort(p); q = np.empty(n); prev = 1.0
    for rank, idx in enumerate(order[::-1]):
        prev = min(prev, p[idx] * n / (n - rank)); q[idx] = prev
    return q


def adherent_pairs(sid, pat):
    adh = set(pat.loc[pat["adherence_group"] == "on_diet_adherent", "patient_id"])
    byid = {}
    for k, (pid, vis) in enumerate(sid):
        if pid in adh:
            byid.setdefault(pid, {})[vis] = k
    pats = [p for p, d in byid.items() if "V1" in d and "V3" in d]
    return pats, np.array([byid[p]["V1"] for p in pats]), np.array([byid[p]["V3"] for p in pats])


def wilcoxon_table(Xlog, i1, i3, names):
    diff = Xlog[:, i3] - Xlog[:, i1]
    p = [1.0 if np.allclose(diff[j], 0) else wilcoxon(diff[j], zero_method="wilcox").pvalue
         for j in range(diff.shape[0])]
    med = np.median(diff, axis=1)
    return pd.DataFrame({"feature": names, "median_log2FC": med, "pct_change": (2 ** med - 1) * 100,
                         "p": p, "q_BH": bh(p)})


def permanova_paired(Xclr, i1, i3, nperm=9999, seed=BASE_SEED):
    rng = np.random.default_rng(seed)
    idx = np.concatenate([i1, i3]); npair = len(i1)
    Z = Xclr[idx]; D2 = ((Z[:, None, :] - Z[None, :, :]) ** 2).sum(-1); N = len(idx)
    def F(lab):
        sst = D2[np.triu_indices(N, 1)].sum() / N; ssw = 0.0
        for lev in (0, 1):
            ii = np.where(lab == lev)[0]
            if len(ii) > 1:
                ssw += D2[np.ix_(ii, ii)][np.triu_indices(len(ii), 1)].sum() / len(ii)
        return (sst - ssw) / (ssw / (N - 2)), (sst - ssw) / sst
    g = np.array([0] * npair + [1] * npair); Fo, R2 = F(g); cnt = 1
    for _ in range(nperm):
        lab = g.copy(); flip = rng.random(npair) < 0.5
        for k in range(npair):
            if flip[k]: lab[k] = 1; lab[k + npair] = 0
        if F(lab)[0] >= Fo - 1e-12: cnt += 1
    return npair, Fo, R2, cnt / (nperm + 1)


def cv_oof(X, y, groups, kind, n_rep=20):
    acc = []
    for rep in range(n_rep):
        skf = StratifiedGroupKFold(5, shuffle=True, random_state=rep); s = np.full(len(y), np.nan)
        for tr, te in skf.split(X, y, groups):
            sc = StandardScaler().fit(X[tr]); a, b = sc.transform(X[tr]), sc.transform(X[te])
            if kind == "rf":
                s[te] = RandomForestClassifier(n_estimators=200, random_state=rep, n_jobs=1).fit(a, y[tr]).predict_proba(b)[:, 1]
            else:
                s[te] = PLSRegression(2).fit(a, y[tr]).predict(b).ravel()
        acc.append(s)
    return np.mean(acc, 0)


def perm_auc(X, y, groups, kind, auc_obs, npair, B=99, seed=BASE_SEED):
    rng = np.random.default_rng(seed); null = []
    for _ in range(B):
        yp = y.copy(); flip = rng.random(npair) < 0.5
        for k in range(npair):
            if flip[k]: yp[k] = 1; yp[k + npair] = 0
        null.append(roc_auc_score(yp, cv_oof(X, yp, groups, kind, n_rep=2)))
    null = np.array(null)
    return (np.sum(null >= auc_obs) + 1) / (B + 1), float(null.mean())


def rf_importance(X, y, seed=0, n_estimators=500):
    Xsc = StandardScaler().fit_transform(X)
    return RandomForestClassifier(n_estimators=n_estimators, random_state=seed).fit(Xsc, y).feature_importances_
