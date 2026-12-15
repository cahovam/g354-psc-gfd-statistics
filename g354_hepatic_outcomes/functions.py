#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Reads the tidy inputs (patients.csv, long.csv, meta.csv) and computes Model A,
Model B and the Benjamini-Hochberg correction. Every script in the series uses
this module.

Input formats (see the hand-off recipe):
- patients.csv: patient_id, completer (0/1), adherence_group
    {on_diet_adherent, non_adherent, unclassified}
- long.csv: patient_id, visit (V0-V3), outcome, value, time_years
    (years from V1, V1 = 0, run-in negative). value in native units.
- meta.csv: outcome, family, scale (native/log), type (continuous/ordinal)

Procedural visits = V1, V3; routine visits = V0, V2.
"""

__author__ = "Monika Cahova"
__email__ = "moca@ikem.cz"
__date__ = "2026-12-15"
__license__ = "MIT"


import numpy as np
import pandas as pd
import warnings
warnings.filterwarnings("ignore")
import statsmodels.formula.api as smf

PROC_VISITS = ("V1", "V3")           # procedoralni (lacneni + priprava)
ROUTINE_VISITS = ("V0", "V2")        # rutinni


def load_inputs(indir):
    """Nacte tri CSV z indir a vrati (patients, long, meta)."""
    import os
    patients = pd.read_csv(os.path.join(indir, "patients.csv"))
    long = pd.read_csv(os.path.join(indir, "long.csv"))
    meta = pd.read_csv(os.path.join(indir, "meta.csv"))
    return patients, long, meta


def dataset_ids(patients, name):
    """Vrati mnozinu patient_id pro danou analyzni sadu."""
    if name == "FAS":
        return set(patients.patient_id)
    if name == "completers":
        return set(patients.loc[patients.completer == 1, "patient_id"])
    if name == "on_diet_adherent":
        return set(patients.loc[patients.adherence_group == "on_diet_adherent", "patient_id"])
    if name == "non_adherent":
        return set(patients.loc[patients.adherence_group == "non_adherent", "patient_id"])
    raise ValueError("neznama sada: %s" % name)


def _scale_of(meta, outcome):
    return meta.loc[meta.outcome == outcome, "scale"].iloc[0]


def _prep(long, meta, outcome, ids=None, visits=None):
    s = long[long.outcome == outcome].copy()
    if ids is not None:
        s = s[s.patient_id.isin(ids)]
    if visits is not None:
        s = s[s.visit.isin(visits)]
    s = s.dropna(subset=["value"])
    s["yv"] = np.log(s["value"]) if _scale_of(meta, outcome) == "log" else s["value"]
    return s


def model_A(long, meta, outcome, patients, dataset="FAS", v1_v3=("V1", "V3")):
    """
    Model A: kontrast V1 vs V3, linearni smiseny model s nahodnym interceptem.
    Pro scale=log se model fituje na log(value) a vysledek je % zmena.
    Vraci dict s est, lo, hi (95% CI), p, n (pocet s druhou navstevou).
    """
    ids = dataset_ids(patients, dataset)
    s = _prep(long, meta, outcome, ids=ids, visits=list(v1_v3))
    s["ind"] = (s.visit == v1_v3[1]).astype(int)
    n2 = int((s.ind == 1).sum())
    if s["ind"].nunique() < 2 or n2 < 3 or (s.ind == 0).sum() < 3:
        return dict(outcome=outcome, dataset=dataset, est=np.nan, lo=np.nan,
                    hi=np.nan, p=np.nan, n=n2)
    m = smf.mixedlm("yv ~ ind", s, groups=s.patient_id).fit(reml=True, method="lbfgs")
    b, se = m.params["ind"], m.bse["ind"]
    lo, hi = b - 1.96 * se, b + 1.96 * se
    if _scale_of(meta, outcome) == "log":
        est, lo, hi = (np.exp(b) - 1) * 100, (np.exp(lo) - 1) * 100, (np.exp(hi) - 1) * 100
        unit = "pct"
    else:
        est, unit = b, "native"
    return dict(outcome=outcome, dataset=dataset, est=est, lo=lo, hi=hi,
                p=m.pvalues["ind"], n=n2, unit=unit)


def model_B(long, meta, outcome, patients, dataset="FAS"):
    """
    Model B: segmentovany model V0-V3 se zlomem ve V1 a indikatorem typu
    navstevy (procedoralni V1,V3 vs rutinni V0,V2). Intervencni efekt je
    rozdil sklonu (on-diet minus run-in). Vraci run-in a on-diet sklon,
    intervencni efekt a p. Pro scale=log jsou sklony % za rok.
    """
    ids = dataset_ids(patients, dataset)
    s = _prep(long, meta, outcome, ids=ids, visits=["V0", "V1", "V2", "V3"])
    if (s.visit == "V0").sum() < 5:
        return dict(outcome=outcome, dataset=dataset, intervention=np.nan,
                    runin=np.nan, ondiet=np.nan, p=np.nan)
    s["t"] = s["time_years"]
    s["tpos"] = np.clip(s["t"], 0, None)
    s["procedure"] = s.visit.isin(PROC_VISITS).astype(int)
    m = smf.mixedlm("yv ~ t + tpos + procedure", s, groups=s.patient_id).fit(reml=True, method="lbfgs")
    cov = m.cov_params()
    b1, b2 = m.params["t"], m.params["tpos"]
    se_i = m.bse["tpos"]
    se_r = np.sqrt(cov.loc["t", "t"])
    se_o = np.sqrt(cov.loc["t", "t"] + cov.loc["tpos", "tpos"] + 2 * cov.loc["t", "tpos"])

    def tf(b, se):
        lo, hi = b - 1.96 * se, b + 1.96 * se
        if _scale_of(meta, outcome) == "log":
            return (np.exp(b) - 1) * 100, (np.exp(lo) - 1) * 100, (np.exp(hi) - 1) * 100
        return b, lo, hi

    return dict(outcome=outcome, dataset=dataset,
                intervention=tf(b2, se_i), runin=tf(b1, se_r), ondiet=tf(b1 + b2, se_o),
                procedure_p=m.pvalues["procedure"], p=m.pvalues["tpos"])


def bh(pvals):
    """Benjamini-Hochberg q-hodnoty pro vektor p (NaN se ignoruji)."""
    p = np.asarray(pvals, float)
    ok = ~np.isnan(p)
    q = np.full_like(p, np.nan)
    pp = p[ok]
    n = len(pp)
    if n == 0:
        return q
    order = np.argsort(pp)
    ranks = np.empty(n, int)
    ranks[order] = np.arange(1, n + 1)
    qq = pp * n / ranks
    qs = qq[order]
    for i in range(n - 2, -1, -1):
        qs[i] = min(qs[i], qs[i + 1])
    out = np.empty(n)
    out[order] = np.clip(qs, 0, 1)
    q[ok] = out
    return q
