#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Shared helpers for the questionnaire analyses (G354).

Data contract (tidy CSV in indir/):
  patients.csv : patient_id, completer (0/1), adherence_group
                 in {on_diet_adherent, non_adherent, unclassified}
  long.csv     : patient_id, visit (V0-V3), outcome, value, time_years
                 value in native units; time_years = years from V1 (V1=0, run-in negative),
                 blank where the visit date is missing or out of order.
  meta.csv     : outcome, family, scale (native/log), type (continuous/ordinal)

Visit types: procedure = V1, V3 (bowel prep and fasting); routine = V0, V2.
Only real measured values are present; missing values are not imputed.
"""

__author__ = "Monika Cahova"
__email__ = "moca@ikem.cz"
__date__ = "2026-12-15"
__license__ = "MIT"


import numpy as np
import pandas as pd
import statsmodels.formula.api as smf

PROCEDURE_VISITS = ("V1", "V3")
ROUTINE_VISITS = ("V0", "V2")


def load_inputs(indir):
    """Read the three tidy CSVs and return (patients, long, meta)."""
    patients = pd.read_csv(f"{indir}/patients.csv")
    long = pd.read_csv(f"{indir}/long.csv")
    meta = pd.read_csv(f"{indir}/meta.csv")
    return patients, long, meta


def population_ids(patients):
    """Return the analysis sets as sets of patient_id."""
    return {
        "FAS": set(patients.patient_id),
        "Completers": set(patients.loc[patients.completer == 1, "patient_id"]),
        "On-diet adherent": set(patients.loc[patients.adherence_group == "on_diet_adherent", "patient_id"]),
        "Non-adherent": set(patients.loc[patients.adherence_group == "non_adherent", "patient_id"]),
    }


def _fit_lmm(df, formula):
    return smf.mixedlm(formula, df, groups=df["patient_id"]).fit(reml=True, method="lbfgs")


def model_a(long, outcome, scale, ids, visits=("V1", "V3")):
    """Linear mixed model, patient random intercept, REML, two visits.

    Returns a dict with the change from visits[0] to visits[1]. Log scale
    outcomes are reported as percentage change, native outcomes in native units.
    """
    d = long[(long.outcome == outcome) & (long.patient_id.isin(ids)) & (long.visit.isin(visits))]
    d = d[["patient_id", "visit", "value"]].dropna().copy()
    n0 = int((d.visit == visits[0]).sum())
    n1 = int((d.visit == visits[1]).sum())
    both = int(d.groupby("patient_id").visit.nunique().eq(2).sum())
    d["visit"] = pd.Categorical(d["visit"], list(visits))
    d["y"] = np.log(d["value"]) if scale == "log" else d["value"]
    m = _fit_lmm(d, "y ~ visit")
    key = [c for c in m.params.index if c.startswith("visit")][0]
    b, se, p = m.params[key], m.bse[key], m.pvalues[key]
    lo, hi = b - 1.96 * se, b + 1.96 * se
    out = dict(outcome=outcome, contrast=f"{visits[0]} vs {visits[1]}", scale=scale,
               n_first=n0, n_second=n1, n_paired=both, p=p)
    if scale == "log":
        out.update(estimate=(np.exp(b) - 1) * 100, ci_low=(np.exp(lo) - 1) * 100,
                   ci_high=(np.exp(hi) - 1) * 100, unit="% change")
    else:
        out.update(estimate=b, ci_low=lo, ci_high=hi, unit="native")
    return out


def model_b(long, outcome, scale):
    """Segmented run-in mixed model on V0-V3 with a change of slope at V1 and a
    procedure-vs-routine visit-type indicator. Needs time_years.

    Returns run-in slope, on-diet slope and their difference (intervention
    effect), each per year, with 95% CI. Log outcomes are reported as % per year.
    """
    d = long[long.outcome == outcome][["patient_id", "visit", "value", "time_years"]].dropna().copy()
    d["t_pre"] = np.where(d.time_years < 0, d.time_years, 0.0)
    d["t_post"] = np.where(d.time_years >= 0, d.time_years, 0.0)
    d["proc"] = d.visit.isin(PROCEDURE_VISITS).astype(int)
    d["y"] = np.log(d["value"]) if scale == "log" else d["value"]
    m = _fit_lmm(d, "y ~ t_pre + t_post + proc")

    def conv(b, se):
        lo, hi = b - 1.96 * se, b + 1.96 * se
        if scale == "log":
            return (np.exp(b) - 1) * 100, (np.exp(lo) - 1) * 100, (np.exp(hi) - 1) * 100
        return b, lo, hi

    unit = "%/year" if scale == "log" else "native/year"
    rows = []
    for name, key in [("Run-in slope", "t_pre"), ("On-diet slope", "t_post")]:
        e, lo, hi = conv(m.params[key], m.bse[key])
        rows.append(dict(outcome=outcome, quantity=name, estimate=e, ci_low=lo, ci_high=hi, unit=unit, p=m.pvalues[key]))
    idx = list(m.params.index)
    c = np.zeros(len(idx)); c[idx.index("t_post")] = 1; c[idx.index("t_pre")] = -1
    b = float(c @ m.params.values); se = float(np.sqrt(c @ m.cov_params().values @ c))
    from scipy.stats import norm
    p = 2 * (1 - norm.cdf(abs(b / se)))
    e, lo, hi = conv(b, se)
    rows.append(dict(outcome=outcome, quantity="Intervention effect (on-diet minus run-in)",
                     estimate=e, ci_low=lo, ci_high=hi, unit=unit, p=p))
    return rows


def bh(pvals):
    """Benjamini-Hochberg adjusted p-values, order preserved."""
    p = np.asarray(pvals, float)
    o = np.argsort(p); ranks = np.empty_like(o); ranks[o] = np.arange(1, len(p) + 1)
    adj = p * len(p) / ranks
    adj[o] = np.minimum.accumulate(adj[o][::-1])[::-1]
    return np.clip(adj, 0, 1)


def descriptives(long, outcome, ids, visits=("V0", "V1", "V2", "V3")):
    """Median (IQR) of value by visit for one outcome and one id set."""
    d = long[(long.outcome == outcome) & (long.patient_id.isin(ids))]
    rows = []
    for v in visits:
        x = d.loc[d.visit == v, "value"].dropna()
        rows.append(dict(outcome=outcome, visit=v, n=len(x),
                         median=np.median(x) if len(x) else np.nan,
                         q25=x.quantile(.25) if len(x) else np.nan,
                         q75=x.quantile(.75) if len(x) else np.nan))
    return pd.DataFrame(rows)
