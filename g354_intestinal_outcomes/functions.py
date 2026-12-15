#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Reads the tidy inputs described in each domain script's docstring and runs the
models defined in the statistical analysis plan:

  Model A : V1 vs V3 contrast, linear mixed model with a patient random
            intercept (REML). Reported as percent change for log-scale
            outcomes, or as a native-unit difference otherwise.
  Model B : segmented run-in model on V0 to V3 with a change of slope at V1
            and a visit-type indicator (procedure visits V1, V3 versus routine
            visits V0, V2), patient random intercept.
  Sign test : exact sign test on the direction of the within-patient V1 to V3
            change, for ordinal outcomes.

Conventions (shared across the series):
  procedure visits = V1, V3   (bowel preparation and colonoscopy)
  routine   visits = V0, V2
  time_years : years from V1 (V1 = 0, run-in negative)
  scale column in meta decides the log transform ("log" vs "native")
"""

__author__ = "Monika Cahova"
__email__ = "moca@ikem.cz"
__date__ = "2026-12-15"
__license__ = "MIT"

import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy import stats
from statsmodels.stats.multitest import multipletests

PROCEDURE_VISITS = ["V1", "V3"]
ROUTINE_VISITS = ["V0", "V2"]


def load_inputs(indir):
    """Read patients.csv, long.csv, meta.csv from indir."""
    patients = pd.read_csv(f"{indir}/patients.csv")
    long = pd.read_csv(f"{indir}/long.csv")
    meta = pd.read_csv(f"{indir}/meta.csv")
    return patients, long, meta


def analysis_sets(patients):
    """Return the patient-id sets used across the series."""
    pid = "patient_id"
    return {
        "FAS": set(patients[pid]),
        "completers": set(patients.loc[patients.completer == 1, pid]),
        "on_diet_adherent": set(patients.loc[patients.adherence_group == "on_diet_adherent", pid]),
        "non_adherent": set(patients.loc[patients.adherence_group == "non_adherent", pid]),
    }


def _meta_row(meta, outcome):
    hit = meta[meta.outcome == outcome]
    if hit.empty:
        raise KeyError(f"outcome '{outcome}' not found in meta.csv")
    return hit.iloc[0]


def _prep(long, meta, outcome, ids=None):
    """Slice one outcome, apply the scale transform, optionally restrict to ids."""
    row = _meta_row(meta, outcome)
    d = long[long.outcome == outcome].copy()
    if ids is not None:
        d = d[d.patient_id.isin(ids)]
    d["y"] = np.log(d["value"]) if row["scale"] == "log" else d["value"]
    return d, row


def _robust_fit(model):
    """Fit a mixed model, trying several optimizers (single-visit patients can
    make REML unstable)."""
    for meth in ["lbfgs", "bfgs", "cg", "powell", "nm"]:
        try:
            r = model.fit(reml=True, method=meth)
            if r.converged or meth in ("powell", "nm"):
                return r
        except Exception:
            continue
    return model.fit(reml=True, method="nm", maxiter=2000)


def _report_effect(b, se, scale):
    """Turn a log coefficient into percent change, or keep native units."""
    if scale == "log":
        f = lambda z: (np.exp(z) - 1) * 100
        return dict(effect=f(b), ci_low=f(b - 1.96 * se), ci_high=f(b + 1.96 * se), unit="percent")
    return dict(effect=b, ci_low=b - 1.96 * se, ci_high=b + 1.96 * se, unit="native")


def model_A(long, meta, outcome, ids=None, ref="V1", alt="V3"):
    """Two-visit contrast (default V1 vs V3) by a random-intercept LMM.
    Set ref='V0', alt='V2' for the routine-visit sensitivity contrast."""
    d, row = _prep(long, meta, outcome, ids)
    d = d[d.visit.isin([ref, alt])].dropna(subset=["y"]).copy()
    d["visit_f"] = pd.Categorical(d.visit, categories=[ref, alt])
    m = _robust_fit(smf.mixedlm("y ~ visit_f", d, groups=d.patient_id))
    k = f"visit_f[T.{alt}]"
    out = dict(outcome=outcome, model="A", contrast=f"{ref} vs {alt}",
               n_ref=int((d.visit == ref).sum()), n_alt=int((d.visit == alt).sum()),
               p=float(m.pvalues[k]))
    out.update(_report_effect(m.fe_params[k], m.bse[k], row["scale"]))
    return out


def model_B(long, meta, outcome, ids=None):
    """Segmented run-in model on V0 to V3: slope change at V1 plus a visit-type
    indicator. Returns run-in slope, on-diet slope and their difference
    (intervention effect), all per year."""
    d, row = _prep(long, meta, outcome, ids)
    d = d[d.visit.isin(["V0", "V1", "V2", "V3"])].dropna(subset=["y", "time_years"]).copy()
    d["t"] = d["time_years"].astype(float)
    d["tpos"] = d["t"].clip(lower=0)
    d["procedure"] = d["visit"].isin(PROCEDURE_VISITS).astype(int)
    m = _robust_fit(smf.mixedlm("y ~ t + tpos + procedure", d, groups=d.patient_id))
    cov = m.cov_params()
    bt, btp = m.fe_params["t"], m.fe_params["tpos"]
    se_run = np.sqrt(cov.loc["t", "t"])
    se_on = np.sqrt(cov.loc["t", "t"] + cov.loc["tpos", "tpos"] + 2 * cov.loc["t", "tpos"])
    out = dict(outcome=outcome, model="B", n=int(d.patient_id.nunique()),
               scale=row["scale"],
               run_in=_report_effect(bt, se_run, row["scale"]),
               on_diet=_report_effect(bt + btp, se_on, row["scale"]),
               intervention=dict(p=float(m.pvalues["tpos"]),
                                 **_report_effect(btp, m.bse["tpos"], row["scale"])))
    return out


def sign_test(long, meta, outcome, ids=None, ref="V1", alt="V3"):
    """Exact sign test on the direction of the within-patient ref->alt change.
    Ties (no change) are excluded from the test, as the sign test requires."""
    d, row = _prep(long, meta, outcome, ids)
    w = d[d.visit.isin([ref, alt])].pivot_table(index="patient_id", columns="visit",
                                                 values="value", aggfunc="first").dropna(subset=[ref, alt])
    diff = w[alt] - w[ref]
    improved = int((diff < 0).sum()); worsened = int((diff > 0).sum()); unchanged = int((diff == 0).sum())
    nnz = improved + worsened
    p = float(stats.binomtest(worsened, nnz, 0.5).pvalue) if nnz else np.nan
    return dict(outcome=outcome, model="sign_test", n_pairs=int(len(w)),
                improved=improved, worsened=worsened, unchanged=unchanged,
                median_ref=float(w[ref].median()), median_alt=float(w[alt].median()), p=p)


def bh_within_family(pvalues):
    """Benjamini-Hochberg FDR across a list of p-values (one family)."""
    q = multipletests(pvalues, method="fdr_bh")[1]
    return [float(x) for x in q]
