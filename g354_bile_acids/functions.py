#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Shared helpers for the serum bile acids domain g354 analysis.

Tidy input contract (see each script docstring and the README):
  patients.csv : patient_id, completer (0/1), adherence_group
                 in {on_diet_adherent, non_adherent, unclassified}
  long.csv     : patient_id, visit (V0-V3), outcome, value (native units), time_years
  meta.csv     : outcome, family, scale (native/log), type (continuous/ordinal),
                 lloq, uloq, tested (1/0)   [lloq/uloq are the bile-acid domain columns]

Censoring is derived from the native value and the quantification limits in meta:
  value < lloq            -> left-censored  (true value in [0, lloq))
  uloq set and value>=uloq-> right-censored (true value >= uloq)
  otherwise               -> observed
A below-limit sample is recorded in long.csv as value 0 (native lab export); a sample
that was not taken has no row. Only measured rows are present.

Procedure visits are V1 and V3; routine visits are V0 and V2.
"""

__author__ = "Monika Cahova"
__email__ = "moca@ikem.cz"
__date__ = "2026-12-15"
__license__ = "MIT"


import csv
import math
import numpy as np
from scipy import stats
from scipy.optimize import minimize

VISITS = ("V0", "V1", "V2", "V3")
PROCEDURE_VISITS = ("V1", "V3")


# ---------------------------------------------------------------- loading
def load_patients(path):
    out = {}
    for r in csv.DictReader(open(path)):
        out[int(r["patient_id"])] = dict(
            completer=int(r["completer"]), adherence_group=r["adherence_group"].strip())
    return out


def load_meta(path):
    out = {}
    for r in csv.DictReader(open(path)):
        def num(x):
            return None if x is None or x == "" else float(x)
        out[r["outcome"]] = dict(
            family=r["family"], scale=r["scale"], type=r["type"],
            lloq=num(r.get("lloq")), uloq=num(r.get("uloq")),
            tested=int(r.get("tested", "1")))
    return out


def load_long(path):
    """Return records[(outcome, patient_id, visit)] = dict(value, time_years)."""
    rec = {}
    for r in csv.DictReader(open(path)):
        if r["value"] == "" or r["value"] is None:
            continue  # missing, not filled
        rec[(r["outcome"], int(r["patient_id"]), r["visit"])] = dict(
            value=float(r["value"]), time_years=float(r["time_years"]))
    return rec


# ---------------------------------------------------------------- censoring
def censor_of(value, lloq, uloq):
    if value is None:
        return None
    if value < lloq:
        return "left"
    if uloq is not None and value >= uloq:
        return "right"
    return "none"


def bounds(value, cen, lloq, uloq):
    if cen == "none":
        return (value, value)
    if cen == "left":
        return (0.0, lloq)
    return (uloq, math.inf)  # right


def at_limit(value, cen, lloq, uloq):
    return {"none": value, "left": lloq, "right": uloq}[cen]


# ---------------------------------------------------------------- analysis sets
def analysis_sets(patients, rec, outcomes):
    """Patient sets and the baseline visit per patient, for the bile-acid design.

    Strict V1 to V3 contrast: baseline is always V1. V0 is never used as a
    substitute baseline; patients without V1 are excluded.

    primary      : patients with both V1 and V3
    adherent     : primary and adherence_group == on_diet_adherent
    nonadherent  : primary and adherence_group == non_adherent
    (The former 'sensitivity' set, strict V1 to V3, is now identical to
    'primary' and has been removed.)
    """
    vis = {}
    for (o, p, v) in rec:
        if o in outcomes:
            vis.setdefault(p, set()).add(v)
    primary = sorted(p for p, s in vis.items() if "V1" in s and "V3" in s)
    base = {p: "V1" for p in primary}
    grp = lambda p: patients.get(p, {}).get("adherence_group")
    sets = {
        "primary":     (primary, base),
        "adherent":    ([p for p in primary if grp(p) == "on_diet_adherent"], base),
        "nonadherent": ([p for p in primary if grp(p) == "non_adherent"], base),
    }
    return sets


# ---------------------------------------------------------------- tests
def sign_test(up, dn):
    n = up + dn
    if n == 0:
        return float("nan")
    return stats.binomtest(up, n, 0.5, alternative="two-sided").pvalue


def _censored_normal_mle(obs, left, right):
    xo = np.asarray(obs, float)
    if len(xo) < 3:
        return None

    def nll(pr):
        mu, ls = pr
        sig = np.exp(ls)
        ll = np.sum(stats.norm.logpdf(xo, mu, sig))
        if left:
            ll += np.sum(stats.norm.logcdf(np.asarray(left, float), mu, sig))
        if right:
            ll += np.sum(stats.norm.logsf(np.asarray(right, float), mu, sig))
        return -ll

    r = minimize(nll, [xo.mean(), math.log(max(xo.std(ddof=1), 1e-3))],
                 method="Nelder-Mead", options=dict(xatol=1e-6, fatol=1e-6, maxiter=5000))
    return (r.x[0], float(np.exp(r.x[1]))) if r.success else None


def _fit_visit(acid, visit, pats, rec, lloq, uloq):
    o, l, ri = [], [], []
    for p in pats:
        d = rec.get((acid, p, visit))
        if d is None:
            continue
        cen = censor_of(d["value"], lloq, uloq)
        if cen == "none":
            o.append(math.log(d["value"]))
        elif cen == "left":
            l.append(math.log(lloq))
        else:
            ri.append(math.log(uloq))
    return _censored_normal_mle(o, l, ri)


def _trunc_draw(mu, sig, rng, lo=None, hi=None):
    a = (math.log(lo) - mu) / sig if lo else -np.inf
    b = (math.log(hi) - mu) / sig if hi else np.inf
    return float(np.exp(stats.truncnorm.rvs(a, b, loc=mu, scale=sig, random_state=rng)))


def doubly_censored_mi(acid, pats, basemap, rec, lloq, uloq, M, rng):
    """Doubly censored multiple imputation, Rubin pooling, on the natural log scale.
    Returns geometric percent change with 95% CI and a p-value, or None."""
    pv0 = [p for p in pats if basemap[p] == "V0"]
    pv1 = [p for p in pats if basemap[p] == "V1"]
    f0 = _fit_visit(acid, "V0", pv0, rec, lloq, uloq) if pv0 else None
    f1 = _fit_visit(acid, "V1", pv1, rec, lloq, uloq) if pv1 else None
    f3 = _fit_visit(acid, "V3", pats, rec, lloq, uloq)
    if f3 is None or (pv0 and f0 is None) or (pv1 and f1 is None):
        return None
    mu3, s3 = f3
    qs, us = [], []
    for _ in range(M):
        d = []
        for p in pats:
            vb = basemap[p]
            mub, sb = (f1 if vb == "V1" else f0)
            db = rec[(acid, p, vb)]["value"]
            d3 = rec[(acid, p, "V3")]["value"]

            def draw(value, mu, sig):
                cen = censor_of(value, lloq, uloq)
                if cen == "none":
                    return math.log(value)
                if cen == "left":
                    return math.log(_trunc_draw(mu, sig, rng, hi=lloq))
                return math.log(_trunc_draw(mu, sig, rng, lo=uloq))

            d.append(draw(d3, mu3, s3) - draw(db, mub, sb))
        d = np.asarray(d)
        qs.append(d.mean())
        us.append(d.var(ddof=1) / len(d))
    qs = np.asarray(qs)
    us = np.asarray(us)
    qbar, ubar, B = qs.mean(), us.mean(), qs.var(ddof=1)
    T = ubar + (1 + 1 / M) * B
    se = math.sqrt(T)
    lam = (1 + 1 / M) * B / T
    df = (M - 1) / max(lam ** 2, 1e-12)
    p = 2 * stats.t.sf(abs(qbar / se), df)
    lo = qbar - stats.t.ppf(0.975, df) * se
    hi = qbar + stats.t.ppf(0.975, df) * se
    pct = lambda x: (math.exp(x) - 1) * 100
    return dict(pct=pct(qbar), lo=pct(lo), hi=pct(hi), p=float(p))


def benjamini_hochberg(pmap):
    items = [(k, v) for k, v in pmap.items() if v == v]
    m = len(items)
    q = {}
    prev = 1.0
    for i, (k, p) in enumerate(reversed(sorted(items, key=lambda kv: kv[1]))):
        val = min(prev, p * m / (m - i))
        prev = val
        q[k] = val
    return q


def run_tiered(acids, pats, basemap, rec, meta, M=100, seed=20261113):
    """Tiered censored analysis per acid for one patient set.
    Tier 1 (primary): exact sign test on direction, using censoring bounds.
    Tier 2 (confirmatory): doubly censored multiple imputation, Rubin pooling.
    Tier 3 (conservative): values held at their limits, same sign test.
    Benjamini-Hochberg is applied to the primary sign-test p-values across acids.
    """
    rng = np.random.default_rng(seed)
    res = {}
    p_sign = {}
    for a in acids:
        lloq, uloq = meta[a]["lloq"], meta[a]["uloq"]
        sb, sc = [], []
        nobs_b = nobs3 = 0
        for p in pats:
            db = rec[(a, p, basemap[p])]["value"]
            d3 = rec[(a, p, "V3")]["value"]
            cb = censor_of(db, lloq, uloq)
            c3 = censor_of(d3, lloq, uloq)
            nobs_b += cb == "none"
            nobs3 += c3 == "none"
            lo1, hi1 = bounds(db, cb, lloq, uloq)
            lo3, hi3 = bounds(d3, c3, lloq, uloq)
            sb.append(1 if lo3 > hi1 else (-1 if hi3 < lo1 else 0))
            sc.append(np.sign(at_limit(d3, c3, lloq, uloq) - at_limit(db, cb, lloq, uloq)))
        up = sum(x > 0 for x in sb)
        dn = sum(x < 0 for x in sb)
        upc = sum(x > 0 for x in sc)
        dnc = sum(x < 0 for x in sc)
        res[a] = dict(n=len(pats), nobs_b=nobs_b, nobs3=nobs3, up=up, dn=dn,
                      tie=len(pats) - up - dn, p_sign=sign_test(up, dn),
                      p_cons=sign_test(upc, dnc),
                      mi=doubly_censored_mi(a, pats, basemap, rec, lloq, uloq, M, rng))
        p_sign[a] = res[a]["p_sign"]
    for a, q in benjamini_hochberg(p_sign).items():
        res[a]["q_sign"] = q
    return res
