#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Main figure for the ALP primary outcome (G354), per the figure rules:
three panels at 180 mm full width, panel letters Arial bold 14 pt, other
lettering 8 pt, no frame, export PNG (300 dpi) + PDF + SVG with editable text.

  Panel A  waterfall of per-patient ALP change V1 to V3 (completers), responder
           threshold -25%, non-adherent patients marked with an asterisk
  Panel B  forest of Model A estimates (FAS, completers, on-diet adherent,
           non-adherent) plus the routine-visit V0 to V2 sensitivity
  Panel C  Model B run-in slope and on-diet slope (relative change per year)

Inputs (in --indir): patients.csv, clinical_long.csv  (see 00_build_indir.py)
Shared model code is imported from functions.py (Model A).

Usage:
  python 02_figures.py --indir indir --outdir figures --outcome ALP
"""

__author__ = "Monika Cahova"
__email__ = "moca@ikem.cz"
__date__ = "2026-12-15"
__license__ = "MIT"


import argparse, os
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import matplotlib.font_manager as fm
import functions as fn

BLUE, RED, GREY = "#2B5C8A", "#C0392B", "#888888"
PROC = {"V1", "V3"}
RESP_DROP = 0.25

def _use_arial():
    for p in ["/usr/share/fonts/truetype/liberation/LiberationSans-Regular.ttf",
              "/usr/share/fonts/truetype/liberation/LiberationSans-Bold.ttf"]:
        if os.path.exists(p):
            fm.fontManager.addfont(p)
    plt.rcParams.update({
        "font.family": "Liberation Sans", "font.size": 8,
        "axes.titlesize": 14, "axes.titleweight": "bold", "axes.labelsize": 8,
        "xtick.labelsize": 8, "ytick.labelsize": 8, "axes.linewidth": 0.8,
        "svg.fonttype": "none", "pdf.fonttype": 42,
    })

def model_A_pct(clin, outcome, ids, from_="V1", to="V3"):
    df = clin[(clin.outcome == outcome) & (clin.patient_id.isin(ids))]
    r = fn.model_A(df, from_=from_, to=to, log_scale=True).iloc[0]
    return r["estimate"] * 100, r["ci_low"] * 100, r["ci_high"] * 100, int(r["n_patients"])

def model_B_slopes(clin, outcome, ids):
    """Run-in and on-diet slopes (percent per year) from the segmented model."""
    d = clin[(clin.outcome == outcome) & (clin.patient_id.isin(ids))].copy()
    d["t"] = pd.to_numeric(d["time_years"], errors="coerce")
    d["y"] = np.log(d["value"]); d = d.dropna(subset=["y", "t"])
    d["t_post"] = d["t"].clip(lower=0); d["vtype"] = d["visit"].isin(PROC).astype(float)
    m = smf.mixedlm("y ~ t + t_post + vtype", d, groups=d["patient_id"]).fit(reml=True, method="lbfgs")
    cov = m.cov_params()
    def pct(b, se): return (np.exp(b)-1)*100, (np.exp(b-1.96*se)-1)*100, (np.exp(b+1.96*se)-1)*100
    runin = pct(m.params["t"], np.sqrt(cov.loc["t","t"]))
    on = m.params["t"] + m.params["t_post"]
    se_on = np.sqrt(cov.loc["t","t"] + cov.loc["t_post","t_post"] + 2*cov.loc["t","t_post"])
    return runin, pct(on, se_on)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--indir", default="indir")
    ap.add_argument("--outdir", default="figures")
    ap.add_argument("--outcome", default="ALP")
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)
    oc = args.outcome
    patients = pd.read_csv(os.path.join(args.indir, "patients.csv"))
    clin = pd.read_csv(os.path.join(args.indir, "clinical_long.csv"))

    comp = fn.patient_ids_for_set(patients, "completers")
    fas = fn.patient_ids_for_set(patients, "fas")
    nonadh = set(patients.loc[patients.adherence_group == "non_adherent", "patient_id"])

    # waterfall data (completers, paired V1/V3)
    w = clin[(clin.outcome == oc) & (clin.patient_id.isin(comp))].pivot_table(
        index="patient_id", columns="visit", values="value", aggfunc="first")
    w = w.dropna(subset=["V1", "V3"]).copy()
    w["pct"] = (w["V3"] / w["V1"] - 1) * 100
    w["na"] = w.index.isin(nonadh)
    w = w.sort_values("pct", ascending=False).reset_index()
    nR = int((w["pct"] <= -RESP_DROP*100).sum())

    # forest estimates
    est = [("Model A\n(FAS, n=%d)",       model_A_pct(clin, oc, fas), BLUE),
           ("Model A\n(Completers, n=%d)", model_A_pct(clin, oc, comp), BLUE),
           ("Model A\n(On-diet adherent, n=%d)",
            model_A_pct(clin, oc, fn.patient_ids_for_set(patients, "on_diet_adherent")), BLUE),
           ("Model A\n(Non-adherent, n=%d)",
            model_A_pct(clin, oc, fn.patient_ids_for_set(patients, "non_adherent")), BLUE),
           ("V0 to V2\n(FAS, n=%d)", model_A_pct(clin, oc, fas, from_="V0", to="V2"), GREY)]
    runin, ondiet = model_B_slopes(clin, oc, fas)

    _use_arial()
    fig = plt.figure(figsize=(7.09, 5.4))  # 180 mm full width
    gs = gridspec.GridSpec(2, 2, height_ratios=[1, 1.05], width_ratios=[2.25, 1],
                           hspace=0.45, wspace=0.1, figure=fig)
    axW = fig.add_subplot(gs[0, :]); axF = fig.add_subplot(gs[1, 0]); axC = fig.add_subplot(gs[1, 1])

    # A waterfall
    axW.bar(range(len(w)), w["pct"], width=0.82,
            color=[RED if p <= -RESP_DROP*100 else BLUE for p in w["pct"]])
    axW.axhline(0, color="k", lw=0.9); axW.axhline(-25, color=RED, lw=1.2, ls="--")
    axW.text(0.3, -25, "Responder threshold (-25%)", color=RED, va="bottom", ha="left", fontsize=8)
    for i, r in w.iterrows():
        if r["na"]:
            off = 2.5 if r["pct"] >= 0 else -2.5
            axW.text(i, r["pct"]+off, "*", ha="center",
                     va="bottom" if r["pct"] >= 0 else "top", fontsize=12, fontweight="bold")
    axW.set_ylabel(f"{oc} change V1 to V3 (%)"); axW.set_xticks([])
    axW.set_xlim(-0.6, len(w)-0.4); axW.set_ylim(w["pct"].min()-10, w["pct"].max()+12)
    axW.set_title("A", loc="left")
    axW.text(0.99, 0.95, "* Non-adherent", transform=axW.transAxes, ha="right", va="top", fontsize=8)
    axW.set_xlabel(f"Patients (completers, n={len(w)}), sorted by change")
    axW.spines[["top", "right"]].set_visible(False)

    # B forest
    y = np.arange(len(est))[::-1]
    axF.axvline(0, color="k", lw=0.9)
    for yi, (lab, (p, lo, hi, n), col) in zip(y, est):
        axF.plot([lo, hi], [yi, yi], color=col, lw=1.6); axF.plot(p, yi, "o", color=col, ms=6)
    axF.set_yticks(y)
    axF.set_yticklabels([lab % n for (lab, (p, lo, hi, n), col) in est])
    axF.axhline(0.5, color="#DDD", lw=0.8)
    axF.set_xlabel(f"{oc} change (%)"); axF.set_ylim(-0.6, len(est)-0.4)
    axF.spines[["top", "right"]].set_visible(False)
    axF.set_title("B", loc="left")

    # C Model B slopes
    for x, (p, lo, hi), col in [(0, runin, GREY), (1, ondiet, BLUE)]:
        axC.errorbar(x, p, yerr=[[p-lo], [hi-p]], fmt="o", color=col, ms=8, capsize=5, lw=1.6)
    axC.axhline(0, color="k", lw=0.9, ls="--")
    axC.set_xticks([0, 1]); axC.set_xticklabels(["Run-in", "On-diet"]); axC.set_xlim(-0.6, 1.6)
    axC.set_ylabel("Relative change per year (%)")
    axC.set_title("C", loc="left")
    axC.spines[["top", "right"]].set_visible(False)

    stem = os.path.join(args.outdir, f"fig_{oc}_main")
    fig.savefig(stem+".png", dpi=300, bbox_inches="tight")
    fig.savefig(stem+".pdf", bbox_inches="tight")
    fig.savefig(stem+".svg", bbox_inches="tight")
    print(f"wrote {stem}.png/.pdf/.svg  (responders {nR}/{len(w)})")

if __name__ == "__main__":
    main()
