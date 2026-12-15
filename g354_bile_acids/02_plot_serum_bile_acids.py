"""
Forest figure of serum bile acid change (Figure S1), from the result tables that
01_serum_bile_acids.py writes to outdir/. 

Shows two analyses (doubly censored imputation, geometric percent change, 95% CI):
primary (strict V1 to V3, the former sensitivity analysis) and on-diet adherent (within
the primary set, also V1 to V3). An acid is shown only where the imputation is reliable
(at least 8 quantified values at both V1 and V3). The non-adherent set is not plotted
(too small to estimate).

Run:  python 02_plot_serum_bile_acids.py            # reads ./outdir and ./indir, writes ./figures
"""

__author__ = "Monika Cahova"
__email__ = "moca@ikem.cz"
__date__ = "2026-12-15"
__license__ = "MIT"

import csv
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.transforms as mtrans
from matplotlib.lines import Line2D

plt.rcParams.update({"font.family": "sans-serif",
                     "font.sans-serif": ["Liberation Sans", "Arial", "DejaVu Sans"],
                     "font.size": 8, "pdf.fonttype": 42, "ps.fonttype": 42,
                     "svg.fonttype": "none"})

# analyses -> (result file, colour, marker, legend label, vertical offset)
SERIES = [("ba_primary.csv",  "#0072B2", "o", "Primary, V1 to V3", +0.15),
          ("ba_adherent.csv", "#009E73", "^", "On-diet adherent",  -0.15)]


def conj_class(acid):
    if acid.startswith("g"):
        return "Glyco"
    if acid.startswith("t"):
        return "Tauro"
    return "Unconjugated"


def read_results(path):
    out = {}
    for r in csv.DictReader(open(path)):
        def num(x):
            return None if x in (None, "") else float(x)
        out[r["outcome"]] = dict(
            nb=int(r["baseline_quantified"]), n3=int(r["v3_quantified"]),
            pct=num(r["imputation_pct"]), lo=num(r["imputation_lo"]),
            hi=num(r["imputation_hi"]))
    return out


def reliable(row):
    return row["pct"] is not None and min(row["nb"], row["n3"]) >= 8


def main(outdir="outdir", indir="indir", figdir="figures"):
    res = {f: read_results(os.path.join(outdir, f)) for f, *_ in SERIES}
    # tested-acid order from meta, kept in file order
    order = [r["outcome"] for r in csv.DictReader(open(os.path.join(indir, "meta.csv")))
             if r["family"] == "bile_acids" and r["tested"] == "1"]
    primary = res["ba_primary.csv"]
    shown = [a for a in order if a in primary and reliable(primary[a])]

    groups = []
    for g in ["Unconjugated", "Glyco", "Tauro"]:
        acids = [a for a in shown if conj_class(a) == g]
        if acids:
            groups.append((g, acids))

    # y positions, blocks separated by a gap
    rows, spans, y = [], [], 0.0
    for gname, acids in groups:
        start = y
        for a in acids:
            rows.append((y, a)); y += 1.0
        spans.append((gname, start, y - 1.0)); y += 0.8
    ymax = y
    ypos = {a: yy for yy, a in rows}

    xmax = 140
    fig, ax = plt.subplots(figsize=(7.087, 6.4))  # 180 mm full width
    for fname, col, mk, _, dy in SERIES:
        R = res[fname]
        for _, a in rows:
            row = R.get(a)
            if row is None or not reliable(row):
                continue
            Y = ymax - ypos[a] + dy
            hic = min(row["hi"], xmax)
            ax.plot([row["lo"], hic], [Y, Y], color=col, lw=1.3, solid_capstyle="round", zorder=2)
            if row["hi"] > xmax:
                ax.plot(xmax, Y, marker=">", color=col, ms=4.5, zorder=3)
                ax.text(xmax - 3, Y + 0.02, f"+{row['hi']:.0f}", fontsize=6,
                        ha="right", va="bottom", color=col)
            ax.plot(row["pct"], Y, marker=mk, color=col, ms=5, zorder=4,
                    markeredgecolor="white", markeredgewidth=0.4)

    ax.axvline(0, color="#444444", lw=0.8, ls=(0, (4, 3)), zorder=1)
    ax.set_yticks([ymax - ypos[a] for _, a in rows])
    ax.set_yticklabels([a for _, a in rows], fontsize=8)
    tr = mtrans.blended_transform_factory(ax.transAxes, ax.transData)
    for gname, s, e in spans:
        ax.text(-0.135, ymax - (s + e) / 2.0, gname, fontsize=8, rotation=90,
                va="center", ha="center", color="#333333", transform=tr)
        ax.plot([-0.108, -0.108], [ymax - s + 0.3, ymax - e - 0.3], color="#BBBBBB",
                lw=0.8, transform=tr, clip_on=False)
    ax.set_xlim(-100, xmax)
    ax.set_ylim(-0.8, ymax + 0.6)
    ax.set_xlabel("Change (%)", fontsize=8)
    ax.spines[["top", "right"]].set_visible(False)
    ax.text(-0.13, 1.02, "A", transform=ax.transAxes, fontsize=14, fontweight="bold",
            va="bottom", ha="left")
    ax.legend(handles=[Line2D([0], [0], color=c, marker=m, lw=1.3, markeredgecolor="white",
                              markeredgewidth=0.4, label=l) for _, c, m, l, _ in SERIES],
              fontsize=7.5, loc="lower right", frameon=False)
    plt.tight_layout()

    os.makedirs(figdir, exist_ok=True)
    for ext in ("pdf", "png", "svg"):
        fig.savefig(os.path.join(figdir, f"fig_serum_bile_acids.{ext}"), dpi=300,
                    bbox_inches="tight")
    print(f"figure: {len(shown)} acids shown -> {figdir}/fig_serum_bile_acids.(pdf|png|svg)")


if __name__ == "__main__":
    main(*(sys.argv[1:] if len(sys.argv) > 1 else ()))
