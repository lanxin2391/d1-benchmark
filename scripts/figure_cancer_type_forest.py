"""B8 -- per-cancer-type forest plot of the exploratory arbitration margin.

This is a NEW figure for the final report's biological-landing chapter.
It deliberately does NOT modify scripts/figure1.py, figure1_pilot_overview.png
or results/tables/figure1_data.tsv.

Data: results/tables/gr9_cancer_type_summary.tsv (26 named cancer types).
IMPORTANT (docs/gr9_cancer_type_arbitration.md, amendment 4): this is an
EXPLORATORY stratification on the NCG-known arbitration set, NOT the
24-arm pre-registered primary endpoint split by cancer type.  The whiskers
are the arm-level min--max range, NOT a 95% CI.  Several single arms are
negative, so the honest reading is "the advantage is not cancer-type
specific", not "every cancer type is strong".
"""
from __future__ import annotations

import pathlib

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = pathlib.Path(__file__).resolve().parents[1]
STYLE = pathlib.Path(
    r"C:\Users\PC\AppData\Roaming\com.ai4s.workbench\runtime\xdg-config"
    r"\opencode\skills\publication-figures\openscience.mplstyle")
plt.style.use(str(STYLE) if STYLE.exists() else "default")
T = ROOT / "results" / "tables"
OUT = ROOT / "figures" / "cancer_type_forest.png"
INK, MUTED = "#2a2723", "#8c877d"
BLUE, GREY, RED = "#2a78d6", "#9aa0a6", "#e34948"
plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["Times New Roman", "DejaVu Serif"],
    "font.size": 12, "axes.titlesize": 14, "axes.labelsize": 12,
    "xtick.labelsize": 10, "ytick.labelsize": 9.5,
})


def main() -> int:
    d = pd.read_csv(T / "gr9_cancer_type_summary.tsv", sep="\t")
    d = d.sort_values("median_delta_auroc", ascending=True).reset_index(drop=True)
    n = len(d)
    med = d.median_delta_auroc.to_numpy()
    lo = d.min_delta_auroc.to_numpy()
    hi = d.max_delta_auroc.to_numpy()
    frac = (d.n_positive / d.n_arms).to_numpy()  # colour = arm-level win rate

    fig, ax = plt.subplots(figsize=(9.6, 10.2))
    fig.subplots_adjust(left=0.34, right=0.965, top=0.90, bottom=0.17)
    y = np.arange(n)
    # whisker: min--max (an arm range, not a confidence interval)
    ax.hlines(y, lo, hi, color=GREY, linewidth=1.3, zorder=2)
    ax.plot(lo, y, "|", color=GREY, markersize=7, markeredgewidth=1.2)
    ax.plot(hi, y, "|", color=GREY, markersize=7, markeredgewidth=1.2)
    # colour encodes how many of the arms were positive, NOT significance
    sc = ax.scatter(med, y, c=frac, cmap="Blues", vmin=0.4, vmax=1.0,
                    s=52, edgecolors=INK, linewidths=0.6, zorder=3)
    ax.axvline(0, color=RED, linewidth=1.2, linestyle="--", zorder=1)
    # label each median
    for yy, m in zip(y, med):
        ax.text(m + 0.006, yy, f"{m:+.3f}", va="center", ha="left",
                fontsize=8.4, color=INK)
    ax.set_yticks(y)
    ax.set_yticklabels([s.replace("_", " ") for s in d.cancer_type])
    ax.set_xlabel(r"median $\Delta$AUROC (RWR $-$ degree)")
    ax.set_xlim(-0.275, 0.275)
    ax.set_ylim(-0.8, n - 0.2)
    ax.set_title("The advantage is not confined to one cancer type, but "
                 "several single arms are negative", loc="left", fontsize=13)
    ax.grid(axis="x", linestyle=":", linewidth=0.5, color=GREY, alpha=0.6)
    cb = fig.colorbar(sc, ax=ax, fraction=0.028, pad=0.02, shrink=0.32)
    cb.set_label("fraction of arms with a positive margin", fontsize=9)
    cb.ax.tick_params(labelsize=8)
    fig.text(0.012, 0.012,
             "Exploratory stratification on the NCG-known arbitration set "
             "(amendment 4); NOT the 24-arm pre-registered primary endpoint. "
             "Whiskers = arm-level min--max range, NOT a 95% CI. "
             "26/26 medians are positive, but min < 0 in most types "
             "(PDAC -0.258, AML -0.175) -- read as 'not cancer-type specific', "
             "not 'every cancer type is strong'. "
             "Source: results/tables/gr9_cancer_type_summary.tsv.",
             fontsize=8.6, color=MUTED, ha="left", va="bottom")
    OUT.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT, dpi=200, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"saved {OUT}")
    print(f"  rows={n}, median-of-medians={np.median(med):+.4f}, "
          f"min={lo.min():+.5f}, max={hi.max():+.5f}, "
          f"types with min<0={int((lo < 0).sum())}/{n}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
