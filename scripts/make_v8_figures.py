"""Generate the v8 manuscript figures from the v7 result tables.

Saved to figures/v8/:
  fig1_main_endpoints.png : (A) primary dAUROC point estimates,
                            (B) nested supervised gain point estimates,
                            (C) same-budget candidate recovery at K = 100.
  fig2_intervals.png : split-repeat 95% intervals, shown on an estimate-centred
                       scale so that interval widths are visible.
  fig3_nulls_and_perturbation.png : (A) rewiring standardized distance z,
                            (B) matched node-perturbation change in margin.
  fig4_pathway_landing.png : pathway landing under the corrected rules.
"""
from __future__ import annotations

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
TABLES = ROOT / "results/tables"
OUT = ROOT / "figures/v8"
OUT.mkdir(parents=True, exist_ok=True)

LABEL_ORDER = ["intogen2024", "ot_all", "ot_nolit", "intogen_temporal_new"]
LABEL_NAME = {
    "intogen2024": "IntOGen 2024",
    "ot_all": "Open Targets (all)",
    "ot_nolit": "Open Targets (no lit.)",
    "intogen_temporal_new": "New drivers 2020-24",
}
LABEL_COLOR = {
    "intogen2024": "#1b6ca8",
    "ot_all": "#d1495b",
    "ot_nolit": "#edae49",
    "intogen_temporal_new": "#6a4c93",
}
NET_NAME = {
    "funmap": "FunMap",
    "intact": "IntAct",
    "reactome": "Reactome",
    "rna_coexp": "RNA co-exp.",
    "string_full700": "STRING full 700",
    "string_phys700": "STRING phys. 700",
}

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.grid": True,
    "axes.axisbelow": True,
    "grid.color": "#e8e8e8",
    "grid.linewidth": 0.6,
    "figure.dpi": 160,
    "savefig.dpi": 220,
    "legend.frameon": False,
})


def order_by_label(df, value_col, ascending=False):
    parts = []
    for lab in LABEL_ORDER:
        s = df[df.label == lab].sort_values(value_col, ascending=ascending)
        parts.append(s)
    return pd.concat(parts, ignore_index=True)


def arm_labels(d):
    return [f"{NET_NAME[n]} | {LABEL_NAME[l]}" for n, l in zip(d.network, d.label)]


def label_legend(fig, y=0.995):
    handles = [plt.Line2D([], [], marker="o", ls="", color=LABEL_COLOR[l],
                          label=LABEL_NAME[l], markersize=6) for l in LABEL_ORDER]
    fig.legend(handles=handles, fontsize=8, loc="upper center",
               bbox_to_anchor=(0.5, y), ncol=4, handletextpad=0.4, columnspacing=1.2)


def panel_points(ax, d, value, title, xlabel):
    y = np.arange(len(d))[::-1]
    for i, (_, r) in enumerate(d.iterrows()):
        ax.scatter(r[value], y[i], s=28, color=LABEL_COLOR[r.label],
                   zorder=3, edgecolor="white", linewidth=0.5)
    ax.axvline(0, color="#555555", lw=0.9, ls="--")
    ax.set_yticks(y)
    ax.set_yticklabels(arm_labels(d), fontsize=7.2)
    ax.set_title(title, loc="left", fontsize=10, fontweight="bold", pad=7)
    ax.set_xlabel(xlabel, fontsize=8.5)
    ax.tick_params(axis="x", labelsize=8)
    ax.grid(axis="y", visible=False)


def panel_interval(ax, d, value, lo, hi, title, xlabel):
    """Estimate-centred split-repeat interval: each row is shifted by its point estimate."""
    y = np.arange(len(d))[::-1]
    for i, (_, r) in enumerate(d.iterrows()):
        a = r[lo] - r[value]
        b = r[hi] - r[value]
        col = LABEL_COLOR[r.label]
        ax.plot([a, b], [y[i], y[i]], color=col, lw=1.8, zorder=2, solid_capstyle="butt")
        ax.plot([a, a], [y[i] - 0.22, y[i] + 0.22], color=col, lw=1.4, zorder=3)
        ax.plot([b, b], [y[i] - 0.22, y[i] + 0.22], color=col, lw=1.4, zorder=3)
        ax.plot([0], [y[i]], marker="|", color="#333333", ms=3.0, zorder=4)
    ax.axvline(0, color="#555555", lw=0.9, ls="--")
    mx = max(abs(d[lo] - d[value]).max(), abs(d[hi] - d[value]).max())
    ax.set_xlim(-mx * 1.18, mx * 1.18)
    ax.set_yticks(y)
    ax.set_yticklabels(arm_labels(d), fontsize=7.2)
    ax.set_title(title, loc="left", fontsize=10, fontweight="bold", pad=7)
    ax.set_xlabel(xlabel, fontsize=8.5)
    ax.tick_params(axis="x", labelsize=8)
    ax.grid(axis="y", visible=False)


def load():
    d = pd.read_csv(TABLES / "stats_ci_all_units_v40.tsv", sep="\t")
    d = d[np.isclose(d.alpha, 0.5)].copy()
    d = order_by_label(d, "mean")
    s = pd.read_csv(TABLES / "v4_supervised_gain_arms.tsv", sep="\t")
    s = order_by_label(s, "mean_delta_auc")
    c = pd.read_csv(TABLES / "v4_candidate_gain_arms.tsv", sep="\t")
    c = c[c.k == 100].copy()
    c = order_by_label(c, "mean_delta_pos")
    return d, s, c


def fig1():
    d, s, c = load()
    fig, axes = plt.subplots(3, 1, figsize=(7.6, 13.2),
                             gridspec_kw={"height_ratios": [1.15, 1.15, 1.05]})
    panel_points(axes[0], d, "mean",
                 "A  RWR minus degree on 24 arms (point estimates)",
                 "delta AUROC (intervals in Fig. 2)")
    panel_points(axes[1], s, "mean_delta_auc",
                 "B  Nested supervised gain: adding RWR to degree and visibility",
                 "delta AUROC on outer test (intervals in Fig. 2)")
    panel_points(axes[2], c, "mean_delta_pos",
                 "C  Same-budget candidates at K = 100: positives recovered vs degree",
                 "delta label-positive candidates per fold (intervals in Fig. 2)")
    label_legend(fig)
    fig.tight_layout(rect=(0, 0, 1, 0.976), pad=1.2)
    fig.savefig(OUT / "fig1_main_endpoints.png", bbox_inches="tight", pad_inches=0.18)
    plt.close(fig)


def fig2():
    d, s, c = load()
    fig, axes = plt.subplots(3, 1, figsize=(7.6, 13.2),
                             gridspec_kw={"height_ratios": [1.15, 1.15, 1.05]})
    panel_interval(axes[0], d, "mean", "ci_repeat_pct_lo", "ci_repeat_pct_hi",
                   "A  Primary delta AUROC: split-repeat percentile 95% intervals",
                   "centred on estimate (0 = estimate, not zero effect)")
    panel_interval(axes[1], s, "mean_delta_auc", "ci95_low", "ci95_high",
                   "B  Nested supervised gain: 95% t intervals over 40 repeat means",
                   "centred on estimate (0 = estimate, not zero effect)")
    panel_interval(axes[2], c, "mean_delta_pos", "ci95_low", "ci95_high",
                   "C  Same-budget candidate recovery at K = 100: 95% t intervals",
                   "centred on estimate (0 = estimate, not zero effect)")
    label_legend(fig)
    fig.tight_layout(rect=(0, 0, 1, 0.976), pad=1.2)
    fig.savefig(OUT / "fig2_intervals.png", bbox_inches="tight", pad_inches=0.18)
    plt.close(fig)


def fig3():
    r = pd.read_csv(TABLES / "v4_rewiring_empirical.tsv", sep="\t").sort_values("effect_z")
    fig, axes = plt.subplots(2, 1, figsize=(7.6, 10.0),
                             gridspec_kw={"height_ratios": [1.25, 1.0]})
    ax = axes[0]
    y = np.arange(len(r))
    colors = ["#1b6ca8" if q < 0.05 else "#c9c9c9" for q in r.q]
    ax.barh(y, r.effect_z, color=colors, height=0.7)
    ax.set_ylim(-0.55, len(r) + 0.55)
    ax.axvline(0, color="#444444", lw=0.8)
    ax.axvline(5, color="#d1495b", lw=0.9, ls=":")
    ax.text(5.3, len(r) - 0.15, "z = 5", color="#d1495b", fontsize=7.5, va="bottom")
    ax.set_yticks(y)
    ax.set_yticklabels(arm_labels(r), fontsize=7.2)
    ax.set_xlabel("standardized distance z = (T_obs - mean T_null) / SD(T_null)", fontsize=8.5)
    ax.set_title("A  Finite-swap degree-preserving rewiring (2× edges; B = 98–100)",
                 loc="left", fontsize=10, fontweight="bold", pad=8)
    ax.grid(axis="y", visible=False)
    handles = [plt.Rectangle((0, 0), 1, 1, color="#1b6ca8", label="BH q < 0.05 (22/24)"),
               plt.Rectangle((0, 0), 1, 1, color="#c9c9c9", label="not significant (2/24)")]
    ax.legend(handles=handles, fontsize=7.5, loc="lower right", bbox_to_anchor=(1.0, 0.01))

    n = pd.read_csv(TABLES / "v4_node_perturbation_summary.tsv", sep="\t")
    keep = ["hub 5%", "hub 10%", "random 5%"]
    n = n[n.perturbation.isin(keep)].copy()
    short_net = {"funmap": "FunMap", "rna_coexp": "RNA co-exp.", "reactome": "Reactome"}
    short_lab = {"intogen2024": "IntOGen 2024", "ot_all": "OT (all)"}
    n["arm"] = n.network + "|" + n.label
    arms = list(dict.fromkeys(n.arm))
    arm_names = {f"{k}|{l}": f"{short_net[k]}\n{short_lab[l]}" for k in short_net for l in short_lab}
    ax = axes[1]
    x = np.arange(len(arms))
    width = 0.26
    shades = {"hub 5%": "#1b6ca8", "hub 10%": "#0d3b66", "random 5%": "#c9c9c9"}
    for j, p in enumerate(keep):
        sub = n[n.perturbation == p].set_index("arm").loc[arms]
        ax.bar(x + (j - 1) * width, sub.margin_vs_unperturbed, width=width,
               color=shades[p], label=p)
    ax.axhline(0, color="#444444", lw=0.8)
    ax.set_xticks(x)
    ax.set_xticklabels([arm_names[a] for a in arms], fontsize=7.4)
    ax.set_ylabel("change in delta AUROC vs unperturbed", fontsize=8.5)
    ax.set_title("B  Node deletion: 5% hub/random matched; 10% hub dose",
                 loc="left", fontsize=10, fontweight="bold", pad=8)
    lo, hi = ax.get_ylim()
    ax.set_ylim(lo, hi + (hi - lo) * 0.24)
    ax.legend(fontsize=7.5, ncol=3, loc="upper right", bbox_to_anchor=(1.0, 1.0), frameon=False)
    fig.tight_layout(pad=1.3, h_pad=2.2)
    fig.savefig(OUT / "fig3_nulls_and_perturbation.png", bbox_inches="tight", pad_inches=0.18)
    plt.close(fig)


def fig4():
    d = pd.read_csv(TABLES / "v4_pathway_landing_overall.tsv", sep="\t")
    d = d[d.collection == "primary"].copy()
    labels = ["intogen2024", "ot_all", "ot_nolit", "intogen_temporal_new"]
    scorers = ["the prior", "degree", "a random pick"]
    names = {"the prior": "RWR prior", "degree": "degree", "a random pick": "random pick"}
    colors = {"the prior": "#1b6ca8", "degree": "#5c8a8a", "a random pick": "#bdbdbd"}
    fig, axes = plt.subplots(1, 2, figsize=(8.0, 4.1))
    x = np.arange(len(labels))
    ax = axes[0]
    for j, sc in enumerate(scorers):
        vals = []
        for lab in labels:
            r = d[(d.label == lab) & (d.scorer == sc)]
            vals.append(0.0 if len(r) == 0 or pd.isna(r.total_hits.iloc[0]) else r.total_hits.iloc[0] / 6.0)
        ax.bar(x + (j - 1) * 0.25, vals, width=0.25, color=colors[sc], label=names[sc])
    for i, lab in enumerate(labels):
        ax.text(x[i] + 0.25, 0.8, "0", ha="center", va="bottom", fontsize=7.2, color="#444444")
    ax.set_xticks(x)
    ax.set_xticklabels([LABEL_NAME[l] for l in labels], rotation=18, ha="right", fontsize=7.5)
    ax.set_ylabel("hit gene-set records per network", fontsize=8.3)
    ax.set_title("A  Hits per network (mean over six networks)", loc="left", fontsize=9.8, fontweight="bold", pad=10)

    ax = axes[1]
    # grey band marks the catalog whose driver-enriched reference set is empty
    ax.axvspan(x[-1] - 0.46, x[-1] + 0.46, color="#d9d9d9", alpha=0.35, zorder=0)
    for j, sc in enumerate(scorers[:2]):
        vals, ann = [], []
        for lab in labels:
            r = d[(d.label == lab) & (d.scorer == sc)].iloc[0]
            if lab == "intogen_temporal_new":
                vals.append(0.0); ann.append("")
            else:
                vals.append(r.pooled_precision)
                ann.append(f"{int(r.total_driver_hits)}/{int(r.total_hits)}")
        pos = x[:3] + (j - 0.5) * 0.28
        bars = ax.bar(pos, vals[:3], width=0.28, color=colors[sc], label=names[sc], zorder=2)
        for xi, v, t in zip(pos, vals[:3], ann[:3]):
            ax.text(xi, v + 0.018, t, ha="center", va="bottom", fontsize=6.0, color="#333333")
    ax.text(x[-1], 0.95, "not evaluable\n(empty reference)", ha="center", va="top",
            fontsize=6.8, color="#5b3f86", fontweight="bold")
    ax.text(0.02, 0.985, "random pick: 0 hits in every label; 0/0 share undefined",
            transform=ax.transAxes, ha="left", va="top", fontsize=6.7, color="#555555")
    ax.set_xticks(x)
    ax.set_xticklabels([LABEL_NAME[l] for l in labels], rotation=18, ha="right", fontsize=7.5)
    ax.set_xlim(-0.55, 3.55)
    ax.set_ylim(0, 1.12)
    ax.set_ylabel("driver-enriched share of hits", fontsize=8.2)
    ax.set_title("B  Pooled share (mixes contributing networks)", loc="left", fontsize=9.8, fontweight="bold", pad=10)
    handles = [plt.Rectangle((0, 0), 1, 1, color=colors[sc], label=names[sc]) for sc in scorers]
    fig.legend(handles=handles, fontsize=7.6, loc="upper center", bbox_to_anchor=(0.5, 0.995),
               ncol=3, handletextpad=0.4, columnspacing=1.2)
    fig.tight_layout(rect=(0, 0, 1, 0.93), pad=1.2, w_pad=1.8)
    fig.savefig(OUT / "fig4_pathway_landing.png", bbox_inches="tight", pad_inches=0.18)
    plt.close(fig)


if __name__ == "__main__":
    fig1()
    fig2()
    fig3()
    fig4()
    print("figures written to", OUT)
