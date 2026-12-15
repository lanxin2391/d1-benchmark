"""Generate the v5 manuscript figures from the v4/v5 result tables.

Saved to figures/v5/:
  fig1_main_endpoints.png : (A) primary dAUROC with split-repeat 95% intervals,
                            (B) nested supervised gain,
                            (C) same-budget candidate recovery at K = 100.
  fig2_nulls_and_perturbation.png : (A) rewiring standardized distance z,
                            (B) matched node-perturbation change in margin.
  fig3_pathway_landing.png : pathway landing under the corrected rules.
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
OUT = ROOT / "figures/v5"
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


def panel_forest(ax, d, value, lo, hi, title, xlabel):
    y = np.arange(len(d))[::-1]
    for i, (_, r) in enumerate(d.iterrows()):
        ax.plot([r[lo], r[hi]], [y[i], y[i]], color="#8a8a8a", lw=1.0, zorder=1)
        ax.scatter(r[value], y[i], s=24, color=LABEL_COLOR[r.label],
                   zorder=3, edgecolor="white", linewidth=0.4)
    ax.axvline(0, color="#555555", lw=0.9, ls="--")
    ax.set_yticks(y)
    ax.set_yticklabels(arm_labels(d), fontsize=7.2)
    ax.set_title(title, loc="left", fontsize=10, fontweight="bold", pad=7)
    ax.set_xlabel(xlabel, fontsize=8.5)
    ax.tick_params(axis="x", labelsize=8)
    ax.grid(axis="y", visible=False)


def fig1():
    fig, axes = plt.subplots(3, 1, figsize=(7.6, 13.4),
                             gridspec_kw={"height_ratios": [1.15, 1.15, 1.05]})
    d = pd.read_csv(TABLES / "stats_ci_all_units_v40.tsv", sep="\t")
    d = d[np.isclose(d.alpha, 0.5)].copy()
    d = order_by_label(d, "mean")
    panel_forest(axes[0], d, "mean", "ci_repeat_pct_lo", "ci_repeat_pct_hi",
                 "A  RWR minus degree on 24 arms (split-repeat 95% interval)",
                 "delta AUROC")
    s = pd.read_csv(TABLES / "v4_supervised_gain_arms.tsv", sep="\t")
    s = order_by_label(s, "mean_delta_auc")
    panel_forest(axes[1], s, "mean_delta_auc", "ci95_low", "ci95_high",
                 "B  Nested supervised gain: adding RWR to degree and visibility",
                 "delta AUROC on outer test")
    c = pd.read_csv(TABLES / "v4_candidate_gain_arms.tsv", sep="\t")
    c = c[c.k == 100].copy()
    c = order_by_label(c, "mean_delta_pos")
    panel_forest(axes[2], c, "mean_delta_pos", "ci95_low", "ci95_high",
                 "C  Same-budget candidates at K = 100: positives recovered vs degree",
                 "delta label-positive candidates per fold")
    handles = [plt.Line2D([], [], marker="o", ls="", color=LABEL_COLOR[l],
                          label=LABEL_NAME[l], markersize=6) for l in LABEL_ORDER]
    fig.legend(handles=handles, fontsize=8, loc="upper center",
               bbox_to_anchor=(0.5, 0.997), ncol=4, handletextpad=0.4,
               columnspacing=1.2)
    fig.tight_layout(rect=(0, 0, 1, 0.976), pad=1.2)
    fig.savefig(OUT / "fig1_main_endpoints.png", bbox_inches="tight", pad_inches=0.18)
    plt.close(fig)


def fig2():
    r = pd.read_csv(TABLES / "v4_rewiring_empirical.tsv", sep="\t")
    r = r.sort_values("effect_z")
    fig, axes = plt.subplots(2, 1, figsize=(7.6, 10.0),
                             gridspec_kw={"height_ratios": [1.25, 1.0]})
    ax = axes[0]
    y = np.arange(len(r))
    colors = ["#1b6ca8" if q < 0.05 else "#c9c9c9" for q in r.q]
    ax.barh(y, r.effect_z, color=colors, height=0.7)
    ax.axvline(0, color="#444444", lw=0.8)
    ax.axvline(5, color="#d1495b", lw=0.9, ls=":")
    ax.text(5.2, len(r) - 1.0, "z = 5", color="#d1495b", fontsize=7.5, va="center")
    ax.set_yticks(y)
    ax.set_yticklabels(arm_labels(r), fontsize=7.2)
    ax.set_xlabel("standardized distance z = (T_obs - mean T_null) / SD(T_null)", fontsize=8.5)
    ax.set_title("A  Degree-preserving rewiring null (B = 98-100 random graphs per arm)",
                 loc="left", fontsize=10, fontweight="bold", pad=8)
    ax.grid(axis="y", visible=False)
    handles = [plt.Rectangle((0, 0), 1, 1, color="#1b6ca8", label="BH q < 0.05 (22/24)"),
               plt.Rectangle((0, 0), 1, 1, color="#c9c9c9", label="not significant (2/24)")]
    ax.legend(handles=handles, fontsize=7.5, loc="lower right",
              bbox_to_anchor=(1.0, 0.01))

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
    ax.set_title("B  Matched node deletion: change in the margin over degree",
                 loc="left", fontsize=10, fontweight="bold", pad=8)
    ax.legend(fontsize=7.5, ncol=3, loc="upper right")
    fig.tight_layout(pad=1.3, h_pad=2.2)
    fig.savefig(OUT / "fig2_nulls_and_perturbation.png", bbox_inches="tight", pad_inches=0.18)
    plt.close(fig)


def fig3():
    d = pd.read_csv(TABLES / "v4_pathway_landing_overall.tsv", sep="\t")
    d = d[d.collection == "primary"].copy()
    labels = ["intogen2024", "ot_all", "ot_nolit", "intogen_temporal_new"]
    scorers = ["the prior", "degree", "a random pick"]
    names = {"the prior": "RWR prior", "degree": "degree", "a random pick": "random pick"}
    colors = {"the prior": "#1b6ca8", "degree": "#5c8a8a", "a random pick": "#bdbdbd"}
    fig, axes = plt.subplots(1, 2, figsize=(7.6, 3.6))
    x = np.arange(len(labels))
    ax = axes[0]
    for j, sc in enumerate(scorers):
        vals = []
        for lab in labels:
            r = d[(d.label == lab) & (d.scorer == sc)]
            vals.append(0.0 if len(r) == 0 or pd.isna(r.total_hits.iloc[0]) else r.total_hits.iloc[0] / 6.0)
        ax.bar(x + (j - 1) * 0.26, vals, width=0.26, color=colors[sc], label=names[sc])
    ax.set_xticks(x)
    ax.set_xticklabels([LABEL_NAME[l] for l in labels], rotation=18, ha="right", fontsize=7.5)
    ax.set_ylabel("hit pathways per network", fontsize=8.5)
    ax.set_title("A  Pathway hits per network", loc="left", fontsize=9.8, fontweight="bold", pad=10)

    ax = axes[1]
    for j, sc in enumerate(scorers[:2]):
        vals = []
        for lab in labels:
            r = d[(d.label == lab) & (d.scorer == sc)]
            vals.append(np.nan if len(r) == 0 else r.pooled_precision.iloc[0])
        ax.bar(x + (j - 0.5) * 0.30, [0 if pd.isna(v) else v for v in vals], width=0.30,
               color=colors[sc], label=names[sc])
        for i, v in enumerate(vals):
            if pd.isna(v):
                ax.text(x[i] + (j - 0.5) * 0.30, 0.025, "no hits", rotation=90,
                        ha="center", va="bottom", fontsize=6.2, color="#666666")
    ax.set_xticks(x)
    ax.set_xticklabels([LABEL_NAME[l] for l in labels], rotation=18, ha="right", fontsize=7.5)
    ax.set_ylim(0, 1.02)
    ax.set_ylabel("share of hits that are driver pathways", fontsize=8.2)
    ax.set_title("B  Precision of the hit pathways", loc="left", fontsize=9.8, fontweight="bold", pad=10)
    handles = [plt.Rectangle((0, 0), 1, 1, color=colors[sc], label=names[sc]) for sc in scorers]
    fig.legend(handles=handles, fontsize=7.6, loc="upper center", bbox_to_anchor=(0.5, 0.995),
               ncol=3, handletextpad=0.4, columnspacing=1.2)
    fig.tight_layout(rect=(0, 0, 1, 0.93), pad=1.2, w_pad=1.8)
    fig.savefig(OUT / "fig3_pathway_landing.png", bbox_inches="tight", pad_inches=0.18)
    plt.close(fig)


if __name__ == "__main__":
    fig1()
    fig2()
    fig3()
    print("figures written to", OUT)
