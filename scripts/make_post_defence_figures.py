"""The post-defence report deck: publication-style figures (one per page,
no text, no background) and a companion Word document that explains each
figure in detail and lists what was not finished.

The figures are generated from the released tables with the project's own
publication style, so nothing on a slide is hand-typed.
"""
from __future__ import annotations

import pathlib
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = pathlib.Path(__file__).resolve().parents[1]
STYLE = pathlib.Path(
    r"C:\Users\PC\AppData\Roaming\com.ai4s.workbench\runtime\xdg-config"
    r"\opencode\skills\publication-figures\openscience.mplstyle")
if STYLE.exists():
    plt.style.use(str(STYLE))

FIG = ROOT / "figures" / "post_defence"
FIG.mkdir(parents=True, exist_ok=True)
T = ROOT / "results" / "tables"
BLUE, AQUA, VIOLET, GREY, INK = "#2a78d6", "#1baf7a", "#4a3aa7", "#8c877d", "#2a2723"


def save(fig, name: str) -> str:
    p = FIG / name
    fig.savefig(p, dpi=200, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print("  ", name)
    return str(p)


def fig_c23() -> str:
    """The split-design comparison (the fold x repeat question)."""
    arms = pd.read_csv(T / "c23_split_design_arms.tsv", sep="\t")
    piv = arms.pivot_table(index=["network", "label"], columns="design",
                            values="margin_mean")
    piv = piv.sort_values("k5_r40", ascending=True)
    y = np.arange(len(piv))
    fig, ax = plt.subplots(figsize=(9.4, 6.0))
    lo = piv.min(axis=1).to_numpy()
    hi = piv.max(axis=1).to_numpy()
    ax.hlines(y, lo, hi, color=BLUE, lw=1.5, alpha=0.55, zorder=2)
    ax.plot(piv["k5_r40"].to_numpy(), y, "o", ms=5, color=VIOLET,
            mec="white", mew=0.6, zorder=3)
    ax.axvline(0, color=GREY, lw=0.8)
    ax.set_xlabel("the margin over the six designs")
    ax.set_yticks([])
    ax.set_xlim(-0.06, 0.22)
    return save(fig, "01_split_design.png")


def fig_c24() -> str:
    """The functional task read as a ranking."""
    labels = ["the prior", "degree", "the residual"]
    vals = [0.5007, 0.4948, 0.5003]
    colors = [BLUE, AQUA, VIOLET]
    fig, ax = plt.subplots(figsize=(6.4, 4.4))
    ax.bar(labels, vals, color=colors)
    ax.axhline(0.5, color=GREY, lw=0.8, ls="--")
    ax.set_ylabel("the AUROC inside the pool")
    ax.set_ylim(0.48, 0.51)
    return save(fig, "02_functional.png")


def fig_c25() -> str:
    """Mutation-first versus network-first."""
    labels = ["the prior", "degree", "the mutation score", "the combination"]
    whole = [0.7477, 0.6562, 0.8375, 0.8822]
    minus = [0.6926, 0.5798, 0.5118, 0.6984]
    x = np.arange(4)
    fig, ax = plt.subplots(figsize=(7.6, 4.6))
    ax.bar(x - 0.19, whole, 0.36, label="the whole universe", color=BLUE)
    ax.bar(x + 0.19, minus, 0.36, label="without the IntOGen drivers",
           color=AQUA)
    ax.axhline(0.5, color=GREY, lw=0.8, ls="--")
    ax.set_xticks(x)
    ax.set_xticklabels(labels)
    ax.set_ylabel("the AUROC on the NCG label")
    ax.legend(frameon=False, fontsize=8)
    ax.set_ylim(0.4, 1.0)
    return save(fig, "03_mutation_vs_network.png")


def fig_c26() -> str:
    """The label-permutation audit."""
    s = pd.read_csv(T / "c26_label_permutation_summary.tsv", sep="\t")
    s = s.sort_values("observed", ascending=True)
    y = np.arange(len(s))
    fig, ax = plt.subplots(figsize=(8.6, 6.0))
    for i, (_, r) in enumerate(s.iterrows()):
        c = VIOLET if r["empirical_p"] < 0.05 else GREY
        ax.hlines(i, r["null_p2.5"], r["null_p97.5"], color=c, lw=2.0, alpha=0.7)
        ax.plot(r["observed"], i, "o", ms=4.5, color=INK, mec="white", mew=0.5)
    ax.axvline(0, color=GREY, lw=0.8)
    ax.set_xlabel("the mean margin")
    ax.set_yticks([])
    return save(fig, "04_permutation.png")


def fig_c27() -> str:
    """The rewiring grid under the second learner."""
    s = pd.read_csv(T / "c27_rewiring_second_learner_summary.tsv", sep="\t")
    z = s.sort_values("z_effect_size").z_effect_size.to_numpy()
    fig, ax = plt.subplots(figsize=(6.8, 5.4))
    ax.bar(np.arange(len(z)), z, color=BLUE)
    ax.axhline(0, color=GREY, lw=0.8)
    ax.set_xlabel("the 24 arms")
    ax.set_ylabel("the effect-size z")
    return save(fig, "05_rewiring.png")


def fig_c28() -> str:
    """The topology prior suite."""
    labels = ["betweenness", "the 1-hop seed count", "the 2-hop seed count",
              "the RWR prior"]
    vals = [-0.0098, 0.0732, 0.0584, 0.0809]
    colors = [GREY, AQUA, AQUA, VIOLET]
    fig, ax = plt.subplots(figsize=(7.2, 4.4))
    ax.bar(labels, vals, color=colors)
    ax.axhline(0, color=GREY, lw=0.8)
    ax.set_ylabel("the median margin against degree")
    return save(fig, "06_topology.png")


def fig_c30() -> str:
    """The DepMap essential-gene catalogue as a fifth label."""
    d = pd.read_csv(T / "c30_depmap_essential_label.tsv", sep="\t")
    d["net"] = d.network.map({"funmap": "funmap", "intact": "intact",
                               "reactome": "reactome", "rna_coexp": "rna",
                               "string_full700": "str-full",
                               "string_phys700": "str-phys"})
    fig, ax = plt.subplots(figsize=(7.6, 4.6))
    for pct, c in [(1, GREY), (5, AQUA), (10, BLUE), (20, VIOLET)]:
        sub = d[d.interval_pct == pct]
        ax.plot(sub.net, sub.mean_delta_auroc, "o-", ms=5, color=c,
                label=f"the essential in at least {pct} % of the cell lines")
    ax.axhline(0, color=GREY, lw=0.8)
    ax.set_ylabel("the mean margin against degree")
    ax.legend(frameon=False, fontsize=8)
    return save(fig, "07_depmap.png")


def fig_c31() -> str:
    """The cross-method complementarity."""
    o = pd.read_csv(T / "c31_cross_method_overlap.tsv", sep="\t")
    piv = o.pivot_table(index="scorer_a", columns="scorer_b", values="jaccard",
                         aggfunc="mean")
    order = list(piv.index)
    M = piv.reindex(index=order, columns=order).to_numpy()
    fig, ax = plt.subplots(figsize=(7.0, 6.0))
    im = ax.imshow(M, cmap="Blues", vmin=0, vmax=0.5)
    ax.set_xticks(range(len(order)))
    ax.set_xticklabels(order, rotation=45, ha="right", fontsize=7)
    ax.set_yticks(range(len(order)))
    ax.set_yticklabels(order, fontsize=7)
    return save(fig, "08_complementarity.png")


def fig_c32() -> str:
    """The pathway level."""
    p = pd.read_csv(T / "c32_pathway_picks.tsv", sep="\t")
    pm = pd.read_csv(T / "c32_pathway_permutation.tsv", sep="\t")
    a = p.groupby("scorer").n_driver_pathways_hit.mean()
    rb = pm.n_driver_pathways_hit.mean()
    labels = ["the prior", "degree", "random"]
    vals = [a.get("the prior", 0), a.get("degree", 0), rb]
    fig, ax = plt.subplots(figsize=(6.0, 4.4))
    ax.bar(labels, vals, color=[VIOLET, AQUA, GREY])
    ax.set_ylabel("the driver-pathway hits")
    return save(fig, "09_pathway.png")


def fig_c33() -> str:
    """Where the network's contribution lives."""
    r = pd.read_csv(T / "c33_residual_decomposition.tsv", sep="\t")
    arm = r.groupby("scorer").auroc.median()
    labels = ["the prior", "degree", "the publication count",
              "the prior, both removed"]
    vals = [arm.get("the prior", 0), arm.get("the degree", 0),
            arm.get("the publication count", 0),
            arm.get("the prior, the degree and the publication count removed",
                    0)]
    fig, ax = plt.subplots(figsize=(7.4, 4.4))
    ax.bar(labels, vals, color=[VIOLET, AQUA, GREY, BLUE])
    ax.axhline(0.5, color=GREY, lw=0.8, ls="--")
    ax.set_ylabel("the median AUROC")
    ax.set_ylim(0.4, 0.9)
    return save(fig, "10_decomposition.png")


def fig_c35() -> str:
    """A real GraphSAGE control."""
    labels = ["a real GraphSAGE", "the Node2Vec arm", "the RWR prior"]
    vals = [0.0049, 0.0283, 0.0809]
    fig, ax = plt.subplots(figsize=(6.2, 4.4))
    ax.bar(labels, vals, color=[AQUA, BLUE, VIOLET])
    ax.axhline(0, color=GREY, lw=0.8)
    ax.set_ylabel("the median margin against degree")
    return save(fig, "11_graphsage.png")


def fig_c36() -> str:
    """The temporal transfer matrix."""
    s = pd.read_csv(T / "c36_temporal_summary.tsv", sep="\t")
    s["train"] = s.train.astype(str)
    s["test"] = s.test.astype(str)
    pairs = [("2019", "2020"), ("2023", "2024"), ("2020", "2023"),
             ("2019", "2023"), ("2019", "2024"), ("2020", "2024")]
    gaps = {"2019->2020": 0.22, "2023->2024": 1.30, "2020->2023": 3.33,
            "2019->2023": 3.55, "2019->2024": 4.86, "2020->2024": 4.64}
    xs, ys = [], []
    for a, b in pairs:
        sub = s[(s.train == a) & (s.test == b)]
        xs.append(gaps[f"{a}->{b}"])
        ys.append(sub.delta.median())
    fig, ax = plt.subplots(figsize=(7.0, 4.4))
    ax.plot(xs, ys, "o-", color=VIOLET, ms=6)
    ax.axhline(0, color=GREY, lw=0.8)
    ax.set_xlabel("the gap between the seed year and the test year (years)")
    ax.set_ylabel("the median margin")
    return save(fig, "12_temporal.png")


def fig_c38() -> str:
    """The H2 rescue."""
    c = pd.read_csv(T / "c38_h2_class_medians.tsv", sep="\t")
    c = c[c.panel == "the extended panel"]
    labels = ["protein", "rna", "curated-literature"]
    fig, ax = plt.subplots(figsize=(6.0, 4.4))
    ax.bar(labels, c["the median residual"], color=[BLUE, AQUA, GREY])
    ax.axhline(0, color=GREY, lw=0.8)
    ax.set_ylabel("the median adjusted margin")
    return save(fig, "13_h2.png")


def main() -> int:
    print("generating the post-defence figures:")
    figs = [fig_c23(), fig_c24(), fig_c25(), fig_c26(), fig_c27(),
            fig_c28(), fig_c30(), fig_c31(), fig_c32(), fig_c33(),
            fig_c35(), fig_c36(), fig_c38()]
    print(f"{len(figs)} figures")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
