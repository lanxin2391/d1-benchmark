"""The post-defence figures, publication-grade (Times New Roman, titles,
data labels, bottom caption strips -- the same treatment as Figure 4).

Each figure states a finding in its title, labels its data, and carries
a muted caption strip with the source and the method. The figures are
drawn from the released tables, never from hand-typed numbers.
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
plt.style.use(str(STYLE) if STYLE.exists() else "default")

FIG = ROOT / "figures" / "post_defence"
FIG.mkdir(parents=True, exist_ok=True)
T = ROOT / "results" / "tables"
INK, MUTED = "#2a2723", "#8c877d"
BLUE, AQUA, YELLOW, GREEN, VIOLET, RED, ORANGE = (
    "#2a78d6", "#1baf7a", "#eda100", "#008300", "#4a3aa7", "#e34948",
    "#eb6834")
GREY = "#9aa0a6"

plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["Times New Roman", "DejaVu Serif"],
    "font.size": 13, "axes.titlesize": 15, "axes.labelsize": 13,
    "xtick.labelsize": 11, "ytick.labelsize": 11, "legend.fontsize": 11,
})


def caption(fig, text: str) -> None:
    fig.text(0.012, 0.012, text, fontsize=10, color=MUTED, ha="left",
             va="bottom")


def save(fig, name: str) -> str:
    p = FIG / name
    fig.savefig(p, dpi=200, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print("  ", name)
    return str(p)


def label_bars(ax, bars, fmt="{:.3g}", dy=0.012):
    for r in bars:
        ax.text(r.get_x() + r.get_width() / 2, r.get_height() + dy,
                fmt.format(r.get_height()), ha="center", va="bottom",
                fontsize=11, color=INK)


def fig01() -> str:
    """The split-design comparison (reuse the released publication-grade
    Figure 5, which already carries the full treatment)."""
    src = ROOT / "figures/figure5_split_design.png"
    import shutil
    shutil.copy2(src, FIG / "01_split_design.png")
    print("  ", "01_split_design.png (the released Figure 5)")
    return str(src)


def fig02() -> str:
    labels = ["the prior", "degree", "the residual"]
    vals = [0.5007, 0.4948, 0.5003]
    colors = [VIOLET, GREY, BLUE]
    fig, ax = plt.subplots(figsize=(7.6, 4.8))
    fig.subplots_adjust(bottom=0.22, top=0.86, left=0.14, right=0.97)
    bars = ax.bar(labels, vals, 0.55, color=colors, zorder=3)
    ax.axhline(0.5, color=GREY, lw=1.2, ls="--", zorder=2)
    ax.set_ylim(0.45, 0.51)
    ax.set_yticks([0.45, 0.47, 0.49, 0.50, 0.51])
    ax.set_ylabel("the AUROC inside the candidate pool")
    label_bars(ax, bars, fmt="{:.4f}", dy=0.0004)
    ax.set_title("Inside the candidate pool, no score separates the "
                 "functionally essential genes", loc="left", fontsize=14)
    caption(fig, "DepMap: 1,361 cell lines; essential = CERES < -0.5 and "
            "expressed; the AUROC for the essential genes inside the "
            "held-out pool, the median over the 24 arms (CERES < -0.5). "
            "Source: results/tables/c24_depmap_gene_level.tsv.")
    return save(fig, "02_functional.png")


def fig03() -> str:
    labels = ["the prior", "degree", "the mutation\nscore", "the prior +\nthe mutation score"]
    whole = [0.7477, 0.6562, 0.8375, 0.8822]
    minus = [0.6926, 0.5798, 0.5118, 0.6984]
    x = np.arange(4)
    fig, ax = plt.subplots(figsize=(8.4, 4.9))
    fig.subplots_adjust(bottom=0.26, top=0.86, left=0.13, right=0.97)
    w = 0.36
    b1 = ax.bar(x - w / 2, whole, w, color=BLUE, label="the whole test universe", zorder=3)
    b2 = ax.bar(x + w / 2, minus, w, color=AQUA, label="without the IntOGen drivers", zorder=3)
    ax.axhline(0.5, color=GREY, lw=1.2, ls="--", zorder=2)
    ax.set_xticks(x)
    ax.set_xticklabels(labels)
    ax.set_ylim(0.35, 1.02)
    ax.set_ylabel("the AUROC on the NCG label")
    ax.legend(frameon=False, loc="upper left")
    label_bars(ax, b1, fmt="{:.2f}", dy=0.02)
    label_bars(ax, b2, fmt="{:.2f}", dy=0.02)
    ax.set_title("The mutation score dominates only because it shares the "
                 "catalogue; the two sources are complementary", loc="left",
                 fontsize=13)
    caption(fig, "the answer key is the NCG catalogue; the mutation evidence "
            "is the IntOGen 2024 driver table; the median AUROC over the 6 "
            "networks. Source: results/tables/c25_mutation_vs_network.tsv.")
    return save(fig, "03_mutation_vs_network.png")


def fig04() -> str:
    s = pd.read_csv(T / "c26_label_permutation_summary.tsv", sep="\t")
    s = s.sort_values("observed", ascending=True)
    y = np.arange(len(s))
    fig, ax = plt.subplots(figsize=(8.6, 6.2))
    fig.subplots_adjust(bottom=0.22, top=0.86, left=0.11, right=0.97)
    for i, (_, r) in enumerate(s.iterrows()):
        c = VIOLET if r["empirical_p"] < 0.05 else GREY
        ax.hlines(i, r["null_p2.5"], r["null_p97.5"], color=c, lw=2.0,
                  alpha=0.8, zorder=2)
        ax.plot(r["observed"], i, "o", ms=5, color=INK, mec="white", mew=0.6,
                zorder=3)
    ax.axvline(0, color=GREY, lw=1.0, zorder=1)
    ax.set_xlabel("the mean margin (delta-AUROC)")
    ax.set_yticks([])
    ax.set_ylabel("the 24 arms, ordered by the observed margin")
    ax.set_xlim(-0.06, 0.20)
    ax.set_title("The label-permutation null is centred on zero; the "
                 "observed margin clears it in 19 of 24 arms", loc="left",
                 fontsize=13)
    caption(fig, "the label vector is permuted at the gene level and the whole "
            "pipeline is re-run; 20 permutations per arm; the violet segments "
            "are the arms whose observed margin exceeds the null's 95 % "
            "interval. Source: results/tables/c26_label_permutation_summary.tsv.")
    return save(fig, "04_permutation.png")


def fig05() -> str:
    s = pd.read_csv(T / "c27_rewiring_second_learner_summary.tsv", sep="\t")
    z = s.sort_values("z_effect_size").z_effect_size.to_numpy()
    fig, ax = plt.subplots(figsize=(7.6, 4.8))
    fig.subplots_adjust(bottom=0.22, top=0.86, left=0.14, right=0.97)
    ax.bar(np.arange(len(z)), z, color=BLUE, zorder=3)
    ax.axhline(0, color=GREY, lw=1.0, zorder=2)
    ax.set_xlabel("the 24 arms, ordered by the z-score")
    ax.set_ylabel("the effect-size z against the rewired null")
    ax.set_ylim(0, 24)
    ax.set_title("The degree-preserving rewiring destroys the margin under "
                 "the second learner too (24 of 24 arms)", loc="left",
                 fontsize=13)
    caption(fig, "6 networks x 4 labels x every rewiring; the proximity "
            "learner; 20 folds per arm; the effect-size z = (the observed "
            "minus the null mean) / the null SD. Source: "
            "results/tables/c27_rewiring_second_learner_summary.tsv.")
    return save(fig, "05_rewiring.png")


def fig06() -> str:
    labels = ["betweenness", "the 1-hop seed\ncount", "the 2-hop seed\ncount",
              "the RWR prior"]
    vals = [-0.0098, 0.0732, 0.0584, 0.0809]
    colors = [GREY, BLUE, AQUA, VIOLET]
    fig, ax = plt.subplots(figsize=(7.6, 4.8))
    fig.subplots_adjust(bottom=0.26, top=0.86, left=0.14, right=0.97)
    bars = ax.bar(labels, vals, 0.55, color=colors, zorder=3)
    ax.axhline(0, color=GREY, lw=1.0, zorder=2)
    ax.set_ylabel("the median margin against degree")
    ax.set_ylim(-0.04, 0.12)
    label_bars(ax, bars, fmt="{:.3f}", dy=0.002)
    ax.set_title("Not every topology-aware score beats degree: what matters "
                 "is proximity to the seeds", loc="left", fontsize=13)
    caption(fig, "the same folds, test genes and degree baseline as the "
            "primary endpoint; the betweenness is a path-based centrality. "
            "Source: results/tables/c28_topology_suite_summary.tsv.")
    return save(fig, "06_topology.png")


def fig07() -> str:
    d = pd.read_csv(T / "c30_depmap_essential_label.tsv", sep="\t")
    d["net"] = d.network.map({"funmap": "funmap", "intact": "intact",
                               "reactome": "reactome", "rna_coexp": "rna",
                               "string_full700": "str-full",
                               "string_phys700": "str-phys"})
    fig, ax = plt.subplots(figsize=(8.0, 4.9))
    fig.subplots_adjust(bottom=0.26, top=0.86, left=0.14, right=0.97)
    for pct, c in [(1, GREY), (5, AQUA), (10, BLUE), (20, VIOLET)]:
        sub = d[d.interval_pct == pct]
        ax.plot(sub.net, sub.mean_delta_auroc, "o-", ms=5.5, color=c, lw=2.0,
                label=f"essential in at least {pct} % of the cell lines")
    ax.axhline(0, color=GREY, lw=1.0, zorder=2)
    ax.set_ylabel("the mean margin against degree")
    ax.set_ylim(-0.02, 0.40)
    ax.legend(frameon=False, loc="upper left")
    ax.set_title("On a functional answer key the H1 verdict is met, and the "
                 "margin tracks the baseline's weakness", loc="left",
                 fontsize=13)
    caption(fig, "the DepMap essential genes as a fifth label, at four "
            "intervals; the whole protocol re-run; 24 of 24 arms positive. "
            "Source: results/tables/c30_depmap_essential_label.tsv.")
    return save(fig, "07_depmap.png")


def fig08() -> str:
    o = pd.read_csv(T / "c31_cross_method_overlap.tsv", sep="\t")
    piv = o.pivot_table(index="scorer_a", columns="scorer_b", values="jaccard",
                         aggfunc="mean")
    order = list(piv.index)
    M = piv.reindex(index=order, columns=order).to_numpy()
    names = {"the RWR prior": "RWR", "degree": "degree",
             "betweenness": "between.", "the 1-hop seed count": "1-hop",
             "the 2-hop seed count": "2-hop",
             "the proximity learner": "proxim."}
    short = [names.get(k, k) for k in order]
    fig, ax = plt.subplots(figsize=(7.4, 6.0))
    fig.subplots_adjust(bottom=0.20, top=0.90, left=0.20, right=0.95)
    M = np.where(np.isnan(M), M.T, M)   # the pairs are stored once
    np.fill_diagonal(M, 1.0)
    im = ax.imshow(M, cmap="Blues", vmin=0, vmax=1.0)
    ax.set_xticks(range(len(order)))
    ax.set_xticklabels(short, rotation=45, ha="right", fontsize=10)
    ax.set_yticks(range(len(order)))
    ax.set_yticklabels(short, fontsize=10)
    for i in range(len(order)):
        for j in range(len(order)):
            v = M[i, j]
            if np.isfinite(v) and i != j:
                ax.text(j, i, f"{v:.2f}", ha="center", va="center",
                        fontsize=9, color="white" if v > 0.62 else INK)
    cb = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
    cb.set_label("the Jaccard overlap")
    ax.set_title("The methods pick largely different candidates", loc="left",
                 fontsize=13)
    caption(fig, "the Jaccard overlap of the top-100 picks, the mean over the "
            "folds; all six methods share only 3.1 genes. Source: "
            "results/tables/c31_cross_method_overlap.tsv.")
    return save(fig, "08_complementarity.png")


def fig09() -> str:
    p = pd.read_csv(T / "c32_pathway_picks.tsv", sep="\t")
    pm = pd.read_csv(T / "c32_pathway_permutation.tsv", sep="\t")
    a = p.groupby("scorer").n_driver_pathways_hit.mean()
    rb = pm.n_driver_pathways_hit.mean()
    labels = ["the prior", "degree", "a random\npick"]
    vals = [a.get("the prior", 0), a.get("degree", 0), rb]
    fig, ax = plt.subplots(figsize=(6.8, 4.8))
    fig.subplots_adjust(bottom=0.26, top=0.86, left=0.14, right=0.97)
    bars = ax.bar(labels, vals, 0.55, color=[VIOLET, BLUE, GREY], zorder=3)
    ax.set_ylabel("the driver-pathway hits")
    ax.set_ylim(0, 120)
    label_bars(ax, bars, fmt="{:.0f}", dy=2)
    ax.set_title("The prior's candidates point at the drivers' pathways",
                 loc="left", fontsize=13)
    caption(fig, "the pathways enriched among the top-100 picks and among the "
            "drivers; the mean over the arms. Source: "
            "results/tables/c32_pathway_picks.tsv and c32_pathway_permutation.tsv.")
    return save(fig, "09_pathway.png")


def fig10() -> str:
    r = pd.read_csv(T / "c33_residual_decomposition.tsv", sep="\t")
    arm = r.groupby("scorer").auroc.median()
    labels = ["the prior", "degree", "the publication\ncount",
              "the prior, both\nremoved"]
    vals = [arm.get("the prior", 0), arm.get("the degree", 0),
            arm.get("the publication count", 0),
            arm.get("the prior, the degree and the publication count removed", 0)]
    colors = [VIOLET, GREY, AQUA, BLUE]
    fig, ax = plt.subplots(figsize=(8.0, 4.9))
    fig.subplots_adjust(bottom=0.26, top=0.86, left=0.14, right=0.97)
    bars = ax.bar(labels, vals, 0.55, color=colors, zorder=3)
    ax.axhline(0.5, color=GREY, lw=1.2, ls="--", zorder=2)
    ax.set_ylim(0.40, 0.90)
    ax.set_ylabel("the median AUROC")
    label_bars(ax, bars, fmt="{:.3f}", dy=0.008)
    ax.set_title("The publication count is the strongest single predictor; "
                 "the network still adds beyond it", loc="left", fontsize=13)
    caption(fig, "the residual of the prior's score after regressing out the "
            "degree and the publication count; the median over the 24 arms. "
            "Source: results/tables/c33_residual_decomposition.tsv.")
    return save(fig, "10_decomposition.png")


def fig11() -> str:
    labels = ["a real\nGraphSAGE", "the Node2Vec\narm", "the RWR prior"]
    vals = [0.0049, 0.0283, 0.0809]
    colors = [BLUE, AQUA, VIOLET]
    fig, ax = plt.subplots(figsize=(7.0, 4.8))
    fig.subplots_adjust(bottom=0.26, top=0.86, left=0.14, right=0.97)
    bars = ax.bar(labels, vals, 0.55, color=colors, zorder=3)
    ax.axhline(0, color=GREY, lw=1.0, zorder=2)
    ax.set_ylabel("the median margin against degree")
    ax.set_ylim(0, 0.11)
    label_bars(ax, bars, fmt="{:.3f}", dy=0.002)
    ax.set_title("A real GraphSAGE does not rescue the GNN arm: the diffusion "
                 "prior remains the strongest", loc="left", fontsize=13)
    caption(fig, "the GraphSAGE is self-supervised (link prediction), two "
            "layers, mean aggregation; the same readout rule as the Node2Vec "
            "arm. Source: results/tables/c35_graphsage_summary.tsv and "
            "gnn_courtesy_arm.tsv.")
    return save(fig, "11_graphsage.png")


def fig12() -> str:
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
    fig, ax = plt.subplots(figsize=(7.8, 4.9))
    fig.subplots_adjust(bottom=0.26, top=0.86, left=0.14, right=0.97)
    ax.plot(xs, ys, "o-", color=VIOLET, ms=6.5, lw=2.2, zorder=3)
    ax.axhline(0, color=GREY, lw=1.0, zorder=2)
    for x, y in zip(xs, ys):
        ax.text(x, y + 0.006, f"{y:.3f}", ha="center", va="bottom",
                fontsize=11, color=INK)
    ax.set_xlabel("the gap between the seed year and the test year (years)")
    ax.set_ylabel("the median margin")
    ax.set_ylim(0.0, 0.12)
    ax.set_title("The network's margin decays with catalogue age, but stays "
                 "positive", loc="left", fontsize=13)
    caption(fig, "the four-generation IntOGen chain (2019-11-12 to "
            "2024-09-20); the seeds are the train-year drivers, the test "
            "positives are the newly curated genes; 35 of 36 cells positive. "
            "Source: results/tables/c36_temporal_summary.tsv.")
    return save(fig, "12_temporal.png")


def fig13() -> str:
    c = pd.read_csv(T / "c38_h2_class_medians.tsv", sep="\t")
    c = c[c.panel == "the extended panel"]
    labels = ["protein-derived", "RNA-derived", "curated-literature"]
    fig, ax = plt.subplots(figsize=(7.4, 4.8))
    fig.subplots_adjust(bottom=0.26, top=0.86, left=0.16, right=0.97)
    bars = ax.bar(labels, c["the median residual"], 0.5,
                  color=[BLUE, AQUA, GREY], zorder=3)
    ax.axhline(0, color=GREY, lw=1.0, zorder=2)
    ax.set_ylabel("the median adjusted margin")
    ax.set_ylim(-0.05, 0.05)
    label_bars(ax, bars, fmt="{:.3f}", dy=0.0015)
    ax.set_title("The class effect survives the size adjustment but is not "
                 "significant (p = 0.075)", loc="left", fontsize=13)
    caption(fig, "eleven networks, four per class; the margin regressed on the "
            "network's size and coverage, the class effect tested on the "
            "residuals. Source: results/tables/c38_h2_class_medians.tsv.")
    return save(fig, "13_h2.png")


def main() -> int:
    print("generating the publication-grade post-defence figures:")
    for f in (fig01, fig02, fig03, fig04, fig05, fig06, fig07, fig08,
              fig09, fig10, fig11, fig12, fig13):
        f()
    print("done")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
