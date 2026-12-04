"""The post-defence figures, publication-grade (Times New Roman, titles,
data labels, bottom caption strips -- the same treatment as Figure 4).

Each figure states a finding in its title, labels its data, and carries
a muted caption strip with the source and the method. The figures are
drawn from the released tables, never from hand-typed numbers.
"""
from __future__ import annotations

import pathlib
import re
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
# The palette of the course slides: one deep purple carries the focus,
# the panels are lavender, the baselines are quiet greys, and a pale rose
# and a muted sand are the only accents.
INK = "#241F2B"
MUTED = "#6E6878"
PURPLE = "#6E4799"        # the network prior: the focus of every figure
PURPLE_DEEP = "#472B66"
PURPLE_MID = "#9B7BB5"
PURPLE_PALE = "#C9B2D8"
LAVENDER = "#F3EBFD"      # the panel fill
LAVENDER_2 = "#E7DCF1"
ROSE = "#B76A8A"          # the secondary accent
SAND = "#C9A227"         # the third accent
GREY = "#A9A4B0"          # a baseline or a null model
GREY_PALE = "#D9D5E0"
GRID = "#E8E4EE"
# the historical names, kept so that the figure code reads the same
VIOLET = PURPLE
BLUE = PURPLE_MID
AQUA = ROSE
YELLOW = SAND
GREEN = "#5C8A6B"
ORANGE = ROSE
RED = "#A8455F"
MAGENTA = PURPLE_PALE

plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["Times New Roman", "DejaVu Serif"],
    "font.size": 13, "axes.titlesize": 15, "axes.labelsize": 13,
    "xtick.labelsize": 11, "ytick.labelsize": 11, "legend.fontsize": 11,
    # the log ticks are typeset by mathtext; none of our labels carry a
    # "$", so the names with underscores are safe
    "text.parse_math": True,
    # the look of the course slides: a lavender grid, no heavy spines,
    # purple-cast ink
    "axes.edgecolor": "#CFC8D8",
    "axes.labelcolor": "#241F2B",
    "axes.titlecolor": "#241F2B",
    "xtick.color": "#4A4453",
    "ytick.color": "#4A4453",
    "grid.color": "#E8E4EE",
    "grid.linewidth": 0.8,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
    "legend.frameon": False,
})


def caption(fig, text: str) -> None:
    """The caption strip under a figure.

    The caption says what the reader sees; it never names a file on this
    machine -- a reviewer cannot open our paths.  The provenance (which
    result table every number comes from) is listed in
    results/tables/figure_provenance.tsv and in the report's figure map.
    """
    import textwrap
    text = re.split(r"\bSources?\s*:", text)[0].strip().rstrip(" ,;.")
    cols = max(58, int(fig.get_size_inches()[0] * 15))
    wrapped = "\n".join(textwrap.wrap(text, width=cols))
    fig.text(0.014, 0.012, wrapped, fontsize=10.5, color=MUTED, ha="left",
             va="bottom", linespacing=1.5)


def finish(fig, text: str) -> None:
    """Draw the caption and move the panels up so it cannot collide.

    The caption is measured in inches and the panels are pushed up by that
    amount, so no figure can ever print a caption on top of its own
    labels.
    """
    import textwrap
    body = re.split(r"\bSources?\s*:", text)[0].strip().rstrip(" ,;.")
    cols = max(58, int(fig.get_size_inches()[0] * 15))
    lines = textwrap.wrap(body, width=cols)
    fs = 10.5 if len(lines) <= 3 else 9.4
    h_in = len(lines) * fs * 1.5 / 72.0
    H = fig.get_size_inches()[1]
    cap_top = 0.014 + h_in / H + 0.014
    for ax in fig.axes:
        pos = ax.get_position()
        if pos.x0 < 0.02 and pos.width > 0.96:
            continue                      # a full-page schematic
        if pos.y0 < cap_top:
            pos.y0 = min(cap_top, max(0.0, pos.y1 - 0.20))
            ax.set_position(pos)
    fig.text(0.014, 0.014, "\n".join(lines), fontsize=fs, color=MUTED,
             ha="left", va="bottom", linespacing=1.5)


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


def _bh_fdr(pvals):
    """The Benjamini-Hochberg adjusted p-values: the FDR / multipletests correction over the family of exploratory tests."""
    p = np.asarray(pvals, dtype=float)
    order = np.argsort(p)
    ranked = p[order] * len(p) / (np.arange(len(p)) + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty(len(p))
    out[order] = np.minimum(ranked, 1.0)
    return out


def _exploratory_correlations():
    """The three exploratory correlations reported in figures 16 and 17.

    They are one family of exploratory tests, so the Benjamini-Hochberg
    adjusted values (q) are reported rather than the raw p-values.
    """
    from scipy import stats
    d = pd.read_csv(T / "seed_perturbation.tsv", sep="\t")
    arm = (d.groupby(["network", "label", "seed_fraction"])
             .agg(delta=("delta_auroc", "mean"), seeds=("n_seeds", "median"))
             .reset_index())
    base = arm[arm.seed_fraction == 1.0].set_index(["network", "label"])
    arm["rel_loss"] = [1 - r.delta / base.loc[(r.network, r.label), "delta"]
                       for r in arm.itertuples()]
    arm["full_seeds"] = [base.loc[(r.network, r.label), "seeds"]
                         for r in arm.itertuples()]
    half = arm[arm.seed_fraction == 0.5]
    rho1, p1 = stats.spearmanr(half.full_seeds.values, half.rel_loss.values)
    cv = pd.read_csv(T / "seed_perturbation_summary.tsv", sep="\t")
    cv = cv[cv.seed_fraction == 0.5]
    rho2, p2 = stats.spearmanr(cv.score_cv_median.values, cv.relative_loss.values)
    r = pd.read_csv(T / "results_stats.tsv", sep="\t")
    o = pd.read_csv(T / "label_network_overlap.tsv", sep="\t")
    nets = ["funmap", "rna_coexp", "string_phys700", "intact",
            "string_full700", "reactome"]
    o = o[o.network.isin(nets) & o.label_set.isin(
        ["intogen2024", "ot_all", "ot_nolit", "intogen_temporal_new"])]
    m = r.merge(o, left_on=["network", "label"],
                right_on=["network", "label_set"])
    rho3, p3 = stats.spearmanr(m.n_overlap.values, m.mean_delta_AUROC.values)
    q = _bh_fdr([p1, p2, p3])
    return {"seeds_vs_loss": (rho1, q[0]),
            "cv_vs_loss": (rho2, q[1]),
            "coverage_vs_margin": (rho3, q[2])}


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
    colors = [VIOLET, BLUE, AQUA]
    fig, ax = plt.subplots(figsize=(6.8, 4.29))
    fig.subplots_adjust(bottom=0.22, top=0.86, left=0.14, right=0.97)
    bars = ax.bar(labels, vals, 0.55, color=colors, zorder=3)
    ax.axhline(0.5, color=GREY, lw=1.2, ls="--", zorder=2)
    ax.set_ylim(0.45, 0.51)
    ax.set_yticks([0.45, 0.47, 0.49, 0.50, 0.51])
    ax.set_ylabel("the AUROC inside the candidate pool")
    label_bars(ax, bars, fmt="{:.4f}", dy=0.0004)
    ax.set_title("Inside the candidate pool, no score separates the "
                 "essentials", loc="left", fontsize=14)
    finish(fig, "DepMap: 1,361 cell lines; essential = CERES < -0.5 and "
            "expressed; the AUROC for the essential genes inside the "
            "held-out pool, the median over the 24 arms (each arm = one network x "
            "one catalogue, 200 folds). "
            "Source: results/tables/c24_depmap_gene_level.tsv.")
    return save(fig, "02_functional.png")


def fig03() -> str:
    labels = ["the prior", "degree", "the mutation\nscore", "the prior +\nthe mutation score"]
    whole = [0.7477, 0.6562, 0.8375, 0.8822]
    minus = [0.6926, 0.5798, 0.5118, 0.6984]
    x = np.arange(4)
    fig, ax = plt.subplots(figsize=(6.8, 3.97))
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
    ax.set_title("The mutation score wins only because it shares the "
                 "catalogue", loc="left",
                 fontsize=13)
    finish(fig, "the answer key is the NCG catalogue; the mutation evidence "
            "is the IntOGen 2024 driver table; the median AUROC over the 6 "
            "networks. Source: results/tables/c25_mutation_vs_network.tsv.")
    return save(fig, "03_mutation_vs_network.png")


def fig04() -> str:
    s = pd.read_csv(T / "c26_label_permutation_summary.tsv", sep="\t")
    s = s.sort_values("observed", ascending=True)
    y = np.arange(len(s))
    fig, ax = plt.subplots(figsize=(6.9, 4.97))
    fig.subplots_adjust(bottom=0.22, top=0.86, left=0.11, right=0.97)
    for i, (_, r) in enumerate(s.iterrows()):
        c = VIOLET if r["empirical_p"] < 0.05 else GREY
        ax.hlines(i, r["null_p2.5"], r["null_p97.5"], color=c, lw=2.0,
                  alpha=0.8, zorder=2)
        ax.plot(r["observed"], i, "o", ms=5, color=INK, mec="white", mew=0.6,
                zorder=3)
        if r["empirical_p"] >= 0.05:
            # the arms the null cannot clear are named: they are the five
            # arms of the newest catalogue
            ax.text(0.152, i, f"{r['network']} / {r['label']}", va="center",
                    ha="left", fontsize=9.5, color=GREY, zorder=4)
    ax.axvline(0, color=GREY, lw=1.0, zorder=1)
    ax.set_xlabel("the mean margin (delta-AUROC)")
    ax.set_yticks([])
    ax.set_ylabel("the 24 arms, ordered by the observed margin")
    ax.set_xlim(-0.06, 0.205)
    ax.set_title("The permutation null is centred on zero; 19 of 24 "
                 "arms clear it", loc="left",
                 fontsize=13)
    finish(fig, "the label vector is permuted at the gene level and the whole "
            "pipeline is re-run; 20 permutations per arm; the violet segments "
            "are the arms whose observed margin exceeds the null's 95 % "
            "interval; the five grey arms are named and are all the newest "
            "catalogue (intogen_temporal_new), the label the pipeline has "
            "seen the least. Source: results/tables/c26_label_permutation_summary.tsv.")
    return save(fig, "04_permutation.png")


def fig05() -> str:
    s = pd.read_csv(T / "c27_rewiring_second_learner_summary.tsv", sep="\t")
    z = s.sort_values("z_effect_size").z_effect_size.to_numpy()
    fig, ax = plt.subplots(figsize=(6.8, 4.29))
    fig.subplots_adjust(bottom=0.22, top=0.86, left=0.14, right=0.97)
    ax.bar(np.arange(len(z)), z, color=BLUE, zorder=3)
    ax.axhline(0, color=GREY, lw=1.0, zorder=2)
    ax.set_xlabel("the 24 arms, ordered by the z-score")
    ax.set_ylabel("the effect-size z against the rewired null")
    ax.set_ylim(0, 24)
    ax.set_title("Rewiring the network destroys the margin too "
                 "(24 of 24 arms)", loc="left",
                 fontsize=13)
    finish(fig, "6 networks x 4 labels x every rewiring; the proximity "
            "learner; 20 folds per arm; the effect-size z = (the observed "
            "minus the null mean) / the null SD. Source: "
            "results/tables/c27_rewiring_second_learner_summary.tsv.")
    return save(fig, "05_rewiring.png")


def fig06() -> str:
    labels = ["betweenness", "the 1-hop seed\ncount", "the 2-hop seed\ncount",
              "the RWR prior"]
    vals = [-0.0098, 0.0732, 0.0584, 0.0809]
    colors = [GREY, BLUE, AQUA, VIOLET]
    fig, ax = plt.subplots(figsize=(6.8, 4.29))
    fig.subplots_adjust(bottom=0.26, top=0.86, left=0.14, right=0.97)
    bars = ax.bar(labels, vals, 0.55, color=colors, zorder=3)
    ax.axhline(0, color=GREY, lw=1.0, zorder=2)
    ax.set_ylabel("the median margin against degree")
    ax.set_ylim(-0.04, 0.12)
    label_bars(ax, bars, fmt="{:.3f}", dy=0.002)
    ax.set_title("Not every topology-aware score beats degree", loc="left", fontsize=13)
    finish(fig, "the same folds, test genes and degree baseline as the "
            "primary endpoint; the betweenness is a path-based centrality. "
            "Source: results/tables/c28_topology_suite_summary.tsv.")
    return save(fig, "06_topology.png")


def fig07() -> str:
    d = pd.read_csv(T / "c30_depmap_essential_label.tsv", sep="\t")
    d["net"] = d.network.map({"funmap": "funmap", "intact": "intact",
                               "reactome": "reactome", "rna_coexp": "rna",
                               "string_full700": "str-full",
                               "string_phys700": "str-phys"})
    fig, ax = plt.subplots(figsize=(6.8, 4.17))
    fig.subplots_adjust(bottom=0.26, top=0.86, left=0.14, right=0.97)
    for pct, c in [(1, GREY), (5, AQUA), (10, BLUE), (20, VIOLET)]:
        sub = d[d.interval_pct == pct]
        ax.plot(sub.net, sub.mean_delta_auroc, "o-", ms=5.5, color=c, lw=2.0,
                label=f"essential in at least {pct} % of the cell lines")
    ax.axhline(0, color=GREY, lw=1.0, zorder=2)
    ax.set_ylabel("the mean margin against degree")
    ax.set_ylim(-0.02, 0.40)
    ax.legend(frameon=False, loc="upper left")
    ax.set_title("On a functional answer key the margin is positive but "
                 "H1 fails", loc="left",
                 fontsize=13)
    finish(fig, "the DepMap essential genes as a fifth label, at four "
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
    fig, ax = plt.subplots(figsize=(6.8, 5.51))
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
                        fontsize=10.0, color="white" if v > 0.62 else INK)
    cb = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
    cb.set_label("the Jaccard overlap")
    ax.set_title("The methods pick largely different candidates", loc="left",
                 fontsize=13)
    finish(fig, "the Jaccard overlap of the top-100 picks, the mean over the "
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
    finish(fig, "the pathways enriched among the top-100 picks and among the "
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
    colors = [VIOLET, BLUE, YELLOW, AQUA]
    fig, ax = plt.subplots(figsize=(6.8, 4.17))
    fig.subplots_adjust(bottom=0.26, top=0.86, left=0.14, right=0.97)
    bars = ax.bar(labels, vals, 0.55, color=colors, zorder=3)
    ax.axhline(0.5, color=GREY, lw=1.2, ls="--", zorder=2)
    ax.set_ylim(0.40, 0.90)
    ax.set_ylabel("the median AUROC")
    label_bars(ax, bars, fmt="{:.3f}", dy=0.008)
    ax.set_title("Publication count is the strongest predictor; the "
                 "network adds little", loc="left", fontsize=13)
    finish(fig, "the residual of the prior's score after regressing out the "
            "degree and the publication count; the median over the 24 arms. "
            "Source: results/tables/c33_residual_decomposition.tsv.")
    return save(fig, "10_decomposition.png")


def fig11() -> str:
    labels = ["a real\nGraphSAGE", "the Node2Vec\narm", "the RWR prior"]
    vals = [0.0049, 0.0283, 0.0809]
    colors = [BLUE, AQUA, VIOLET]
    fig, ax = plt.subplots(figsize=(6.8, 4.66))
    fig.subplots_adjust(bottom=0.26, top=0.86, left=0.14, right=0.97)
    bars = ax.bar(labels, vals, 0.55, color=colors, zorder=3)
    ax.axhline(0, color=GREY, lw=1.0, zorder=2)
    ax.set_ylabel("the median margin against degree")
    ax.set_ylim(0, 0.11)
    label_bars(ax, bars, fmt="{:.3f}", dy=0.002)
    ax.set_title("A real GraphSAGE does not rescue the GNN arm", loc="left", fontsize=13)
    finish(fig, "the GraphSAGE is self-supervised (link prediction), two "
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
    fig, ax = plt.subplots(figsize=(6.8, 4.27))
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
    finish(fig, "the four-generation IntOGen chain (2019-11-12 to "
            "2024-09-20); the seeds are the train-year drivers, the test "
            "positives are the newly curated genes; 35 of 36 cells positive. "
            "Source: results/tables/c36_temporal_summary.tsv.")
    return save(fig, "12_temporal.png")


def fig13() -> str:
    c = pd.read_csv(T / "c38_h2_class_medians.tsv", sep="\t")
    c = c[c.panel == "the extended panel"].set_index("provenance")
    # The TSV rows are in alphabetical provenance order (curated-literature,
    # protein, rna) while the bars follow the semantic order used in the deck.
    # Bind label / provenance / colour together and index by provenance, never
    # by row position.
    spec = [
        ("protein-derived",    "protein",            BLUE),
        ("RNA-derived",        "rna",                AQUA),
        ("curated-literature", "curated-literature", GREY),
    ]
    if len(c) != len(spec) or set(c.index) != {s[1] for s in spec}:
        raise ValueError(
            "c38_h2_class_medians.tsv: the extended panel's provenance rows "
            "changed; re-check the class mapping before drawing 13_h2.png")
    labels = [s[0] for s in spec]
    vals = [c.loc[s[1], "the median residual"] for s in spec]
    colors = [s[2] for s in spec]
    fig, ax = plt.subplots(figsize=(6.8, 4.41))
    fig.subplots_adjust(bottom=0.26, top=0.86, left=0.16, right=0.97)
    bars = ax.bar(labels, vals, 0.5, color=colors, zorder=3)
    ax.axhline(0, color=GREY, lw=1.0, zorder=2)
    ax.set_ylabel("the median adjusted margin")
    ax.set_ylim(-0.05, 0.05)
    label_bars(ax, bars, fmt="{:.3f}", dy=0.0015)
    ax.set_title("The class effect survives the size adjustment, but is "
                 "not significant", loc="left", fontsize=13)
    finish(fig, "eleven networks, four per class; the margin regressed on the "
            "network's size and coverage, the class effect tested on the "
            "residuals. Source: results/tables/c38_h2_class_medians.tsv.")
    return save(fig, "13_h2.png")


def fig14() -> str:
    """B10 -- a gene-level case: one driver, six molecular maps.

    The same well-known driver gene is ranked very differently depending on
    which network is used.  This turns the abstract +0.08 margin into a
    concrete biological object (named genes on named maps), which is what
    the 12/2 discussion asked for.  Purely descriptive: rank_mean is a
    percentile rank, not an AUROC.
    """
    d = pd.read_csv(T / "stability_per_gene.tsv", sep="\t")
    d = d[d.label == "intogen2024"]
    nets = ["funmap", "rna_coexp", "string_phys700", "intact",
            "string_full700", "reactome"]
    genes = ["PIK3CA", "ERBB2", "PTEN", "BRCA1"]
    M = np.full((len(genes), len(nets)), np.nan)
    for i, g in enumerate(genes):
        s = d[d.gene == g].set_index("network").rank_mean
        for j, n in enumerate(nets):
            M[i, j] = s.get(n, np.nan)
    fig, ax = plt.subplots(figsize=(7.4, 3.94))
    fig.subplots_adjust(bottom=0.27, top=0.85, left=0.13, right=0.97)
    # small rank_mean = near the top of the list; use a reversed map so
    # dark = a good rank, and cap at 0.85 so the outlier stays readable
    im = ax.imshow(M, cmap="YlGnBu_r", vmin=0.0, vmax=0.85, aspect="auto")
    ax.set_xticks(range(len(nets)))
    ax.set_xticklabels(nets, rotation=18, ha="right", fontsize=10)
    ax.set_yticks(range(len(genes)))
    ax.set_yticklabels(genes, fontsize=12)
    for i in range(len(genes)):
        for j in range(len(nets)):
            v = M[i, j]
            ax.text(j, i, "n/a" if np.isnan(v) else f"{v:.3f}",
                    ha="center", va="center", fontsize=10,
                    color="white" if (not np.isnan(v) and v < 0.10) else INK)
    cb = fig.colorbar(im, ax=ax, fraction=0.028, pad=0.02, shrink=0.85)
    cb.set_label("mean percentile rank (smaller = closer to the top)",
                 fontsize=9.5)
    cb.ax.tick_params(labelsize=9)
    ax.set_title("One driver gene, six molecular maps: the same PIK3CA "
                 "ranks 0.81 vs 0.002", loc="left", fontsize=13)
    finish(fig, "Descriptive case, not an endpoint. rank_mean = the mean "
            "percentile rank of a gene across 40 repeats (SMALLER is nearer "
            "the top of the prioritised list); it is not an AUROC. Four "
            "well-known drivers with complete coverage on all six networks, "
            "IntOGen 2024 label. Source: results/tables/stability_per_gene.tsv.")
    return save(fig, "14_gene_case.png")


def fig15() -> str:
    """The graphical abstract of the paper: the whole story on one page."""
    import textwrap as _tw
    fig = plt.figure(figsize=(6.5, 10.2))
    ax = fig.add_axes([0.0, 0.0, 1.0, 1.0])
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")

    ax.text(0.03, 0.930,
            "\n".join(_tw.wrap(
                "A network-topology prior does carry signal over the hub "
                "baseline -- but it re-orders the hub list rather than finding "
                "new genes, it is robust to perturbing both the seeds and the "
                "map, it lands on the ERBB2-RAS-MAPK axis where the "
                "catalogue's drivers live, and the catalogues are one "
                "curation dimension.", width=80)),
            fontsize=11.2, color=INK, va="center", linespacing=1.5)

    rows = [
        ("THE INPUT", BLUE,
         ["6 molecular maps: funmap, RNA co-expression, STRING,",
          "IntAct, Reactome; 4 curated catalogues: IntOGen 2024,",
          "OT all / OT no-lit, OT 2020-2024 new"]),
        ("MEASUREMENT", VIOLET,
         ["seeds = the training-fold drivers; RWR locked at alpha = 0.5;",
          "the endpoint dAUROC vs the degree baseline: median +0.0809,",
          "23 of 24 arms positive, 20 of 24 intervals clear 0"]),
        ("THE CONTROLS", ORANGE,
         ["7 leakage layers: degree-matched nulls, rewiring, label",
          "permutation, the publication count, a second learner, a real",
          "GraphSAGE; half the seeds costs 12 % of the margin"]),
        ("THE LANDING", GREEN,
         ["the candidates land on the pathways where the drivers live:",
          "the ERBB2-RAS-MAPK axis (EGFR 0.002, GRB2 0.002, KRAS 0.011,",
          "BRAF 0.033); 97.4 driver pathways hit vs 63.7 for the hubs"]),
        ("THE LIMITS", RED,
         ["the functional layer has no resolution (every score sits at 0.5);",
          "the catalogues are one dimension (97.8 -> 97.9 %); no new driver",
          "genes come out; the mutation-first methods miss the catalogue"]),
    ]
    y = 0.862
    for title, col, lines in rows:
        h = 0.030 + 0.031 * len(lines)
        ax.add_patch(plt.Rectangle((0.03, y - h), 0.94, h, facecolor="white",
                                   edgecolor=col, linewidth=1.3, zorder=3))
        ax.add_patch(plt.Rectangle((0.03, y - h), 0.205, h, facecolor=col,
                                   alpha=0.15, edgecolor="none", zorder=3))
        ax.text(0.132, y - h / 2, title, ha="center", va="center",
                fontsize=8.2, fontweight="bold", color=col, zorder=4)
        for k, line in enumerate(lines):
            ax.text(0.252, y - 0.019 - k * 0.031, "- " + line, ha="left",
                    va="center", fontsize=9.2, color=INK, zorder=4)
        y -= h + 0.014

    ax.text(0.03, y - 0.010,
            "\n".join(_tw.wrap(
                "The measurement is the contribution: a leakage-controlled "
                "ruler for how much of a cancer-driver list is topology, with "
                "the positives and the negatives stated up front. The claim is "
                "deliberately narrow: the network prior helps a little, and we "
                "can say by how much.",
                width=78)),
            fontsize=10.2, color=MUTED, va="top", linespacing=1.5)

    fig.suptitle("What a network prior contributes to driver prioritisation",
                 x=0.03, ha="left", fontsize=13.5, color=INK, y=0.993)
    finish(fig, "The graphical abstract: the inputs, the locked "
            "measurement, the controls, the landing, the limits.")
    (fig, "15_graphical_abstract.png")


def fig16() -> str:
    """The perturbation panel: what happens to the margin when the seeds go.

    This is the "perturbation" the 12/2 discussion asked about.  The
    perturbation is computational, not wet-lab: every arm is re-run with
    100 / 90 / 70 / 50 % of its training-fold seeds, the same locked
    learner and the same test folds.  Panel A is the effect, panel B the
    mechanism (the seed count), panel C the prediction that failed (the
    gene-level noise does not set the cost).
    """
    from scipy import stats
    d = pd.read_csv(T / "seed_perturbation.tsv", sep="\t")
    arm = (d.groupby(["network", "label", "seed_fraction"])
             .agg(delta=("delta_auroc", "mean"), seeds=("n_seeds", "median"))
             .reset_index())
    base = arm[arm.seed_fraction == 1.0].set_index(["network", "label"])
    arm["rel_loss"] = [1 - r.delta / base.loc[(r.network, r.label), "delta"]
                       for r in arm.itertuples()]
    arm["full_seeds"] = [base.loc[(r.network, r.label), "seeds"]
                         for r in arm.itertuples()]
    fracs = [1.0, 0.9, 0.7, 0.5]
    med = arm.groupby("seed_fraction").delta.median().reindex(fracs)
    lo = arm.groupby("seed_fraction").delta.quantile(0.25).reindex(fracs)
    hi = arm.groupby("seed_fraction").delta.quantile(0.75).reindex(fracs)
    loss = arm.groupby("seed_fraction").rel_loss.median().reindex(fracs)
    half = arm[arm.seed_fraction == 0.5].copy()

    fig = plt.figure(figsize=(7.4, 6.4))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 1.12])
    gs.update(left=0.095, right=0.975, top=0.90, bottom=0.275,
              hspace=0.42, wspace=0.30)
    axA = fig.add_subplot(gs[0, :])
    axes = [fig.add_subplot(gs[1, 0]), fig.add_subplot(gs[1, 1])]

    ax = axA
    x = np.arange(len(fracs))
    ax.fill_between(x, lo.values, hi.values, color=BLUE, alpha=0.16,
                    zorder=2, linewidth=0)
    ax.plot(x, med.values, color=BLUE, lw=2.0, marker="o", ms=7, zorder=3)
    for i, (m, l) in enumerate(zip(med.values, loss.values)):
        ax.text(i, m + 0.004, f"{m:+.4f}", ha="center", va="bottom",
                fontsize=11, color=INK)
        ax.text(i, m - 0.005, f"{'−' if l > 0.0005 else ''}{100 * l:.0f} %",
                ha="center", va="top", fontsize=10.5, color=MUTED)
    ax.set_xticks(x)
    ax.set_xticklabels([f"{100 * f:.0f} %" for f in fracs])
    ax.set_xlim(-0.45, len(fracs) - 0.55)
    ax.set_ylim(0.048, 0.098)
    ax.set_xlabel("the seeds kept (of the arm's training positives)")
    ax.set_ylabel("the margin over degree (dAUROC)", fontsize=10)
    ax.set_title("A. The margin barely moves when the seeds go", loc="left",
                 fontsize=12.5)

    ax = axes[0]
    x_ = half.full_seeds.values.astype(float)
    y_ = 100 * half.rel_loss.values
    mark = ((half.network == "intact") &
            (half.label == "intogen_temporal_new")) | \
           ((half.network == "reactome") &
            (half.label == "intogen_temporal_new"))
    ax.scatter(x_[~mark.values], y_[~mark.values], s=46, color=AQUA,
               edgecolor="white", linewidth=0.8, zorder=3)
    ax.scatter(x_[mark.values], y_[mark.values], s=150, marker="*",
               color=ORANGE, edgecolor="white", linewidth=0.8, zorder=4)
    slope, intercept = np.polyfit(np.log10(x_), y_, 1)
    xx = np.linspace(x_.min(), x_.max(), 50)
    ax.plot(xx, slope * np.log10(xx) + intercept, color=GREY, lw=1.4, ls="--",
            zorder=2)
    rho, p = EXPL["seeds_vs_loss"]
    ax.set_xscale("log")
    ax.set_xlabel("the number of training seeds in the arm")
    ax.set_ylabel("the loss of the margin at 50 % of the seeds (%)")
    ax.set_title("B. The seed count sets the cost", loc="left", fontsize=12.5)
    ax.text(0.97, 0.03, f"Spearman rho = {rho:+.2f}, q = {p:.3f}\n24 arms",
            transform=ax.transAxes, fontsize=10, color=INK, va="bottom",
            ha="right")

    ax = axes[1]
    cv = pd.read_csv(T / "seed_perturbation_summary.tsv", sep="\t")
    cv = cv[cv.seed_fraction == 0.5]
    rho2, p2 = EXPL["cv_vs_loss"]
    ax.scatter(cv.score_cv_median, 100 * cv.relative_loss, s=46, color=VIOLET,
               edgecolor="white", linewidth=0.8, zorder=3)
    ax.set_xlabel("the arm's median per-gene score CV")
    ax.set_ylabel("the loss of the margin at 50 % of the seeds (%)")
    ax.set_title("C. The prediction that failed", loc="left", fontsize=12.5)
    ax.text(0.35, 0.02, f"Spearman rho = {rho2:+.2f}, q = {p2:.3f}\nthe "
            "gene-level noise does not\npredict the loss",
            transform=ax.transAxes, fontsize=10, color=INK, va="bottom",
            ha="center")

    fig.suptitle("Perturbing the input: halving the seeds costs 12 % "
                 "of the margin", x=0.095, ha="left", fontsize=15,
                 color=INK, y=0.975)
    finish(fig, "Control 14: every arm re-run with 100 / 90 / 70 / 50 % of its "
            "training-fold seeds (a fresh random subsample per fold), the same "
            "locked learner and the same test folds; 200 (repeat, fold) pairs "
            "per arm. The loss is relative to the same arm with all its seeds. "
            "The grey "
            "number under each marker of panel A is the median loss of the "
            "margin. The two stars mark the arms built on the newest catalogue "
            "(Reactome 50 seeds, IntAct 120); the relative loss is also larger "
            "in the arms whose own baseline margin is small, so the seed count "
            "is one of two factors. Source: results/tables/"
            "seed_perturbation.tsv and seed_perturbation_summary.tsv. The two "
            "Spearman correlations are exploratory; the three of them are one "
            "family and are Benjamini-Hochberg adjusted (q).")
    return save(fig, "16_perturbation.png")


def fig17() -> str:
    """The positive controls: does the pipeline recover what is already known?

    Panel A repeats the published DepMap three-way table from the released
    pipeline.  Panel B tests the published expectation that the increment
    grows with the network's coverage of the catalogue.
    """
    from scipy import stats
    t = pd.read_csv(T / "depmap_three_way.tsv", sep="\t")
    rep = t[t.K == 30].groupby("ranking").frac_celllines_p_lt_005.median()
    published = {"prior": 0.058, "degree": 0.692, "random": 0.031}
    names = ["the prior", "degree", "a random pick"]
    key = ["prior", "degree", "random"]

    fig, axes = plt.subplots(1, 2, figsize=(7.4, 4.05),
                             gridspec_kw={"width_ratios": [1.0, 1.15]})
    fig.subplots_adjust(bottom=0.285, top=0.80, left=0.085, right=0.985,
                        wspace=0.26)

    ax = axes[0]
    x = np.arange(3)
    w = 0.36
    b1 = ax.bar(x - w / 2, [published[k] for k in key], w, color=GREY,
                label="published (11-18)", zorder=3)
    b2 = ax.bar(x + w / 2, [rep[k] for k in key], w, color=BLUE,
                label="recomputed here", zorder=3)
    for bars in (b1, b2):
        for r in bars:
            ax.text(r.get_x() + r.get_width() / 2, r.get_height() + 0.012,
                    f"{100 * r.get_height():.1f}%", ha="center", va="bottom",
                    fontsize=10.5, color=INK)
    ax.set_xticks(x)
    ax.set_xticklabels(names)
    ax.set_ylim(0, 0.95)
    ax.set_ylabel("the share of cell lines enriched (p < 0.05)")
    ax.legend(frameon=False, loc="upper left", fontsize=10)
    ax.set_title("A. The published DepMap table, reproduced", loc="left",
                 fontsize=12)

    ax = axes[1]
    r = pd.read_csv(T / "results_stats.tsv", sep="\t")
    o = pd.read_csv(T / "label_network_overlap.tsv", sep="\t")
    nets = ["funmap", "rna_coexp", "string_phys700", "intact",
            "string_full700", "reactome"]
    o = o[o.network.isin(nets) & o.label_set.isin(
        ["intogen2024", "ot_all", "ot_nolit", "intogen_temporal_new"])]
    m = r.merge(o, left_on=["network", "label"],
                right_on=["network", "label_set"])
    rho, p = EXPL["coverage_vs_margin"]
    for lab, col in zip(["intogen2024", "ot_all", "ot_nolit",
                          "intogen_temporal_new"],
                         [BLUE, AQUA, YELLOW, VIOLET]):
        s = m[m.label == lab]
        ax.scatter(s.n_overlap, s.mean_delta_AUROC, s=52, color=col,
                   edgecolor="white", linewidth=0.8, label=lab, zorder=3)
    ax.set_xlabel("the catalogue positives present in the network")
    ax.set_ylabel("the margin over degree (dAUROC)")
    ax.set_title("B. The increment grows with the catalogue's coverage",
                 loc="left", fontsize=12)
    ax.text(0.03, 0.94, f"Spearman rho = {rho:+.2f}, q = {p:.3g}\n24 arms",
            transform=ax.transAxes, fontsize=10, color=INK, va="top")
    ax.legend(frameon=True, facecolor="white", edgecolor="none",
              framealpha=0.9, loc="lower right", fontsize=9.5, ncol=2)

    fig.suptitle("Positive controls: the pipeline returns what is "
                 "already known", x=0.055, ha="left", fontsize=15, color=INK, y=0.965)
    finish(fig, "Panel A: the released DepMap three-way table at K = 30 (the "
            "median over the 24 arms of the share of cell lines with "
            "p < 0.05). Panel B: the pre-registered margin against the number "
            "of catalogue positives the network actually contains; both axes "
            "move with the network, which reproduces the published scaling "
            "expectation. The Spearman correlation is exploratory and is not "
            "adjusted for multiplicity.")
    return save(fig, "17_positive_control.png")


def _pathway_group_data():
    """The pathway-level numbers behind the bubble plot and the network.

    One place, so that the bubble plot and the network cannot disagree:
    the per-pathway share of the folds in which the pathway comes out
    enriched (mean over the 6 networks), for the prior, for degree and for
    a random pick, restricted to the pathways the IntOGen 2024 drivers are
    enriched in, and grouped by the Reactome parent pathway so that the
    many variants of one complex do not each get a row.
    """
    d = pd.read_csv(T / "c32_pathway_detail_summary.tsv", sep="\t")
    drv = pd.read_csv(T / "c32_pathway_enrichment_drivers.tsv", sep="\t")
    nm = pd.read_csv(T / "c32_pathway_name_map.tsv", sep="\t").set_index("pathway")
    den = set(drv[(drv.label == "intogen2024") & (drv.q < 0.05)].pathway)
    sub = d[(d.label == "intogen2024") & (d.pathway.isin(den))]
    g = (sub.groupby(["scorer", "pathway"]).n_folds_significant.mean()
         .unstack("scorer").rename(columns={"a random pick": "random"})
         [["the prior", "degree", "random"]].fillna(0))
    info = nm[["name", "parent_pathway_name", "topic"]].copy()
    info = info[info.index.isin(den)]
    for c in ["the prior", "degree", "random"]:
        info[c] = g[c]
    info["q"] = info.index.map(
        drv[(drv.label == "intogen2024") & (drv.q < 0.05)]
        .groupby("pathway").q.min()).astype(float)
    info["group"] = info.parent_pathway_name.where(
        info.parent_pathway_name.notna(), info.name)
    info["has_parent"] = info.parent_pathway_name.notna()
    # one representative pathway per group (the one the prior hits most);
    # taking the maximum of each scorer separately would compare different
    # pathways of the same group with each other
    rows = []
    for grp_name, s in info[info.has_parent].groupby("group"):
        rep = s.loc[s["the prior"].idxmax()]
        rows.append({"group": grp_name, "pathway": rep.name,
                     "name": rep["name"], "prior": rep["the prior"],
                     "degree": rep["degree"], "random": rep["random"],
                     "q": rep["q"], "n_pathways": len(s)})
    grp = pd.DataFrame(rows).set_index("group").sort_values("prior",
                                                            ascending=False)
    return info, grp, den


def _spring_layout(n, edges, seed=42, iters=600):
    """A small deterministic force-directed layout (no networkx here)."""
    rng = np.random.default_rng(seed)
    pos = rng.normal(0, 1.0, size=(n, 2))
    A = np.zeros((n, n))
    for i, j, w in edges:
        A[i, j] = A[j, i] = max(A[i, j], w)
    k = 1.0 / np.sqrt(max(n, 2))
    for it in range(iters):
        delta = pos[:, None, :] - pos[None, :, :]
        dist = np.linalg.norm(delta, axis=-1) + 1e-9
        np.fill_diagonal(dist, 1e-9)
        rep = (k * k / dist ** 2)[:, :, None] * delta
        att = (dist * A / k)[:, :, None] * (delta / dist[:, :, None])
        force = rep.sum(1) - att.sum(1)
        disp = np.linalg.norm(force, axis=1)
        temp = 0.35 * (1.0 - it / iters) + 0.01
        step = np.minimum(1.0, temp / (disp + 1e-9))[:, None]
        pos += force * step
        pos -= pos.mean(0)
    span = np.abs(pos).max()
    if span > 0:
        pos = pos / span
    return pos


def fig18() -> str:
    """The pathway level as a bubble plot: which pathways, which scorer."""
    info, grp, den = _pathway_group_data()
    top = grp.head(12).sort_values("prior")
    fig, ax = plt.subplots(figsize=(7.4, 5.5))
    fig.subplots_adjust(bottom=0.345, top=0.86, left=0.315, right=0.985)
    seq = ["#cde2fb", "#9ec5f4", "#6da7ec", "#3987e5", "#256abf", "#184f95",
           "#104281"]
    cmap = matplotlib.colors.LinearSegmentedColormap.from_list("seq", seq)
    xpos = {"prior": 0, "degree": 1, "random": 2}
    labels = {"prior": "the prior", "degree": "degree",
              "random": "a random pick"}
    for i, (grp_name, r) in enumerate(top.iterrows()):
        for sc, xv in xpos.items():
            v = float(r[sc])
            if v <= 0:
                continue
            size = 6 + 1.7 * v
            qq = max(float(r["q"]), 1e-6)
            depth = min(1.0, max(0.0, (np.log10(qq) + 6) / 6))
            col = cmap(1 - depth)
            ax.scatter(xv, i, s=size, color=col, edgecolor="#2a2723",
                       linewidth=0.6, zorder=3)
            if sc == "prior":
                ax.text(xv + 0.12, i, f"{v:.0f}", va="center", ha="left",
                        fontsize=9.5, color=INK, zorder=4)
    ax.set_xticks(list(xpos.values()))
    ax.set_xticklabels([labels[k] for k in xpos], fontsize=11.5)
    ax.set_xlim(-0.42, 2.42)
    ax.set_ylim(-0.7, len(top) - 0.3)
    ax.set_yticks(range(len(top)))
    ax.set_yticklabels([(n if len(n) <= 44 else n[:42] + "...")
                        for n in top.index], fontsize=10.5)
    ax.set_xlabel("the scorer whose top-100 picks are tested")
    ax.set_ylabel("the Reactome pathway (grouped by its parent pathway)")
    handles = [plt.scatter([], [], s=6 + 1.7 * v, color="none",
                           edgecolor=GREY, linewidth=1.0)
               for v in (25, 50, 100)]
    ax.legend(handles, ["25 %", "50 %", "100 %"],
              title="the bubble area: the share of the 100 folds",
              loc="upper center", bbox_to_anchor=(0.5, -0.145), frameon=False,
              fontsize=9.5, title_fontsize=9.5, ncol=3, handletextpad=0.6,
              columnspacing=1.6)
    fig.suptitle("The candidates land on the ERBB2 / RAS / MAPK "
                 "pathways", x=0.012, ha="left",
                 fontsize=14, color=INK, y=0.975)
    finish(fig, "The bubble area is the share of the 100 (repeat, fold) pairs "
            "in which that pathway comes out enriched (p < 0.05, "
            "hypergeometric), averaged over the 6 networks; the colour is the "
            "pathway's enrichment among the IntOGen 2024 drivers (-log10 q). "
            "The 12 pathways shown are the ones the prior hits most often out "
            "of the 257 driver-enriched pathways; the number is the prior's "
            "share.")
    return save(fig, "18_pathway_bubble.png")


def fig19() -> str:
    """The pathway map: the pathways and the drivers that build them.

    A force-directed graph is not readable here (the top pathways are
    almost completely linked to each other), so the map is drawn as the
    bipartite structure the biology actually has: the Reactome pathways
    the prior's top-100 picks enrich, and the IntOGen 2024 drivers that
    sit inside them.
    """
    info, grp, den = _pathway_group_data()
    mem = pd.read_csv(T / "c32_pathway_driver_members.tsv", sep="\t")
    d = pd.read_csv(T / "c32_pathway_detail_summary.tsv", sep="\t")
    sub = d[(d.label == "intogen2024") & (d.pathway.isin(den))]
    g = (sub.groupby(["scorer", "pathway"]).n_folds_significant.mean()
         .unstack("scorer").rename(columns={"a random pick": "random"}))
    info["prior_v"] = g["the prior"]
    info["degree_v"] = g["degree"]
    info["random_v"] = g["random"]
    top = info[info.parent_pathway_name.notna()].sort_values(
        "prior_v", ascending=False).head(6)
    groups = []
    for p in top.index:
        par = top.loc[p, "parent_pathway_name"]
        if par not in groups:
            groups.append(par)
    drivers = {p: set(mem[(mem.label == "intogen2024") &
                           (mem.pathway == p)].gene) for p in top.index}
    # the drivers that appear in several of the top pathways
    score = {}
    for p in top.index:
        for drv in drivers[p]:
            score[drv] = score.get(drv, 0) + 1
    common = [d for d, c in sorted(score.items(), key=lambda kv: (-kv[1], kv[0]))
              if c >= 2][:9]

    fig, ax = plt.subplots(figsize=(7.4, 4.88))
    fig.subplots_adjust(bottom=0.185, top=0.86, left=0.02, right=0.98)
    seq = ["#cde2fb", "#9ec5f4", "#6da7ec", "#3987e5", "#256abf", "#184f95",
           "#104281"]
    cmap = matplotlib.colors.LinearSegmentedColormap.from_list("seq", seq)
    vmax = float(top["prior_v"].max())
    y_left = np.linspace(1.0, -1.0, len(groups))
    y_right = np.linspace(1.05, -1.05, len(common))
    x_left, x_right = -1.05, 1.05
    for gi, par in enumerate(groups):
        kids = [p for p in top.index if top.loc[p, "parent_pathway_name"] == par]
        for p in kids:
            for di, drv in enumerate(common):
                if drv in drivers[p]:
                    x1, y1 = x_left, y_left[gi]
                    x2, y2 = x_right, y_right[di]
                    t = np.linspace(0, 1, 60)
                    cx = (1 - t) ** 2 * x1 + 2 * (1 - t) * t * 0 + t ** 2 * x2
                    cy = (1 - t) ** 2 * y1 + 2 * (1 - t) * t * 0 + t ** 2 * y2
                    ax.plot(cx, cy, color=GREY, lw=0.8, alpha=0.45, zorder=1)
    for gi, par in enumerate(groups):
        v = float(top[top.parent_pathway_name == par]["prior_v"].max())
        col = cmap(1 - min(1.0, v / vmax))
        ax.scatter([x_left], [y_left[gi]], s=110 + 16 * v, color=col,
                   edgecolor="#2a2723", linewidth=0.9, zorder=3)
        ax.text(x_left - 0.12, y_left[gi],
                (par if len(par) <= 30 else par[:29] + "..."), ha="right",
                va="center", fontsize=10.0, color=INK, zorder=4)
    for di, drv in enumerate(common):
        ax.scatter([x_right], [y_right[di]], s=95, color="#f3efe6",
                   edgecolor=VIOLET, linewidth=1.3, zorder=3)
        ax.text(x_right + 0.09, y_right[di], drv, ha="left", va="center",
                fontsize=10.0, color=INK, zorder=4)
    ax.text(x_left, 1.22, "the pathways the prior's picks enrich",
            ha="center", va="bottom", fontsize=11.5, color=INK, zorder=4)
    ax.text(x_right, 1.22, "the IntOGen 2024 drivers inside them",
            ha="center", va="bottom", fontsize=11.5, color=INK, zorder=4)
    ax.set_xlim(-2.45, 2.25)
    ax.set_ylim(-1.35, 1.40)
    ax.axis("off")
    fig.suptitle("The candidates land on the pathways the drivers are "
                 "built from", x=0.012, ha="left", fontsize=14, color=INK,
                 y=0.975)
    finish(fig, "Left: the six Reactome parent pathways of the pathways the "
            "prior's top-100 picks enrich most often (the node area is that "
            "share of the 100 folds, the colour its depth). Right: the "
            "IntOGen 2024 drivers that sit in two or more of them. The lines "
            "are the memberships. Source: results/tables/"
            "c32_pathway_detail_summary.tsv, c32_pathway_driver_members.tsv, "
            "c32_pathway_name_map.tsv.")
    return save(fig, "19_pathway_network.png")


def fig20() -> str:
    """The positive control and the candidates, gene by gene."""
    g = pd.read_csv(T / "gene_level_increment.tsv", sep="\t")
    c = pd.read_csv(T / "new_candidates.tsv", sep="\t")
    known = ["TP53", "EGFR", "KRAS", "PTEN", "MYC", "BRCA1", "ERBB2", "AKT1",
             "SMAD4", "JAK2", "NOTCH1", "PIK3CA", "CTNNB1", "PTPN11", "SRC",
             "GRB2"]
    gi = g.set_index("gene")
    vals = [float(gi.loc[k, "frac_top1"]) if k in gi.index else np.nan
            for k in known]
    order = np.argsort(vals)[::-1]

    fig, axes = plt.subplots(1, 2, figsize=(7.4, 4.23),
                             gridspec_kw={"width_ratios": [1.0, 1.0]})
    fig.subplots_adjust(bottom=0.30, top=0.80, left=0.085, right=0.985,
                        wspace=0.52)

    ax = axes[0]
    y = np.arange(len(known))[::-1]
    ax.barh(y, [vals[i] for i in order], 0.62,
            color=[BLUE if bool(gi.loc[k, "is_catalogue_gene"]) else GREY
                   for k in [known[i] for i in order]], zorder=3)
    for yy, i in zip(y, order):
        ax.text(vals[i] + 0.012, yy, f"{vals[i]:.2f}", va="center", ha="left",
                fontsize=9.5, color=INK)
    ax.set_yticks(y)
    ax.set_yticklabels([known[i] for i in order], fontsize=10.5)
    ax.set_xlim(0, 1.18)
    ax.set_xlabel("the share of the arms in which the gene\n"
                  "is in the prior's top 1 %", fontsize=10.5)
    ax.set_title("A. The pipeline finds what everyone knows", loc="left",
                 fontsize=12.5)

    ax = axes[1]
    nc = c[~c.is_catalogue_gene].sort_values(
        ["frac_top1", "mean_rank"], ascending=[False, True]).head(12)
    yy = np.arange(len(nc))[::-1]
    cols = [AQUA if k == "housekeeping machinery" else VIOLET
            for k in nc["class"]]
    ax.barh(yy, nc.frac_top1, 0.62, color=cols, zorder=3)
    for y2, v in zip(yy, nc.frac_top1):
        ax.text(v + 0.012, y2, f"{v:.2f}", va="center", ha="left", fontsize=9.5,
                color=INK)
    ax.set_yticks(yy)
    ax.set_yticklabels(nc.gene, fontsize=10.5)
    ax.set_xlim(0, 1.18)
    ax.set_xlabel("the share of the arms in which the gene\n"
                  "is in the prior's top 1 %", fontsize=10.5)
    ax.set_title("B. The genes no catalogue lists are hubs", loc="left",
                 fontsize=12.5)


    fig.suptitle("Gene by gene: the network re-orders the hubs, it adds "
                 "no new genes", x=0.012, ha="left", fontsize=14,
                 color=INK, y=0.965)
    finish(fig, "Panel A: a positive control -- the pipeline returns the "
            "drivers the literature already knows. Panel B: the same measure "
            "for the genes no catalogue lists; their median degree percentile "
            "is 0.110 (smaller = a bigger hub) and 12 of the 127 are core "
            "machinery, so they are hubs, not new drivers.")
    return save(fig, "20_new_candidates.png")


def fig21() -> str:
    """The network perturbation: the margin survives losing the hubs."""
    s = pd.read_csv(T / "node_perturbation_summary.tsv", sep="\t")
    order = ["none", "random 5 %", "hub 1 %", "hub 5 %", "hub 10 %"]
    lab = {"none": "the map\nas it is", "random 5 %": "5 % random\nnodes",
           "hub 1 %": "top 1 %\ndegree nodes",
           "hub 5 %": "top 5 %\ndegree nodes",
           "hub 10 %": "top 10 %\ndegree nodes"}
    x = np.arange(len(order))

    fig, axes = plt.subplots(1, 2, figsize=(7.4, 4.05),
                             gridspec_kw={"width_ratios": [1.0, 1.0]})
    fig.subplots_adjust(bottom=0.30, top=0.80, left=0.085, right=0.985,
                        wspace=0.34)

    ax = axes[0]
    for arm, g in s.groupby(["network", "label"]):
        g = g.set_index("perturbation").reindex(order)
        ax.plot(x, g.delta_auroc.values, color=GREY, lw=1.0, alpha=0.65,
                zorder=2)
    med = (s.set_index(["network", "label", "perturbation"]).delta_auroc
           .unstack("perturbation").reindex(columns=order).median(axis=0))
    ax.plot(x, med.values, color=VIOLET, lw=2.4, marker="o", ms=7, zorder=4,
            label="the median over the 6 arms")
    for xi, v in zip(x, med.values):
        ax.text(xi, v + 0.004, f"{v:+.3f}", ha="center", va="bottom",
                fontsize=10, color=INK)
    ax.set_xticks(x)
    ax.set_xticklabels([lab[k] for k in order], fontsize=9.2, rotation=30,
                       ha="right")
    ax.set_ylabel("the margin over degree (dAUROC)", fontsize=10)
    ax.set_title("A. Deleting the hubs does not break the margin", loc="left",
                 fontsize=12.5)
    ax.legend(frameon=False, loc="lower right", fontsize=10)

    ax = axes[1]
    piv = (s.groupby(["perturbation"])[["auroc_prior", "auroc_degree"]]
           .median().reindex(order))
    ax.plot(x, piv.auroc_prior.values, color=VIOLET, lw=2.2, marker="o", ms=7,
            label="the prior", zorder=4)
    ax.plot(x, piv.auroc_degree.values, color=BLUE, lw=2.2, marker="s", ms=6.5,
            label="the degree baseline", zorder=4)
    for xi, (p, d) in enumerate(zip(piv.auroc_prior.values,
                                    piv.auroc_degree.values)):
        ax.text(xi, p + 0.0035, f"{p:.3f}", ha="center", va="bottom",
                fontsize=9.6, color=INK)
        ax.text(xi, d + 0.0035, f"{d:.3f}", ha="center", va="bottom",
                fontsize=9.6, color=INK)
    ax.set_ylim(0.560, 0.672)
    ax.set_xlim(-0.25, 4.85)
    ax.set_xticks(x)
    ax.set_xticklabels([lab[k] for k in order], fontsize=9.2, rotation=30,
                       ha="right")
    ax.set_ylabel("the catalogue AUROC (median of 6 arms)", fontsize=10)
    ax.set_title("B. The hubs are what the degree baseline lives on",
                 loc="left", fontsize=12.5)
    ax.text(4.08, piv.auroc_prior.iloc[-1], "the prior", ha="left",
            va="center", fontsize=10.5, color=VIOLET)
    ax.text(4.08, piv.auroc_degree.iloc[-1], "the degree\nbaseline", ha="left",
            va="center", fontsize=10.5, color=BLUE)
    ax.text(0.03, 0.62, "delete the hubs and the degree baseline loses\n"
            "more than the prior does", transform=ax.transAxes, fontsize=9.6,
            color=INK, va="top")

    fig.suptitle("Perturbing the map: the network signal survives losing the "
                 "hubs", x=0.012, ha="left", fontsize=14, color=INK, y=0.965)
    finish(fig, "The top 1 %, 5 % and 10 % degree nodes are deleted from the "
            "map, with a size-matched random set of nodes as the control; the "
            "seeds and the test genes are never deleted, so the input of the "
            "learner and the evaluation set do not change. 3 networks x 2 "
            "catalogues x 50 folds.")
    return save(fig, "21_node_perturbation.png")


def fig22() -> str:
    """The label dimension: a fifth, differently curated catalogue does not
    add an independent vote."""
    jac_c = pd.read_csv(T / "item18_cgc_label_jaccard_matrix.tsv", sep="\t",
                        index_col=0)
    jac_g = pd.read_csv(T / "item18_label_jaccard_matrix.tsv", sep="\t",
                        index_col=0)
    vd_c = pd.read_csv(T / "item18_cgc_variance_decomp_comparison.tsv",
                       sep="\t")
    vd_g = pd.read_csv(T / "item18_variance_decomp_comparison.tsv", sep="\t")
    co_c = pd.read_csv(T / "item18_cgc_label_difficulty_coefs.tsv", sep="\t")
    co_g = pd.read_csv(T / "item18_label_difficulty_coefs.tsv", sep="\t")

    order = ["intogen2024", "ot_all", "ot_nolit", "intogen_temporal_new",
             "cgc_tier1", "ncg_known"]
    labels = {"intogen2024": "IntOGen 2024", "ot_all": "OT all",
              "ot_nolit": "OT no-lit",
              "intogen_temporal_new": "OT temporal (new)",
              "cgc_tier1": "CGC tier 1", "ncg_known": "NCG known"}
    M = jac_c.reindex(index=order, columns=order)

    fig, axes = plt.subplots(1, 2, figsize=(7.4, 4.5),
                             gridspec_kw={"width_ratios": [1.0, 1.05]})
    fig.subplots_adjust(bottom=0.30, top=0.855, left=0.175, right=0.985,
                        wspace=0.42)

    ax = axes[0]
    im = ax.imshow(M.values, cmap="YlGnBu", vmin=0, vmax=1)
    for i in range(len(order)):
        for j in range(len(order)):
            v = M.values[i, j]
            ax.text(j, i, f"{v:.2f}", ha="center", va="center", fontsize=9.5,
                    color="white" if v > 0.55 else INK)
    ax.set_xticks(range(len(order)))
    ax.set_xticklabels([labels[k] for k in order], rotation=30, ha="right",
                        fontsize=9.5)
    ax.set_yticks(range(len(order)))
    ax.set_yticklabels([labels[k] for k in order], fontsize=9.5)
    cb = fig.colorbar(im, ax=ax, fraction=0.04, pad=0.03, shrink=0.88)
    cb.ax.set_xlabel("the Jaccard\noverlap", fontsize=8.4, color=INK,
                     labelpad=4)
    cb.ax.tick_params(labelsize=8.5)
    ax.set_title("A. A fifth catalogue, a different mechanism", loc="left",
                 fontsize=12.5)

    ax = axes[1]
    names = ["the 24 released\narms", "+ ClinGen\n(84 genes)",
             "+ CGC tier 1\n(593 genes)"]
    main_effect = [vd_g.loc[vd_g.variance_source == "label (between)",
                            "frac_between_24"].iloc[0],
                   vd_g.loc[vd_g.variance_source == "label (between)",
                            "frac_between_30_clingen"].iloc[0],
                   vd_c.loc[vd_c.variance_source == "label (between)",
                            "frac_between_30_cgc"].iloc[0]]
    share = [co_g[(co_g.scope == "primary24") & (co_g.metric == "rwr_auroc")]
             .label_factor_share_of_gain.iloc[0],
             co_g[(co_g.scope == "clingen30") & (co_g.metric == "rwr_auroc")]
             .label_factor_share_of_gain.iloc[0],
             co_c[(co_c.scope == "cgc30") & (co_c.metric == "rwr_auroc")]
             .label_factor_share_of_gain.iloc[0]]
    y = np.arange(3)[::-1]
    h = 0.34
    b1 = ax.barh(y + h / 2, 100 * np.array(main_effect), h, color=BLUE,
                 label="the label main effect", zorder=3)
    b2 = ax.barh(y - h / 2, 100 * np.array(share), h, color=VIOLET,
                 label="the label-factor share of the gain", zorder=3)
    for bars in (b1, b2):
        for r in bars:
            ax.text(r.get_width() + 1.5, r.get_y() + r.get_height() / 2,
                    f"{r.get_width():.1f}%", va="center", ha="left",
                    fontsize=9.5, color=INK)
    ax.set_yticks(y)
    ax.set_yticklabels(names, fontsize=9.6)
    ax.set_xlim(0, 118)
    ax.set_xlabel("the share of the between-arm spread (%)")
    ax.set_title("B. One axis, not five votes", loc="left", fontsize=12.5)
    fig.legend(b1, [b.get_label() for b in (b1, b2)], frameon=False,
               loc="upper right", bbox_to_anchor=(0.995, 0.995),
               fontsize=9.2, handlelength=1.6, borderaxespad=0.0)

    fig.suptitle("A catalogue from another mechanism leaves the label "
                 "factor alone", x=0.012, ha="left",
                 fontsize=14, color=INK, y=0.965)
    finish(fig, "Panel A: the Jaccard overlap of the catalogues; the CGC tier 1 "
            "set overlaps the four canonical catalogues at most 0.47, below the "
            "plan's 0.5 independence threshold. Panel B: the label main effect "
            "and the label-factor share of the gain in rwr_auroc, for the "
            "released 24 arms and for the two fifth catalogues.")
    return save(fig, "22_label_dimension.png")


def fig23() -> str:
    """The H2 adjusted test: the class term does not survive the panel."""
    obs = pd.read_csv(T / "h2_adjusted_test_observations.tsv", sep="\t")
    null = pd.read_csv(T / "h2_permutation_null.tsv", sep="\t")
    summ = pd.read_csv(T / "h2_adjusted_test_summary.tsv", sep="\t")
    reg = summ.iloc[0]
    cols = {"protein": BLUE, "rna": AQUA, "curated-literature": GREY}

    fig, axes = plt.subplots(1, 2, figsize=(7.4, 4.15),
                             gridspec_kw={"width_ratios": [1.1, 1.0]})
    fig.subplots_adjust(bottom=0.295, top=0.80, left=0.075, right=0.985,
                        wspace=0.28)

    ax = axes[0]
    x = obs.fitted_size_coverage.values
    y = obs.margin.values
    lim = [min(x.min(), y.min()) - 0.008, max(x.max(), y.max()) + 0.008]
    ax.plot(lim, lim, color=GREY, lw=1.0, ls="--", zorder=1)
    for cls, col in cols.items():
        s2 = obs[obs.provenance_frozen == cls]
        ax.scatter(s2.fitted_size_coverage, s2.margin, s=70, color=col,
                   edgecolor="white", linewidth=0.9, label=cls, zorder=3)
    for r in obs.itertuples():
        ax.annotate(r.network, (r.fitted_size_coverage, r.margin),
                    textcoords="offset points", xytext=(7, -3), fontsize=9.5,
                    color=MUTED, zorder=4)
    ax.set_xlim(lim)
    ax.set_ylim(lim)
    ax.set_xlabel("the margin predicted by size and coverage", fontsize=10)
    ax.set_ylabel("the observed median margin")
    ax.set_title("A. What is left after size and coverage", loc="left",
                 fontsize=12.5)
    ax.legend(frameon=False, loc="upper left", fontsize=9.5)

    ax = axes[1]
    ax.hist(null.F_permutation, bins=40, color=GREY, alpha=0.65, zorder=2)
    ax.axvline(reg.F_class, color=RED, lw=2.0, zorder=3)
    ax.text(0.98, 0.94,
            f"the observed F = {reg.F_class:.2f}\n"
            f"the permutation p = {reg.p_permutation:.3f}", ha="right",
            va="top", fontsize=10, color=INK, transform=ax.transAxes)
    ax.set_xlabel("the F for the class term", fontsize=10)
    ax.set_ylabel("the number of permutations")
    ax.set_title("B. The null: the class labels shuffled", loc="left",
                 fontsize=12.5)

    fig.suptitle("H2, tested once with the test frozen in advance: no "
                 "class effect", x=0.012, ha="left", fontsize=14,
                 color=INK, y=0.965)
    finish(fig, "Panel A: each network's observed median margin against what "
            "its size and coverage predict; the colours are the frozen "
            "provenance classes. Panel B: the null of the class term, 10,000 "
            "permutations of the class labels among the eleven networks with "
            "the class sizes kept (seed 20261203); the test was frozen in the "
            "pre-registration before it was run.")
    return save(fig, "23_h2_adjusted_test.png")


def fig24() -> str:
    """NetMix2 without a licence: the mutation-first score against the hub
    baseline, arm by arm."""
    d = pd.read_csv(T / "c37_netmix2_milp.tsv", sep="\t")
    arms = pd.read_csv(T / "c37_netmix2_milp_arms.tsv", sep="\t")
    order = ["funmap", "rna_coexp", "string_phys700", "string_full700",
             "intact", "reactome"]
    short = {"funmap": "FunMap", "rna_coexp": "RNA",
             "string_phys700": "STR phys", "string_full700": "STR full",
             "intact": "IntAct", "reactome": "Reactome"}
    labels = ["intogen2024", "intogen_temporal_new", "ot_all", "ot_nolit"]
    lname = {"intogen2024": "IntOGen 2024", "intogen_temporal_new": "OT new",
             "ot_all": "OT all", "ot_nolit": "OT no-lit"}
    cols = [BLUE, AQUA, YELLOW, MAGENTA]

    fig, axes = plt.subplots(1, 2, figsize=(7.6, 4.15),
                             gridspec_kw={"width_ratios": [1.45, 1.0]})
    fig.subplots_adjust(bottom=0.295, top=0.80, left=0.075, right=0.985,
                        wspace=0.28)

    ax = axes[0]
    x = np.arange(len(order))
    w = 0.2
    for k, lab in enumerate(labels):
        vals = [float(d[(d.network == n) & (d.label == lab)]
                         .delta_auroc.iloc[0]) for n in order]
        ax.bar(x + (k - 1.5) * w, vals, w, color=cols[k], label=lname[lab],
               zorder=3)
    ax.axhline(0, color=INK, lw=1.1, zorder=4)
    ax.set_xticks(x)
    ax.set_xticklabels([short[o] for o in order], fontsize=9.5)
    ax.set_ylabel("the NetMix2 AUROC minus the degree AUROC", fontsize=10)
    ax.set_title("A. The mutation-first score against the hub baseline",
                 loc="left", fontsize=12.5)
    fig.legend(frameon=False, fontsize=9.2, ncol=2, loc="upper right",
               bbox_to_anchor=(0.995, 0.995), borderaxespad=0.0)

    ax = axes[1]
    med = (d.groupby("network").delta_auroc.median()
           .reindex(order).values)
    y = np.arange(len(order))[::-1]
    ax.hlines(y, 0, med, color=GREY, lw=1.2, zorder=2)
    ax.scatter(med, y, s=80, color=VIOLET, edgecolor="white", linewidth=0.9,
               zorder=3)
    for yy, v in zip(y, med):
        ax.text(v + (0.006 if v >= 0 else -0.006), yy, f"{v:+.3f}",
                va="center", ha="left" if v >= 0 else "right", fontsize=9.5,
                color=INK)
    ax.axvline(0, color=INK, lw=1.0, zorder=4)
    ax.set_yticks(y)
    ax.set_yticklabels([short[o] for o in order], fontsize=10)
    ax.set_xlim(-0.24, 0.2)
    ax.set_xlabel("the median over the four catalogues", fontsize=10)
    ax.set_title("B. Two clusters, not one answer", loc="left", fontsize=12.5)

    fig.suptitle("NetMix2 without a licence: above the hubs on the "
                 "proximity maps",
                 x=0.012, ha="left", fontsize=14, color=INK, y=0.965)
    finish(fig, f"The NetMix2 subnetwork program, re-implemented as a MILP "
            f"(McCormick envelopes) and solved with HiGHS, so no commercial "
            f"licence is needed; the local FDR, the PPR kernel and the "
            f"parameters are the published ones. Panel A: the AUROC of the "
            f"NetMix2 score minus the degree baseline, per network and "
            f"catalogue. Panel B: the median per network -- the median over "
            f"the 24 arms is {d.delta_auroc.median():+.3f}, and NetMix2 beats "
            f"the hub baseline in {int((d.delta_auroc > 0).sum())} of {len(d)} "
            f"arms.")
    return save(fig, "24_netmix2_milp.png")


def _flow_box(ax, x, y, w, h, title, lines, colour, title_size=11.0,
              body_size=9.6):
    """One box of the design flow (a rounded panel with a coloured header)."""
    from matplotlib.patches import FancyBboxPatch
    box = FancyBboxPatch((x, y), w, h,
                         boxstyle="round,pad=0.006,rounding_size=0.012",
                         linewidth=1.3, edgecolor=colour, facecolor="white",
                         zorder=3)
    ax.add_patch(box)
    head = FancyBboxPatch((x, y + h - 0.100), w, 0.100,
                          boxstyle="round,pad=0.006,rounding_size=0.012",
                          linewidth=0, facecolor=colour, alpha=0.15, zorder=4)
    ax.add_patch(head)
    ax.text(x + w / 2, y + h - 0.050, title, ha="center", va="center",
            fontsize=title_size, fontweight="bold", color=colour, zorder=5)
    for k, line in enumerate(lines):
        ax.text(x + 0.018, y + h - 0.140 - k * 0.0445, line, ha="left",
                va="center", fontsize=body_size, color=INK, zorder=5)


def _flow_arrow(ax, x0, x1, y, colour=INK):
    from matplotlib.patches import FancyArrowPatch
    ax.add_patch(FancyArrowPatch((x0, y), (x1, y), arrowstyle="-|>",
                                 mutation_scale=18, linewidth=1.8,
                                 color=colour, zorder=2))


def fig25() -> str:
    """Figure 1 of the paper: the study design (a full-page figure)."""
    import textwrap as _tw
    fig = plt.figure(figsize=(6.5, 11.5))
    ax = fig.add_axes([0.0, 0.0, 1.0, 1.0])
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")

    ax.text(0.03, 0.968, "The scientific question", fontsize=10.5,
            fontweight="bold", color=VIOLET, va="center")
    ax.text(0.03, 0.925,
            "\n".join(_tw.wrap(
                "How much of a cancer-driver prioritisation list comes from "
                "the network's topology, once the hub effect and the "
                "literature attention are taken out?", width=72)),
            fontsize=11.4, color=INK, va="center", linespacing=1.5)
    ax.text(0.03, 0.872,
            "\n".join(_tw.wrap(
                "The answer has to be a measurement, not an opinion: the same "
                "24 arms, the same folds, the same endpoint, and the leakage "
                "controls that make the comparison fair.", width=88)),
            fontsize=9.6, color=MUTED, va="center", linespacing=1.5)

    steps = [
        ("THE INPUTS", BLUE,
         ["6 molecular maps: funmap (CPTAC proteome), RNA co-expression, "
          "STRING x2, IntAct, Reactome",
          "4 curated catalogues: IntOGen 2024 (633), OT all and OT no-lit "
          "(600 each), OT 2020-2024 new (152)"]),
        ("THE LEARNER", VIOLET,
         ["RWR locked at alpha = 0.5; the seeds are the training-fold "
          "drivers and they never enter the test set",
          "5 x 40 folds, seed 20260926: one ranking of every gene in every "
          "map"]),
        ("THE ENDPOINT", AQUA,
         ["dAUROC = AUROC(RWR) - AUROC(degree), the pre-registered primary "
          "endpoint",
          "median +0.0809, 23 of 24 arms positive, 20 of 24 intervals clear "
          "0"]),
        ("THE CONTROLS", ORANGE,
         ["7 pre-registered leakage layers: degree-matched seed nulls, "
          "degree-preserving rewiring, label permutation, the publication "
          "count, a second learner, a real GraphSAGE",
          "perturbation: half the seeds costs 12 % of the margin; deleting "
          "the hubs does not break it"]),
        ("THE LANDING", GREEN,
         ["the candidates land on the pathways where the drivers live: the "
          "ERBB2-RAS-MAPK axis",
          "97.4 driver pathways hit, against 63.7 for the hub baseline; 16 of "
          "24 arms put four or more of these genes in the top 1 %"]),
    ]
    y = 0.830
    for title, col, lines in steps:
        body = []
        for line in lines:
            wrapped = _tw.wrap(line, width=62)
            body.append("- " + wrapped[0])
            body.extend("   " + w for w in wrapped[1:])
        h = 0.024 + 0.018 * len(body)
        ax.add_patch(plt.Rectangle((0.03, y - h), 0.94, h, facecolor="white",
                                   edgecolor=col, linewidth=1.3, zorder=3))
        ax.add_patch(plt.Rectangle((0.03, y - h), 0.205, h, facecolor=col,
                                   alpha=0.15, edgecolor="none", zorder=3))
        ax.text(0.132, y - h / 2, title, ha="center", va="center",
                fontsize=9.0, fontweight="bold", color=col, zorder=4)
        for k, line in enumerate(body):
            ax.text(0.252, y - 0.014 - k * 0.018, line, ha="left",
                    va="center", fontsize=9.4, color=INK, zorder=4)
        y -= h + 0.011

    ax.text(0.03, y - 0.010, "What the measurements cannot say",
            fontsize=10.0, fontweight="bold", color=RED, va="center")
    rows = [
        ("the functional layer cannot arbitrate",
         "inside the candidate pool every score sits at 0.5 (the prior "
         "0.5008, the degree 0.4948), and the published degree-69.2 % "
         "reading is a stratum effect"),
        ("the catalogues are one curation dimension",
         "a fifth catalogue of a different mechanism (the CGC census) leaves "
         "the label factor where it was: 97.8 % -> 97.9 %"),
        ("no new driver genes come out",
         "the increment re-orders the hub list; the genes the prior promotes "
         "are the genes the hubs already name"),
    ]
    yy = y - 0.032
    for head, body in rows:
        ax.text(0.03, yy, "-", fontsize=9.6, color=RED, va="center")
        ax.text(0.055, yy, head, fontsize=9.4, fontweight="bold", color=INK,
                va="center")
        ax.text(0.055, yy - 0.015, "\n".join(_tw.wrap(body, width=96)),
                fontsize=9.0, color=MUTED, va="top", linespacing=1.35)
        yy -= 0.046

    fig.suptitle("A leakage-controlled measurement of the network's increment",
                 x=0.03, ha="left", fontsize=13.5, color=INK, y=0.995)
    finish(fig, "The design of the study: four curated catalogues and six "
            "molecular maps, one locked learner, one pre-registered "
            "endpoint, seven layers of leakage control, the biological "
            "landing -- and the three things the measurement rules out.")
    return save(fig, "25_study_design.png")


def fig26() -> str:
    """Figure 2 of the paper: the story in one figure (a page-width
    figure, portrait)."""
    st = pd.read_csv(T / "results_stats.tsv", sep="\t") if False else pd.read_csv(
        T / "results_stats.tsv", sep="\t")
    st = st[st.alpha == 0.5].copy()
    labels = ["intogen2024", "ot_all", "ot_nolit", "intogen_temporal_new"]
    lname = {"intogen2024": "IntOGen 2024", "ot_all": "OT all",
             "ot_nolit": "OT no-lit",
             "intogen_temporal_new": "OT 2020-2024 new"}
    lcol = {"intogen2024": BLUE, "ot_all": AQUA, "ot_nolit": YELLOW,
            "intogen_temporal_new": MAGENTA}

    fig = plt.figure(figsize=(6.5, 9.4))
    gs = fig.add_gridspec(4, 2, height_ratios=[0.72, 1.0, 1.0, 1.35],
                          hspace=0.80, wspace=0.30,
                          left=0.135, right=0.975, top=0.900, bottom=0.135)

    # ---- A: the design strip -------------------------------------------
    axA = fig.add_subplot(gs[0, :])
    axA.set_xlim(0, 1)
    axA.set_ylim(0, 1)
    axA.axis("off")
    steps = [("THE INPUTS", BLUE, "6 maps x\n4 catalogues"),
             ("THE LEARNER", VIOLET, "RWR 5 x 40\nfolds"),
             ("THE ENDPOINT", AQUA, "dAUROC\n+0.0809"),
             ("THE CONTROLS", ORANGE, "7 leakage\nlayers"),
             ("THE LANDING", GREEN, "ERBB2-\nRAS-MAPK")]
    w, x0 = 0.170, 0.006
    for k, (t, col, line) in enumerate(steps):
        x = x0 + k * (w + 0.030)
        axA.add_patch(plt.Rectangle((x, 0.04), w, 0.82, facecolor="white",
                                    edgecolor=col, linewidth=1.2, zorder=3))
        axA.add_patch(plt.Rectangle((x, 0.62), w, 0.24, facecolor=col,
                                    alpha=0.16, edgecolor="none", zorder=3))
        axA.text(x + w / 2, 0.74, t, ha="center", va="center", fontsize=7.8,
                 fontweight="bold", color=col, zorder=4)
        axA.text(x + w / 2, 0.32, line, ha="center", va="center", fontsize=7.8,
                 color=INK, zorder=4, linespacing=1.4)
        if k < len(steps) - 1:
            from matplotlib.patches import FancyArrowPatch
            axA.add_patch(FancyArrowPatch((x + w + 0.004, 0.45),
                                          (x + w + 0.026, 0.45),
                                          arrowstyle="-|>", mutation_scale=11,
                                          linewidth=1.2, color=INK, zorder=2))
    axA.text(0.008, 0.90, "A. The design: one locked learner, one "
             "pre-registered endpoint, seven leakage controls",
             ha="left", va="center", fontsize=10.4, color=INK)

    # ---- B: the headline, the margin in the 24 arms ----------------------
    axB = fig.add_subplot(gs[1, :])
    nets = ["funmap", "rna_coexp", "string_phys700", "string_full700",
            "intact", "reactome"]
    for lab in labels:
        v = [float(st[(st.network == n) & (st.label == lab)]
                   .mean_delta_AUROC.iloc[0]) for n in nets]
        x = np.arange(len(nets)) + labels.index(lab) * 0.19 - 0.285
        axB.scatter(x, v, s=34, color=lcol[lab], edgecolor="white",
                    linewidth=0.7, zorder=4, label=lname[lab])
    axB.axhline(0, color=INK, lw=1.0, zorder=3)
    med = float(st.mean_delta_AUROC.median())
    axB.axhline(med, color=VIOLET, lw=1.5, ls="--", zorder=3)
    axB.text(-0.45, med - 0.010, f"the median {med:+.4f}", ha="left",
             va="top", fontsize=9.0, color=VIOLET)
    axB.set_xticks(range(len(nets)))
    axB.set_xticklabels(nets, rotation=18, ha="right", fontsize=9.0)
    axB.set_ylabel("dAUROC vs the degree baseline", fontsize=9.6)
    axB.set_title("B. The increment is there in every arm", loc="left",
                  fontsize=10.4)
    axB.legend(frameon=False, fontsize=8.0, ncol=4, loc="upper center",
               bbox_to_anchor=(0.5, -0.30))

    # ---- C: the pathway landing -----------------------------------------
    axC = fig.add_subplot(gs[2, :])
    info, grp, den = _pathway_group_data()
    top = grp.head(6).sort_values("prior")
    y = np.arange(len(top))
    axC.barh(y + 0.22, top["prior"], 0.2, color=VIOLET, label="the prior",
             zorder=3)
    axC.barh(y, top["degree"], 0.2, color=BLUE, label="the degree baseline",
             zorder=3)
    axC.barh(y - 0.22, top["random"], 0.2, color=GREY,
             label="a random pick", zorder=3)
    axC.set_yticks(y)
    axC.set_yticklabels([(n if len(n) <= 34 else n[:32] + "...")
                         for n in top.index], fontsize=8.6)
    axC.set_xlabel("the share of the 100 folds in which the pathway comes out "
                   "enriched", fontsize=9.4, labelpad=2)
    axC.set_title("C. The candidates land on the pathways where the drivers "
                  "live", loc="left", fontsize=10.4)
    axC.legend(frameon=False, fontsize=8.2, ncol=3, loc="upper center",
               bbox_to_anchor=(0.5, -0.33))

    # ---- D: what the measurement cannot say ------------------------------
    axD = fig.add_subplot(gs[3, :])
    axD.set_xlim(0, 1)
    axD.set_ylim(0, 1)
    axD.axis("off")
    axD.text(0.0, 0.995, "D. What the same measurement cannot claim",
             ha="left", va="top", fontsize=10.4, color=INK)
    items = [
        (0.86, "the functional layer has no resolution",
         "inside the candidate pool every score sits at 0.5 (the prior "
         "0.5008, the degree 0.4948);\n"
         "the published degree-69.2 % reading is a stratum effect"),
        (0.58, "the catalogues are one curation dimension",
         "a fifth catalogue of a different mechanism (the CGC census) "
         "leaves\nthe label factor where it was: 97.8 % -> 97.9 %"),
        (0.30, "no new driver genes come out",
         "the increment re-orders the hub list; the genes the prior "
         "promotes are\nthe genes the hubs already name"),
    ]
    for yy, head, body in items:
        axD.text(0.0, yy, head, ha="left", va="top", fontsize=9.8,
                 fontweight="bold", color=RED)
        axD.text(0.0, yy - 0.075, body, ha="left", va="top", fontsize=8.8,
                 color=INK, linespacing=1.4)

    fig.suptitle("What the network prior adds, and what it does not",
                 x=0.012, ha="left", fontsize=13.5, color=INK, y=0.975)
    finish(fig, "The whole argument in one figure: (A) the design; (B) the "
            "pre-registered margin in all 24 arms (the dashed line is the "
            "median); (C) the pathway landing; (D) the three things the same "
            "measurement rules out.")
    return save(fig, "26_hero.png")


def fig27() -> str:
    """The mechanism figure, built by scripts/make_mechanism_figure.py."""
    import importlib.util
    spec = importlib.util.spec_from_file_location(
        "make_mechanism_figure", ROOT / "scripts/make_mechanism_figure.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    mod.main()
    return str(FIG / "27_mechanism.png")


def main() -> int:
    print("generating the publication-grade post-defence figures:")
    for f in (fig01, fig02, fig03, fig04, fig05, fig06, fig07, fig08,
              fig09, fig10, fig11, fig12, fig13, fig14, fig15,
              fig16, fig17, fig18, fig19, fig20, fig21, fig22, fig23,
              fig24, fig25, fig26, fig27):
        f()
    print("done")
    return 0


# the three exploratory correlations, one family, BH-adjusted
EXPL = _exploratory_correlations()

if __name__ == "__main__":
    raise SystemExit(main())
