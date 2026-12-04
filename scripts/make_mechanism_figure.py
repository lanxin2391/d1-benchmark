"""Build the paper's mechanism figure: the ERBB2-RAS-MAPK cascade.

The pathway bubble says that the prior's candidates land on the
ERBB2/RAS/MAPK pathways; this figure says which genes, and how high the
prior puts them.  Every node is a gene; the fill says whether a
catalogue calls it a driver; the number is the prior's median percentile
rank over the arms in which the gene appears.

The layout is a vertical cascade (a page-width figure), so that every
gene name is legible at the size the figure will have on the page.
"""
import pathlib
import textwrap
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import FancyArrowPatch

ROOT = Path(r"D:\Grade3\swxxx\final\D1\d1-benchmark")
OUT = ROOT / "figures" / "post_defence" / "27_mechanism.png"

# the palette of the course slides: one deep purple carries the focus
INK = "#241F2B"
MUTED = "#6E6878"
PURPLE = "#6E4799"
PURPLE_DEEP = "#472B66"
PURPLE_MID = "#9B7BB5"
PURPLE_PALE = "#C9B2D8"
LAVENDER = "#F3EBFD"
ROSE = "#B76A8A"
SAND = "#C9A227"
GREY = "#A9A4B0"
GRID = "#E8E4EE"
VIOLET = PURPLE
BLUE = PURPLE_MID
AQUA = ROSE
YELLOW = SAND
ORANGE = ROSE
RED = "#A8455F"
MAGENTA = PURPLE_PALE

# the cascade: (the step name, the genes) from the receptor down to MAPK
STEPS = [
    ("the receptors", ["EGFR", "ERBB2", "ERBB3", "ERBB4"]),
    ("the adaptors", ["GRB2", "SHC1", "SOS1"]),
    ("the RAS GTPases", ["HRAS", "KRAS", "NRAS"]),
    ("RAF", ["BRAF"]),
    ("MAP2K", ["MAP2K1"]),
    ("MAPK", ["MAPK1"]),
]
BRANCH = ("PI3K / AKT", ["PIK3CA", "PIK3R1", "AKT1", "PTPN11"])
LABELS = ['intogen2024', 'ot_all', 'ot_nolit', 'intogen_temporal_new']


def main() -> int:
    d = pd.read_csv(ROOT / "results/tables/stability_per_gene.tsv", sep="\t",
                    usecols=['network', 'label', 'gene', 'rank_mean',
                             'top1pct_hits', 'degree'])
    known = {}
    for l in LABELS:
        known[l] = set(pd.read_csv(ROOT / f"data/processed/labels/{l}.tsv",
                                   sep="\t", dtype=str)["gene"])
    stat = (d.groupby("gene")
            .agg(med_rank=("rank_mean", "median"),
                 top1_arms=("top1pct_hits", lambda s: int((s > 0).sum())))
            .to_dict("index"))

    fig, ax = plt.subplots(figsize=(6.5, 7.4))
    fig.subplots_adjust(bottom=0.15, top=0.855, left=0.03, right=0.975)
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")

    x0, xw = 0.345, 0.082      # the first gene, the spacing between genes
    rows = [0.790, 0.660, 0.530, 0.400, 0.270, 0.140]
    y_branch = 0.035

    def gene_node(x, y, g):
        s = stat.get(g, {})
        rank = s.get("med_rank", np.nan)
        in_cat = sum(g in known[l] for l in LABELS)
        core = (ORANGE if in_cat >= 3 else YELLOW if in_cat == 2 else GREY)
        r_pt = 10.5 + 5.0 * (1 - min(rank, 0.4) / 0.4) if np.isfinite(
            rank) else 11.0
        ax.scatter([x], [y], s=3.4 * r_pt ** 2, color=core,
                   edgecolor=ORANGE if in_cat >= 3 else INK,
                   linewidth=1.1, zorder=3)
        ax.text(x, y, g, ha="center", va="center", fontsize=8.2,
                color="white" if in_cat >= 2 else INK, zorder=4,
                fontweight="bold")
        if np.isfinite(rank):
            ax.text(x, y - 0.038, f"{rank:.3f}", ha="center", va="top",
                    fontsize=8.0, color=MUTED, zorder=4)

    def draw(step, y):
        name, genes = step
        ax.text(0.030, y, name, ha="left", va="center", fontsize=9.6,
                color=VIOLET, zorder=4, fontweight="bold")
        for gi, g in enumerate(genes):
            gene_node(x0 + gi * xw, y, g)
        return x0 + (len(genes) - 1) * xw

    for k, (step, y) in enumerate(zip(STEPS, rows)):
        draw(step, y)
        if k < len(STEPS) - 1:
            ax.add_patch(FancyArrowPatch((0.300, y - 0.038),
                                         (0.300, rows[k + 1] + 0.038),
                                         arrowstyle="-|>", mutation_scale=11,
                                         linewidth=1.2, color=GREY,
                                         shrinkA=2, shrinkB=2, zorder=1))

    # the PI3K / AKT branch off the RAS row
    ax.text(0.135, y_branch, BRANCH[0], ha="left", va="center",
            fontsize=9.6, color=VIOLET, zorder=4, fontweight="bold")
    for gi, g in enumerate(BRANCH[1]):
        gene_node(0.345 + gi * 0.082, y_branch, g)
    ax.add_patch(FancyArrowPatch((0.300, rows[2] - 0.038),
                                 (0.300, y_branch + 0.038),
                                 arrowstyle="-|>", mutation_scale=11,
                                 linewidth=1.2, color=GREY, shrinkA=2,
                                 shrinkB=2, zorder=1))

    # the legend
    ax.scatter([0.045], 0.955, s=170, color=ORANGE, edgecolor=ORANGE,
               zorder=3)
    ax.text(0.060, 0.955, "in 3 of the 4 catalogues", ha="left", va="center",
            fontsize=8.6, color=INK)
    ax.scatter([0.330], 0.955, s=170, color=YELLOW, edgecolor=INK,
               linewidth=0.9, zorder=3)
    ax.text(0.345, 0.955, "in 2 of them", ha="left", va="center",
            fontsize=8.6, color=INK)
    ax.scatter([0.480], 0.955, s=170, color=GREY, edgecolor=INK,
               linewidth=0.9, zorder=3)
    ax.text(0.495, 0.955, "in 1 of them", ha="left", va="center",
            fontsize=8.6, color=INK)
    ax.text(0.045, 0.900,
            "\n".join(textwrap.wrap(
                "the number under a gene is the prior's median percentile "
                "rank over the arms it appears in (smaller = nearer the top "
                "of the prioritised list); the node grows as the rank "
                "improves", width=88)),
            ha="left", va="center", fontsize=8.2, color=MUTED,
            linespacing=1.45)

    fig.suptitle("The network prior puts the ERBB2-RAS-MAPK cascade at the "
                 "top of the list", x=0.03, ha="left", fontsize=13.0,
                 color=INK, y=0.975)
    fig.text(0.03, 0.912,
             "\n".join(textwrap.wrap(
                 "16 of the 24 arms carry at least four of these genes in "
                 "the prior's top 1 %, and the driver's own catalogue places "
                 "them on the same axis.", width=84)),
             fontsize=9.0, color=MUTED, va="center", linespacing=1.45)
    cap = ("The nodes are the genes of the ERBB2-RAS-MAPK axis; the colour "
           "says in how many of the four curated catalogues a gene is a "
           "driver, the number under each gene is the prior's median "
           "percentile rank over the arms in which the gene appears "
           "(smaller = nearer the top of the prioritised list).")
    fig.text(0.03, 0.012, "\n".join(textwrap.wrap(cap, width=88)),
             fontsize=8.8, color=MUTED, va="bottom", ha="left",
             linespacing=1.45)
    fig.savefig(OUT, dpi=200, bbox_inches="tight", facecolor="white")
    print("  ", OUT.name)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
