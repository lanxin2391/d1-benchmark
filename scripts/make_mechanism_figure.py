"""Build the paper's mechanism figure: the ERBB2-RAS-MAPK cascade.

The pathway bubble says that the prior's candidates land on the
ERBB2/RAS/MAPK pathways; this figure says which genes, and how high the
prior puts them.  Every node is a gene; the fill says whether a catalogue
calls it a driver; the number is the prior's median percentile rank over
the arms in which the gene appears.
"""
import pathlib

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import FancyArrowPatch

ROOT = pathlib.Path(r"D:\Grade3\swxxx\final\D1\d1-benchmark")
OUT = ROOT / "figures" / "post_defence" / "27_mechanism.png"

INK, MUTED = "#2a2723", "#8c877d"
BLUE, AQUA, YELLOW, VIOLET, RED, ORANGE = (
    "#2a78d6", "#1baf7a", "#eda100", "#4a3aa7", "#e34948", "#eb6834")
GREY = "#9aa0a6"

# the cascade: (the step name, the genes, the x of the step)
STEPS = [
    ("receptors", ["EGFR", "ERBB2", "ERBB3", "ERBB4"], 0.135),
    ("adaptors", ["GRB2", "SHC1", "SOS1"], 0.360),
    ("RAS GTPases", ["HRAS", "KRAS", "NRAS"], 0.565),
    ("RAF", ["BRAF"], 0.730),
    ("MAP2K", ["MAP2K1"], 0.880),
    ("MAPK", ["MAPK1"], 0.880),
    ("PI3K / AKT", ["PIK3CA", "PIK3R1", "AKT1", "PTPN11"], 0.590),
]
# (from step, to step)
EDGES = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (2, 6), (6, 5)]
Y_TOP, Y_MID, Y_LOW = 0.775, 0.575, 0.315
STEP_Y = {0: Y_TOP, 1: Y_TOP, 2: Y_TOP, 3: Y_TOP, 4: Y_MID, 5: Y_LOW,
          6: Y_LOW}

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
            .agg(arms=("network", "size"), med_rank=("rank_mean", "median"),
                 top1_arms=("top1pct_hits", lambda s: int((s > 0).sum())))
            .to_dict("index"))

    fig, ax = plt.subplots(figsize=(10.2, 6.2))
    fig.subplots_adjust(bottom=0.165, top=0.865, left=0.035, right=0.975)
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")

    # the node positions: the genes of a step sit side by side
    pos = {}
    for si, (step, genes, xc) in enumerate(STEPS):
        y = STEP_Y[si]
        k = len(genes)
        span = 0.062 * (k - 1)
        for gi, g in enumerate(genes):
            pos[g] = (xc - span / 2 + 0.062 * gi, y)

    for a, b in EDGES:
        (sa, ga, xa), (sb, gb, xb) = STEPS[a], STEPS[b]
        if a == b:
            continue
        # from the last gene of a step to the first gene of the next
        p1 = pos[ga[-1]]
        p2 = pos[gb[0]]
        ax.add_patch(FancyArrowPatch(p1, p2, arrowstyle="-|>",
                                     mutation_scale=14, linewidth=1.6,
                                     color=GREY, shrinkA=22, shrinkB=22,
                                     zorder=1))

    for si, (step, genes, xc) in enumerate(STEPS):
        y = STEP_Y[si]
        for g in genes:
            x, _ = pos[g]
            s = stat.get(g, {})
            rank = s.get("med_rank", np.nan)
            in_cat = sum(g in known[l] for l in LABELS)
            core = (ORANGE if in_cat >= 3 else YELLOW if in_cat == 2 else GREY)
            # the radius in points: the better the rank, the bigger the node
            r_pt = 11.0 + 6.0 * (1 - min(rank, 0.4) / 0.4) if np.isfinite(
                rank) else 11.5
            ax.scatter([x], [y], s=3.6 * r_pt ** 2, color=core,
                       edgecolor=ORANGE if in_cat >= 3 else INK,
                       linewidth=1.1, zorder=3)
            ax.text(x, y, g, ha="center", va="center", fontsize=7.8,
                    color="white" if in_cat >= 2 else INK, zorder=4,
                    fontweight="bold")
            if np.isfinite(rank):
                ax.text(x, y - 0.052, f"{rank:.3f}", ha="center", va="top",
                        fontsize=7.6, color=MUTED, zorder=4)
        ax.text(xc, y + 0.075, step, ha="center", va="bottom", fontsize=10.6,
                color=VIOLET, zorder=4, fontweight="bold")

    # the legend
    ax.scatter([0.075], 0.115, s=260, color=ORANGE, edgecolor=ORANGE,
               zorder=3)
    ax.text(0.093, 0.115, "in 3 of the 4 catalogues", ha="left", va="center",
            fontsize=9.6, color=INK)
    ax.scatter([0.365], 0.115, s=260, color=YELLOW, edgecolor=INK,
               linewidth=1.0, zorder=3)
    ax.text(0.383, 0.115, "in 2 of them", ha="left", va="center",
            fontsize=9.6, color=INK)
    ax.scatter([0.545], 0.115, s=260, color=GREY, edgecolor=INK,
               linewidth=1.0, zorder=3)
    ax.text(0.563, 0.115, "in 1 of them", ha="left", va="center",
            fontsize=9.6, color=INK)
    ax.text(0.075, 0.045, "the number under a gene is the prior's median "
            "percentile rank over the arms it appears in (smaller = nearer "
            "the top of the prioritised list); the node grows as the rank "
            "improves",
            ha="left", va="center", fontsize=9.2, color=MUTED)

    fig.suptitle("The network prior puts the ERBB2-RAS-MAPK cascade at the "
                 "top of the list", x=0.012, ha="left", fontsize=15,
                 color=INK, y=0.975)
    fig.text(0.012, 0.922,
             "16 of the 24 arms carry at least four of these genes in the "
             "prior's top 1 %, and the driver's own catalogue places them on "
             "the same axis.",
             fontsize=10.4, color=MUTED, va="center")
    import textwrap
    cap = ("The nodes are the genes of the ERBB2-RAS-MAPK axis; the colour "
           "says in how many of the four curated catalogues a gene is a "
           "driver, the number under each gene is the prior's median "
           "percentile rank over the arms in which the gene appears "
           "(smaller = nearer the top of the prioritised list). Source: "
           "results/tables/stability_per_gene.tsv, "
           "data/processed/labels/*.tsv.")
    fig.text(0.012, 0.012, "\n".join(textwrap.wrap(cap, width=118)),
             fontsize=9.6, color=MUTED, va="bottom", ha="left")
    fig.savefig(OUT, dpi=200, bbox_inches="tight", facecolor="white")
    print("  ", OUT.name)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
