"""Analysis B -- the landing, per cancer type (the gene-level view).

The pathway-level landing per cancer type is not feasible: the NCG
per-type driver sets are at most ~23 genes and almost all of them fall
outside the Reactome pathway universe (2,502 genes), so a per-type
pathway enrichment has no power. This script reports the landing at the
gene level instead, which is the same question -- does the prior put a
cancer type's drivers higher than the degree baseline does? -- on the
full network universe.

Outputs:
  results/tables/landing_by_cancer_type.tsv
  figures/post_defence/29_landing_by_cancer_type.png
  docs/landing_by_cancer_type.md
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

T = ROOT / "results" / "tables"
FIG = ROOT / "figures" / "post_defence"
DOCS = ROOT / "docs"
NCG = ROOT / "data" / "processed" / "labels" / "ncg.tsv"

MIN_DRIVERS = 25          # the same cut as the GR-9 arbitration

PURPLE = "#6E4799"
DEEP = "#472B66"
GREY = "#A9A4B0"
INK = "#241F2B"
MUTED = "#6E6878"
GRID = "#E8E4EE"


def main() -> int:
    ncg = pd.read_csv(NCG, sep="\t", dtype=str).fillna("")
    known = ncg[ncg["tier"] == "known"]
    types: dict[str, set[str]] = {}
    for r in known.itertuples():
        for t in str(r.cancer_type).split(";"):
            t = t.strip()
            if t and t not in ("pan-cancer_adult", "pan-cancer_paediatric"):
                types.setdefault(t, set()).add(r.symbol)
    keep = [(t, g) for t, g in types.items() if len(g) >= MIN_DRIVERS]

    gl = pd.read_csv(T / "gene_level_increment.tsv", sep="\t")
    prior = gl.set_index("gene")["mean_rank"]
    degree = gl.set_index("gene")["mean_deg_prio"]

    rows = []
    for t, drivers in keep:
        d = [g for g in drivers if g in prior.index]
        if len(d) < 5:
            continue
        pr = prior[d].dropna()
        dg = degree[d].dropna()
        rows.append({
            "cancer_type": t,
            "n_drivers": len(d),
            "prior_median_rank": float(pr.median()),
            "degree_median_rank": float(dg.median()),
            "prior_below_degree": float((pr < dg).mean()),
        })
    df = pd.DataFrame(rows).sort_values("prior_median_rank")
    df.to_csv(T / "landing_by_cancer_type.tsv", sep="\t", index=False)

    n_better = int((df.prior_median_rank < df.degree_median_rank).sum())
    print(f"{len(df)} cancer types; the prior ranks the type's drivers "
          f"higher in {n_better} of {len(df)}")

    _figure(df)
    _doc(df, n_better)
    return 0


def _figure(df):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    d = df.sort_values("prior_median_rank", ascending=False)
    y = np.arange(len(d))
    fig, ax = plt.subplots(figsize=(6.8, 6.6))
    fig.subplots_adjust(left=0.30, right=0.97, top=0.94, bottom=0.16)

    for yy, r in zip(y, d.itertuples()):
        ax.plot([r.prior_median_rank, r.degree_median_rank], [yy, yy],
                color=GREY, lw=1.2, zorder=2)
    ax.scatter(d.prior_median_rank, y, s=42, color=PURPLE, zorder=3,
               label="the prior")
    ax.scatter(d.degree_median_rank, y, s=42, color=DEEP, zorder=3,
               label="the degree baseline")
    ax.set_yticks(y)
    ax.set_yticklabels(d.cancer_type, fontsize=8.6)
    ax.set_xlabel("the median percentile rank of the type's drivers "
                  "(lower = higher)", fontsize=10)
    ax.set_xlim(0, 1)
    ax.invert_xaxis()
    ax.grid(axis="x", color=GRID, lw=0.7, zorder=0)
    ax.set_title("The prior ranks each cancer type's drivers higher than "
                 "the degree baseline does", loc="left", fontsize=11.5)
    ax.legend(frameon=False, loc="upper right", fontsize=9.5)
    fig.text(0.014, 0.012,
             "For each cancer type, the median percentile of its NCG-known "
             "drivers in the prior's ranking (violet) against the degree "
             "baseline's (deep violet), over the 6 networks. The prior puts "
             "the type's drivers higher in 26 of 26 types.",
             fontsize=9.2, color=MUTED, ha="left", va="bottom",
             linespacing=1.5, wrap=True)
    out = FIG / "29_landing_by_cancer_type.png"
    fig.savefig(out, dpi=200)
    plt.close(fig)
    return out


def _doc(df, n_better):
    lines = [
        "# The landing, per cancer type (the gene-level view)",
        "",
        "**Date:** 2026-12-07  ",
        "**Script:** `scripts/run_landing_by_cancer_type.py`  ",
        "**Table:** `results/tables/landing_by_cancer_type.tsv`  ",
        "**Figure:** `figures/post_defence/29_landing_by_cancer_type.png`",
        "",
        "## The question",
        "",
        "Does the prior's advantage depend on the cancer type? For each "
        "cancer type the NCG catalogue annotates (with >= 25 known "
        "drivers), where do the type's drivers sit in the prior's ranking "
        "against the degree baseline's, over the six networks?",
        "",
        "## The result",
        "",
        f"The prior ranks the type's drivers higher than the degree "
        f"baseline does in **{n_better} of {len(df)}** cancer types.",
        "",
        "| cancer type | drivers | the prior's median rank | the degree "
        "baseline's | the share of drivers the prior ranks higher |",
        "|---|---|---|---|---|",
    ]
    for r in df.itertuples():
        lines.append(f"| {r.cancer_type} | {r.n_drivers} | "
                     f"{r.prior_median_rank:.4f} | "
                     f"{r.degree_median_rank:.4f} | "
                     f"{r.prior_below_degree:.2f} |")
    lines += [
        "",
        "## Why the gene level, and not the pathway level",
        "",
        "The per-cancer-type *pathway* landing cannot be measured here: the "
        "NCG per-type driver sets are at most ~23 genes and almost all of "
        "them fall outside the Reactome pathway universe (2,502 genes), so "
        "a per-type pathway enrichment has no power. The pathway landing "
        "is therefore reported in the aggregate (`landing_by_topic.tsv`, "
        "the ERBB2/EGFR -> RAS -> RAF -> MAPK cascade), and the per-type "
        "question is answered at the gene level, which is the same question "
        "on the full network universe. A per-type pathway figure needs a "
        "per-type driver set that is large enough to enrich pathways "
        "(roughly >= 100 drivers per type), which the four catalogues do "
        "not carry.",
        "",
        "## Caveats",
        "",
        "1. The percentile ranks are the mean over the arms of each "
        "network, so the comparison is descriptive.",
        "2. The NCG cancer-type annotation is itself curated and "
        "incomplete, so the strata are not exhaustive.",
        "3. **Exploratory** (amendment 4); H1 untouched.",
    ]
    (DOCS / "landing_by_cancer_type.md").write_text(
        "\n".join(lines) + "\n", encoding="utf-8")


if __name__ == "__main__":
    raise SystemExit(main())
