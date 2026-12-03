"""The pathway gene sets and the driver membership, for the pathway figures.

The Control 32 analysis (scripts/run_c32_pathway_level.py) computed the
pathway enrichment of the drivers but kept the pathway -> gene mapping in
memory.  The 12/2 discussion asked for a pathway-level bubble plot and a
pathway network, both of which need the membership itself: which driver
genes sit in which pathway, so that two pathways can be linked when they
share drivers.

This script recomputes the mapping with the same code path as Control 32
(the same Reactome file, the same HGNC mapping, the same "at least 5 genes"
rule) and writes two additive tables.  It does not touch any Control 32
output.

Outputs:
  results/tables/c32_pathway_gene_sets.tsv   pathway, gene
  results/tables/c32_pathway_driver_members.tsv
        pathway, label, gene  (the driver genes inside a pathway)
"""
from __future__ import annotations

import sys
import time
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from d1.networks.io import load_network  # noqa: E402
from run_c32_pathway_level import (  # noqa: E402
    LABELS, NETS, pathways_for_genes)

TABLES = ROOT / "results/tables"
SETS = TABLES / "c32_pathway_gene_sets.tsv"
MEMBERS = TABLES / "c32_pathway_driver_members.tsv"


def log(msg: str):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def main() -> int:
    genes_r, _ = load_network(str(NETS / "reactome.tsv"))
    universe = set(genes_r)
    log(f"the Reactome network: {len(universe)} genes")
    pathways = pathways_for_genes(universe)
    keep = {p: g for p, g in pathways.items() if len(g) >= 5}
    log(f"  {len(pathways)} pathways, {len(keep)} with at least 5 genes")

    rows = [{"pathway": p, "gene": g, "n_genes": len(gl)}
            for p, gl in keep.items() for g in gl]
    df = pd.DataFrame(rows)
    df.to_csv(SETS, sep="\t", index=False)
    log(f"wrote {SETS.name} ({len(df)} rows)")

    mem = []
    for label in LABELS:
        lab_path = ROOT / f"data/processed/labels/{label}.tsv"
        if not lab_path.exists():
            continue
        pos = set(pd.read_csv(lab_path, sep="\t")["gene"]) & universe
        for p, gl in keep.items():
            for g in gl:
                if g in pos:
                    mem.append({"pathway": p, "label": label, "gene": g})
    md = pd.DataFrame(mem)
    md.to_csv(MEMBERS, sep="\t", index=False)
    log(f"wrote {MEMBERS.name} ({len(md)} rows)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
