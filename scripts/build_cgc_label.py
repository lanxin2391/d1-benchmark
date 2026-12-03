"""Build the CGC (Cancer Gene Census) catalogue as a project label.

The Cancer Gene Census is the COSMIC/CGP curation that is driven by
somatic mutation evidence rather than by the literature reading of the
four canonical catalogues, so it is the fifth catalogue the item-18 plan
asks for: a different curation mechanism, not a fifth vote.

The raw export is the COSMIC census TSV (downloaded by hand from
https://cancer.sanger.ac.uk/cosmic -> Cancer Gene Census -> Export TSV);
it carries the Tier column (1 = the high-confidence cancer gene set,
2 = the candidate set), the somatic/germline flags and the tumour types.

Two labels are built:

  cgc_tier1.tsv   the Tier 1 genes only (the primary fifth catalogue)
  cgc_all.tsv     Tier 1 + Tier 2 (a sensitivity label)

Both follow the C3 label schema used by every other label in the project:
gene, rank (1..n), source, release.

Outputs:
  data/processed/labels/cgc_tier1.tsv
  data/processed/labels/cgc_all.tsv
  results/tables/cgc_census_summary.tsv
"""
from __future__ import annotations

import sys
import time
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data/raw/labels"
LABELS = ROOT / "data/processed/labels"
TABLES = ROOT / "results/tables"
SUMMARY = TABLES / "cgc_census_summary.tsv"


def log(msg: str):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def find_raw() -> Path:
    cands = sorted(RAW.glob("Census_*.tsv"))
    if not cands:
        raise SystemExit("no Census_*.tsv in data/raw/labels")
    # the exports are timestamped; the Tier-1-only export is the smaller one
    return max(cands, key=lambda p: p.stat().st_size)


def main() -> int:
    raw = find_raw()
    log(f"the raw export: {raw.name}")
    df = pd.read_csv(raw, sep="\t", dtype=str, encoding="utf-8")
    log(f"  {len(df)} rows, {len(df.columns)} columns")
    df["Tier"] = df["Tier"].astype(str).str.strip()

    canon = ["intogen2024", "ot_all", "ot_nolit", "intogen_temporal_new"]
    genes_canon = {}
    for c in canon:
        d = pd.read_csv(LABELS / f"{c}.tsv", sep="\t", dtype=str)
        genes_canon[c] = set(d.gene.dropna())

    rows = []
    for name, keep in (("cgc_tier1", {"1"}), ("cgc_all", {"1", "2"})):
        sub = df[df.Tier.isin(keep)].copy()
        genes = sub["Gene Symbol"].dropna().astype(str).str.strip()
        genes = genes[genes != ""]
        genes = genes[~genes.duplicated()].sort_values()
        out = pd.DataFrame({"gene": genes})
        out["rank"] = range(1, len(out) + 1)
        out["source"] = "cosmic_cancer_gene_census"
        out["release"] = ("2026-12-03 (COSMIC Cancer Gene Census, tier 1)"
                          if name == "cgc_tier1" else
                          "2026-12-03 (COSMIC Cancer Gene Census, tiers 1+2)")
        out.to_csv(LABELS / f"{name}.tsv", sep="\t", index=False,
                   lineterminator="\n")
        log(f"  wrote {name}.tsv: {len(out)} genes")
        for c in canon:
            inter = len(set(out.gene) & genes_canon[c])
            union = len(set(out.gene) | genes_canon[c])
            rows.append({"label": name, "tier": "+".join(sorted(keep)),
                         "n_genes": len(out),
                         "compared_with": c,
                         "n_overlap": inter,
                         "jaccard": inter / union if union else float("nan")})
    pd.DataFrame(rows).to_csv(SUMMARY, sep="\t", index=False,
                               lineterminator="\n")
    log(f"wrote {SUMMARY.name}")
    for r in rows:
        if r["tier"] == "1":
            log(f"  {r['label']} vs {r['compared_with']}: "
                f"Jaccard {r['jaccard']:.3f} ({r['n_overlap']} genes)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
