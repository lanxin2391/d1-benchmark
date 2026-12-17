"""Regenerate the manifest of the per-gene score dumps actually used by v4/v7 scripts.

Fields are read from each NPZ file (shape, alpha values, fold/repeat counts)
and the SHA-256 is recomputed from the file bytes.  This replaces the stale
manifest that listed alphas 0.3,0.5,0.7 even though the released dumps store
only the alpha=0.5 slice.
"""
from __future__ import annotations

import hashlib
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
SCORES = ROOT / "results" / "scores_v40"
OUT = ROOT / "results" / "tables" / "stats_per_gene_scores_manifest.tsv"


def main() -> int:
    rows = []
    for fp in sorted(SCORES.glob("*.npz")):
        d = np.load(fp, allow_pickle=True)
        alphas = np.asarray(d["alphas"], dtype=float)
        if not (len(alphas) == 1 and np.isclose(alphas[0], 0.5)):
            raise ValueError(f"{fp.name}: expected a single alpha=0.5 slice, got {alphas}")
        n_genes = int(len(d["genes"]))
        n_folds = int(d["in_test"].shape[0])
        n_repeats = int(len(np.unique(d["repeat_idx"])))
        rows.append({
            "file": fp.name,
            "bytes": fp.stat().st_size,
            "sha256": hashlib.sha256(fp.read_bytes()).hexdigest(),
            "n_genes": n_genes,
            "n_positives": int(np.asarray(d["y"]).astype(int).sum()),
            "n_folds": n_folds,
            "n_repeats": n_repeats,
            "alphas": ",".join(f"{a:g}" for a in alphas),
            "alpha_primary": 0.5,
            "rwr_shape": "x".join(str(x) for x in d["rwr"].shape),
        })
    df = pd.DataFrame(rows)
    df.to_csv(OUT, sep="\t", index=False, lineterminator="\n")
    print(f"wrote {OUT} ({len(df)} rows)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
