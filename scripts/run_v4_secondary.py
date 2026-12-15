"""v4 revision: secondary endpoints (AUPRC, precision@K) from the score dumps.

Reads results/scores_v40/*.npz (one file per network x label, 200 folds,
rwr score at alpha = 0.5 and degree score for the same fold) and computes
paired delta vs degree for:
  * AUPRC (average precision)
  * precision@50, @100, @500 (fraction of the top-K test genes that are
    label positives; K is capped at the number of test genes)
Arm summary: mean over 40 repeats of per-repeat means, repeat-level 95% CI
(percentile bootstrap), number of positive repeats.

Output: results/tables/v4_secondary_endpoints.tsv
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score

ROOT = Path(__file__).resolve().parents[1]
SCORES = ROOT / "results/scores_v40"
OUT = ROOT / "results/tables/v4_secondary_endpoints.tsv"
KS = (50, 100, 500)
B = 2000
SEED = 20261215


def precision_at_k(score, y, k):
    k = min(int(k), len(y))
    if k <= 0:
        return np.nan
    top = np.argpartition(-score, k - 1)[:k]
    return float(y[top].mean())


def boot_ci(vals, rng):
    idx = rng.integers(0, len(vals), size=(B, len(vals)))
    m = vals[idx].mean(axis=1)
    return float(np.percentile(m, 2.5)), float(np.percentile(m, 97.5))


def main():
    rng = np.random.default_rng(SEED)
    rows = []
    for fp in sorted(SCORES.glob("*.npz")):
        d = np.load(fp, allow_pickle=True)
        net, label = fp.stem.split("__")
        y = d["y"].astype(int)
        deg = d["degree"]
        score = d["rwr"][0]
        in_test = d["in_test"].astype(bool)
        rep = d["repeat_idx"].astype(int)
        n_folds = score.shape[1]
        fold_delta = {k: np.empty(n_folds) for k in ("auprc",) + KS}
        for t in range(n_folds):
            m = in_test[t]
            yt = y[m]
            s = score[m, t]
            b = deg[m]
            fold_delta["auprc"][t] = (average_precision_score(yt, s)
                                      - average_precision_score(yt, b))
            for k in KS:
                fold_delta[k][t] = (precision_at_k(s, yt, k)
                                    - precision_at_k(b, yt, k))
        for endpoint in ("auprc",) + KS:
            v = fold_delta[endpoint]
            rep_means = np.array([v[rep == r].mean() for r in np.unique(rep)])
            lo, hi = boot_ci(rep_means, rng)
            rows.append({
                "network": net, "label": label,
                "endpoint": ("delta_auprc" if endpoint == "auprc"
                             else f"delta_precision_at_{endpoint}"),
                "n_repeats": len(rep_means),
                "mean": rep_means.mean(),
                "median": np.median(rep_means),
                "ci95_low": lo, "ci95_high": hi,
                "n_positive_repeats": int((rep_means > 0).sum()),
            })
        print(f"{net} x {label}: done", flush=True)
    out = pd.DataFrame(rows)
    out.to_csv(OUT, sep="\t", index=False)
    summ = (out.groupby("endpoint")
            .agg(n_arms=("mean", "size"), n_positive=("mean", lambda x: int((x > 0).sum())),
                 n_ci_excl0=("ci95_low", lambda x: int((x > 0).sum())),
                 median=("mean", "median"), min=("mean", "min"), max=("mean", "max")))
    print(summ.round(4).to_string())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
