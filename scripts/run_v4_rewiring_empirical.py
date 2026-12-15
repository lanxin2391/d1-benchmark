"""v4 revision: rewiring null with a matched statistic.

The v3 implementation compared a first-fold random-graph value to a full-fold
observed mean and used the Monte Carlo standard error of the null mean as the
denominator of z.  This script recomputes the control from the per-fold
rewired run files in results/runs/w5:

  * for each arm and each random graph b, T_b = mean over the 50 folds of
    AUROC(rwr) - AUROC(degree) on the rewired graph;
  * T_obs is the observed full-fold mean from w5_p_values.tsv;
  * p_emp = (1 + #{b: T_b >= T_obs}) / (B + 1);
  * effect_z = (T_obs - mean T_null) / SD(T_null) (effect-size z, not a
    Monte Carlo standard-error z);
  * q is Benjamini-Hochberg over the 24 arms.

Output: results/tables/v4_rewiring_empirical.tsv
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RUNS = ROOT / "results/runs/w5"
TABLES = ROOT / "results/tables"
OUT = TABLES / "v4_rewiring_empirical.tsv"


def bh(p):
    p = np.asarray(p, dtype=float)
    n = len(p)
    order = np.argsort(p, kind="mergesort")
    ranked = p[order] * n / np.arange(1, n + 1)
    # enforce monotonicity from the largest p downwards
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    q = np.empty(n)
    q[order] = np.minimum(1.0, ranked)
    return q


def arm_null(net, label):
    files = sorted(RUNS.glob(f"rewired_{net}_seed*__{label}.tsv"))
    vals = []
    for fp in files:
        d = pd.read_csv(fp, sep="\t")
        rwr = d[d.method == "rwr"].sort_values(["repeat", "fold"])
        deg = d[d.method == "degree"].sort_values(["repeat", "fold"])
        # both methods have the same (repeat, fold) rows and are paired
        vals.append(float((rwr.auroc.to_numpy() - deg.auroc.to_numpy()).mean()))
    return np.asarray(vals)


def main():
    obs = pd.read_csv(TABLES / "w5_p_values.tsv", sep="\t")
    obs = obs.set_index(["network", "label"])
    rows = []
    for (net, label), r in obs.iterrows():
        t = arm_null(net, label)
        B = len(t)
        tobs = float(r["observed_delta"])
        ge = int((t >= tobs - 1e-12).sum())
        p_emp = (1 + ge) / (B + 1)
        rows.append({
            "network": net, "label": label, "B": B, "observed": tobs,
            "null_mean": float(t.mean()), "null_sd": float(t.std(ddof=1)),
            "effect_z": float((tobs - t.mean()) / t.std(ddof=1)),
            "p_emp": p_emp, "ge": ge,
        })
    out = pd.DataFrame(rows)
    out["q"] = bh(out.p_emp)
    out.to_csv(OUT, sep="\t", index=False)
    print(out.sort_values("p_emp").to_string(index=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
