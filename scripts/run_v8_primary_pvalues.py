"""Full-precision primary-test P/q values, BH/BY sensitivity and TOST definitions."""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import stats as sps

from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
T = ROOT / "results/tables"


def bh(p):
    p = np.asarray(p, float); n = len(p); order = np.argsort(p)
    q = p[order] * n / (np.arange(n) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(n); out[order] = np.minimum(q, 1.0)
    return out


def by(p):
    return bh(p) * np.sum(1.0 / np.arange(1, len(p) + 1))


def main():
    d = pd.read_csv(T / "stats_ci_all_units_v40.tsv", sep="\t")
    d = d[np.isclose(d.alpha, 0.5)].copy().reset_index(drop=True)
    n = d.n_repeats.astype(int)
    df = n - 1
    se = d.sd_repeat.to_numpy(float) / np.sqrt(n.to_numpy(float))
    mean = d["mean"].to_numpy(float)
    t = mean / se
    p1 = sps.t.sf(t, df)
    p2 = 2 * sps.t.sf(np.abs(t), df)
    tost_lo = (mean + 0.05) / se
    tost_hi = (mean - 0.05) / se
    p_lo = sps.t.sf(tost_lo, df)      # H1: mu > -0.05
    p_hi = sps.t.cdf(tost_hi, df)     # H1: mu < +0.05
    crit = sps.t.ppf(0.95, df)
    out = pd.DataFrame({
        "network": d.network, "label": d.label, "mean": mean, "sd_repeat": d.sd_repeat,
        "n_repeats": n, "df": df, "se_repeat": se, "t_one_sided": t,
        "p_one_sided": p1, "p_two_sided": p2,
        "q_BH": bh(p1), "q_BY": by(p1),
        "reject_positive_BH": bh(p1) < 0.05, "reject_positive_BY": by(p1) < 0.05,
        "tost_t_low": tost_lo, "tost_p_low": p_lo,
        "tost_t_high": tost_hi, "tost_p_high": p_hi,
        "tost_ci90_low": mean - crit * se, "tost_ci90_high": mean + crit * se,
        "tost_equivalent": (p_lo < 0.05) & (p_hi < 0.05),
    })
    out.to_csv(T / "v8_primary_pvalues_full.tsv", sep="\t", index=False, float_format="%.15g")
    print("positive BH", int(out.reject_positive_BH.sum()), "BY", int(out.reject_positive_BY.sum()))
    print("equiv", int(out.tost_equivalent.sum()))
    pos = out[out["mean"] > 0].sort_values("p_one_sided")
    print("weakest positive:", pos.tail(1)[["network", "label", "mean", "t_one_sided", "p_one_sided", "q_BH", "q_BY"]].to_string(index=False))
    print("negative arm:", out[out["mean"] < 0][["network", "label", "p_one_sided", "q_BY"]].to_string(index=False))
    print("TOST equiv arms:", out[out.tost_equivalent][["network", "label", "tost_ci90_low", "tost_ci90_high"]].round(4).to_string(index=False))


if __name__ == "__main__":
    main()
