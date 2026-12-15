"""v4 revision: H2 provenance test with the pre-registered class assignment.

The v3 manuscript's Table 1 re-classified the networks
(FunMap and IntAct as curated/literature, STRING full as protein) and the
frozen H2 test used that re-classification.  This script restores the
assignment frozen in docs/pre_registration.md:

    protein-derived : funmap, intact, string_phys700
    curated/lit.    : string_full700, string_full400, string_full900,
                      reactome, biogrid_curated
    RNA-derived     : rna_coexp, rna_coexp_d150k, rna_coexp_d250k

It recomputes the frozen statistic (partial F for the class term in
margin ~ log10(n_nodes) + coverage + class, 10,000 permutations of the
class labels, seed 20261203) on the 11-network extended panel and on the
released 6-network panel.  A second assignment that treats all STRING
full-channel networks as protein is reported as a sensitivity analysis.

Outputs:
  results/tables/v4_h2_provenance_summary.tsv
  results/tables/v4_h2_provenance_observations.tsv
"""
from __future__ import annotations

import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
TABLES = ROOT / "results/tables"
OBS = TABLES / "h2_adjusted_test_observations.tsv"

N_PERM = 10_000
SEED = 20261203

# Pre-registered assignment (docs/pre_registration.md, panel table).
PROVENANCE = {
    "funmap": "protein", "intact": "protein", "string_phys700": "protein",
    "string_full700": "curated", "string_full400": "curated",
    "string_full900": "curated", "reactome": "curated",
    "biogrid_curated": "curated",
    "rna_coexp": "rna", "rna_coexp_d150k": "rna", "rna_coexp_d250k": "rna",
}
# Sensitivity: all STRING full-channel networks count as protein.
PROVENANCE_SENS = dict(PROVENANCE)
PROVENANCE_SENS.update({
    "string_full700": "protein", "string_full400": "protein",
    "string_full900": "protein",
})
RELEASED = ["funmap", "rna_coexp", "string_phys700", "intact",
            "string_full700", "reactome"]
CLASSES = ["protein", "rna", "curated"]


def log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def design(sub, classes):
    dummies = np.column_stack(
        [(sub["provenance"].to_numpy() == c).astype(float) for c in classes[1:]])
    return np.column_stack([np.ones(len(sub)), sub["log_n_nodes"].to_numpy(),
                            sub["coverage"].to_numpy(), dummies])


def partial_f(sub, classes):
    y = sub["margin"].to_numpy(float)
    X = design(sub, classes)
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    resid = y - X @ beta
    rss_f = float((resid ** 2).sum())
    Xr = X[:, :3]
    beta_r, *_ = np.linalg.lstsq(Xr, y, rcond=None)
    resid_r = y - Xr @ beta_r
    rss_r = float((resid_r ** 2).sum())
    df1 = X.shape[1] - Xr.shape[1]
    df2 = len(y) - X.shape[1]
    if df2 <= 0 or rss_f <= 0:
        return np.nan
    return float(((rss_r - rss_f) / df1) / (rss_f / df2))


def perm_test(sub, classes):
    rng = np.random.default_rng(SEED)
    f_obs = partial_f(sub, classes)
    labels = sub["provenance"].to_numpy()
    null = np.empty(N_PERM)
    for i in range(N_PERM):
        s2 = sub.copy()
        s2["provenance"] = rng.permutation(labels)
        null[i] = partial_f(s2, classes)
    p = (1 + int((null >= f_obs).sum())) / (1 + N_PERM)
    return f_obs, p


def run(obs, mapping, panel_name, networks):
    sub = obs[obs.network.isin(networks)].copy()
    sub["provenance"] = sub.network.map(mapping)
    sub["log_n_nodes"] = np.log10(sub["n_nodes"].to_numpy(float))
    sizes = sub["provenance"].value_counts().to_dict()
    f_obs, p = perm_test(sub, CLASSES)
    log(f"{panel_name}: n={len(sub)}, class sizes={sizes}, "
        f"F={f_obs:.3f}, p={p:.4f}")
    return sub, f_obs, p, sizes


def main():
    obs = pd.read_csv(OBS, sep="\t")
    # one row per network: the per-network median margin over the labels
    obs = (obs.groupby("network", as_index=False)
           .agg(margin=("margin", "median"), n_nodes=("n_nodes", "first"),
                coverage=("coverage", "first")))
    rows, out_obs = [], []
    for label, mapping in [("pre-registered", PROVENANCE),
                           ("STRING-full-as-protein", PROVENANCE_SENS)]:
        for panel, nets in [("extended_11", list(PROVENANCE)),
                            ("released_6", RELEASED)]:
            sub, f_obs, p, sizes = run(obs, mapping, f"{label}/{panel}", nets)
            sub["assignment"] = label
            sub["panel"] = panel
            out_obs.append(sub)
            rows.append({
                "assignment": label, "panel": panel, "n_networks": len(sub),
                "class_sizes": ";".join(f"{k}:{v}" for k, v in sorted(sizes.items())),
                "F_class": f_obs, "p_permutation": p,
                "n_permutations": N_PERM, "seed": SEED,
                "decision": ("class effect detectable" if p < 0.05 else
                             "no class effect detectable on this panel"),
            })
    out_obs = pd.concat(out_obs, ignore_index=True)
    out_obs.to_csv(TABLES / "v4_h2_provenance_observations.tsv", sep="\t", index=False)
    summ = pd.DataFrame(rows)
    summ.to_csv(TABLES / "v4_h2_provenance_summary.tsv", sep="\t", index=False)
    print(summ.round(4).to_string(index=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
