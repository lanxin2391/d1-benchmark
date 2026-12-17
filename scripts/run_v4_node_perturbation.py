"""v4 revision: matched node-deletion perturbation.

Fixes the v3 Control-14 implementation:
  * hub and random controls delete the same number of nodes (the random set
    is sampled from the deletable pool of that fold, excluding protected
    seeds and test genes; the hub set is the top-k deletable nodes);
  * the number of protected high-degree nodes and the actual deleted node
    and edge counts are stored per fold;
  * connectedness is restored by iteratively removing isolated non-protected
    nodes; protected nodes are never removed.  A protected test node that
    becomes isolated receives score 0; an isolated seed retains its restart
    mass but cannot propagate.  Both counts are stored so the evaluation set
    is identical across perturbations.

Design: 3 networks x 2 catalogues x 10 repeats (50 folds), exploratory.
Outputs:
  results/tables/v4_node_perturbation_folds.tsv
  results/tables/v4_node_perturbation_summary.tsv
"""
from __future__ import annotations

import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import rankdata

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from d1.engine.baselines import degree_scores
from d1.engine.evaluate import evaluate, read_splits
from d1.engine.rwr import rwr, seed_matrix, transition_T


def transition_T_allow_zero(A):
    """W^T with zero rows for degree-0 (isolated, protected) vertices."""
    A = sp.csr_matrix(A, dtype=np.float64)
    deg = np.asarray(A.sum(axis=1)).ravel()
    inv = np.zeros_like(deg, dtype=np.float64)
    nz = deg > 0
    inv[nz] = 1.0 / deg[nz]
    W = sp.diags(inv) @ A
    return sp.csr_matrix(W.T)
from d1.networks.io import load_network

NETS = ["funmap", "rna_coexp", "reactome"]
LABELS = ["intogen2024", "ot_all"]
ALPHA = 0.5
N_REPEATS = 10
SEED = 20261202
PERTURBATIONS = [("none", 0.0, "none"), ("hub 1%", 0.01, "hub"),
                 ("hub 5%", 0.05, "hub"), ("hub 10%", 0.10, "hub"),
                 ("random 5%", 0.05, "random")]


def log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def remove_nodes(A, drop_idx, keep_idx):
    n = A.shape[0]
    keep_mask = np.zeros(n, dtype=bool)
    keep_mask[keep_idx] = True
    alive = np.ones(n, dtype=bool)
    alive[drop_idx] = False
    alive[keep_idx] = True
    while True:
        keep_alive = keep_mask & alive
        sub = A[alive][:, alive]
        d = np.asarray(sub.sum(axis=1)).ravel()
        alive_idx = np.where(alive)[0]
        keep_in_alive = keep_mask[alive_idx]
        bad = (d == 0) & (~keep_in_alive)
        if not bad.any():
            break
        alive[alive_idx[bad]] = False
    # keep isolated protected vertices as isolated vertices
    sub = A[alive][:, alive]
    d = np.asarray(sub.sum(axis=1)).ravel()
    keep_in_alive = keep_mask[alive]
    n_isolated_protected = int((d[keep_in_alive] == 0).sum())
    return sub, np.where(alive)[0], n_isolated_protected


def spearman(a, b):
    ra, rb = rankdata(a), rankdata(b)
    if ra.std() == 0 or rb.std() == 0:
        return np.nan
    return float(np.corrcoef(ra, rb)[0, 1])


def main():
    rows, skipped = [], 0
    for net in NETS:
        genes, A = load_network(str(ROOT / f"data/processed/networks/{net}.tsv"))
        deg_full = np.asarray(A.sum(axis=1)).ravel()
        hub_order = np.argsort(-deg_full, kind="mergesort")
        index = pd.Series(np.arange(len(genes)), index=genes)
        for label in LABELS:
            sp = read_splits(str(ROOT / f"data/processed/splits_v40/{label}__native_{net}.tsv"))
            sp["idx"] = index.loc[sp.gene].to_numpy()
            for (rep, fold) in sorted(sp.groupby(["repeat", "fold"]).groups):
                if int(rep) >= N_REPEATS:
                    continue
                d = sp[sp.repeat == rep]
                seeds = d.loc[(d.fold != fold) & (d.y == 1), "idx"].to_numpy()
                test = d[d.fold == fold]
                ti = test.idx.to_numpy()
                ty = test.y.to_numpy()
                tg = test.gene.to_numpy()
                keep = np.unique(np.concatenate([seeds, ti]))
                keep_mask = np.zeros(len(genes), dtype=bool)
                keep_mask[keep] = True
                base_scores = None
                base_top = None
                base_margin = None
                for pname, frac, mode in PERTURBATIONS:
                    k = 0 if frac == 0 else min(int(round(len(genes) * frac)),
                                                int((~keep_mask).sum()))
                    protected_hub = 0
                    if k == 0:
                        drop = np.array([], dtype=int)
                        alive = np.arange(len(genes))
                        sub = A
                    else:
                        if mode == "hub":
                            cand = hub_order[~keep_mask[hub_order]]
                            drop = cand[:k]
                            protected_hub = int(keep_mask[hub_order[:k]].sum())
                        else:
                            rng = np.random.default_rng(SEED + 1000 * int(rep) + 37 * int(fold) + int(frac * 100))
                            cand = np.where(~keep_mask)[0]
                            drop = rng.choice(cand, size=k, replace=False)
                            protected_hub = np.nan
                        sub, alive, n_iso_prot = remove_nodes(A, drop, keep)
                    if k == 0:
                        n_iso_prot = 0
                    deg2 = degree_scores(sub)
                    WT = transition_T_allow_zero(sub)
                    seeds_new = np.searchsorted(alive, seeds)
                    ti_new = np.searchsorted(alive, ti)
                    # isolated protected vertices: separate seeds and test nodes
                    iso_alive = (deg2 == 0)
                    iso_seed = int(iso_alive[seeds_new].sum()) if len(seeds_new) else 0
                    iso_test = int(iso_alive[ti_new].sum()) if len(ti_new) else 0
                    P, _ = rwr(WT, seed_matrix(sub.shape[0], [seeds_new]), alpha=ALPHA)
                    s = P[ti_new, 0]
                    ev_p = evaluate(s, ty, tg)
                    ev_d = evaluate(deg2[ti_new], ty, tg)
                    if base_scores is None:
                        base_scores = s
                        base_top = set(np.argsort(-s, kind="mergesort")[:100].tolist())
                        base_margin = ev_p["auroc"] - ev_d["auroc"]
                    top = set(np.argsort(-s, kind="mergesort")[:100].tolist())
                    rows.append({
                        "network": net, "label": label, "repeat": int(rep), "fold": int(fold),
                        "perturbation": pname, "mode": mode, "fraction": frac,
                        "target_k": k, "deletable_pool": int((~keep_mask).sum()),
                        "n_nodes_removed": int(len(genes) - len(alive)),
                        "n_edges_removed": int((A.nnz - sub.nnz) // 2),
                        "n_symmetric_nnz_removed": int(A.nnz - sub.nnz),
                        "n_protected_hubs_in_topk": protected_hub,
                        "n_isolated_protected": int(n_iso_prot),
                        "n_isolated_seeds": iso_seed,
                        "n_isolated_test": iso_test,
                        "n_seeds": int(len(seeds)), "n_test": int(len(ti)),
                        "auroc_prior": ev_p["auroc"], "auroc_degree": ev_d["auroc"],
                        "delta_auroc": ev_p["auroc"] - ev_d["auroc"],
                        "margin_vs_unperturbed": ev_p["auroc"] - ev_d["auroc"] - base_margin,
                        "rank_corr": spearman(s, base_scores),
                        "top100_overlap": len(top & base_top) / 100.0,
                    })
            log(f"{net} x {label}: done")
    df = pd.DataFrame(rows)
    df.to_csv(ROOT / "results/tables/v4_node_perturbation_folds.tsv", sep="\t", index=False)
    # arm-level summary; pair hub 5% and random 5% by fold
    arm = (df.groupby(["network", "label", "perturbation"])
           .agg(target_k=("target_k", "mean"),
                nodes_removed=("n_nodes_removed", "mean"),
                edges_removed=("n_edges_removed", "mean"),
                isolated_protected=("n_isolated_protected", "mean"),
                isolated_seeds=("n_isolated_seeds", "mean"),
                isolated_test=("n_isolated_test", "mean"),
                delta_auroc=("delta_auroc", "mean"),
                margin_vs_unperturbed=("margin_vs_unperturbed", "mean"),
                rank_corr=("rank_corr", "mean"),
                top100_overlap=("top100_overlap", "mean"),
                n_folds=("delta_auroc", "size")).reset_index())
    arm.to_csv(ROOT / "results/tables/v4_node_perturbation_summary.tsv", sep="\t", index=False)
    print(arm.round(4).to_string(index=False))
    log(f"skipped folds: {skipped}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
