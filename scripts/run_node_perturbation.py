"""The network-perturbation experiment: what happens when the map itself changes.

The seed-perturbation experiment (Control 14) perturbs the INPUT of the
prior: it drops a fraction of the training seeds.  The 12/2 discussion
asked about the perturbation in general, and the network itself has never
been perturbed in this project.  This script does that:

  * the top 1 %, 5 % and 10 % degree nodes are deleted (the hubs);
  * a random set of nodes of the same size as the 5 % hub set is deleted
    (the size-matched control: does the margin survive losing nodes at
    all, or only losing hubs?);
  * the seeds and the test genes are never deleted, so the input of the
    learner and the evaluation set stay exactly as they were -- only the
    map changes.

For every arm and every perturbation it reports the margin over the degree
baseline (the pre-registered endpoint, computed on the perturbed map), the
rank correlation between the perturbed and the unperturbed prioritised
list, and the overlap of their top 100.

The design is reduced on purpose: 3 networks (one protein, one RNA, one
curated), 2 catalogues, 10 of the 40 repeats (50 folds per arm), so that
the experiment fits in an afternoon.  It is exploratory (amendment 4): the
pre-registered endpoint is not touched.

Outputs:
  results/tables/node_perturbation.tsv
  results/tables/node_perturbation_summary.tsv
  docs/node_perturbation.md
"""
from __future__ import annotations

import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from d1.engine.baselines import degree_scores  # noqa: E402
from d1.engine.evaluate import evaluate, read_splits  # noqa: E402
from d1.engine.rwr import rwr, seed_matrix, transition_T  # noqa: E402
from d1.networks.io import load_network  # noqa: E402

NETS = ROOT / "data/processed/networks"
SPLITS = ROOT / "data/processed/splits_v40"
TABLES = ROOT / "results/tables"
DOC = ROOT / "docs/node_perturbation.md"

NETWORKS = ["funmap", "rna_coexp", "reactome"]
LABELS = ["intogen2024", "ot_all"]
ALPHA = 0.5
N_REPEATS = 10          # of the 40 released repeats
SEED = 20261202
# the perturbations: (name, the fraction of the nodes to delete, the mode)
PERTURBATIONS = [("none", 0.0, "none"),
                 ("hub 1 %", 0.01, "hub"),
                 ("hub 5 %", 0.05, "hub"),
                 ("hub 10 %", 0.10, "hub"),
                 ("random 5 %", 0.05, "random")]


def log(msg: str):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def remove_nodes(A, drop_idx, keep_idx):
    """Drop the edges of the nodes in drop_idx and any node left with no edge.

    The genes in keep_idx (the seeds and the test genes of the fold) are
    never removed, so the evaluation set does not change.
    """
    n = A.shape[0]
    mask = np.ones(n, dtype=bool)
    mask[drop_idx] = False
    mask[keep_idx] = True
    # a node whose neighbours are all dropped would end up with degree 0
    deg = np.asarray(A.sum(axis=1)).ravel()
    alive = mask & (deg > 0)
    while True:
        sub = A[alive][:, alive]
        d = np.asarray(sub.sum(axis=1)).ravel()
        bad = d == 0
        if not bad.any():
            break
        idx = np.where(alive)[0][bad]
        alive[idx] = False
        mask[alive] = True
    sub = A[alive][:, alive]
    return sub, np.where(alive)[0]


def spearman_value(a, b) -> float:
    """The Spearman correlation without a hypothesis test.

    The per-fold rank correlation is a descriptive quantity here (there is
    one per fold and no test is attached to it), so it is computed from
    the ranks directly.
    """
    ra = rankdata(a)
    rb = rankdata(b)
    if ra.std() == 0 or rb.std() == 0:
        return float("nan")
    return float(np.corrcoef(ra, rb)[0, 1])


def main() -> int:
    rows = []
    for net in NETWORKS:
        net_file = NETS / f"{net}.tsv"
        if not net_file.exists():
            continue
        genes, A = load_network(str(net_file))
        deg_full = np.asarray(A.sum(axis=1)).ravel()
        hub_order = np.argsort(-deg_full, kind="mergesort")
        rng = np.random.default_rng(SEED)
        rand_order = rng.permutation(len(genes))
        index = pd.Series(np.arange(len(genes)), index=genes)
        for label in LABELS:
            sp_path = SPLITS / f"{label}__native_{net}.tsv"
            if not sp_path.exists():
                continue
            sp = read_splits(sp_path)
            sp = sp.assign(idx=index.loc[sp.gene].to_numpy())
            for (rep, fold) in sorted(sp.groupby(["repeat", "fold"]).groups):
                if int(rep) >= N_REPEATS:
                    continue
                d = sp[sp.repeat == rep]
                seeds = d.loc[(d.fold != fold) & (d.y == 1), "idx"].to_numpy()
                test = d[d.fold == fold]
                ti = test.idx.to_numpy()
                ty = test.y.to_numpy()
                tg = test.gene.to_numpy()
                if len(ti) < 20 or len(seeds) < 5:
                    continue
                keep = np.unique(np.concatenate([seeds, ti]))
                base_scores = None
                for pname, frac, mode in PERTURBATIONS:
                    if frac == 0:
                        drop = np.array([], dtype=int)
                    else:
                        k = int(round(len(genes) * frac))
                        if mode == "hub":
                            drop = hub_order[:k]
                        else:
                            drop = rand_order[:k]
                        drop = drop[~np.isin(drop, keep)]
                    if len(drop) == 0:
                        A2 = A
                        alive = np.arange(len(genes))
                    else:
                        A2, alive = remove_nodes(A, drop, keep)
                    deg2 = degree_scores(A2)
                    WT = transition_T(A2)
                    seeds_new = np.searchsorted(alive, seeds)
                    ti_new = np.searchsorted(alive, ti)
                    P0 = seed_matrix(A2.shape[0], [seeds_new])
                    P, _ = rwr(WT, P0, alpha=ALPHA)
                    s = P[ti_new, 0]
                    ev_p = evaluate(s, ty, tg)
                    ev_d = evaluate(deg2[ti_new], ty, tg)
                    if base_scores is None:
                        base_scores = s
                        base_top = set(np.argsort(-s)[:100].tolist())
                        base_margin = ev_p["auroc"] - ev_d["auroc"]
                    rho = spearman_value(s, base_scores)
                    top = set(np.argsort(-s)[:100].tolist())
                    rows.append({
                        "network": net, "label": label,
                        "repeat": int(rep), "fold": int(fold),
                        "perturbation": pname, "mode": mode,
                        "fraction": frac,
                        "n_nodes_removed": int(len(genes) - len(alive)),
                        "n_edges_removed": int(A.nnz - A2.nnz),
                        "n_seeds": int(len(seeds)),
                        "auroc_prior": ev_p["auroc"],
                        "auroc_degree": ev_d["auroc"],
                        "delta_auroc": ev_p["auroc"] - ev_d["auroc"],
                        "margin_vs_unperturbed": (ev_p["auroc"] - ev_d["auroc"]
                                                  - base_margin),
                        "rank_corr_vs_unperturbed": rho,
                        "top100_overlap": len(top & base_top) / 100.0,
                    })
            log(f"  {net} x {label}: done")
    df = pd.DataFrame(rows)
    df.to_csv(TABLES / "node_perturbation.tsv", sep="\t", index=False)
    log(f"wrote node_perturbation.tsv ({len(df)} rows)")

    arm = (df.groupby(["network", "label", "perturbation", "mode", "fraction"])
           .agg(delta_auroc=("delta_auroc", "mean"),
                auroc_prior=("auroc_prior", "mean"),
                auroc_degree=("auroc_degree", "mean"),
                margin_vs_unperturbed=("margin_vs_unperturbed", "mean"),
                rank_corr=("rank_corr_vs_unperturbed", "mean"),
                top100_overlap=("top100_overlap", "mean"),
                nodes_removed=("n_nodes_removed", "mean"),
                n_folds=("delta_auroc", "size")).reset_index())
    arm.to_csv(TABLES / "node_perturbation_summary.tsv", sep="\t",
               index=False)
    log("wrote node_perturbation_summary.tsv")
    write_doc(df, arm)
    log(f"wrote {DOC.name}")
    return 0


def write_doc(df, arm):
    lines = [
        "# The network-perturbation experiment",
        "",
        "**Date:** 2026-12-02  ",
        "**Script:** `scripts/run_node_perturbation.py`  ",
        "**Tables:** `node_perturbation.tsv`, `node_perturbation_summary.tsv`",
        "",
        "## The question",
        "",
        "Control 14 perturbs the input of the prior (it drops a fraction of "
        "the training seeds).  This one perturbs the **map**: the top 1 %, "
        "5 % and 10 % degree nodes are deleted, and a random set of nodes "
        "of the same size as the 5 % hub set is deleted as the "
        "size-matched control.  The seeds and the test genes are never "
        "deleted, so only the network changes.",
        "",
        "## The design",
        "",
        "3 networks (funmap = protein, rna_coexp = RNA, reactome = curated), "
        "2 catalogues (intogen2024, ot_all), 10 of the 40 released repeats "
        "(50 folds per arm), the locked learner (RWR, alpha = 0.5) and the "
        "released splits.  Exploratory family (amendment 4): the "
        "pre-registered endpoint is not touched.",
        "",
        "## The result",
        "",
        "| network | label | perturbation | nodes removed | the margin | "
        "the change vs the unperturbed map | the rank correlation | the "
        "top-100 overlap |",
        "|---|---|---|---|---|---|---|---|",
    ]
    for r in arm.itertuples():
        lines.append(
            f"| {r.network} | {r.label} | {r.perturbation} | "
            f"{r.nodes_removed:.0f} | {r.delta_auroc:+.4f} | "
            f"{r.margin_vs_unperturbed:+.4f} | {r.rank_corr:.3f} | "
            f"{r.top100_overlap:.2f} |")
    lines += [
        "",
        "## Caveats",
        "",
        "1. A reduced design (10 of the 40 repeats, 3 of the 6 networks, 2 "
        "of the 4 catalogues); it is a first look, not the full grid.",
        "2. Deleting nodes changes the network size, so the degree baseline "
        "changes too; that is why the endpoint is the margin over degree "
        "recomputed on the same perturbed map.",
        "3. A node that is a seed or a test gene of the fold is never "
        "deleted, so the input of the learner and the evaluation set are "
        "identical across the perturbations.",
    ]
    DOC.write_text("\n".join(lines) + "\n", encoding="utf-8")


if __name__ == "__main__":
    raise SystemExit(main())
