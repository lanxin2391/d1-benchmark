"""The pathway-level detail behind the pathway bubble plot and network.

Control 32 (scripts/run_c32_pathway_level.py) counted, for every arm, how
many pathways the prior's top-100 picks enriched and how many of the
drivers' pathways those picks hit.  The 12/2 discussion asked for the
pathway level to be shown per pathway (a bubble plot) and as a network
(pathways linked by the drivers they share), so this script repeats the
same computation and keeps the per-pathway counts.

Everything is identical to Control 32: the same Reactome pathways (>= 5
genes), the same pre-computed RWR scores, the same splits, the same top-100
picks, the same 20 random permutations per fold and the same hypergeometric
enrichment test.  Only the output granularity is new: the per-pathway
counts instead of the arm-level totals.

Outputs:
  results/tables/c32_pathway_detail.tsv
        network, label, scorer, pathway, n_folds_significant
  results/tables/c32_pathway_detail_summary.tsv
        network, label, scorer, pathway, n_folds_significant,
        mean_hits_per_fold, n_driver_genes, q_driver
"""
from __future__ import annotations

import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse as sp
from scipy import stats as sps

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from d1.engine.baselines import degree_scores  # noqa: E402
from d1.engine.evaluate import read_splits  # noqa: E402
from d1.networks.io import load_network  # noqa: E402
from run_c32_pathway_level import (  # noqa: E402
    ALPHA, K, LABELS, N_FOLDS, N_PERM, NETS, NETWORKS, SEED, SPLITS,
    SCORES, TABLES, pathways_for_genes)

OUT = TABLES / "c32_pathway_detail.tsv"
SUMMARY = TABLES / "c32_pathway_detail_summary.tsv"
DRIVERS = TABLES / "c32_pathway_enrichment_drivers.tsv"
MEMBERS = TABLES / "c32_pathway_driver_members.tsv"


def log(msg: str):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def main() -> int:
    genes_r, _ = load_network(str(NETS / "reactome.tsv"))
    universe = set(genes_r)
    pathways = pathways_for_genes(universe)
    keep = {p: g for p, g in pathways.items() if len(g) >= 5}
    path_list = sorted(keep)
    path_ix = {p: i for i, p in enumerate(path_list)}
    gene_ix = {g: i for i, g in enumerate(sorted(universe))}
    r, c = [], []
    for p, gl in keep.items():
        for g in gl:
            r.append(path_ix[p])
            c.append(gene_ix[g])
    incidence = sp.csr_matrix((np.ones(len(r)), (r, c)),
                              shape=(len(path_list), len(gene_ix)))
    path_sizes = np.array([len(keep[p]) for p in path_list], dtype=float)
    log(f"{len(path_list)} pathways, the incidence matrix "
        f"{incidence.shape}")

    rows = []
    for net in NETWORKS:
        net_file = NETS / f"{net}.tsv"
        if not net_file.exists():
            continue
        genes, An = load_network(str(net_file))
        deg = degree_scores(An)
        index = pd.Series(np.arange(len(genes)), index=genes)
        for label in LABELS:
            sp_path = SPLITS / f"{label}__native_{net}.tsv"
            npz_path = SCORES / f"{net}__{label}.npz"
            if not sp_path.exists() or not npz_path.exists():
                continue
            d = np.load(npz_path, allow_pickle=True)
            ai = int(np.argmin(np.abs(np.asarray(d["alphas"], dtype=float)
                                      - ALPHA)))
            rwr_all = np.asarray(d["rwr"][ai], dtype=float)
            sp_ = read_splits(sp_path)
            sp_ = sp_.assign(idx=index.loc[sp_.gene].to_numpy())
            acc: dict[tuple[str, str], np.ndarray] = {}
            for (rep, fold) in sorted(sp_.groupby(["repeat", "fold"]).groups):
                if int(rep) >= N_FOLDS:
                    continue
                j = int(rep) * 5 + int(fold)
                if j >= rwr_all.shape[1]:
                    continue
                test = sp_[(sp_.repeat == rep) & (sp_.fold == fold)]
                ti = test.idx.to_numpy()
                names = test.gene.to_numpy()
                if len(ti) < K:
                    continue
                pool = [i for i, g in enumerate(names) if g in universe]
                if len(pool) < K:
                    continue
                picks = {
                    "the prior": np.argsort(-rwr_all[ti, j],
                                            kind="mergesort")[:K],
                    "degree": np.argsort(-deg[ti], kind="mergesort")[:K],
                }
                rng = np.random.default_rng(SEED + 13 * int(rep) + int(fold))
                for p_ in range(N_PERM):
                    picks[f"random {p_}"] = rng.permutation(len(pool))[:K]
                for name, idxs in picks.items():
                    sel = {names[i] for i in idxs if names[i] in universe}
                    n_sel = len(sel)
                    if n_sel == 0:
                        continue
                    vec = np.zeros(len(gene_ix), dtype=float)
                    for g in sel:
                        vec[gene_ix[g]] = 1.0
                    n_in = incidence @ vec
                    pv = sps.hypergeom.sf(n_in - 1, len(gene_ix),
                                          path_sizes, n_sel)
                    key = "a random pick" if name.startswith("random") else name
                    hit = (pv < 0.05).astype(np.int32)
                    if key in acc:
                        acc[key] += hit
                    else:
                        acc[key] = hit
            for key, hit in acc.items():
                for i in np.where(hit > 0)[0]:
                    rows.append({"network": net, "label": label,
                                 "scorer": key, "pathway": path_list[i],
                                 "n_folds_significant": int(hit[i])})
            log(f"  {net} x {label}: {len(acc)} scorers")
    df = pd.DataFrame(rows)
    df.to_csv(OUT, sep="\t", index=False)
    log(f"wrote {OUT.name} ({len(df)} rows)")

    drv = pd.read_csv(DRIVERS, sep="\t")
    drv_q = drv.groupby("pathway").q.min()
    drv_n = drv.groupby("pathway").n_positive.max()
    mem = pd.read_csv(MEMBERS, sep="\t")
    mem_n = mem.groupby("pathway").size()
    n_folds = N_FOLDS * 5
    summ = df.copy()
    summ["mean_hits_per_fold"] = summ.n_folds_significant / n_folds
    summ["n_driver_genes"] = summ.pathway.map(mem_n).fillna(0).astype(int)
    summ["q_driver"] = summ.pathway.map(drv_q)
    summ["n_driver_genes_max_label"] = summ.pathway.map(drv_n)
    summ.to_csv(SUMMARY, sep="\t", index=False)
    log(f"wrote {SUMMARY.name} ({len(summ)} rows)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
