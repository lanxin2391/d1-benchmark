"""N1 sensitivity: pathway enrichment against the fold-specific eligible pool.

The candidate lists are frozen exactly as in the parent analysis: same top-100
RWR and degree lists and the same 20 random draws per fold (same seed).  Only
the hypergeometric background changes from the global Reactome annotation
universe (3,953 genes) to U = eligible test genes of that network and fold in
the Reactome annotation universe:

    M = |U|, K = |S intersect U|, n = number of candidates, x = |candidate intersect S|
    P(X >= x) = hypergeom.sf(x - 1, M, K, n)

The driver-enriched reference sets are held fixed at their primary-analysis
values so the sensitivity isolates the background definition.  Per-draw BH
and the >=20% draw hit rule are unchanged.  Pathways with K = 0 receive p = 1
and cannot become hits.  Folds with fewer than 100 eligible test genes are
skipped, as in the parent implementation, and counted.

Outputs (results/tables/):
  v8_pathway_background_network.tsv
  v8_pathway_background_overall.tsv
  v8_pathway_background_diag.tsv
  v8_pathway_background_compare.tsv
  v8_pathway_background_overall_compare.tsv
"""
from __future__ import annotations

import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats as sps

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from d1.engine.evaluate import read_splits
from d1.networks.io import load_network
from scripts.run_v4_pathway import (
    ALPHA, K, LABELS, N_PERM, N_REPEATS, NETS, SEED, TABLES,
    bh, build_incidence, driver_enrichment, load_pathway_collection,
)


def log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def main() -> int:
    t0 = time.time()
    sets, _ = load_pathway_collection(False)
    genes_r, _ = load_network(str(ROOT / "data/processed/networks/reactome.tsv"))
    universe = sorted(genes_r)
    path_list, gene_ix, inc, sizes = build_incidence(sets, universe)
    _, driver_sets = driver_enrichment(universe, gene_ix, inc, sizes, path_list)
    log(f"loaded {len(path_list)} gene sets over {len(universe)} genes")

    net_rows, fold_calls, diag = [], [], []
    for net in NETS:
        genes, _ = load_network(str(ROOT / f"data/processed/networks/{net}.tsv"))
        index = pd.Series(np.arange(len(genes)), index=genes)
        for label in LABELS:
            fp = ROOT / f"results/scores_v40/{net}__{label}.npz"
            if not fp.exists():
                continue
            d = np.load(fp, allow_pickle=True)
            alphas = np.asarray(d["alphas"], dtype=float)
            match = np.where(np.isclose(alphas, ALPHA, atol=1e-12))[0]
            if len(match) != 1:
                raise ValueError(f"{fp.name}: expected one alpha={ALPHA}, got {alphas}")
            rwr_all = np.asarray(d["rwr"][int(match[0])], dtype=float)
            deg_all = np.asarray(d["degree"], dtype=float)
            spdf = read_splits(str(ROOT / f"data/processed/splits_v40/{label}__native_{net}.tsv"))
            spdf["idx"] = index.loc[spdf.gene].to_numpy()
            acc = {s: {"q": 0, "draws": 0} for s in ("the prior", "degree", "a random pick")}
            n_total = n_used = n_skip = 0
            Ms = []
            for (r, f) in sorted(spdf.groupby(["repeat", "fold"]).groups):
                if int(r) >= N_REPEATS:
                    continue
                n_total += 1
                j = int(r) * 5 + int(f)
                test = spdf[(spdf.repeat == r) & (spdf.fold == f)]
                elig = test[test.gene.isin(gene_ix)].copy()
                if len(elig) < K:
                    n_skip += 1
                    continue
                n_used += 1
                u_idx = np.array([gene_ix[g] for g in elig.gene.astype(str)], dtype=int)
                M = len(u_idx)
                Ms.append(M)
                inc_u = inc[:, u_idx].tocsr()
                K_s = np.asarray(inc_u.sum(axis=1)).ravel().astype(int)
                pos = {g: i for i, g in enumerate(elig.gene.astype(str))}
                ti = elig.idx.to_numpy()
                prior_order = np.argsort(-rwr_all[ti, j], kind="mergesort")[:K]
                degree_order = np.argsort(-deg_all[ti], kind="mergesort")[:K]
                draws = [("the prior", elig.iloc[prior_order].gene.to_numpy()),
                         ("degree", elig.iloc[degree_order].gene.to_numpy())]
                rng = np.random.default_rng(SEED + 13 * int(r) + int(f))
                for _ in range(N_PERM):
                    pick = rng.permutation(len(elig))[:K]
                    draws.append(("a random pick", elig.iloc[pick].gene.to_numpy()))
                for scorer, gsel in draws:
                    cols = np.array([pos[g] for g in gsel], dtype=int)
                    x = np.asarray(inc_u[:, cols].sum(axis=1)).ravel().astype(int)
                    p = np.ones(len(path_list), dtype=float)
                    m = x > 0
                    if m.any():
                        p[m] = sps.hypergeom.sf(x[m] - 1, M, K_s[m], len(cols))
                    q = bh(p)
                    sig = q < 0.05
                    acc[scorer]["q"] += sig.astype(np.int32)
                    acc[scorer]["draws"] += 1
                    fold_calls.append({"network": net, "label": label, "scorer": scorer,
                                       "repeat": int(r), "fold": int(f),
                                       "n_q_calls": int(sig.sum()), "n_draws": len(cols)})
            diag.append({"network": net, "label": label, "n_folds_total": n_total,
                         "n_folds_used": n_used, "n_folds_skipped": n_skip,
                         "M_min": int(min(Ms)) if Ms else 0, "M_max": int(max(Ms)) if Ms else 0,
                         "n_zero_K_sets_max": int((np.asarray(inc.sum(axis=1)).ravel() == 0).sum())})
            for scorer, a in acc.items():
                hit_mask = a["q"] / max(a["draws"], 1) >= 0.20
                hit_paths = np.asarray(path_list)[hit_mask]
                n_hit = int(hit_mask.sum())
                n_drv = int(len(set(hit_paths) & driver_sets[label]))
                calls = [c["n_q_calls"] for c in fold_calls
                         if c["network"] == net and c["label"] == label and c["scorer"] == scorer]
                net_rows.append({"background": "eligible_pool", "network": net, "label": label,
                                 "scorer": scorer, "n_draws": int(a["draws"]), "n_hit": n_hit,
                                 "n_driver_hit": n_drv,
                                 "precision": (n_drv / n_hit) if n_hit else np.nan,
                                 "mean_calls_per_draw": float(np.mean(calls)) if calls else np.nan})
            log(f"{net} x {label}: used {n_used}/{n_total}, skipped {n_skip}")

    elig = pd.DataFrame(net_rows)
    diagdf = pd.DataFrame(diag)
    glob = pd.read_csv(TABLES / "v4_pathway_landing_network.tsv", sep="\t")
    glob = glob[(glob.collection == "primary") & (glob.threshold == "q")].copy()
    glob = glob[["network", "label", "scorer", "n_draws", "n_hit", "n_driver_hit",
                 "precision", "mean_calls_per_draw"]].assign(background="global_reactome")
    cols = ["background", "network", "label", "scorer", "n_draws", "n_hit",
            "n_driver_hit", "precision", "mean_calls_per_draw"]
    netdf = pd.concat([glob[cols], elig[cols]], ignore_index=True)
    netdf.to_csv(TABLES / "v8_pathway_background_network.tsv", sep="\t", index=False)
    diagdf.to_csv(TABLES / "v8_pathway_background_diag.tsv", sep="\t", index=False)

    def overall(df, bg):
        out = []
        for (label, scorer), g in df.groupby(["label", "scorer"]):
            ok = g[g.n_hit > 0]
            out.append({"background": bg, "label": label, "scorer": scorer,
                        "n_networks_with_hits": int(len(ok)),
                        "total_hits": int(g.n_hit.sum()),
                        "total_driver_hits": int(g.n_driver_hit.sum()),
                        "pooled_precision": (g.n_driver_hit.sum() / g.n_hit.sum()) if g.n_hit.sum() else np.nan,
                        "mean_hits_per_network": float(g.n_hit.mean())})
        return pd.DataFrame(out)

    ov = pd.concat([overall(glob, "global_reactome"), overall(elig, "eligible_pool")], ignore_index=True)
    ov.to_csv(TABLES / "v8_pathway_background_overall.tsv", sep="\t", index=False)

    cmp = netdf.pivot_table(index=["network", "label", "scorer"],
                            columns="background",
                            values=["n_hit", "n_driver_hit", "precision"], aggfunc="first").reset_index()
    cmp.columns = ["_".join([str(x) for x in c if str(x)]) for c in cmp.columns]
    cmp.to_csv(TABLES / "v8_pathway_background_compare.tsv", sep="\t", index=False)
    ovc = ov.pivot_table(index=["label", "scorer"], columns="background",
                         values=["total_hits", "total_driver_hits", "pooled_precision"],
                         aggfunc="first").reset_index()
    ovc.columns = ["_".join([str(x) for x in c if str(x)]) for c in ovc.columns]
    ovc.to_csv(TABLES / "v8_pathway_background_overall_compare.tsv", sep="\t", index=False)

    print("\nOverall comparison:")
    print(ov.round(3).to_string(index=False))
    print("\nDiag summary: folds", int(diagdf.n_folds_total.sum()), "used", int(diagdf.n_folds_used.sum()),
          "skipped", int(diagdf.n_folds_skipped.sum()), "M range", int(diagdf.M_min.min()), int(diagdf.M_max.max()))
    log(f"done in {(time.time()-t0)/60:.1f} min")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
