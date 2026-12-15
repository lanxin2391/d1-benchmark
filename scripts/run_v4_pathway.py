"""v4 revision: pathway-level landing with corrected sampling and thresholds.

Three implementation problems in the v3 Control-32 family are fixed here.

1. Random-pick membership.  v3 drew indices 0..len(pool)-1 and then indexed
   ``names`` rather than the ``pool`` list, so a random pick was not drawn
   from the annotatable test genes whenever ``pool`` was not the leading
   positions.  Every scorer now ranks/picks from the same eligible set
   (test genes inside the Reactome network universe), and random picks are
   mapped through that pool.
2. Hit threshold.  v3 required >=20 significant folds for every scorer, even
   though the random scorer contributed 20 draws per fold (2,000 draws vs
   100).  A hit is now a gene set significant in at least 20% of the draws
   that scorer actually contributed.  The denominator is stored per row.
3. Fold-level multiplicity.  A per-fold top-100 set is tested against all
   gene sets; the hit flag uses Benjamini-Hochberg q<0.05 across gene sets.
   Raw p<0.05 counts are kept as a sensitivity column.

The annotation unit is the Reactome interaction-context gene set (reactions
and complexes from the Reactome interaction file), not a purified set of
top-level pathways.  We therefore also report a non-redundant sensitivity
analysis that collapses identical gene sets (4,294 contexts -> 1,756 unique
sets).

Outputs (all under results/tables/):
  v4_pathway_driver_enrichment.tsv
  v4_pathway_counts.tsv
  v4_pathway_landing_network.tsv
  v4_pathway_landing_overall.tsv
  v4_pathway_landing_topic.tsv
  v4_pathway_sensitivity.tsv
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

from d1.engine.evaluate import read_splits
from d1.networks.io import load_network

TABLES = ROOT / "results/tables"
NETS = ["funmap", "rna_coexp", "string_phys700", "intact",
        "string_full700", "reactome"]
LABELS = ["intogen2024", "ot_all", "ot_nolit", "intogen_temporal_new"]
ALPHA = 0.5
K = 100
N_REPEATS = 20                     # 20 x 5 = 100 folds per arm
N_PERM = 20                        # 20 random draws per fold -> 2,000 draws
HIT_FRACTION = 0.20
SEED = 20261125


def log(msg: str) -> None:
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def bh(p: np.ndarray) -> np.ndarray:
    n = len(p)
    order = np.argsort(p)
    ranked = p[order] * n / (np.arange(n) + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty(n)
    out[order] = np.minimum(ranked, 1.0)
    return out


def load_pathway_collection(dedupe: bool):
    gs = pd.read_csv(TABLES / "c32_pathway_gene_sets.tsv", sep="\t")
    nm = pd.read_csv(TABLES / "c32_pathway_name_map.tsv", sep="\t")
    topic = dict(zip(nm.pathway.astype(str), nm.topic.fillna("")))
    sets = {str(p): frozenset(g.gene.astype(str)) for p, g in gs.groupby("pathway")}
    if not dedupe:
        return sets, topic
    # keep one representative per identical gene set; prefer a labelled topic
    by_set: dict[frozenset, list[str]] = {}
    for p, s in sets.items():
        by_set.setdefault(s, []).append(p)
    out = {}
    for s, ps in by_set.items():
        ps_sorted = sorted(ps, key=lambda p: (topic.get(p, "") == "", p))
        rep = ps_sorted[0]
        out[rep] = s
    return out, topic


def build_incidence(sets: dict[str, frozenset], universe: list[str]):
    path_list = sorted(sets)
    gene_ix = {g: i for i, g in enumerate(universe)}
    rows, cols = [], []
    for i, p in enumerate(path_list):
        for g in sets[p]:
            if g in gene_ix:
                rows.append(i)
                cols.append(gene_ix[g])
    inc = sp.csr_matrix((np.ones(len(rows)), (rows, cols)),
                        shape=(len(path_list), len(universe)))
    sizes = np.asarray(inc.sum(axis=1)).ravel()
    return path_list, gene_ix, inc, sizes


def driver_enrichment(universe, gene_ix, inc, sizes, path_list):
    rows, sets = [], {}
    for label in LABELS:
        p = ROOT / f"data/processed/labels/{label}.tsv"
        pos = set(pd.read_csv(p, sep="\t")["gene"].astype(str)) & set(universe)
        vec = np.zeros(len(universe))
        for g in pos:
            vec[gene_ix[g]] = 1.0
        n_in = np.asarray(inc @ vec).ravel()
        pv = sps.hypergeom.sf(n_in - 1, len(universe), sizes, len(pos))
        q = bh(pv)
        sets[label] = set(np.asarray(path_list)[q < 0.05])
        for i, pid in enumerate(path_list):
            rows.append({"label": label, "pathway": pid, "n_genes": int(sizes[i]),
                         "n_positive": int(n_in[i]), "p": float(pv[i]),
                         "q": float(q[i])})
        log(f"  {label}: {len(sets[label])} driver-enriched gene sets / {len(path_list)}")
    return pd.DataFrame(rows), sets


def analyse_collection(name: str, dedupe: bool):
    log(f"[{name}] loading gene sets (dedupe={dedupe})")
    sets, topic = load_pathway_collection(dedupe)
    genes_r, _ = load_network(str(ROOT / "data/processed/networks/reactome.tsv"))
    universe = sorted(genes_r)
    path_list, gene_ix, inc, sizes = build_incidence(sets, universe)
    log(f"[{name}] {len(path_list)} gene sets over {len(universe)} genes")
    drv, driver_sets = driver_enrichment(universe, gene_ix, inc, sizes, path_list)
    if name == "primary":
        drv.to_csv(TABLES / "v4_pathway_driver_enrichment.tsv", sep="\t", index=False)

    count_rows = []
    fold_calls = []                  # (net,label,scorer,n_calls) per fold/draw for means
    for net in NETS:
        genes, An = load_network(str(ROOT / f"data/processed/networks/{net}.tsv"))
        index = pd.Series(np.arange(len(genes)), index=genes)
        for label in LABELS:
            fp = ROOT / f"results/scores_v40/{net}__{label}.npz"
            if not fp.exists():
                continue
            d = np.load(fp, allow_pickle=True)
            ai = int(np.argmin(np.abs(np.asarray(d["alphas"], dtype=float) - ALPHA)))
            rwr_all = np.asarray(d["rwr"][ai], dtype=float)
            spdf = read_splits(str(ROOT / f"data/processed/splits_v40/{label}__native_{net}.tsv"))
            spdf["idx"] = index.loc[spdf.gene].to_numpy()
            deg_all = np.asarray(d["degree"], dtype=float)
            # accumulators per scorer: (n_pathways,) counts
            acc = {s: {"q": np.zeros(len(path_list), dtype=np.int32),
                       "p": np.zeros(len(path_list), dtype=np.int32),
                       "draws": 0} for s in ("the prior", "degree", "a random pick")}
            for (r, f) in sorted(spdf.groupby(["repeat", "fold"]).groups):
                if int(r) >= N_REPEATS:
                    continue
                j = int(r) * 5 + int(f)
                test = spdf[(spdf.repeat == r) & (spdf.fold == f)]
                elig = test[test.gene.isin(gene_ix)].copy()
                if len(elig) < K:
                    continue
                ti = elig.idx.to_numpy()
                # scores aligned to elig order
                sets_to_test = []
                prior_idx = np.argsort(-rwr_all[ti, j], kind="mergesort")[:K]
                degree_idx = np.argsort(-deg_all[ti], kind="mergesort")[:K]
                sets_to_test.append(("the prior", elig.iloc[prior_idx].gene.to_numpy()))
                sets_to_test.append(("degree", elig.iloc[degree_idx].gene.to_numpy()))
                rng = np.random.default_rng(SEED + 13 * int(r) + int(f))
                for _ in range(N_PERM):
                    pick = rng.permutation(len(elig))[:K]
                    sets_to_test.append(("a random pick", elig.iloc[pick].gene.to_numpy()))
                for scorer, gsel in sets_to_test:
                    vec = np.zeros(len(universe))
                    for g in gsel:
                        vec[gene_ix[g]] = 1.0
                    n_in = np.asarray(inc @ vec).ravel()
                    pv = sps.hypergeom.sf(n_in - 1, len(universe), sizes, len(gsel))
                    qv = bh(pv)
                    acc[scorer]["draws"] += 1
                    acc[scorer]["q"] += (qv < 0.05).astype(np.int32)
                    acc[scorer]["p"] += (pv < 0.05).astype(np.int32)
                    fold_calls.append({"network": net, "label": label, "scorer": scorer,
                                       "repeat": int(r), "fold": int(f),
                                       "n_q_calls": int((qv < 0.05).sum()),
                                       "n_p_calls": int((pv < 0.05).sum())})
            for scorer, a in acc.items():
                for i, pid in enumerate(path_list):
                    count_rows.append({"network": net, "label": label, "scorer": scorer,
                                       "pathway": pid, "n_draws": a["draws"],
                                       "n_sig_q": int(a["q"][i]),
                                       "n_sig_p": int(a["p"][i]),
                                       "hit_q": bool(a["q"][i] / a["draws"] >= HIT_FRACTION),
                                       "hit_p": bool(a["p"][i] / a["draws"] >= HIT_FRACTION)})
            log(f"[{name}] {net} x {label}: done")
    counts = pd.DataFrame(count_rows)
    if name == "primary":
        counts.to_csv(TABLES / "v4_pathway_counts.tsv", sep="\t", index=False)
    calls = pd.DataFrame(fold_calls)
    # network-level landing table
    land_rows = []
    for (net, label, scorer), g in counts.groupby(["network", "label", "scorer"]):
        for hit_col, label_tag in (("hit_q", "q"), ("hit_p", "p")):
            h = g[g[hit_col]]
            drv_set = driver_sets[label]
            n_hit = len(h)
            n_drv = int(h.pathway.isin(drv_set).sum()) if n_hit else 0
            # mean number of significant calls per fold/draw
            csub = calls[(calls.network == net) & (calls.label == label) & (calls.scorer == scorer)]
            col = "n_q_calls" if label_tag == "q" else "n_p_calls"
            land_rows.append({"collection": name, "network": net, "label": label,
                              "scorer": scorer, "threshold": label_tag,
                              "n_draws": int(g.n_draws.iloc[0]), "n_hit": n_hit,
                              "n_driver_hit": n_drv,
                              "precision": (n_drv / n_hit) if n_hit else np.nan,
                              "mean_calls_per_draw": float(csub[col].mean()) if len(csub) else np.nan})
    land = pd.DataFrame(land_rows)
    # overall averages across networks
    overall_rows = []
    for (label, scorer, thr), g in land[land.threshold == "q"].groupby(["label", "scorer", "threshold"]):
        ok = g[g.n_hit > 0]
        overall_rows.append({
            "collection": name, "label": label, "scorer": scorer,
            "n_networks": int(len(g)), "n_networks_with_hits": int(len(ok)),
            "total_hits": int(g.n_hit.sum()), "total_driver_hits": int(g.n_driver_hit.sum()),
            "mean_precision_across_networks": float(ok.precision.mean()) if len(ok) else np.nan,
            "pooled_precision": float(g.n_driver_hit.sum() / g.n_hit.sum()) if g.n_hit.sum() else np.nan,
            "mean_hits_per_network": float(g.n_hit.mean()),
            "mean_calls_per_draw": float(g.mean_calls_per_draw.mean()),
        })
    overall = pd.DataFrame(overall_rows)
    # topic-level: attach topic to each hit pathway, aggregate per network then average
    counts["topic"] = counts.pathway.map(topic).fillna("")
    topic_rows = []
    sub = counts[counts.hit_q]
    for (net, label, scorer, tpc), g in sub.groupby(["network", "label", "scorer", "topic"]):
        drv_set = driver_sets[label]
        n_drv = int(g.pathway.isin(drv_set).sum())
        topic_rows.append({"collection": name, "network": net, "label": label,
                           "scorer": scorer, "topic": tpc, "n_hit": len(g),
                           "n_driver_hit": n_drv, "precision": n_drv / len(g)})
    topic_net = pd.DataFrame(topic_rows)
    topic_avg = (topic_net.groupby(["collection", "label", "scorer", "topic"])
                 .agg(n_networks=("network", "nunique"), n_hit=("n_hit", "sum"),
                      n_driver_hit=("n_driver_hit", "sum"),
                      mean_precision=("precision", "mean")).reset_index())
    if name == "primary":
        land.to_csv(TABLES / "v4_pathway_landing_network.tsv", sep="\t", index=False)
        overall.to_csv(TABLES / "v4_pathway_landing_overall.tsv", sep="\t", index=False)
        topic_net.to_csv(TABLES / "v4_pathway_landing_topic_network.tsv", sep="\t", index=False)
        topic_avg.to_csv(TABLES / "v4_pathway_landing_topic.tsv", sep="\t", index=False)
    return land, overall, topic_avg


def main() -> int:
    t0 = time.time()
    land, overall, topic_avg = analyse_collection("primary", dedupe=False)
    _, overall_u, topic_u = analyse_collection("unique_sets", dedupe=True)
    sens = pd.concat([overall.assign(collection="primary"),
                      overall_u.assign(collection="unique_sets")], ignore_index=True)
    sens.to_csv(TABLES / "v4_pathway_sensitivity.tsv", sep="\t", index=False)
    print("\nOverall (q<0.05 across gene sets; 20% draw threshold):")
    print(overall.round(3).to_string(index=False))
    print("\nSensitivity (unique gene sets):")
    print(overall_u.round(3).to_string(index=False))
    log(f"done in {(time.time() - t0) / 60:.1f} min")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
