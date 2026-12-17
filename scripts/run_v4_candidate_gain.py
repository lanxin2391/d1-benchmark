"""v4 revision: same-budget candidate comparison between RWR and degree.

The v3 claim that the prior "adds no new genes" rested on the degree
percentile of RWR top-1% rows.  That is not a same-budget candidate
comparison.  This script compares the two rankings on identical test genes
and identical K (50, 100, 500):

  * intersection of the two top-K sets;
  * RWR-only and degree-only candidates;
  * positives recovered by each ranking and the paired recovery difference;
  * per-gene RWR-only counts, label status and covariates for transparent
    candidate inspection.

Outputs:
  results/tables/v4_candidate_gain_repeat.tsv
  results/tables/v4_candidate_gain_arms.tsv
  results/tables/v4_candidate_unique_genes.tsv
"""
from __future__ import annotations

import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from d1.engine.ranking import topk_indices

NETS = ["funmap", "rna_coexp", "string_phys700", "intact",
        "string_full700", "reactome"]
LABELS = ["intogen2024", "ot_all", "ot_nolit", "intogen_temporal_new"]
KS = (50, 100, 500)
ALPHA = 0.5


def log(msg: str):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def topk(scores, genes, y, k):
    idx, k_eff = topk_indices(scores, genes, k)
    return set(idx.tolist()), int(y[idx].sum()), k_eff


def main() -> int:
    pc = pd.read_csv(ROOT / "data/processed/labels/pubcount.tsv", sep="\t")
    pub = {str(g): float(v) for g, v in zip(pc["gene"], pc["log10"])}
    rows = []
    unique_rows = []
    for net in NETS:
        for label in LABELS:
            fp = ROOT / f"results/scores_v40/{net}__{label}.npz"
            if not fp.exists():
                continue
            d = np.load(fp, allow_pickle=True)
            alphas = np.asarray(d["alphas"], dtype=float)
            match = np.where(np.isclose(alphas, ALPHA, atol=1e-12))[0]
            if len(match) != 1:
                raise ValueError(f"{fp.name}: expected exactly one alpha={ALPHA}, got {alphas}")
            P = np.asarray(d["rwr"][int(match[0])], dtype=float)
            y = np.asarray(d["y"]).astype(int)
            deg = np.asarray(d["degree"], dtype=float)
            genes = np.asarray(d["genes"]).astype(str)
            in_test = np.asarray(d["in_test"], dtype=bool)
            rpt = np.asarray(d["repeat_idx"]).astype(int)
            fld = np.asarray(d["fold_idx"]).astype(int)
            # rank of degree within the full network (for covariates)
            deg_rank = pd.Series(deg).rank(pct=True, method="average").to_numpy()
            for j in range(in_test.shape[0]):
                ti = np.where(in_test[j])[0]
                g = genes[ti]
                yt = y[ti]
                deg_t = deg[ti]
                p_t = P[ti, j]
                for k in KS:
                    rset, rpos, k_r = topk(p_t, g, yt, k)
                    dset, dpos, k_d = topk(deg_t, g, yt, k)
                    if k_r != k_d:
                        raise AssertionError("RWR and degree used different effective K")
                    rows.append({
                        "network": net, "label": label, "repeat": int(rpt[j]),
                        "fold": int(fld[j]), "k": k, "k_eff": k_r,
                        "overlap": len(rset & dset),
                        "rwr_only": len(rset - dset),
                        "degree_only": len(dset - rset),
                        "pos_rwr": rpos, "pos_degree": dpos,
                        "delta_pos": rpos - dpos,
                        "n_test": len(ti), "n_pos": int(yt.sum()),
                    })
                    if k == 100:
                        # per-gene counts for K=100
                        for i in rset - dset:
                            unique_rows.append({
                                "network": net, "label": label, "gene": str(g[i]),
                                "is_label_positive": int(yt[i]),
                                "degree_pct_in_network": float(deg_rank[ti[i]]),
                                "log10_pubcount": float(pub.get(str(g[i]), np.nan)),
                            })
            log(f"{net} x {label} done")
    f = pd.DataFrame(rows)
    # repeat-level means then arm summaries
    rep = (f.groupby(["network", "label", "k", "repeat"])
           .agg(overlap=("overlap", "mean"), rwr_only=("rwr_only", "mean"),
                degree_only=("degree_only", "mean"), pos_rwr=("pos_rwr", "mean"),
                pos_degree=("pos_degree", "mean"), delta_pos=("delta_pos", "mean"),
                n_test=("n_test", "mean"), n_pos=("n_pos", "mean")).reset_index())
    rep.to_csv(ROOT / "results/tables/v4_candidate_gain_repeat.tsv", sep="\t", index=False)
    arm_rows = []
    from scipy import stats
    for (net, label, k), g in rep.groupby(["network", "label", "k"]):
        n = len(g)
        dm = g.delta_pos.to_numpy()
        mean = float(dm.mean()); sd = float(dm.std(ddof=1)); se = sd / np.sqrt(n)
        tc = float(stats.t.ppf(0.975, n - 1))
        arm_rows.append({
            "network": net, "label": label, "k": k, "n_repeats": n,
            "mean_overlap": float(g.overlap.mean()),
            "mean_rwr_only": float(g.rwr_only.mean()),
            "mean_degree_only": float(g.degree_only.mean()),
            "mean_pos_rwr": float(g.pos_rwr.mean()),
            "mean_pos_degree": float(g.pos_degree.mean()),
            "mean_delta_pos": mean, "sd_delta_pos": sd,
            "ci95_low": mean - tc * se, "ci95_high": mean + tc * se,
            "n_positive_repeats": int((dm > 0).sum()),
        })
    arms = pd.DataFrame(arm_rows)
    arms.to_csv(ROOT / "results/tables/v4_candidate_gain_arms.tsv", sep="\t", index=False)
    u = pd.DataFrame(unique_rows)
    if len(u):
        agg = (u.groupby(["network", "label", "gene"])
               .agg(rwr_only_folds=("is_label_positive", "size"),
                    is_label_positive=("is_label_positive", "first"),
                    degree_pct_in_network=("degree_pct_in_network", "mean"),
                    log10_pubcount=("log10_pubcount", "mean")).reset_index())
        agg.to_csv(ROOT / "results/tables/v4_candidate_unique_genes.tsv", sep="\t", index=False)
    print(arms[arms.k == 100].round(3).to_string(index=False))
    print("\nK=100 summary across arms:")
    a100 = arms[arms.k == 100]
    print(a100[["mean_overlap", "mean_rwr_only", "mean_degree_only",
                "mean_pos_rwr", "mean_pos_degree", "mean_delta_pos"]].describe().round(3))
    print("delta_pos > 0 arms:", int((a100.mean_delta_pos > 0).sum()), "of", len(a100))
    log("done")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
