"""v4 revision: nested, label-disjoint evaluation of the supervised gain.

The v3 `c33_self_written_model.tsv` fitted both the base model (degree +
publication count) and the extended model (+ RWR score) on the outer test
genes and then evaluated AUROC on the same genes.  Those numbers are
in-sample fit improvements, not held-out predictive gains.

This script re-estimates the supervised comparison with the outer test
labels kept out of every fitting step:

  * outer split: one of the 5 folds of one repeat (the 40-repeat panel);
  * outer training rows: the other four original folds, reused directly as
    four inner partitions (no new five-fold split is drawn);
  * RWR feature for an outer-training gene: out-of-fold score within its
    inner partition, generated from the positives of the other three inner
    partitions (so a gene's own label is never a seed when its feature is
    used to fit);
  * RWR feature for an outer-test gene: the ordinary outer-training-seed
    RWR score, exactly as in the benchmark endpoint;
  * standardisation, L2 penalised logistic coefficients and the intercept
    are fitted on outer-training rows only; C = 1.0 is fixed a priori
    (no test-label model selection);
  * AUROC is computed on outer-test rows only.

Outputs:
  results/tables/v4_supervised_gain_folds.tsv
  results/tables/v4_supervised_gain_arms.tsv
  results/tables/v4_supervised_gain_summary.tsv
"""
from __future__ import annotations

import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from d1.engine.evaluate import read_splits
from d1.engine.rwr import rwr, seed_matrix, transition_T
from d1.networks.io import load_network

NETS = ["funmap", "rna_coexp", "string_phys700", "intact",
        "string_full700", "reactome"]
LABELS = ["intogen2024", "ot_all", "ot_nolit", "intogen_temporal_new"]
ALPHA = 0.5
C_PENALTY = 1.0


def log(msg: str) -> None:
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def auc_rank(score: np.ndarray, y: np.ndarray) -> float:
    """Mann-Whitney AUROC with average ranks for ties."""
    order = np.argsort(score, kind="mergesort")
    s = score[order]
    ranks = np.empty(len(s), dtype=float)
    i = 0
    while i < len(s):
        j = i
        while j + 1 < len(s) and s[j + 1] == s[i]:
            j += 1
        ranks[i:j + 1] = 0.5 * (i + j) + 1.0
        i = j + 1
    out = np.empty(len(score), dtype=float)
    out[order] = ranks
    n1 = int((y > 0).sum())
    n0 = int((y <= 0).sum())
    if n1 == 0 or n0 == 0:
        return np.nan
    return float((out[y > 0].sum() - n1 * (n1 + 1) / 2.0) / (n1 * n0))


def logistic_fit(X: np.ndarray, y: np.ndarray, c: float = C_PENALTY,
                 iters: int = 40) -> np.ndarray:
    """Ridge-stabilised IRLS logistic regression (intercept unpenalised)."""
    A = np.column_stack([np.ones(len(y)), X])
    p = A.shape[1]
    beta = np.zeros(p)
    pen = np.eye(p) / c
    pen[0, 0] = 0.0
    for _ in range(iters):
        eta = np.clip(A @ beta, -30, 30)
        mu = 1.0 / (1.0 + np.exp(-eta))
        w = np.clip(mu * (1.0 - mu), 1e-9, None)
        z = eta + (y - mu) / w
        WA = A * w[:, None]
        try:
            new = np.linalg.solve(WA.T @ A + pen, WA.T @ z)
        except np.linalg.LinAlgError:
            new = np.linalg.lstsq(WA.T @ A + pen, WA.T @ z, rcond=None)[0]
        if np.max(np.abs(new - beta)) < 1e-8:
            beta = new
            break
        beta = new
    return beta


def design(deg: np.ndarray, vis: np.ndarray, rwr_s: np.ndarray) -> np.ndarray:
    return np.column_stack([np.log1p(deg), vis, rwr_s])


def main() -> int:
    tables = ROOT / "results/tables"
    pc = pd.read_csv(ROOT / "data/processed/labels/pubcount.tsv", sep="\t")
    pub = {str(g): float(v) for g, v in
           zip(pc["gene"], pc["log10"])}
    fold_rows = []
    t_all = time.time()
    for net in NETS:
        genes, A = load_network(str(ROOT / f"data/processed/networks/{net}.tsv"))
        WT = transition_T(A)
        index = pd.Series(np.arange(len(genes)), index=genes)
        for label in LABELS:
            fp = ROOT / f"results/scores_v40/{net}__{label}.npz"
            if not fp.exists():
                log(f"missing {fp.name}; skipped")
                continue
            d = np.load(fp, allow_pickle=True)
            ai = int(np.argmin(np.abs(np.asarray(d["alphas"], dtype=float) - ALPHA)))
            P = np.asarray(d["rwr"][ai], dtype=float)       # (N, 200)
            y = np.asarray(d["y"]).astype(int)
            deg = np.asarray(d["degree"], dtype=float)
            in_test = np.asarray(d["in_test"], dtype=bool)
            rpt = np.asarray(d["repeat_idx"], dtype=int)
            fld = np.asarray(d["fold_idx"], dtype=int)
            sp = read_splits(str(ROOT / f"data/processed/splits_v40/{label}__native_{net}.tsv"))
            sp["idx"] = index.loc[sp.gene].to_numpy()
            vis = np.array([pub.get(str(g), 0.0) for g in genes], dtype=float)
            fold_pos = {(r, f): sp.loc[(sp.repeat == r) & (sp.fold == f) & (sp.y == 1), "idx"].to_numpy()
                        for r, f in sp.groupby(["repeat", "fold"]).groups}
            # cache inner OOF RWR features per (repeat, outer fold)
            for r in sorted(sp.repeat.unique()):
                j_base = int(np.where(rpt == r)[0][0])
                # outer folds 0..4, inner folds 0..4
                inner_cols, inner_masks = [], []
                for f in range(5):
                    for g in range(5):
                        if g == f:
                            continue
                        seeds = np.concatenate([fold_pos[(r, h)] for h in range(5)
                                                if h not in (f, g)])
                        inner_cols.append(seeds)
                        inner_masks.append((f, g, np.where(in_test[j_base + g])[0]))
                P_inner, _ = rwr(WT, seed_matrix(len(genes), inner_cols), alpha=ALPHA)
                # map (f,g) -> column
                col = {}
                k = 0
                for f in range(5):
                    for g in range(5):
                        if g == f:
                            continue
                        col[(f, g)] = k
                        k += 1
                for f in range(5):
                    j = j_base + f
                    test_idx = np.where(in_test[j])[0]
                    train_idx = np.setdiff1d(np.arange(len(genes)), test_idx)
                    # inner OOF RWR feature for every outer-training gene
                    rwr_train = np.full(len(genes), np.nan)
                    for g in range(5):
                        if g == f:
                            continue
                        val_idx = np.where(in_test[j_base + g])[0]
                        rwr_train[val_idx] = P_inner[val_idx, col[(f, g)]]
                    assert np.isfinite(rwr_train[train_idx]).all()
                    Xtr_raw = design(deg[train_idx], vis[train_idx], rwr_train[train_idx])
                    Xte_raw = design(deg[test_idx], vis[test_idx], P[test_idx, j])
                    mu = Xtr_raw.mean(axis=0)
                    sd = Xtr_raw.std(axis=0)
                    sd[sd == 0] = 1.0
                    Xtr = (Xtr_raw - mu) / sd
                    Xte = (Xte_raw - mu) / sd
                    ytr = y[train_idx].astype(float)
                    yte = y[test_idx].astype(int)
                    b0 = logistic_fit(Xtr[:, :2], ytr)
                    b1 = logistic_fit(Xtr, ytr)
                    s0 = b0[0] + Xte[:, :2] @ b0[1:]
                    s1 = b1[0] + Xte @ b1[1:]
                    fold_rows.append({
                        "network": net, "label": label, "repeat": int(r), "fold": int(f),
                        "n_train": int(len(train_idx)), "n_test": int(len(test_idx)),
                        "n_test_pos": int(yte.sum()),
                        "auc_degree_visibility": auc_rank(s0, yte),
                        "auc_with_network": auc_rank(s1, yte),
                        "delta_auc": auc_rank(s1, yte) - auc_rank(s0, yte),
                    })
            log(f"{net} x {label}: {len(fold_rows)} total fold rows")
    fdf = pd.DataFrame(fold_rows)
    fdf.to_csv(tables / "v4_supervised_gain_folds.tsv", sep="\t", index=False)
    # arm summaries: mean over the 40 repeat means, paired
    rep = (fdf.groupby(["network", "label", "repeat"])
           .agg(delta=("delta_auc", "mean"),
                base=("auc_degree_visibility", "mean"),
                full=("auc_with_network", "mean")).reset_index())
    rows = []
    for (net, label), g in rep.groupby(["network", "label"]):
        d = g.delta.to_numpy()
        n = len(d)
        mean = float(d.mean())
        sd = float(d.std(ddof=1)) if n > 1 else np.nan
        se = sd / np.sqrt(n)
        from scipy import stats
        tcrit = float(stats.t.ppf(0.975, n - 1))
        rows.append({
            "network": net, "label": label, "n_repeats": n,
            "mean_delta_auc": mean, "median_delta_auc": float(np.median(d)),
            "sd_repeat": sd, "ci95_low": mean - tcrit * se,
            "ci95_high": mean + tcrit * se,
            "n_positive_repeats": int((d > 0).sum()),
            "base_auc": float(g.base.mean()), "full_auc": float(g.full.mean()),
        })
    adf = pd.DataFrame(rows).sort_values("mean_delta_auc", ascending=False)
    adf.to_csv(tables / "v4_supervised_gain_arms.tsv", sep="\t", index=False)
    summary = pd.DataFrame([{
        "n_arms": len(adf),
        "n_arms_positive": int((adf.mean_delta_auc > 0).sum()),
        "n_arms_ci_excl0": int((adf.ci95_low > 0).sum()),
        "median_arm_delta": float(adf.mean_delta_auc.median()),
        "min_arm_delta": float(adf.mean_delta_auc.min()),
        "max_arm_delta": float(adf.mean_delta_auc.max()),
        "max_abs_fold_delta": float(fdf.delta_auc.abs().max()),
    }])
    summary.to_csv(tables / "v4_supervised_gain_summary.tsv", sep="\t", index=False)
    print(adf.round(5).to_string(index=False))
    print(summary.round(5).to_string(index=False))
    log(f"done in {(time.time() - t_all) / 60:.1f} min")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
