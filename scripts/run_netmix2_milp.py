"""NetMix2 without a commercial solver: the subnetwork IP as a MILP.

NetMix2 (Priebe et al.) has two steps: a local false-discovery rate that
estimates the size of the altered subnetwork, and an integer program that
picks the subnetwork of that size with the largest total vertex score.
The second step is a MIQCP (the edge-density constraint multiplies two
binary variables), and the size-limited Gurobi licence that ships with
the pip package refuses it.

This script re-implements that integer program as a **MILP** and solves it
with **HiGHS** (through `scipy.optimize.milp`), which needs no licence:

  * the edge-density constraint is linearised with the McCormick
    envelopes for binary variables:  z_ij >= x_i + x_j - 1,
    z_ij <= x_i, z_ij <= x_j, z_ij >= 0;
  * the objective (the product of the selected vertices' z-scores) is
    linearised exactly for positive scores as the sum of their
    logarithms; a vertex with a non-positive score is excluded, which is
    what maximising the product does anyway (a product with a
    non-positive factor is never the maximum).

Everything else is the published pipeline: the mutation heat -> the
rank-based uniform p-values (the same jittered construction the project's
fallback uses, because the raw mutation burden is far too skewed for the
local FDR's normal null), the local FDR, the PPR kernel, the
similarity threshold at the num_edges-th largest value, and the same
alpha / rho.  The local-FDR implementation is the upstream NetMix2
checkout's (GPL, used as a dependency from its own directory -- nothing
is copied into this repository).

The network is trimmed to the top-degree core exactly as the project's
trimmed-network variant does, because the PPR kernel is dense and the
similarity graph is what makes the integer program large.

Outputs:
  results/tables/c37_netmix2_milp.tsv      the arm-level table
  results/tables/c37_netmix2_milp_arms.tsv the per-network solve details
  docs/c37_netmix2_milp.md
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse
from scipy.optimize import Bounds, LinearConstraint, milp

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from d1.engine.baselines import degree_scores  # noqa: E402
from d1.engine.evaluate import evaluate  # noqa: E402
from d1.networks.io import load_network  # noqa: E402

UPSTREAM = Path(r"C:\Users\PC\AppData\Local\Temp\opencode\netmix2")
NETS_DIR = ROOT / "data/processed/networks"
LABELS_DIR = ROOT / "data/processed/labels"
TABLES = ROOT / "results/tables"
WORK = Path(r"C:\Users\PC\AppData\Local\Temp\opencode\netmix2_run")
DOC = ROOT / "docs/c37_netmix2_milp.md"
LABELS = ["intogen2024", "ot_all", "ot_nolit", "intogen_temporal_new"]

ALPHA_DENSITY = 0.05     # the upstream's -density default
PPR_R = 0.4              # the upstream's PPR restart
JITTER_SEED = 20261126   # the fallback's jitter seed


def log(msg: str):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def heat_table() -> pd.DataFrame:
    """The MC3 mutation heat -> the per-gene p-values.

    NetMix2 takes a per-gene p-value (the upstream's own example scores
    give the recurrently mutated drivers p = 1e-16 and a median of 0.76),
    which is the Poisson tail of the gene's mutation count against the
    background rate -- so that is what is computed here: the expected
    count of a gene over the cohort is the average burden per gene, and
    the p-value is the Poisson upper tail.

    The project's earlier fallback used a rank-based uniform p-value
    because the raw burden is skewed; with that input the local FDR finds
    no non-null genes at all (the signal is destroyed), so the Poisson
    construction is used here and the deviation is documented.
    """
    from scipy import stats as sps
    snv = WORK / "mc3_snvs.tsv"
    df = pd.read_csv(snv, sep="\t", header=None, names=["sample", "genes"],
                     dtype=str)
    counts: dict[str, int] = {}
    n_mut = 0
    for genes in df.genes.dropna():
        for g in str(genes).split("\t"):
            counts[g] = counts.get(g, 0) + 1
            n_mut += 1
    lam = n_mut / len(counts)          # the expected count of one gene
    m = np.array(list(counts.values()), dtype=float)
    p = np.clip(sps.poisson.sf(m - 1, lam), 1e-300, 1.0)
    return pd.DataFrame({"gene": list(counts), "heat": m, "p": p})


def local_fdr(z: np.ndarray):
    """The upstream's local FDR, with the null types tried in order."""
    sys.path.insert(0, str(UPSTREAM / "locfdrpython"))
    sys.path.insert(0, str(UPSTREAM / "src"))
    from locfdr import locfdr
    last = None
    for nt in (1, 2, 3):
        try:
            return locfdr(z, nulltype=nt, plot=0)
        except Exception as exc:  # the null fit can fail on a skewed z
            last = exc
    raise RuntimeError(f"the local FDR fit failed: {last}")


def correct_nans(r_locfdr, z: np.ndarray) -> int:
    """The upstream's NaN correction; returns the non-null count s."""
    resps = 1 - r_locfdr["fdr"]
    mu = r_locfdr["fp0"]["delta"]["mlest"]
    nonnull = 0
    for ind, t in enumerate(resps):
        if np.isnan(t):
            resps[ind] = 1 if z[ind] > 4 else 0
        elif t > 0 and z[ind] < mu:
            resps[ind] = 0
        if resps[ind] > 0.5:
            nonnull += 1
    return int(nonnull)


def ppr_similarity(A) -> np.ndarray:
    """The upstream's PPR similarity kernel (min(PPR, PPR'))."""
    from scipy.stats import norm  # noqa: F401  (kept for parity)
    degs = np.asarray(A.sum(axis=0)).ravel()
    D = np.diag(1.0 / degs)
    P = A.dot(D)
    PPR = PPR_R * np.linalg.inv(np.eye(len(A)) - (1 - PPR_R) * P)
    return np.minimum(PPR, PPR.T)


def solve_milp(z: np.ndarray, edges: np.ndarray, size: int, rho: float,
               time_limit: float, mip_rel_gap: float):
    """The NetMix2 subnetwork program as a MILP, solved with HiGHS.

    maximise  sum_i log(max(z_i, eps)) x_i
    s.t.      sum_i x_i <= size
              sum_{(i,j) in E} z_ij >= rho/2 * sum_i x_i
              z_ij >= x_i + x_j - 1,  z_ij <= x_i,  z_ij <= x_j,  z_ij >= 0
    """
    n = len(z)
    m = len(edges)
    c = np.where(z > 0, np.log(np.maximum(z, 1e-300)), -1e4)
    obj = np.concatenate([-c, np.zeros(m)])
    integrality = np.concatenate([np.ones(n), np.zeros(m)])
    lb = np.concatenate([np.zeros(n), np.zeros(m)])
    ub = np.concatenate([np.ones(n), np.ones(m)])

    rows, cols, vals, rl, ru = [], [], [], [], []
    r = 0
    # 1. the size constraint
    for i in range(n):
        rows.append(r); cols.append(i); vals.append(1.0)
    rl.append(-np.inf); ru.append(float(size)); r += 1
    # 2. the edge-density constraint: -sum z_ij + (rho/2) sum x_i <= 0
    for i in range(n):
        rows.append(r); cols.append(i); vals.append(rho / 2.0)
    for e in range(m):
        rows.append(r); cols.append(n + e); vals.append(-1.0)
    rl.append(-np.inf); ru.append(0.0); r += 1
    # 3. the McCormick envelopes: z >= x_i + x_j - 1 is written as
    #    x_i + x_j - z <= 1 (and z <= x_i, z <= x_j)
    for e, (i, j) in enumerate(edges):
        rows.append(r); cols.append(i); vals.append(1.0)
        rows.append(r); cols.append(j); vals.append(1.0)
        rows.append(r); cols.append(n + e); vals.append(-1.0)
        rl.append(-np.inf); ru.append(1.0); r += 1
        rows.append(r); cols.append(n + e); vals.append(-1.0)
        rows.append(r); cols.append(i); vals.append(1.0)
        rl.append(-np.inf); ru.append(0.0); r += 1
        rows.append(r); cols.append(n + e); vals.append(-1.0)
        rows.append(r); cols.append(j); vals.append(1.0)
        rl.append(-np.inf); ru.append(0.0); r += 1
    A = sparse.coo_matrix((vals, (rows, cols)), shape=(r, n + m)).tocsc()
    cons = LinearConstraint(A, np.array(rl), np.array(ru))
    t0 = time.time()
    res = milp(c=obj, constraints=[cons], integrality=integrality,
               bounds=Bounds(lb, ub),
               options={"time_limit": time_limit,
                        "mip_rel_gap": mip_rel_gap,
                        "presolve": True})
    dt = time.time() - t0
    if res.x is None:
        return None, dt, res
    x = np.asarray(res.x[:n])
    return x, dt, res


def evaluate_scores(net: str, best: dict[str, float]) -> list[dict]:
    genes, A = load_network(str(NETS_DIR / f"{net}.tsv"))
    deg = degree_scores(A)
    degmap = dict(zip(genes, deg))
    gset = set(genes)
    rows = []
    for label in LABELS:
        p = LABELS_DIR / f"{label}.tsv"
        if not p.exists():
            continue
        pos = sorted(g for g in set(pd.read_csv(p, sep="\t", dtype=str)
                                     ["gene"]) if g in gset)
        posset = set(pos)
        neg = sorted(g for g in genes if g not in posset)
        if len(pos) < 10 or len(neg) < 100:
            continue
        sc = np.array([best.get(g, 0.0) for g in pos + neg])
        labs = np.concatenate([np.ones(len(pos)), np.zeros(len(neg))])
        ev_h = evaluate(sc, labs, np.arange(len(sc)))
        d = np.array([degmap[g] for g in pos + neg])
        ev_d = evaluate(d, labs, np.arange(len(d)))
        rows.append({"network": net, "label": label, "n_positives": len(pos),
                     "n_scored": sum(1 for g in pos + neg if best.get(g, 0.0) > 0),
                     "netmix2_milp_auroc": ev_h["auroc"],
                     "degree_auroc": ev_d["auroc"],
                     "delta_auroc": ev_h["auroc"] - ev_d["auroc"]})
    return rows


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--networks", nargs="*",
                    default=["reactome", "funmap", "string_phys700",
                             "rna_coexp"])
    ap.add_argument("--max-nodes", type=int, default=700,
                    help="trim the network to its top-degree core (0 = no trim)")
    ap.add_argument("--num-edges", type=int, default=175000,
                    help="the upstream's G_delta size")
    ap.add_argument("--time-limit", type=float, default=600.0,
                    help="the HiGHS time limit per network, in seconds")
    ap.add_argument("--mip-rel-gap", type=float, default=0.01)
    ap.add_argument("--doc-only", action="store_true",
                    help="rewrite the record document from the tables")
    ap.add_argument("--append", action="store_true",
                    help="append to the existing tables (for a network that "
                         "has to be run on its own)")
    args = ap.parse_args()

    if args.doc_only:
        rows = pd.read_csv(TABLES / "c37_netmix2_milp.tsv",
                           sep="\t").to_dict("records")
        details = pd.read_csv(TABLES / "c37_netmix2_milp_arms.tsv",
                              sep="\t").to_dict("records")
        write_doc(rows, details, args)
        log(f"rewrote {DOC.name} from the tables")
        return 0
    scores = heat_table()
    log(f"the mutation heat: {len(scores):,} genes")
    rows, details = [], []
    for net in args.networks:
        genes, A = load_network(str(NETS_DIR / f"{net}.tsv"))
        n_full = len(genes)
        if args.max_nodes and len(genes) > args.max_nodes:
            deg = degree_scores(A)
            keep = set(np.array(genes)[np.argsort(-deg)[:args.max_nodes]])
            idx = {g: i for i, g in enumerate(genes)}
            genes = [g for g in genes if g in keep]
            sub = A.tocsr()[np.ix_([idx[g] for g in genes],
                                    [idx[g] for g in genes])]
        else:
            sub = A.tocsr()
        n = len(genes)
        log(f"  {net}: {n} of {n_full} nodes, {int(sub.nnz / 2)} edges")

        # the genes with a mutation score, and the largest connected
        # component of what is left -- the upstream does the same
        # (restrict_to_genes_in_network), and it matters: a gene without a
        # score would put a spike at p = 1 in the z-histogram and the
        # local FDR's null fit would fail ("the middle of the histogram is
        # nonnormal").
        pmap = dict(zip(scores.gene, scores.p))
        has_score = np.array([g in pmap for g in genes])
        if has_score.sum() < 20:
            log(f"    only {int(has_score.sum())} genes carry a mutation "
                f"score: skipped")
            continue
        idx = np.where(has_score)[0]
        genes = [genes[i] for i in idx]
        sub = sub.tocsr()[np.ix_(idx, idx)]
        ncomp, comp = sparse.csgraph.connected_components(sub, directed=False)
        lcc = int(np.argmax(np.bincount(comp)))
        keep = np.where(comp == lcc)[0]
        genes = [genes[i] for i in keep]
        sub = sub.tocsr()[np.ix_(keep, keep)]
        n = len(genes)
        log(f"    {n} genes with a mutation score, {int(sub.nnz / 2)} edges")

        # the p-values -> the z-scores
        pvals = np.clip(np.array([pmap.get(g, 1.0) for g in genes]), 1e-10, 1.0)
        from scipy.stats import norm
        z = -norm.ppf(pvals)
        finite = z[np.isfinite(z)]
        zmin = float(finite.min())
        z[~np.isfinite(z)] = zmin

        # the local FDR -> the size of the altered subnetwork
        t0 = time.time()
        s_source = "the local FDR"
        try:
            r_locfdr = local_fdr(z)
            s = correct_nans(r_locfdr, z)
        except Exception as exc:
            # the upstream's local FDR is numerically fragile (a singular
            # GLM fit, or its null-type-3 branch reads an unset variable);
            # when it fails the size of the altered subnetwork is taken
            # from the Benjamini-Hochberg count instead, and the arm is
            # flagged as a deviation.
            log(f"    the local FDR fit failed ({exc}): the size comes "
                f"from the BH count instead")
            from scipy.stats import rankdata
            m_ = len(pvals)
            q = pvals * m_ / np.maximum(rankdata(pvals), 1)
            q = np.minimum.accumulate(q[::-1])[::-1]
            s = int((q < 0.05).sum())
            s_source = "the BH count at q < 0.05 (the local FDR failed)"
        log(f"    the local FDR in {time.time() - t0:.0f}s: "
            f"{s} non-null genes of {n}")

        # the PPR kernel -> the similarity threshold -> G_delta
        t0 = time.time()
        try:
            sim = ppr_similarity(sub.toarray().astype(float))
        except (MemoryError, np.linalg.LinAlgError) as exc:
            log(f"    the PPR kernel failed ({exc}): this network is skipped")
            continue
        np.fill_diagonal(sim, 0.0)
        iu = np.triu_indices(n, 1)
        vals = np.sort(sim[iu])[::-1]
        k = min(args.num_edges, len(vals) - 1)
        delta = float(vals[k])
        sim_delta = (sim > delta).astype(float)
        np.fill_diagonal(sim_delta, 0.0)
        edges = np.array(np.nonzero(np.triu(sim_delta, 1))).T
        log(f"    the PPR kernel in {time.time() - t0:.0f}s: delta = "
            f"{delta:.3e}, G_delta has {len(edges):,} edges")

        # the MILP
        rho = ALPHA_DENSITY * (s - 1)
        x, dt, res = solve_milp(z, edges, int(n * (s / n)) if s else 0, rho,
                                 args.time_limit, args.mip_rel_gap)
        status = f"{res.status} ({res.message})"
        selected: list[str] = []
        if x is not None:
            sel = np.where(x > 0.5)[0]
            selected = [genes[i] for i in sel]
        log(f"    the MILP: {status}, {len(selected)} vertices, "
            f"{dt:.0f}s")
        best = {g: 1.0 for g in selected}
        arm_rows = evaluate_scores(net, best) if best else []
        rows.extend(arm_rows)
        for r in arm_rows:
            log(f"      {r['label']}: the NetMix2-MILP AUROC "
                f"{r['netmix2_milp_auroc']:.4f} vs the degree "
                f"{r['degree_auroc']:.4f}")
        details.append({
            "network": net, "n_nodes_full": n_full, "n_nodes_used": n,
            "n_edges_used": int(sub.nnz / 2), "s_nonnull_genes": s,
            "s_source": s_source,
            "alpha": s / n, "rho": rho, "delta": delta,
            "n_gdelta_edges": int(len(edges)), "n_selected": len(selected),
            "solver_status": status, "solve_seconds": round(dt, 1),
            "mip_gap": (float(res.mip_gap) if res.mip_gap is not None else None),
            "mip_node_count": (int(res.mip_node_count)
                               if res.mip_node_count is not None else None),
        })
    if rows:
        df = pd.DataFrame(rows)
        if args.append and (TABLES / "c37_netmix2_milp.tsv").exists():
            old_df = pd.read_csv(TABLES / "c37_netmix2_milp.tsv", sep="\t")
            df = (pd.concat([old_df, df], ignore_index=True)
                    .drop_duplicates(subset=["network", "label"],
                                     keep="last")
                    .sort_values(["network", "label"]).reset_index(drop=True))
        df.to_csv(TABLES / "c37_netmix2_milp.tsv", sep="\t", index=False)
        log(f"wrote c37_netmix2_milp.tsv ({len(df)} rows)")
    if details:
        dd = pd.DataFrame(details)
        if args.append and (TABLES / "c37_netmix2_milp_arms.tsv").exists():
            old_dd = pd.read_csv(TABLES / "c37_netmix2_milp_arms.tsv",
                                  sep="\t")
            dd = (pd.concat([old_dd, dd], ignore_index=True)
                    .drop_duplicates(subset=["network"], keep="last")
                    .sort_values("network").reset_index(drop=True))
        dd.to_csv(TABLES / "c37_netmix2_milp_arms.tsv", sep="\t", index=False)
        log(f"wrote c37_netmix2_milp_arms.tsv ({len(dd)} rows)")
    write_doc(rows, details, args)
    log(f"wrote {DOC.name}")
    return 0


def write_doc(rows, details, args):
    lines = [
        "# Control 37 / route B -- NetMix2 without a commercial solver",
        "",
        f"**Date:** 2026-12-03  ",
        f"**Script:** `scripts/run_netmix2_milp.py`  ",
        f"**Command:** `--max-nodes {args.max_nodes} --num-edges "
        f"{args.num_edges} --time-limit {args.time_limit:.0f}`  ",
        "**Family:** exploratory (amendment 4). The 24-arm pre-registered "
        "endpoint, the released tables and `release/*.zip` are untouched.",
        "",
        "## What this is",
        "",
        "NetMix2's subnetwork step is a MIQCP (the edge-density constraint "
        "multiplies two binary variables) and the size-limited Gurobi "
        "licence refuses it.  Here the same program is written as a MILP "
        "(McCormick envelopes for the binary products) and solved with "
        "HiGHS through `scipy.optimize.milp`, which needs no licence.  The "
        "rest of the pipeline is the published one: the mutation heat -> the "
        "Poisson p-values of the mutation count against the background rate, "
        "the local FDR (the upstream's own implementation), the PPR kernel, "
        "the similarity threshold, the same alpha and rho.",
        "",
        "**What it is not:** it is not the original Gurobi run, and the "
        "McCormick relaxation of a bilinear term is an approximation.  Every "
        "number below must be read as \"the NetMix2 objective solved without "
        "a commercial solver\", not as \"NetMix2 as published\".",
        "",
        "## The solves",
        "",
        "| network | the nodes used | the non-null genes | G_delta edges | "
        "the vertices selected | the solver | the seconds |",
        "|---|---|---|---|---|---|---|",
    ]
    for d in details:
        lines.append(
            f"| {d['network']} | {d['n_nodes_used']:,} | "
            f"{d['s_nonnull_genes']:,} ({d['s_source']}) | "
            f"{d['n_gdelta_edges']:,} | "
            f"{d['n_selected']:,} | {d['solver_status']} | "
            f"{d['solve_seconds']:.0f} |")
    lines += [
        "",
        "## The comparison",
        "",
        "| network | label | the positives | the NetMix2-MILP AUROC | the "
        "degree AUROC | the difference |",
        "|---|---|---|---|---|---|",
    ]
    for r in rows:
        lines.append(
            f"| {r['network']} | {r['label']} | {r['n_positives']:,} | "
            f"{r['netmix2_milp_auroc']:.4f} | {r['degree_auroc']:.4f} | "
            f"{r['delta_auroc']:+.4f} |")
    lines += [
        "",
        "## Caveats",
        "",
        "1. The trimmed network (the top-degree core) is the same "
        "trimming the project's trimmed-network variant used, so the "
        "subnetwork is selected on a smaller universe; the evaluation is "
        "still over the full network's genes.",
        "2. The McCormick relaxation is exact for the binary products only "
        "at the integer points; the solver's incumbent can be fractional "
        "at the time limit.",
        "3. The upstream's local FDR is used from its own checkout (GPL); "
        "nothing is copied into this repository.",
        "4. Exploratory family (amendment 4): the pre-registered endpoint "
        "is untouched.",
    ]
    DOC.write_text("\n".join(lines) + "\n", encoding="utf-8")


if __name__ == "__main__":
    raise SystemExit(main())
