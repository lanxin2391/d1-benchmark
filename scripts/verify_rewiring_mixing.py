"""Diagnostics for the finite-swap degree-preserving rewiring.

The implementation uses 2 x |E| double-edge swaps per random graph, whereas
the frozen pre-registration asked for 10 x |E|.  This script records graph
diagnostics for the executed scheme at several swap lengths and seeds.  It
does *not* treat residual edge sharing as evidence that a configuration-model
null is calibrated, nor does it assign a direction to any resulting bias.

Columns:
  * n_shared_edges / frac_shared_edges: edges in common with the original graph.
  * frac_nodes_with_shared_neighbour: share of nodes retaining at least one
    original neighbour (the complement of frac_nodes_no_shared_neighbour).
  * n_components / largest_component / assortativity: gross graph structure.
  * config_reference_shared_edges: sum_{(u,v) in E} d_u d_v / (2m-1), the
    configuration-model stub-pairing reference.  It is not the exact
    expectation under uniform simple graphs with the same degree sequence.

The reference is checked against exact enumeration of the three perfect
matchings on four degree-1 vertices in scripts/test_rewiring_mixing.py.
"""
from __future__ import annotations

import sys
import time
from pathlib import Path

import networkx as nx
import numpy as np
import pandas as pd
from scipy.stats import kendalltau

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from scripts.run_rewiring import _read_edge_list, _rewire_one  # noqa: E402

NET_DIR = ROOT / "data" / "processed" / "networks"
TABLES = ROOT / "results" / "tables"
N_SAMPLES = {"intact": 1, "string_full700": 2, "funmap": 2, "rna_coexp": 2,
             "string_phys700": 2, "reactome": 2}
SWAPS_PER_EDGE = 2          # the implementation's setting
PREREG_SWAPS_PER_EDGE = 10  # what the frozen pre-registration asks for


def log(msg: str):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def configuration_model_shared_reference(G: nx.Graph) -> float:
    """Expected shared edges under random stub pairing with fixed degrees.

    For a specific original edge (u, v), the probability that a stub of u
    pairs with a stub of v is d_u d_v / (2m - 1); summing over original edges
    gives this reference.  It ignores the simplicity constraint, so it is a
    configuration-model approximation rather than an exact uniform-simple-
    graph expectation.
    """
    m = G.number_of_edges()
    if m == 0:
        return 0.0
    return float(sum(G.degree(u) * G.degree(v) for u, v in G.edges()) / (2 * m - 1))


def mixing_stats(G: nx.Graph, Gr: nx.Graph) -> dict:
    e1 = {frozenset((u, v)) for u, v in G.edges()}
    e2 = {frozenset((u, v)) for u, v in Gr.edges()}
    shared = len(e1 & e2)
    n1, n2 = set(G.nodes()), set(Gr.nodes())
    nb1 = {u: set(G[u]) for u in n1}
    nb2 = {u: set(Gr[u]) for u in n2}
    common = n1 & n2
    n_changed = sum(1 for u in common if not (nb1[u] & nb2[u]))
    comps = list(nx.connected_components(Gr))
    largest = max((len(c) for c in comps), default=0)
    return {
        "n_nodes": len(n1), "n_edges": len(e1),
        "n_shared_edges": shared,
        "frac_shared_edges": shared / max(len(e1), 1),
        "frac_nodes_no_shared_neighbour": n_changed / max(len(common), 1),
        "frac_nodes_with_shared_neighbour": 1.0 - n_changed / max(len(common), 1),
        "n_components": len(comps),
        "largest_component": largest,
        "assortativity": float(nx.degree_assortativity_coefficient(Gr)),
        "config_reference_shared_edges": configuration_model_shared_reference(G),
        "config_reference_frac_shared_edges": configuration_model_shared_reference(G) / max(len(e1), 1),
    }


def main() -> int:
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--swaps-per-edge", type=int, default=SWAPS_PER_EDGE)
    ap.add_argument("--out", default="rewiring_mixing_check.tsv")
    ap.add_argument("--n-samples", type=int, default=None,
                    help="override the per-network sample count")
    args = ap.parse_args()

    rows = []
    for net_id, n_samp in N_SAMPLES.items():
        if args.n_samples is not None:
            n_samp = args.n_samples
        G, meta = _read_edge_list(NET_DIR / f"{net_id}.tsv")
        m = G.number_of_edges()
        exp_shared = configuration_model_shared_reference(G)
        log(f"{net_id}: {len(G)} nodes, {m} edges; "
            f"configuration-model reference shared edges ~ {exp_shared:.1f}")
        for s in range(n_samp):
            t0 = time.time()
            Gr = _rewire_one(G, s, nswaps_per_edge=args.swaps_per_edge)
            st = mixing_stats(G, Gr)
            st.update({"network": net_id, "sample": s,
                       "swaps_per_edge": args.swaps_per_edge,
                       "n_swaps": args.swaps_per_edge * m,
                       "seconds": time.time() - t0})
            rows.append(st)
            log(f"  sample {s}: shared edges {st['n_shared_edges']} "
                f"({st['frac_shared_edges']:.4%}) | nodes with a shared "
                f"neighbour {st['frac_nodes_with_shared_neighbour']:.1%} | "
                f"components {st['n_components']} | {time.time()-t0:.0f}s")
    df = pd.DataFrame(rows)
    out = TABLES / args.out
    df.to_csv(out, sep="\t", index=False, lineterminator="\n")
    log(f"wrote {out.name} ({len(df)} rows)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
