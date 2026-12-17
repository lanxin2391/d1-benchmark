"""Exact checks for the rewiring diagnostics on small graphs."""
from __future__ import annotations

import itertools
from pathlib import Path
import sys

import networkx as nx
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from scripts.verify_rewiring_mixing import (
    configuration_model_shared_reference,
    mixing_stats,
)


def perfect_matchings(nodes):
    nodes = list(nodes)
    if not nodes:
        yield []
        return
    a = nodes[0]
    for i in range(1, len(nodes)):
        b = nodes[i]
        rest = nodes[1:i] + nodes[i + 1:]
        for rest_m in perfect_matchings(rest):
            yield [(a, b)] + rest_m


def main():
    G = nx.Graph()
    G.add_nodes_from(range(4))
    G.add_edges_from([(0, 1), (2, 3)])
    shared = []
    for m in perfect_matchings(range(4)):
        H = nx.Graph()
        H.add_nodes_from(range(4))
        H.add_edges_from(m)
        shared.append(mixing_stats(G, H)["n_shared_edges"])
    exact = float(np.mean(shared))
    formula = configuration_model_shared_reference(G)
    print("4-node degree-1 matchings shared counts:", shared)
    print("exact mean:", exact, "configuration reference:", formula)
    assert abs(exact - 2.0 / 3.0) < 1e-12
    assert abs(formula - 2.0 / 3.0) < 1e-12

    # complement fields and component diagnostic
    H = nx.Graph()
    H.add_nodes_from(range(4))
    H.add_edges_from([(0, 2), (1, 3)])
    st = mixing_stats(G, H)
    assert st["n_shared_edges"] == 0
    assert abs(st["frac_nodes_no_shared_neighbour"]
               + st["frac_nodes_with_shared_neighbour"] - 1.0) < 1e-12
    assert st["n_components"] == 2
    print("small-graph diagnostics: PASS")


if __name__ == "__main__":
    main()
