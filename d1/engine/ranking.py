"""Shared top-K selection used by all candidate-list endpoints.

The tie-break (ascending gene symbol) is fixed so that precision@K,
positive counts and set overlap are computed from exactly the same indices.
"""
from __future__ import annotations

import numpy as np


def topk_indices(score, genes, k: int):
    """Return (indices, effective_k) for the top-k ranking.

    Primary order: descending score. Ties: ascending gene symbol.
    If k exceeds the number of available genes, the effective budget is
    capped and returned with the indices.
    """
    score = np.asarray(score, dtype=float)
    genes = np.asarray(genes).astype(str)
    if score.shape != genes.shape:
        raise ValueError("score and genes must have the same shape")
    k_eff = min(max(int(k), 0), len(score))
    if k_eff == 0:
        return np.empty(0, dtype=int), 0
    order = np.lexsort((genes, -score))
    return order[:k_eff], k_eff
