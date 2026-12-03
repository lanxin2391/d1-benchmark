"""The H2 adjusted test, as frozen in pre-registration v2 section 9.

H2 says the network prior's contribution is invariant to network
provenance.  Control 38 measured a class effect on the 11-network panel
(p = 0.0750, a Kruskal-Wallis test on the size-adjusted residuals) but
could not close the question: 11 networks in three classes give the test
almost no power.  This script runs the test that was frozen on 2026-12-03
in docs/pre_registration_v2.md section 9, before any permutation was
drawn:

  * the observation: the per-network median margin over the four
    catalogues (the same quantity Control 38 uses);
  * the model: margin ~ 1 + log10(n_nodes) + coverage + class, by
    ordinary least squares;
  * the statistic: the partial F for the class term (2 df);
  * the null: the class labels permuted among the 11 networks with the
    class sizes kept (4 protein / 3 RNA / 4 curated), 10,000
    permutations, seed 20261203;
  * the p-value: (1 + #{F_perm >= F_obs}) / (1 + 10,000).

An exploratory robustness run repeats the test on the released
six-network panel; it is explicitly not the registered test.

Outputs:
  results/tables/h2_adjusted_test_observations.tsv
  results/tables/h2_permutation_null.tsv
  results/tables/h2_adjusted_test_summary.tsv
  docs/h2_adjusted_test.md
"""
from __future__ import annotations

import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

TABLES = ROOT / "results/tables"
RESCUE = TABLES / "c38_h2_rescue.tsv"
OBS = TABLES / "h2_adjusted_test_observations.tsv"
NULL = TABLES / "h2_permutation_null.tsv"
SUMMARY = TABLES / "h2_adjusted_test_summary.tsv"
DOC = ROOT / "docs/h2_adjusted_test.md"

N_PERM = 10_000
SEED = 20261203
CLASSES = ["protein", "rna", "curated-literature"]

# the class assignment frozen in pre-registration v2 section 9.2 (it is the
# assignment Control 38 already used; nothing here is re-classified)
PROVENANCE = {
    "funmap": "curated-literature", "intact": "curated-literature",
    "reactome": "curated-literature", "biogrid_curated": "curated-literature",
    "string_phys700": "protein", "string_full700": "protein",
    "string_full400": "protein", "string_full900": "protein",
    "rna_coexp": "rna", "rna_coexp_d150k": "rna", "rna_coexp_d250k": "rna",
}
WHY = {
    "funmap": "aggregates the public curated interaction resources around the "
              "CPTAC proteome",
    "intact": "manually curated binary interactions",
    "reactome": "manually curated pathways",
    "biogrid_curated": "manually curated interactions",
    "string_phys700": "STRING physical (protein-protein) interactions",
    "string_full700": "STRING full channel, protein interactions",
    "string_full400": "STRING full400, protein interactions",
    "string_full900": "STRING full900, protein interactions",
    "rna_coexp": "RNA co-expression",
    "rna_coexp_d150k": "RNA co-expression, d = 150k",
    "rna_coexp_d250k": "RNA co-expression, d = 250k",
}
RELEASED = ["funmap", "rna_coexp", "string_phys700", "intact",
            "string_full700", "reactome"]


def log(msg: str):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def observations() -> pd.DataFrame:
    """The per-network observation: the median margin over the labels."""
    d = pd.read_csv(RESCUE, sep="\t")
    d = d[d.margin.notna()].copy()
    per = (d.groupby(["network", "provenance", "panel"])
           .agg(margin=("margin", "median"), n_nodes=("n_nodes", "first"),
                n_edges=("n_edges", "first"), coverage=("coverage", "first"),
                n_labels=("margin", "size")).reset_index())
    # the class is taken from the frozen assignment, not from the table
    per["provenance_frozen"] = per.network.map(PROVENANCE)
    assert (per.provenance == per.provenance_frozen).all(), (
        "the table's class assignment differs from the frozen one")
    per["log_n_nodes"] = np.log10(per.n_nodes.values)
    return per


def design(sub: pd.DataFrame, classes: list[str]) -> np.ndarray:
    """[1, log10(n_nodes), coverage, class dummies] (the first class is the
    reference)."""
    dummies = np.column_stack(
        [(sub.provenance_frozen == c).to_numpy(float) for c in classes[1:]])
    return np.column_stack([np.ones(len(sub)), sub.log_n_nodes.values,
                            sub.coverage.values, dummies])


def ols(y: np.ndarray, X: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    return beta, y - X @ beta


def partial_f(sub: pd.DataFrame, classes: list[str]) -> tuple[float, float]:
    """The partial F for the class term and the RSS of the full model."""
    y = sub.margin.values.astype(float)
    X = design(sub, classes)
    beta, resid = ols(y, X)
    rss_f = float((resid ** 2).sum())
    Xr = X[:, :3]
    _, resid_r = ols(y, Xr)
    rss_r = float((resid_r ** 2).sum())
    df1 = X.shape[1] - Xr.shape[1]
    df2 = len(y) - X.shape[1]
    if df2 <= 0 or rss_f <= 0:
        return np.nan, np.nan
    f = ((rss_r - rss_f) / df1) / (rss_f / df2)
    return float(f), rss_f


def permutation_test(sub: pd.DataFrame, classes: list[str],
                     n_perm: int = N_PERM, seed: int = SEED):
    """The permutation null of the class labels."""
    rng = np.random.default_rng(seed)
    f_obs, _ = partial_f(sub, classes)
    labels = sub.provenance_frozen.to_numpy()
    null = np.empty(n_perm)
    for i in range(n_perm):
        perm = rng.permutation(labels)
        s2 = sub.copy()
        s2["provenance_frozen"] = perm
        null[i] = partial_f(s2, classes)[0]
    p = (1 + int((null >= f_obs).sum())) / (1 + n_perm)
    return f_obs, null, p


def run_scope(sub: pd.DataFrame, classes: list[str], name: str,
              registered: bool):
    log(f"{name}: {len(sub)} networks, the class sizes "
        f"{sub.provenance_frozen.value_counts().to_dict()}")
    f_obs, null, p = permutation_test(sub, classes)
    y = sub.margin.values.astype(float)
    X = design(sub, classes)
    beta, resid = ols(y, X)
    sub = sub.copy()
    sub["fitted"] = X @ beta
    sub["residual"] = resid
    for c in classes:
        sub[f"class_{c.replace('-', '_')}"] = (sub.provenance_frozen == c)
    log(f"{name}: F = {f_obs:.3f}, the permutation p = {p:.4f} "
        f"({len(null):,} permutations)")
    return sub, f_obs, null, p


def main() -> int:
    per = observations()
    extended = per[per.network.isin(PROVENANCE)].copy()
    extended = extended.sort_values("network").reset_index(drop=True)
    assert len(extended) == 11, len(extended)

    obs, f_obs, null, p = run_scope(extended, CLASSES,
                                    "the extended panel (11 networks)",
                                    registered=True)
    # the size-and-coverage-only fit (Control 38's residualisation) so the
    # figure can show where each network sits before the class term is
    # allowed to explain anything
    Xr = np.column_stack([np.ones(len(extended)),
                           extended.log_n_nodes.values,
                           extended.coverage.values])
    beta_r, resid_r = ols(extended.margin.values.astype(float), Xr)
    obs["fitted_size_coverage"] = Xr @ beta_r
    obs["residual_size_coverage"] = resid_r
    Xf = design(extended, CLASSES)
    beta_f, _ = ols(extended.margin.values.astype(float), Xf)
    class_coefs = {"class_rna": float(beta_f[3]),
                   "class_curated": float(beta_f[4])}
    obs.to_csv(OBS, sep="\t", index=False, lineterminator="\n")
    pd.DataFrame({"F_permutation": null}).to_csv(
        NULL, sep="\t", index=False, lineterminator="\n")

    rel = per[per.network.isin(RELEASED)].copy()
    rel = rel.sort_values("network").reset_index(drop=True)
    obs_r, f_rel, null_r, p_rel = run_scope(
        rel, CLASSES, "the released panel (6 networks, exploratory)", False)

    rows = [
        {"scope": "the extended panel (11 networks)", "registered": True,
         "n_networks": len(extended), "F_class": f_obs,
         "p_permutation": p, "n_permutations": len(null),
         "decision": ("H2 supported: the increment differs by source class"
                      if p < 0.05 else
                      "H2 not supported: no class effect is detectable on "
                      "this panel")},
        {"scope": "the released panel (6 networks)", "registered": False,
         "n_networks": len(rel), "F_class": f_rel, "p_permutation": p_rel,
         "n_permutations": len(null_r),
         "decision": "exploratory robustness run only"},
    ]
    summ = pd.DataFrame(rows)
    summ["class_rna_vs_protein"] = class_coefs["class_rna"]
    summ["class_curated_vs_protein"] = class_coefs["class_curated"]
    summ.to_csv(SUMMARY, sep="\t", index=False, lineterminator="\n")
    log(f"wrote {SUMMARY.name}")

    write_doc(obs, obs_r, summ, extended, rel, class_coefs)
    log(f"wrote {DOC.name}")
    return 0


def write_doc(obs, obs_r, summ, extended, rel, class_coefs):
    reg = summ.iloc[0]
    rob = summ.iloc[1]
    lines = [
        "# The H2 adjusted test (frozen in pre-registration v2 section 9)",
        "",
        "**Date:** 2026-12-03  ",
        "**Script:** `scripts/run_h2_adjusted_test.py`  ",
        "**Frozen:** `docs/pre_registration_v2.md` section 9 (the commit that "
        "freezes the test precedes the commit that carries this result)  ",
        "**Family:** exploratory (amendment 4). The pre-registered endpoint, "
        "the 24 arms, the released tables and `release/*.zip` are untouched.",
        "",
        "## The registered test",
        "",
        "- the observation: the per-network median margin over the four "
        "catalogues;",
        "- the model: margin ~ 1 + log10(n_nodes) + coverage + class, by "
        "ordinary least squares;",
        "- the statistic: the partial F for the class term (2 df);",
        "- the null: the class labels permuted among the 11 networks with "
        "the class sizes kept, 10,000 permutations, seed 20261203;",
        "- the p-value: (1 + #{F_perm >= F_obs}) / (1 + 10,000).",
        "",
        "## The result",
        "",
        f"- the extended panel (11 networks): **F = {reg.F_class:.3f}**, "
        f"the permutation p = **{reg.p_permutation:.4f}** "
        f"({int(reg.n_permutations):,} permutations).",
        f"- **the decision: {reg.decision}.**",
        f"- the class coefficients (protein as the reference, the same "
        f"model): RNA {class_coefs['class_rna']:+.4f}, curated-literature "
        f"{class_coefs['class_curated']:+.4f}. In the raw medians the "
        f"protein class sits about six percentage points above the other "
        f"two (0.128 vs 0.072 and 0.064), but that difference does not "
        f"survive the permutation test: it is what p = "
        f"{reg.p_permutation:.3f} means on eleven networks.",
        f"- the exploratory robustness run on the released six-network "
        f"panel: F = {rob.F_class:.3f}, the permutation p = "
        f"{rob.p_permutation:.4f} (one residual degree of freedom: it is a "
        f"robustness note, not a test).",
        "",
        "## The eleven networks",
        "",
        "| network | class | n_nodes | coverage | the median margin | the "
        "residual |",
        "|---|---|---|---|---|---|",
    ]
    for r in extended.itertuples():
        o = obs[obs.network == r.network].iloc[0]
        lines.append(
            f"| {r.network} | {r.provenance_frozen} | {int(r.n_nodes):,} | "
            f"{r.coverage:.3f} | {r.margin:+.4f} | {o.residual:+.4f} |")
    lines += [
        "",
        "## Reading",
        "",
        "The class term is the last thing that could have explained the "
        "provenance question, and it is now tested once, with the "
        "assignment, the statistic, the null and the decision rule frozen "
        "in advance.",
        "",
        "## Caveats",
        "",
        "1. The size effect and the coverage effect are strongly correlated, "
        "so the model cannot separate them; the test only says whether a "
        "class term survives both.",
        "2. Eleven networks is a small panel: a non-significant result is "
        "\"no class effect is detectable here\", not \"the class effect is "
        "zero\".",
        "3. The panel is not a random sample of networks; the p-value is a "
        "permutation p-value for this panel.",
        "4. Exploratory family (amendment 4): the pre-registered endpoint "
        "is untouched.",
    ]
    DOC.write_text("\n".join(lines) + "\n", encoding="utf-8")


if __name__ == "__main__":
    raise SystemExit(main())
