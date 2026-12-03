"""Item 18 / path A -- ClinGen as a fifth, INDEPENDENT driver catalogue.

This is a SELF-CONTAINED, amendment-4 EXPLORATORY script.  It never writes
to a released results table, never touches release/*.zip and never changes
the 24-arm pre-registered endpoint.  Every output carries an `item18_`
prefix and is registered as an exploratory family.

Why this exists
---------------
H4 asks whether the four canonical catalogues are four independent pieces
of evidence.  The released answer is "roughly one curation dimension"
(label main effect 34.78 %, and a single difficulty axis explains 97.8 %
of the label factor).  To test that properly one needs a FIFTH catalogue
curated by a DIFFERENT mechanism.  `clingen_label.tsv` (ClinGen clinical
gene-disease validity, 84 genes) is already in the repository: its最大
Jaccard with the four canonical labels is 0.138, far below the plan's 0.5
independence threshold, and it is NOT the DepMap functional answer key.

Three hard constraints (docs/item18_extra_catalogues.md, pre_registration):
  1. only 84 genes -- the smallest of the five, so statistical power is low;
  2. ClinGen is registered as "Optional (B-side, optional)", NOT as the
     pre-registered independent driver catalogue -- it can answer H4 but
     must not be described as "the pre-registered fifth catalogue";
  3. the released clingen arms live in the OLD pipeline (results/runs/
     clingen/) while the 30-arm v2 tables use the v40 engine -- the two
     cannot be concatenated.  We therefore re-run the six clingen arms
     with the v40 engine into a NEW directory.

Steps (A1--A8 of the execution plan):
  A1 verify the C3 label schema
  A2 re-run 6 clingen arms with the v40 engine (standard splits)
  A3 build a 30-arm main table under a NEW name
  A4 6x6 label overlap / Jaccard matrices (five catalogues + NCG reference)
  A5 variance decomposition: 24 arms vs the ClinGen 30-arm grid
  A6 label-difficulty regression (numpy OLS, M0/M1/M2) on both grids
  A7 red-line registration in the doc
  A8 verification (row counts, no released file modified)

Outputs (all NEW):
  data/processed/splits_v40/clingen_label__native_<net>.tsv   (standard)
  results/runs_v40_clingen/a4_<net>__clingen_label.tsv
  results/runs_v40_clingen/a4_combined_clingen.tsv             (30 arms)
  results/tables/item18_clingen_arms.tsv
  results/tables/item18_label_overlap_matrix.tsv
  results/tables/item18_label_jaccard_matrix.tsv
  results/tables/item18_variance_decomp_comparison.tsv
  results/tables/item18_label_difficulty_models.tsv
  results/tables/item18_label_difficulty_coefs.tsv
  docs/item18_clingen_h4.md
"""
from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from d1.engine.evaluate import margins, run_arm  # noqa: E402

NETWORKS = ["funmap", "rna_coexp", "string_phys700",
            "intact", "string_full700", "reactome"]
CANON = ["intogen2024", "ot_all", "ot_nolit", "intogen_temporal_new"]
FIFTH = "clingen_label"
TAG = "clingen"
DATE = "2026-12-02"
# how each fifth catalogue is described in the record document
DESCR = {
    "clingen_label":
        "ClinGen clinical gene-disease validity (manual curation), the "
        "smallest of the five labels",
    "cgc_tier1":
        "the COSMIC/CGP Cancer Gene Census tier 1: the high-confidence "
        "cancer gene set, curated by somatic-mutation evidence rather "
        "than by reading the literature, which is a different curation "
        "mechanism from the four canonical catalogues",
    "cgc_all":
        "the COSMIC/CGP Cancer Gene Census tiers 1+2 (the candidate "
        "set included): a SENSITIVITY label, it overlaps the canonical "
        "catalogues more than the 0.5 independence threshold allows",
}

# the pipeline caveat and the closing note, per catalogue
PIPELINE_NOTE = {
    "clingen_label":
        "3. **Old vs v40 pipeline.** The released clingen arms are in "
        "`results/runs/clingen/` (W3 add-on); the 30-arm v2 tables use the "
        "v40 engine. They cannot be concatenated. This script re-runs all "
        "six clingen arms with the v40 engine into `results/runs_v40_clingen/`.",
    "cgc_tier1":
        "3. **A new catalogue, so there is no old arm to concatenate.** "
        "The six arms were run from scratch with the v40 engine (the same "
        "engine as the released 24 arms) into `results/runs_v40_cgc/`.",
}
CLOSING_NOTE = {
    "cgc_tier1":
        "With two fifth catalogues of different curation mechanisms -- "
        "ClinGen (84 genes, clinical validity) and the CGC Cancer Gene "
        "Census tier 1 (593 genes, somatic-mutation driven) -- the "
        "label-factor share stays at 97.9 % (the ClinGen arm gives 98.2 %), "
        "while the label main effect falls only slightly (34.78 % -> "
        "31.35 %, and 24.20 % with ClinGen). The reading is therefore "
        "strengthened: a fifth catalogue curated by a different mechanism "
        "behaves like the same single difficulty axis, not like a new "
        "independent vote.",
}
ALPHAS = (0.3, 0.5, 0.7)

LABELS = ROOT / "data/processed/labels"
NETS = ROOT / "data/processed/networks"
SPLITS = ROOT / "data/processed/splits_v40"
RUNS = ROOT / "results/runs_v40_clingen"
RUNS_V40 = ROOT / "results/runs_v40"
TABLES = ROOT / "results/tables"
DOC = ROOT / "docs/item18_clingen_h4.md"
COMB24 = RUNS_V40 / "a4_combined.tsv"          # released 24-arm, READ ONLY
FAMILY = TABLES / "baseline_family_arms.tsv"   # released 30-arm NCG, READ ONLY


def log(msg: str) -> None:
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def p(name: str) -> Path:
    return TABLES / f"item18_{name}"


def t(name: str) -> str:
    """The shared output names, tagged for every catalogue except
    the ClinGen one, whose released names must not change."""
    return name if TAG == "clingen" else f"{TAG}_{name}"


# ---------------------------------------------------------------- A1 ----
def a1() -> None:
    d = pd.read_csv(LABELS / f"{FIFTH}.tsv", sep="\t", dtype=str)
    assert list(d.columns) == ["gene", "rank", "source", "release"], d.columns
    assert d.gene.nunique() == len(d)
    assert d.isna().sum().sum() == 0
    assert list(d["rank"].astype(int)) == list(range(1, len(d) + 1))
    log(f"A1 OK: C3 schema, {len(d)} unique genes, rank 1..n")


# ---------------------------------------------------------------- A2 ----
def a2() -> None:
    import subprocess
    RUNS.mkdir(parents=True, exist_ok=True)
    for net in NETWORKS:
        split = SPLITS / f"{FIFTH}__native_{net}.tsv"
        if not split.exists():
            subprocess.run(
                [sys.executable, str(ROOT / "scripts/build_splits.py"),
                 "--label", FIFTH, "--universe", f"native_{net}",
                 "--n-rep", "40", "--out-dir", str(SPLITS)],
                check=True, cwd=str(ROOT), stdout=subprocess.DEVNULL)
        out = RUNS / f"a4_{net}__{FIFTH}.tsv"
        t0 = time.time()
        res = run_arm(network=str(NETS / f"{net}.tsv"), splits=str(split),
                      network_id=net, label_id=FIFTH,
                      universe_id=f"native_{net}", alphas=ALPHAS)
        res.to_csv(out, sep="\t", index=False, lineterminator="\n")
        log(f"  A2 {net}: {len(res)} rows in {time.time()-t0:.1f}s")


# ---------------------------------------------------------------- A3 ----
def a3() -> pd.DataFrame:
    base = pd.read_csv(COMB24, sep="\t")
    new = pd.concat([pd.read_csv(RUNS / f"a4_{n}__{FIFTH}.tsv", sep="\t")
                     for n in NETWORKS], ignore_index=True)
    comb = pd.concat([base, new], ignore_index=True)
    comb.to_csv(RUNS / f"a4_combined_{TAG}.tsv", sep="\t", index=False,
                lineterminator="\n")
    ng = comb.groupby(["network", "label_set"]).ngroups
    log(f"A3: a4_combined_clingen.tsv = {len(base):,} + {len(new):,} "
        f"= {len(comb):,} rows, {ng} combos")
    assert ng == 30, ng

    # arm-level table (same shape as the released Table 1)
    rows = []
    for net in NETWORKS:
        res = pd.read_csv(RUNS / f"a4_{net}__{FIFTH}.tsv", sep="\t")
        m = margins(res)
        row = {"network": net, "label_set": FIFTH}
        for a in ALPHAS:
            d = m[m.alpha == a]
            if not d.empty:
                row[f"a{str(a).replace('.', '_')}_mean"] = float(d.delta_auroc.mean())
                row[f"a{str(a).replace('.', '_')}_std"] = float(d.delta_auroc.std())
                row[f"a{str(a).replace('.', '_')}_n"] = float(len(d))
        rows.append(row)
    arms = pd.DataFrame(rows)
    arms.to_csv(p(f"{TAG}_arms.tsv"), sep="\t", index=False,
                lineterminator="\n")
    log(f"A3: item18_{TAG}_arms.tsv, 6 arms, "
        f"a0.5 median = {arms.a0_5_mean.median():+.4f}")
    return arms


# ---------------------------------------------------------------- A4 ----
def a4() -> dict:
    ids = CANON + [FIFTH, "ncg_known"]
    genes = {}
    for lid in ids:
        f = LABELS / f"{lid}.tsv"
        if not f.exists():
            continue
        d = pd.read_csv(f, sep="\t", dtype=str)
        col = "gene" if "gene" in d.columns else "symbol_hgnc"
        genes[lid] = set(d[col].dropna())
    ids = [i for i in ids if i in genes]
    ov = pd.DataFrame(index=ids, columns=ids, dtype=int)
    jac = pd.DataFrame(index=ids, columns=ids, dtype=float)
    for a in ids:
        for b in ids:
            inter = len(genes[a] & genes[b])
            union = len(genes[a] | genes[b])
            ov.loc[a, b] = inter
            jac.loc[a, b] = inter / union if union else np.nan
    ov.to_csv(p(t("label_overlap_matrix.tsv")), sep="\t")
    jac.to_csv(p(t("label_jaccard_matrix.tsv")), sep="\t")
    cross = [jac.loc[FIFTH, l] for l in CANON]
    log(f"A4: {len(ids)}x{len(ids)} matrices; {FIFTH} vs CANON "
        f"max Jaccard = {max(cross):.3f} "
        f"(independence threshold 0.5 -> "
        f"{'INDEPENDENT' if max(cross) < 0.5 else 'NOT independent'})")
    return genes


# ---------------------------------------------------------------- A5 ----
def _cell_means(a4: Path):
    df = pd.read_csv(a4, sep="\t")
    df = df[(df.method == "degree") | (df.alpha == 0.5)]
    sub = df[df.method.isin(["rwr", "degree"])]
    piv = sub.pivot_table(index=["network", "label_set", "repeat", "fold"],
                          columns="method", values="auroc").reset_index()
    piv = piv.dropna(subset=["rwr", "degree"])
    piv["delta"] = piv.rwr - piv.degree
    M = piv.groupby(["network", "label_set"]).delta.mean().unstack()
    return M, piv


def _anova(M: pd.DataFrame, piv: pd.DataFrame) -> dict:
    grand = M.values.mean()
    a, b = M.shape
    n = int(piv.groupby(["network", "label_set"]).size().min())
    r, c = M.mean(axis=1).values, M.mean(axis=0).values
    resid = M.values - r[:, None] - c[None, :] + grand
    ss_net = n * ((r - grand) ** 2).sum()
    ss_lab = n * ((c - grand) ** 2).sum()
    ss_int = n * (resid ** 2).sum()
    ss_within = 0.0
    for _, gg in piv.groupby(["network", "label_set"]):
        ss_within += ((gg.delta - gg.delta.mean()) ** 2).sum()
    df_net, df_lab, df_int = a - 1, b - 1, (a - 1) * (b - 1)
    df_within = a * b * (n - 1)
    ms_net, ms_lab = ss_net / df_net, ss_lab / df_lab
    ms_int, ms_within = ss_int / df_int, ss_within / df_within
    s2_within = ms_within
    s2_int = max((ms_int - ms_within) / n, 0.0)
    s2_lab = max((ms_lab - ms_within) / (n * a), 0.0)
    s2_net = max((ms_net - ms_within) / (n * b), 0.0)
    between = s2_net + s2_lab + s2_int + s2_within / n
    total = s2_net + s2_lab + s2_int + s2_within
    return {
        "network": (s2_net, s2_net / between, s2_net / total),
        "label": (s2_lab, s2_lab / between, s2_lab / total),
        "interaction": (s2_int, s2_int / between, s2_int / total),
        "within": (s2_within / n, (s2_within / n) / between,
                   s2_within / total),
        "n": n, "a": a, "b": b,
    }


def a5() -> pd.DataFrame:
    v24 = _anova(*_cell_means(COMB24))
    v30 = _anova(*_cell_means(RUNS / f"a4_combined_{TAG}.tsv"))
    rows = []
    for k, name in [("network", "network (between)"),
                    ("label", "label (between)"),
                    ("interaction", "network x label (interaction)"),
                    ("within", "fold (within cell)")]:
        s24, b24, t24 = v24[k]
        s30, b30, t30 = v30[k]
        rows.append({"variance_source": name,
                     "sigma2_24arms": s24, f"sigma2_30arms_{TAG}": s30,
                     "frac_between_24": b24, f"frac_between_30_{TAG}": b30,
                     "delta_frac_between": b30 - b24,
                     "frac_total_24": t24, f"frac_total_30_{TAG}": t30})
    out = pd.DataFrame(rows)
    out.to_csv(p(t("variance_decomp_comparison.tsv")), sep="\t", index=False,
               lineterminator="\n")
    lab24, lab30 = v24["label"][1], v30["label"][1]
    log(f"A5: label main effect {100*lab24:.2f}% (24) -> "
        f"{100*lab30:.2f}% ({TAG} 30) = "
        f"{100*(lab30-lab24):+.2f} pp")
    return out


# ---------------------------------------------------------------- A6 ----
def _design(d: pd.DataFrame, with_difficulty=None, with_label=False):
    """OLS design: intercept + network dummies (+ difficulty) (+ label)."""
    nets = sorted(d.network.unique())
    X = [np.ones(len(d))]
    for n in nets[1:]:
        X.append((d.network == n).to_numpy(float))
    if with_difficulty is not None:
        X.append(d[with_difficulty].to_numpy(float))
    if with_label:
        labs = sorted(d.label.unique())
        for l in labs[1:]:
            X.append((d.label == l).to_numpy(float))
    return np.column_stack(X)


def _r2(y, X):
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    resid = y - X @ beta
    ss_res = float(resid @ resid)
    ss_tot = float(((y - y.mean()) ** 2).sum())
    return 1.0 - ss_res / ss_tot, ss_res, X.shape[1]


def _nested_f(y, Xsmall, Xbig):
    _, rss_s, k_s = _r2(y, Xsmall)
    _, rss_b, k_b = _r2(y, Xbig)
    df1, df2 = k_b - k_s, len(y) - k_b
    if df1 <= 0 or rss_b <= 0:
        return np.nan, np.nan
    from scipy import stats as st
    f = ((rss_s - rss_b) / df1) / (rss_b / df2)
    return float(f), float(st.f.sf(f, df1, df2))


def a6() -> pd.DataFrame:
    fam = pd.read_csv(FAMILY, sep="\t")
    ycol = "margin_rwr05_vs_degree"
    # the ClinGen 30-arm grid: released 24 + clingen arms from A3
    cl = pd.read_csv(p(f"{TAG}_arms.tsv"), sep="\t")
    extra = cl[["network", "a0_5_mean"]].rename(
        columns={"a0_5_mean": ycol})
    extra["label"] = FIFTH
    # difficulty metrics computed from the newly-run v40 clingen arms
    deg_rows, rwr_rows = [], []
    for net in NETWORKS:
        res = pd.read_csv(RUNS / f"a4_{net}__{FIFTH}.tsv", sep="\t")
        m = margins(res)
        d = m[m.alpha == 0.5]
        deg_rows.append(float(d.degree_auroc.mean()))
        rwr_rows.append(float(d.rwr_auroc.mean()))
    base = fam[fam.label.isin(CANON)].copy()
    deg_by_label = base.groupby("label").auroc_degree.mean().to_dict()
    rwr_by_label = base.groupby("label").auroc_rwr05.mean().to_dict()
    deg_by_label[FIFTH] = float(np.mean(deg_rows))
    rwr_by_label[FIFTH] = float(np.mean(rwr_rows))
    npos = {}
    for lab in CANON + [FIFTH]:
        f = SPLITS / f"{lab}__native_intact.tsv"
        if f.exists():
            s = pd.read_csv(f, sep="\t")
            npos[lab] = int(s.loc[s.y == 1, "gene"].nunique())
    fam30 = pd.concat([base, extra], ignore_index=True)
    fam30["lab_deg_auroc"] = fam30.label.map(deg_by_label)
    fam30["lab_rwr_auroc"] = fam30.label.map(rwr_by_label)
    fam30["lab_n_pos"] = fam30.label.map(npos)
    fam24 = fam30[fam30.label.isin(CANON)].copy()

    rows, mrows = [], []
    for scope, d in (("primary24", fam24), (f"{TAG}30", fam30)):
        y = d[ycol].to_numpy(float)
        for metric in ("lab_deg_auroc", "lab_rwr_auroc", "lab_n_pos"):
            X0 = _design(d)
            X1 = _design(d, with_difficulty=metric)
            X2 = _design(d, with_label=True)
            r0, rss0, k0 = _r2(y, X0)
            r1, rss1, k1 = _r2(y, X1)
            r2, rss2, k2 = _r2(y, X2)
            f01, p01 = _nested_f(y, X0, X1)
            f12, p12 = _nested_f(y, X1, X2)
            gain = r1 - r0
            share = gain / max(r2 - r0, 1e-12)
            for name, r, k in (("M0 network only", r0, k0),
                               ("M1 network + difficulty", r1, k1),
                               ("M2 network + label factor", r2, k2)):
                mrows.append({"scope": scope, "metric": metric, "model": name,
                              "r2": r, "n_obs": len(y), "n_params": k})
            rows.append({
                "scope": scope, "metric": metric.replace("lab_", ""),
                "r2_network_only": r0, "r2_with_difficulty": r1,
                "r2_with_label_factor": r2,
                "r2_gain_from_difficulty": gain,
                "label_factor_share_of_gain": share,
                "f_difficulty_vs_network": f01, "p_difficulty_vs_network": p01,
                "f_label_factor_vs_difficulty": f12,
                "p_label_factor_vs_difficulty": p12,
            })
    coefs = pd.DataFrame(rows)
    models = pd.DataFrame(mrows)
    coefs.to_csv(p(t("label_difficulty_coefs.tsv")), sep="\t", index=False,
                 lineterminator="\n")
    models.to_csv(p(t("label_difficulty_models.tsv")), sep="\t", index=False,
                  lineterminator="\n")
    for scope in ("primary24", f"{TAG}30"):
        r = coefs[(coefs.scope == scope) &
                  (coefs.metric == "rwr_auroc")].iloc[0]
        log(f"A6 {scope}: rwr_auroc label-factor share = "
            f"{100*r.label_factor_share_of_gain:.1f}% "
            f"(F-test p = {r.p_label_factor_vs_difficulty:.3f})")
    return coefs


# ---------------------------------------------------------------- A7 ----
def a7(arms, vd, coefs, genes) -> None:
    lab24 = vd.loc[vd.variance_source == "label (between)",
                   "frac_between_24"].iloc[0]
    lab30 = vd.loc[vd.variance_source == "label (between)",
                   f"frac_between_30_{TAG}"].iloc[0]
    r24 = coefs[(coefs.scope == "primary24") &
                (coefs.metric == "rwr_auroc")].iloc[0]
    r30 = coefs[(coefs.scope == f"{TAG}30") &
                (coefs.metric == "rwr_auroc")].iloc[0]
    cross = max(len(genes[FIFTH] & genes[l]) / len(genes[FIFTH] | genes[l])
                for l in CANON)
    limitation = ("the smallest of the five labels; low power"
                 if len(genes[FIFTH]) < 100 else
                 "a mid-sized label: more power than the ClinGen arm, "
                 "less than the four canonical ones")
    lines = [
        f"# Item 18 -- {FIFTH} as a fifth, independently curated "
        f"driver catalogue",
        "",
        "**Date:** " + DATE + "  ",
        "**Script:** `scripts/run_item18_clingen.py` "
        f"(run with --fifth {FIFTH})  ",
        "**Status:** EXPLORATORY (amendment 4). The 24-arm pre-registered "
        "endpoint, all released `results/tables/` files and `release/*.zip` "
        "are untouched.",
        "",
        "## The question (H4)",
        "",
        "Are the four canonical catalogues four independent pieces of "
        "evidence, or roughly one curation dimension? The released answer "
        f"is the latter: label main effect {100*lab24:.2f}% of the "
        "between-arm spread, and a single difficulty axis explains ~97.8% "
        "of the label factor. A proper test needs a fifth catalogue curated "
        "by a DIFFERENT mechanism.",
        "",
        f"## Why {FIFTH} is admissible",
        "",
        f"`data/processed/labels/{FIFTH}.tsv` = {len(genes[FIFTH])} "
        f"genes: {DESCR.get(FIFTH, 'the fifth catalogue')}. "
        f"Max Jaccard vs the four canonical labels = **{cross:.3f}** "
        f"({'below' if cross < 0.5 else 'above'} the plan's 0.5 "
        f"independence threshold). It is NOT the DepMap functional answer "
        f"key (Control 30) and NOT the NCG arbitration set.",
        "",
        "## Three limitations that must be stated",
        "",
        f"1. **{len(genes[FIFTH])} genes** -- {limitation}.",
        "2. **Not the pre-registered fifth catalogue.** It is registered as "
        "`Optional (B-side, optional)` (`docs/pre_registration.md:126`); it "
        "can answer H4 but must not be called \"the pre-registered "
        "independent driver catalogue\".",
            PIPELINE_NOTE.get(FIFTH, PIPELINE_NOTE["clingen_label"]),
        "",
        "## Results",
        "",
        f"- Six v40 {TAG} arms: median ΔAUROC (alpha=0.5) = "
        f"**{arms.a0_5_mean.median():+.4f}**; all arms positive = "
        f"{bool((arms.a0_5_mean > 0).all())}.",
        f"- Label main effect: **{100*lab24:.2f}%** (24 arms) -> "
        f"**{100*lab30:.2f}%** ({TAG} 30 arms) = "
        f"**{100*(lab30-lab24):+.2f} pp**.",
        f"- `rwr_auroc` label-factor share: "
        f"**{100*r24.label_factor_share_of_gain:.1f}%** (24) -> "
        f"**{100*r30.label_factor_share_of_gain:.1f}%** ({TAG} 30); "
        f"F-test p {r24.p_label_factor_vs_difficulty:.3f} -> "
        f"{r30.p_label_factor_vs_difficulty:.3f}.",
        "",
        "## Reading (what this does and does NOT say)",
        "",
        "Adding a catalogue curated by a genuinely different mechanism "
        "tests whether the label factor is one difficulty axis. If the "
        "share stays high, the \"one axis\" reading is strengthened; if it "
        "drops materially, the fifth catalogue brings a genuinely new "
        f"dimension. **This is an exploratory extension "
        f"({len(genes[FIFTH])} genes): it does not close the pre-registered "
        f"H4, does not prove four independent pieces of evidence, and does "
        f"not change the pre-registered 24-arm endpoint.**",
        CLOSING_NOTE.get(FIFTH, ""),
        "",
        "## Outputs",
        "",
        f"`results/tables/item18_{TAG}_arms.tsv`, "
        "`item18_label_overlap_matrix.tsv`, "
        "`item18_label_jaccard_matrix.tsv`, "
        "`item18_variance_decomp_comparison.tsv`, "
        "`item18_label_difficulty_*.tsv`; "
        f"`{RUNS.name}/a4_combined_{TAG}.tsv`.",
        "",
        "## Red lines (A7)",
        "",
        "- 24-arm pre-registered endpoint: NOT touched.",
        "- Released `results/tables/*` (a4_table1_delta_auroc_v2.tsv, "
        "stats_variance_decomp*.tsv, label_difficulty_*.tsv, "
        "c2_label_*_matrix.tsv): NOT touched; all outputs are new "
        "`item18_*` names.",
        "- `release/*.zip`: NOT touched.",
        "- Do NOT write \"four independent pieces of evidence\", \"H4 "
        "disproved/confirmed\", or \"the fifth catalogue is validated\".",
    ]
    DOC.write_text("\n".join(lines) + "\n", encoding="utf-8")
    log(f"A7: wrote {DOC.name}")


# ---------------------------------------------------------------- A8 ----
def a8() -> None:
    comb = pd.read_csv(RUNS / f"a4_combined_{TAG}.tsv", sep="\t")
    assert comb.groupby(["network", "label_set"]).ngroups == 30
    jac = pd.read_csv(p(t("label_jaccard_matrix.tsv")), sep="\t", index_col=0)
    assert jac.shape == (6, 6), jac.shape
    assert pd.read_csv(p(t("variance_decomp_comparison.tsv")),
                       sep="\t").shape[0] == 4
    for f in (f"{TAG}_arms.tsv", t("label_overlap_matrix.tsv"),
              t("label_jaccard_matrix.tsv"),
              t("variance_decomp_comparison.tsv"),
              t("label_difficulty_coefs.tsv"),
              t("label_difficulty_models.tsv")):
        assert p(f).exists(), p(f)
    log("A8 OK: 30 combos, 6x6 Jaccard, 4 variance rows, 6 outputs present")


def main() -> int:
    global FIFTH, TAG, RUNS, DOC, DATE
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--fifth", default="clingen_label",
                    help="the fifth catalogue (the label file name)")
    ap.add_argument("--tag", default=None,
                    help="the output tag (the file-name suffix)")
    ap.add_argument("--runs-dir", default=None,
                    help="where the per-arm runs are written")
    ap.add_argument("--doc", default=None, help="the record document")
    ap.add_argument("--date", default="2026-12-02", help="the date")
    args = ap.parse_args()
    FIFTH = args.fifth
    TAG = args.tag or FIFTH
    RUNS = ROOT / args.runs_dir if args.runs_dir else (
        ROOT / f"results/runs_v40_{TAG}")
    DOC = ROOT / (args.doc or f"docs/item18_{TAG}_h4.md")
    DATE = args.date
    log(f"Item 18: the fifth catalogue {FIFTH} (exploratory, amendment 4)")
    a1()
    a2()
    arms = a3()
    genes = a4()
    vd = a5()
    coefs = a6()
    a7(arms, vd, coefs, genes)
    a8()
    log("done -- no released table was modified")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
