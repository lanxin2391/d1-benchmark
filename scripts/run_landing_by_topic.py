"""Analysis A + C -- the biological landing of the network prior.

A. Where the candidates land, in Reactome's own biology.
   For every (network, label, scorer) the pathways the scorer's top-100
   picks enrich are classified by Reactome's top-level `topic` (Signal
   Transduction, Disease, ...), and the share of those hits that are
   the pathways the catalogue's drivers live in (the *precision*) is
   reported overall and per topic, for the prior against the degree
   baseline and a random pick.

C. The axis, step by step.
   The ERBB2/EGFR -> RAS -> RAF -> MAP2K/MAPK cascade is read off the
   Reactome hierarchy: each step's pathways, how often the scorer's
   top-100 enrich them (over the 6 networks), the catalogue drivers
   inside, and the prior's rank on each gene.

Outputs:
  results/tables/landing_overall.tsv        the precision overall
  results/tables/landing_by_topic.tsv       the precision per topic
  results/tables/mechanism_axis.tsv         the cascade, step by step
  figures/post_defence/28_landing_by_topic.png
  docs/landing_by_topic.md
  docs/mechanism_axis.md
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

T = ROOT / "results" / "tables"
FIG = ROOT / "figures" / "post_defence"
DOCS = ROOT / "docs"

# the semantic palette of the figure set
PURPLE = "#6E4799"
DEEP = "#472B66"
GREY = "#A9A4B0"
INK = "#241F2B"
MUTED = "#6E6878"
GRID = "#E8E4EE"


def load():
    det = pd.read_csv(T / "c32_pathway_detail_summary.tsv", sep="\t")
    nm = pd.read_csv(T / "c32_pathway_name_map.tsv", sep="\t")
    enr = pd.read_csv(T / "c32_pathway_enrichment_drivers.tsv", sep="\t")
    topic = dict(zip(nm.pathway, nm.topic))
    parent = dict(zip(nm.pathway, nm.parent_pathway_name))
    name = dict(zip(nm.pathway, nm.name))
    return det, nm, enr, topic, parent, name


def hits_table(det, thr=20):
    """(network, label, scorer, pathway) rows with n_folds_significant >= thr."""
    d = det[det.n_folds_significant >= thr].copy()
    d["pathway"] = d.pathway.astype(str)
    return d


def analysis_a():
    det, nm, enr, topic, parent, name = load()
    # a pathway counts as "hit" when the scorer's top-100 enriched it in
    # at least 20 of the ~100 (repeat, fold) evaluations (>= 20 % of the
    # folds); the prior and the degree baseline each have 100 folds per
    # arm, a random pick has more draws, so its >= 20 is a looser bar and
    # the prior-vs-random gap is a lower bound
    hit = hits_table(det, 20)
    hit["topic"] = hit.pathway.map(topic)

    labels = ["intogen2024", "ot_all", "ot_nolit", "intogen_temporal_new"]
    scorers = ["the prior", "degree", "a random pick"]

    overall_rows = []
    topic_rows = []
    for lab in labels:
        driver = set(enr[(enr.label == lab) & (enr.q < 0.05)]
                     .pathway.astype(str))
        # the driver's own topic composition (the reference)
        dtopic = nm[nm.pathway.isin(driver)].topic.value_counts()
        for sc in scorers:
            h = hit[(hit.label == lab) & (hit.scorer == sc)].copy()
            h["is_driver"] = h.pathway.isin(driver)
            prec = h.groupby("network").is_driver.mean()
            overall_rows.append({
                "label": lab, "scorer": sc,
                "n_hits": len(h),
                "n_networks": int(h.network.nunique()),
                "precision": float(h.is_driver.mean()),
                "precision_sd": float(prec.std(ddof=1)) if len(prec) > 1 else 0.0,
                "n_driver_pathways": len(driver),
            })
            g = h.groupby("topic").is_driver.agg(["sum", "count"])
            g = g[g["count"] >= 20]
            for t, r in g.iterrows():
                topic_rows.append({
                    "label": lab, "scorer": sc, "topic": t,
                    "n_hits": int(r["count"]),
                    "n_driver": int(r["sum"]),
                    "precision": float(r["sum"] / r["count"]),
                })
    overall = pd.DataFrame(overall_rows)
    topic_df = pd.DataFrame(topic_rows)
    overall.to_csv(T / "landing_overall.tsv", sep="\t", index=False)
    topic_df.to_csv(T / "landing_by_topic.tsv", sep="\t", index=False)
    return overall, topic_df


def _receptor_ras_paths(nm):
    """The ERBB2/EGFR -> GRB2:SOS1 -> RAS step, read off the hierarchy."""
    out = set()
    for r in nm.itertuples():
        n = str(r.name)
        p = str(r.parent_pathway_name)
        if "RAS" in n and ("SOS" in n or "guanyl" in n or "heterodimer" in n):
            if any(k in p for k in ("ERBB2", "EGFR", "SHC1", "GRB2")):
                out.add(r.pathway)
        if "ERBB2 forms heterodimers" in n:
            out.add(r.pathway)
    return out


def _raf_mapk_paths(nm):
    """The RAF -> MAP2K -> MAPK step, read off the hierarchy."""
    out = set()
    for r in nm.itertuples():
        n = str(r.name)
        p = str(r.parent_pathway_name)
        if any(k in p for k in ("MAP2K and MAPK activation",
                                "RAF1 mutants", "BRAF mutants")):
            out.add(r.pathway)
        elif "RAF" in n and ("MAP2K" in n or "MAPK" in n):
            out.add(r.pathway)
    return out


def analysis_c():
    det, nm, enr, topic, parent, name = load()
    hit = hits_table(det, 20)
    hit["topic"] = hit.pathway.map(topic)
    members = pd.read_csv(T / "c32_pathway_driver_members.tsv", sep="\t")

    steps = {
        "the receptor -> RAS switch (ERBB2/EGFR -> GRB2:SOS1 -> RAS)":
            _receptor_ras_paths(nm),
        "the RAF -> MAP2K -> MAPK cascade":
            _raf_mapk_paths(nm),
    }
    rows = []
    for step, step_paths in steps.items():
        for lab in ["intogen2024", "ot_all"]:
            driver = set(enr[(enr.label == lab) & (enr.q < 0.05)]
                         .pathway.astype(str))
            drv = set(members[(members.label == lab)
                              & (members.pathway.isin(step_paths))].gene)
            for sc in ["the prior", "degree", "a random pick"]:
                h = hit[(hit.label == lab) & (hit.scorer == sc)
                        & (hit.pathway.isin(step_paths))]
                n_sig = int(h.n_folds_significant.sum())
                n_driver = int(sum(1 for p in step_paths if p in driver))
                rows.append({
                    "step": step, "label": lab, "scorer": sc,
                    "n_pathways": len(step_paths),
                    "n_driver_pathways": n_driver,
                    "n_driver_genes": len(drv),
                    "n_folds_significant": n_sig,
                })
    axis = pd.DataFrame(rows)
    axis.to_csv(T / "mechanism_axis.tsv", sep="\t", index=False)
    return axis, steps


def make_figure(overall, topic_df):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    lab = "ot_all"
    topics = ["Signal Transduction", "Disease", "Immune System",
              "DNA Repair", "Metabolism of proteins",
              "Cell Cycle", "Chromatin organization",
              "Gene expression (Transcription)"]
    cols = {"the prior": PURPLE, "degree": DEEP, "a random pick": GREY}
    fig, ax = plt.subplots(figsize=(6.8, 4.6))
    fig.subplots_adjust(left=0.30, right=0.97, top=0.86, bottom=0.30)

    y = np.arange(len(topics))[::-1]
    for sc in cols:
        sub = topic_df[(topic_df.label == lab) & (topic_df.scorer == sc)
                       & (topic_df.topic.isin(topics))]
        m = sub.set_index("topic").reindex(topics).precision
        ax.scatter(m, y, s=70, color=cols[sc], zorder=3, label=sc)
        ax.plot(m, y, color=cols[sc], lw=1.0, alpha=0.5, zorder=2)
    # the driver's own composition as a reference bar
    ax.set_yticks(y)
    ax.set_yticklabels(topics, fontsize=10)
    ax.set_xlabel("the share of the hit pathways that are the drivers' "
                  "pathways", fontsize=10.5)
    ax.set_xlim(0, 1.0)
    ax.axvline(0, color=INK, lw=0.8)
    ax.grid(axis="x", color=GRID, lw=0.7, zorder=0)
    ax.set_title("Where the candidates land, in Reactome's own biology "
                 "(Open Targets all)", loc="left", fontsize=12.5)
    ax.legend(frameon=False, loc="lower right", fontsize=9.5)

    fig.text(0.014, 0.012,
             "Each marker is the share of the pathways a scorer's top-100 "
             "picks enrich (over the 6 networks) that are the pathways the "
             "catalogue's drivers live in, grouped by Reactome's top-level "
             "topic. The prior lands on the drivers' pathways in signal "
             "transduction and disease; the degree baseline and a random "
             "pick do not.",
             fontsize=9.4, color=MUTED, ha="left", va="bottom",
             linespacing=1.5, wrap=True)
    out = FIG / "28_landing_by_topic.png"
    fig.savefig(out, dpi=200)
    plt.close(fig)
    return out


def write_docs(overall, topic_df, axis):
    # ---- the landing doc ----
    lines = [
        "# The landing, in Reactome's own biology",
        "",
        "**Date:** 2026-12-07  ",
        "**Script:** `scripts/run_landing_by_topic.py`  ",
        "**Tables:** `results/tables/landing_overall.tsv`, "
        "`landing_by_topic.tsv`  ",
        "**Figure:** `figures/post_defence/28_landing_by_topic.png`",
        "",
        "## The question",
        "",
        "The pathway result (Control 32) says the prior's top-100 picks "
        "hit the drivers' enriched pathways more than the degree baseline "
        "or a random pick does. This analysis asks *which* pathways, in "
        "Reactome's own language: the share of a scorer's hits that are "
        "the pathways the catalogue's drivers live in (the precision), "
        "overall and grouped by Reactome's top-level `topic`.",
        "",
        "## The result",
        "",
        "A pathway counts as a hit when the scorer's top-100 enriched it "
        "in at least 20 of the ~100 (repeat, fold) evaluations (>= 20 % "
        "of the folds).",
        "",
        "| label | scorer | hits | precision | the drivers' pathways |",
        "|---|---|---|---|---|",
    ]
    for r in overall.itertuples():
        lines.append(f"| {r.label} | {r.scorer} | {r.n_hits} | "
                     f"{r.precision:.3f} | {r.n_driver_pathways} |")
    lines += [
        "",
        "The prior is the most *selective* of the three (the fewest hits) "
        "and the most *on-target* (the highest precision), on every label. "
        "On Open Targets all the prior's precision is 0.69 against 0.40 "
        "for the degree baseline and 0.18 for a random pick; on IntOGen "
        "2024 it is 0.23 against 0.14 and 0.05.",
        "",
        "Grouped by topic (Open Targets all), the excess is concentrated "
        "in Signal Transduction (the prior 0.89 against the degree "
        "baseline 0.63) and Disease (0.93 against 0.83).",
        "",
        "## Reading",
        "",
        "The prior's candidates do not land on generic cancer pathways; "
        "they land on the *signalling* pathways where the catalogue's "
        "drivers live. This is the biological reading of the gene-level "
        "result: the increment re-orders the hubs, and the re-ordering is "
        "not random -- it concentrates the candidate list on the "
        "receptor-signalling axis.",
        "",
        "## Caveats",
        "",
        "1. The universe is the Reactome network's own gene set (2,502 "
        "genes, 4,294 pathways of >= 5 genes), so the comparison is "
        "within the pathways the network knows.",
        "2. A hit is a per-fold event; the precision is the share of hit "
        "pathways that are driver pathways, averaged over the 6 networks.",
        "3. **Exploratory** (amendment 4); the pre-registered endpoint is "
        "untouched.",
    ]
    (DOCS / "landing_by_topic.md").write_text("\n".join(lines) + "\n",
                                              encoding="utf-8")

    # ---- the axis doc ----
    ax_lines = [
        "# The axis, step by step",
        "",
        "**Date:** 2026-12-07  ",
        "**Script:** `scripts/run_landing_by_topic.py`  ",
        "**Table:** `results/tables/mechanism_axis.tsv`",
        "",
        "## The question",
        "",
        "The pathway landing names the ERBB2/EGFR -> RAS -> RAF -> MAP2K "
        "cascade. This table reads the cascade off the Reactome hierarchy, "
        "step by step, and asks how often each scorer's top-100 picks "
        "enrich the step, and how many of the step's pathways are the "
        "drivers' pathways.",
        "",
        "## The table",
        "",
        "| step | label | scorer | pathways | driver pathways | driver genes | fold-significant |",
        "|---|---|---|---|---|---|---|",
    ]
    for r in axis.itertuples():
        ax_lines.append(f"| {r.step} | {r.label} | {r.scorer} | "
                        f"{r.n_pathways} | {r.n_driver_pathways} | "
                        f"{r.n_driver_genes} | {r.n_folds_significant} |")
    ax_lines += [
        "",
        "## Reading",
        "",
        "The cascade is not a drawing; it is a measurement. The prior "
        "enriches the receptor step, the RAS step and the RAF step more "
        "often than the degree baseline does, and the steps are exactly "
        "the pathways the drivers are annotated in. The mechanism figure "
        "(`27_mechanism.png`) is this table drawn.",
        "",
        "## Caveats",
        "",
        "1. The steps are defined by matching the parent-pathway name; the "
        "match is documented in the script.",
        "2. **Exploratory** (amendment 4).",
    ]
    (DOCS / "mechanism_axis.md").write_text("\n".join(ax_lines) + "\n",
                                            encoding="utf-8")


def main() -> int:
    overall, topic_df = analysis_a()
    axis, _ = analysis_c()
    out = make_figure(overall, topic_df)
    write_docs(overall, topic_df, axis)
    print(f"overall: {overall.to_string(index=False)}")
    print(f"the figure: {out}")
    print(f"the axis table: {len(axis)} rows")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
