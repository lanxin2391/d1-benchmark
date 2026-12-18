"""Recompute the v8 manuscript's headline numbers from the v7 result tables.

Every quantity is computed from files under results/tables; no number is typed
in by hand.  Outputs:
    review/ground_truth_v8.tsv
    review/ground_truth_v8.json
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
T = ROOT / "results/tables"
OUT = ROOT / "review"
OUT.mkdir(exist_ok=True)

rows = []


def rec(key, value, source, note=""):
    rows.append({"quantity": key, "value": value, "source": source, "note": note})


# ---- primary endpoint -------------------------------------------------------
d = pd.read_csv(T / "stats_ci_all_units_v40.tsv", sep="\t")
d = d[np.isclose(d.alpha, 0.5)].copy()
rec("main.n_arms", int(len(d)), "stats_ci_all_units_v40.tsv")
rec("main.n_positive", int((d["mean"] > 0).sum()), "stats_ci_all_units_v40.tsv")
rec("main.median", float(d["mean"].median()), "stats_ci_all_units_v40.tsv")
rec("main.min", float(d["mean"].min()), "stats_ci_all_units_v40.tsv")
rec("main.max", float(d["mean"].max()), "stats_ci_all_units_v40.tsv")
rec("main.repeat_excl0", int((d.ci_repeat_pct_lo > 0).sum() + (d.ci_repeat_pct_hi < 0).sum()),
    "stats_ci_all_units_v40.tsv", "arms whose split-repeat interval excludes 0 in either direction")
rec("main.repeat_pos_excl0", int((d.ci_repeat_pct_lo > 0).sum()), "stats_ci_all_units_v40.tsv")
rec("main.repeat_neg_excl0", int((d.ci_repeat_pct_hi < 0).sum()), "stats_ci_all_units_v40.tsv")
rec("main.gene_excl0_pos", int((d.ci_gene_lo > 0).sum()), "stats_ci_all_units_v40.tsv")
rec("main.tost_equiv", int(d.tost_repeat_equivalent.sum()), "stats_ci_all_units_v40.tsv")
rs = pd.read_csv(T / "results_stats.tsv", sep="\t")
rs = rs[(rs.alpha == 0.5) & (rs.family.str.contains("primary"))]
rec("main.bh_sig_repeat", int(rs["reject_H0_at_q_0.05_repeat"].sum()), "results_stats.tsv")

# ---- secondary endpoints ----------------------------------------------------
sec = pd.read_csv(T / "v4_secondary_endpoints.tsv", sep="\t")
for ep, key in [("delta_auprc", "auprc"), ("delta_precision_at_50", "pre50"),
                ("delta_precision_at_100", "pre100"), ("delta_precision_at_500", "pre500")]:
    s = sec[sec.endpoint == ep]
    rec(f"sec.{key}.median", float(s["mean"].median()), "v4_secondary_endpoints.tsv")
    rec(f"sec.{key}.positive", int((s["mean"] > 0).sum()), "v4_secondary_endpoints.tsv")

# ---- same-budget candidates -------------------------------------------------
c = pd.read_csv(T / "v4_candidate_gain_arms.tsv", sep="\t")
c100 = c[c.k == 100]
rec("cand.k100.positive_arms", int((c100.mean_delta_pos > 0).sum()), "v4_candidate_gain_arms.tsv")
rec("cand.k100.overlap", float(c100.mean_overlap.median()), "v4_candidate_gain_arms.tsv")
rec("cand.k100.rwr_only", float(c100.mean_rwr_only.median()), "v4_candidate_gain_arms.tsv")
rec("cand.k100.delta_pos", float(c100.mean_delta_pos.median()), "v4_candidate_gain_arms.tsv")
u = pd.read_csv(T / "v4_candidate_unique_genes.tsv", sep="\t")
rec("cand.unique_rows", int(len(u)), "v4_candidate_unique_genes.tsv")
rec("cand.unique_genes", int(u.gene.nunique()), "v4_candidate_unique_genes.tsv")
rec("cand.unique_pos_rows", int(u.is_label_positive.sum()), "v4_candidate_unique_genes.tsv")
rec("cand.unique_pos_genes", int(u.loc[u.is_label_positive == 1, "gene"].nunique()),
    "v4_candidate_unique_genes.tsv")
rec("cand.degree_pct_median", float(u.degree_pct_in_network.median()), "v4_candidate_unique_genes.tsv")
rec("cand.bottom_half_pct", float(100 * (u.degree_pct_in_network < 0.5).mean()),
    "v4_candidate_unique_genes.tsv")

# ---- rewiring null ----------------------------------------------------------
r = pd.read_csv(T / "v4_rewiring_empirical.tsv", sep="\t")
rec("rew.p_sig", int((r.p_emp < 0.05).sum()), "v4_rewiring_empirical.tsv")
rec("rew.q_sig", int((r.q < 0.05).sum()), "v4_rewiring_empirical.tsv")
rec("rew.z_gt5", int((r.effect_z > 5).sum()), "v4_rewiring_empirical.tsv")
floor = r.p_emp <= 0.0102
rec("rew.floor_arms", int(floor.sum()), "v4_rewiring_empirical.tsv",
    "p at 0.0099 (B=100) or 0.0101 (B=98)")
rec("rew.floor_b100", int((r.p_emp < 0.01).sum()), "v4_rewiring_empirical.tsv")
rec("rew.floor_b98", int(((r.p_emp > 0.01) & (r.p_emp < 0.011)).sum()), "v4_rewiring_empirical.tsv")
rec("rew.p_0396", int(np.isclose(r.p_emp, 0.039604, atol=1e-5).sum()), "v4_rewiring_empirical.tsv")
rec("rew.z_median", float(r.effect_z.median()), "v4_rewiring_empirical.tsv")
rec("rew.z_max", float(r.effect_z.max()), "v4_rewiring_empirical.tsv")
rec("rew.null_mean_min", float(r.null_mean.min()), "v4_rewiring_empirical.tsv")
rec("rew.null_mean_max", float(r.null_mean.max()), "v4_rewiring_empirical.tsv")
rec("rew.null_sd_min", float(r.null_sd.min()), "v4_rewiring_empirical.tsv")
rec("rew.null_sd_max", float(r.null_sd.max()), "v4_rewiring_empirical.tsv")

# ---- nested supervised gain -------------------------------------------------
s = pd.read_csv(T / "v4_supervised_gain_arms.tsv", sep="\t")
rec("sup.positive", int((s.mean_delta_auc > 0).sum()), "v4_supervised_gain_arms.tsv")
rec("sup.ci_pos", int((s.ci95_low > 0).sum()), "v4_supervised_gain_arms.tsv")
rec("sup.median", float(s.mean_delta_auc.median()), "v4_supervised_gain_arms.tsv")
rec("sup.min", float(s.mean_delta_auc.min()), "v4_supervised_gain_arms.tsv")
rec("sup.max", float(s.mean_delta_auc.max()), "v4_supervised_gain_arms.tsv")
st = s[s.label == "intogen_temporal_new"]
rec("sup.temporal_positive", int((st.mean_delta_auc > 0).sum()), "v4_supervised_gain_arms.tsv")

# ---- node perturbation ------------------------------------------------------
n = pd.read_csv(T / "v4_node_perturbation_summary.tsv", sep="\t")
for p in ["hub 5%", "hub 10%", "random 5%"]:
    v = n[n.perturbation == p].margin_vs_unperturbed
    rec(f"node.{p}.min", float(v.min()), "v4_node_perturbation_summary.tsv")
    rec(f"node.{p}.max", float(v.max()), "v4_node_perturbation_summary.tsv")
rec("node.folds_per_arm", int(n[n.perturbation == "hub 5%"].n_folds.iloc[0]),
    "v4_node_perturbation_summary.tsv")

# ---- pathway landing --------------------------------------------------------
p = pd.read_csv(T / "v4_pathway_landing_overall.tsv", sep="\t")
p = p[p.collection == "primary"].copy()


def prow(label, scorer):
    return p[(p.label == label) & (p.scorer == scorer)].iloc[0]


for label, tag in [("ot_all", "otall"), ("ot_nolit", "otnolit"), ("intogen2024", "intogen")]:
    for scorer, stag in [("the prior", "prior"), ("degree", "degree")]:
        x = prow(label, scorer)
        rec(f"path.{tag}.{stag}.hits", int(x.total_hits), "v4_pathway_landing_overall.tsv")
        rec(f"path.{tag}.{stag}.driver_hits", int(x.total_driver_hits), "v4_pathway_landing_overall.tsv")
        rec(f"path.{tag}.{stag}.precision", float(x.pooled_precision),
            "v4_pathway_landing_overall.tsv")
        rec(f"path.{tag}.{stag}.networks_with_hits", int(x.n_networks_with_hits),
            "v4_pathway_landing_overall.tsv")
for label in ["intogen2024", "ot_all", "ot_nolit", "intogen_temporal_new"]:
    rec(f"path.{label}.random.hits", int(prow(label, "a random pick").total_hits),
        "v4_pathway_landing_overall.tsv")
rec("path.otall.prior.hits_per_network", float(prow("ot_all", "the prior").total_hits / 6),
    "v4_pathway_landing_overall.tsv")
rec("path.otall.degree.hits_per_network", float(prow("ot_all", "degree").total_hits / 6),
    "v4_pathway_landing_overall.tsv")
rec("path.otnolit.prior.hits_per_network", float(prow("ot_nolit", "the prior").total_hits / 6),
    "v4_pathway_landing_overall.tsv")
rec("path.otnolit.degree.hits_per_network", float(prow("ot_nolit", "degree").total_hits / 6),
    "v4_pathway_landing_overall.tsv")
rec("path.intogen.prior.hits_per_network", float(prow("intogen2024", "the prior").total_hits / 6),
    "v4_pathway_landing_overall.tsv")
rec("path.intogen.degree.hits_per_network", float(prow("intogen2024", "degree").total_hits / 6),
    "v4_pathway_landing_overall.tsv")

# ---- H2 provenance ----------------------------------------------------------
h = pd.read_csv(T / "v4_h2_provenance_summary.tsv", sep="\t")
for panel, tag in [("extended_11", "ext11"), ("released_6", "rel6")]:
    x = h[(h.assignment == "pre-registered") & (h.panel == panel)].iloc[0]
    rec(f"h2.{tag}.F", float(x.F_class), "v4_h2_provenance_summary.tsv")
    rec(f"h2.{tag}.p", float(x.p_permutation), "v4_h2_provenance_summary.tsv")
xs = h[(h.assignment == "STRING-full-as-protein") & (h.panel == "extended_11")].iloc[0]
rec("h2.sens.F", float(xs.F_class), "v4_h2_provenance_summary.tsv")
rec("h2.sens.p", float(xs.p_permutation), "v4_h2_provenance_summary.tsv")


# ---- classical baseline family (Control 19) ---------------------------------
b = pd.read_csv(T / "baseline_family_arms.tsv", sep="\t")
prim = ["intogen2024", "ot_all", "ot_nolit", "intogen_temporal_new"]
b = b[b.label.isin(prim)].copy()
for col, key in [("margin_rwr05_vs_degree", "rwr_degree"),
                 ("margin_rwr15_vs_degree", "rwr15_degree"),
                 ("margin_closeness_vs_degree", "closeness_degree"),
                 ("margin_rwr05_vs_eigen", "rwr_eigen"),
                 ("margin_pagerank_vs_degree", "pagerank_degree"),
                 ("margin_rwr05_vs_closeness", "rwr_closeness"),
                 ("margin_rwr05_vs_best_baseline", "rwr_best")]:
    v = b[col]
    rec(f"baseline.{key}.positive", int((v > 0).sum()), "baseline_family_arms.tsv")
    rec(f"baseline.{key}.median", float(v.median()), "baseline_family_arms.tsv")
    rec(f"baseline.{key}.min", float(v.min()), "baseline_family_arms.tsv")
    rec(f"baseline.{key}.max", float(v.max()), "baseline_family_arms.tsv")
rec("baseline.best_closeness_count", int((b.strongest_baseline == "closeness").sum()),
    "baseline_family_arms.tsv")
rec("baseline.best_eigen_count", int((b.strongest_baseline == "eigen").sum()),
    "baseline_family_arms.tsv")
rec("baseline.rel_shrink_pct",
    float(100 * (1 - b.margin_rwr05_vs_best_baseline.median() / b.margin_rwr05_vs_degree.median())),
    "baseline_family_arms.tsv")

# ---- temporal / shared-universe controls -----------------------------------
d12 = pd.read_csv(T / "d12_table.tsv", sep="\t")
d11 = pd.read_csv(T / "d11_table.tsv", sep="\t")
d09 = pd.read_csv(T / "d09_table.tsv", sep="\t")
rec("d12.shared_genes", int(d12.shared_genes.iloc[0]), "d12_table.tsv")
rec("d12.n_test", int(d12.n_test.iloc[0]), "d12_table.tsv")
rec("d12.positive_arms", int((d12.delta_auroc > 0).sum()), "d12_table.tsv")
rec("d12.reactome_temporal", float(d12[(d12.network == "reactome") & d12.label.str.startswith("intogen_temporal_new")].delta_auroc.iloc[0]),
    "d12_table.tsv")
rec("d12.intact_temporal", float(d12[(d12.network == "intact") & d12.label.str.startswith("intogen_temporal_new")].delta_auroc.iloc[0]),
    "d12_table.tsv")
rec("d11.positive_arms", int((d11.delta_auroc > 0).sum()), "d11_table.tsv")
rec("d11.reactome_intogen", float(d11[(d11.network == "reactome") & (d11.label_base == "intogen2024")].delta_auroc.iloc[0]),
    "d11_table.tsv")
rec("d11.reactome_temporal", float(d11[(d11.network == "reactome") & (d11.label_base == "intogen_temporal_new")].delta_auroc.iloc[0]),
    "d11_table.tsv")
rec("d09.positive_networks_temporal", int((d09[d09.alpha == 0.5].delta_auroc_mean > 0).sum()),
    "d09_table.tsv")
rec("d09.reactome_temporal", float(d09[(d09.network == "reactome") & (d09.alpha == 0.5)].delta_auroc_mean.iloc[0]),
    "d09_table.tsv")
rec("d09.reactome_sd", float(d09[(d09.network == "reactome") & (d09.alpha == 0.5)].delta_auroc_sd.iloc[0]),
    "d09_table.tsv")
rec("d09.min_positive", float(d09[(d09.alpha == 0.5) & (d09.delta_auroc_mean > 0)].delta_auroc_mean.min()),
    "d09_table.tsv")
rec("d09.max_positive", float(d09[(d09.alpha == 0.5) & (d09.delta_auroc_mean > 0)].delta_auroc_mean.max()),
    "d09_table.tsv")
rec("d09.n_eff", int(d09[(d09.alpha == 0.5)].n_eff_seed_sets.min()), "d09_table.tsv")

# ---- rewiring mixing and seed null -----------------------------------------
mx = pd.read_csv(T / "rewiring_mixing_check.tsv", sep="\t")
mx10 = pd.read_csv(T / "rewiring_mixing_check_10x.tsv", sep="\t")
rec("mix.shared_min", float(mx.frac_shared_edges.min()), "rewiring_mixing_check.tsv")
rec("mix.shared_max", float(mx.frac_shared_edges.max()), "rewiring_mixing_check.tsv")
rec("mix.nodes_no_neigh_min", float(mx.frac_nodes_no_shared_neighbour.min()),
    "rewiring_mixing_check.tsv")
rec("mix.nodes_no_neigh_max", float(mx.frac_nodes_no_shared_neighbour.max()),
    "rewiring_mixing_check.tsv")
rec("mix10.shared_min", float(mx10.frac_shared_edges.min()), "rewiring_mixing_check_10x.tsv")
rec("mix10.shared_max", float(mx10.frac_shared_edges.max()), "rewiring_mixing_check_10x.tsv")
rec("mix10.nodes_no_neigh_min", float(mx10.frac_nodes_no_shared_neighbour.min()),
    "rewiring_mixing_check_10x.tsv")
rec("mix10.nodes_no_neigh_max", float(mx10.frac_nodes_no_shared_neighbour.max()),
    "rewiring_mixing_check_10x.tsv")
a5 = pd.read_csv(T / "a5_p_values.tsv", sep="\t")
rec("seed.z_min", float(a5.z_score.min()), "a5_p_values.tsv")
rec("seed.z_max", float(a5.z_score.max()), "a5_p_values.tsv")
rec("seed.z_gt5", int((a5.z_score > 5).sum()), "a5_p_values.tsv")
rec("seed.p_sig", int((a5.p_one_sided_observed_gt_null < 0.05).sum()), "a5_p_values.tsv")
a5n = pd.read_csv(T / "a5_null_distribution.tsv", sep="\t")
rec("seed.null_mean_min", float(a5n.null_mean.min()), "a5_null_distribution.tsv")
rec("seed.null_mean_max", float(a5n.null_mean.max()), "a5_null_distribution.tsv")
rec("seed.n_resamples", int(a5n.n_resamples.iloc[0]), "a5_null_distribution.tsv")

# ---- endpoint identity and input alpha check -------------------------------
for k in (50, 100, 500):
    sp = sec[sec.endpoint == f"delta_precision_at_{k}"][["network", "label", "mean"]]
    cp = c[c.k == k][["network", "label", "mean_delta_pos"]]
    mm = sp.merge(cp, on=["network", "label"])
    diff = (k * mm["mean"] - mm["mean_delta_pos"]).abs()
    rec(f"identity.k{k}.max_abs_diff", float(diff.max()), "v4_secondary_endpoints.tsv;v4_candidate_gain_arms.tsv")
    rec(f"identity.k{k}.sign_disagree", int((np.sign(mm["mean"]) != np.sign(mm["mean_delta_pos"])).sum()),
        "v4_secondary_endpoints.tsv;v4_candidate_gain_arms.tsv")
sm = pd.read_csv(T / "stats_per_gene_scores_manifest.tsv", sep="\t")
rec("scores.n_files", int(len(sm)), "stats_per_gene_scores_manifest.tsv")
rec("scores.unique_alphas", ",".join(sorted(sm.alphas.astype(str).unique())),
    "stats_per_gene_scores_manifest.tsv")
rec("scores.single_alpha_all", bool((sm.alphas.astype(str) == "0.5").all()),
    "stats_per_gene_scores_manifest.tsv")

# ---- node detail (new in v7) ------------------------------------------------
nf = pd.read_csv(T / "v4_node_perturbation_folds.tsv", sep="\t")
for p, tag in [("hub 5%", "hub5"), ("hub 10%", "hub10"), ("random 5%", "rand5")]:
    x = nf[nf.perturbation == p]
    rec(f"node.{tag}.target_k", float(x.target_k.mean()), "v4_node_perturbation_folds.tsv")
    rec(f"node.{tag}.nodes", float(x.n_nodes_removed.mean()), "v4_node_perturbation_folds.tsv")
    rec(f"node.{tag}.edges", float(x.n_edges_removed.mean()), "v4_node_perturbation_folds.tsv")
    rec(f"node.{tag}.iso_test", float(x.n_isolated_test.mean()), "v4_node_perturbation_folds.tsv")
    rec(f"node.{tag}.iso_seed", float(x.n_isolated_seeds.mean()), "v4_node_perturbation_folds.tsv")

# ---- mixing complements (new in v7) ----------------------------------------
for tag, fpath in [("2x", "rewiring_mixing_check.tsv"), ("5x", "rewiring_mixing_check_5x.tsv"),
                   ("10x", "rewiring_mixing_check_10x.tsv")]:
    m = pd.read_csv(T / fpath, sep="\t")
    rec(f"mix{tag}.with_shared_min", float(m.frac_nodes_with_shared_neighbour.min()), fpath)
    rec(f"mix{tag}.with_shared_max", float(m.frac_nodes_with_shared_neighbour.max()), fpath)
    rec(f"mix{tag}.shared_min", float(m.frac_shared_edges.min()), fpath)
    rec(f"mix{tag}.shared_max", float(m.frac_shared_edges.max()), fpath)
    rec(f"mix{tag}.complement_max_abs_err",
        float((m.frac_nodes_with_shared_neighbour + m.frac_nodes_no_shared_neighbour - 1).abs().max()), fpath)

# ---- network-level pathway (new in v7) ------------------------------------
ln = pd.read_csv(T / "v4_pathway_landing_network.tsv", sep="\t")
ln = ln[(ln.collection == "primary") & (ln.threshold == "q")]
for net, label, scorer, tag in [("reactome", "ot_all", "the prior", "react_otall_prior"),
                                ("reactome", "ot_all", "degree", "react_otall_degree"),
                                ("reactome", "ot_nolit", "the prior", "react_otnolit_prior"),
                                ("reactome", "ot_nolit", "degree", "react_otnolit_degree"),
                                ("reactome", "intogen2024", "the prior", "react_intogen_prior"),
                                ("reactome", "intogen2024", "degree", "react_intogen_degree")]:
    r = ln[(ln.network == net) & (ln.label == label) & (ln.scorer == scorer)].iloc[0]
    rec(f"pathnet.{tag}.hits", int(r.n_hit), "v4_pathway_landing_network.tsv")
    rec(f"pathnet.{tag}.driver", int(r.n_driver_hit), "v4_pathway_landing_network.tsv")
    rec(f"pathnet.{tag}.precision", float(r.precision), "v4_pathway_landing_network.tsv")

# ---- v8: full-precision primary tests and pathway background sensitivity --------
pv = pd.read_csv(T / "v8_primary_pvalues_full.tsv", sep="\t")
rec("pval.bh_pos", int(pv.reject_positive_BH.sum()), "v8_primary_pvalues_full.tsv")
rec("pval.by_pos", int(pv.reject_positive_BY.sum()), "v8_primary_pvalues_full.tsv")
rec("pval.tost_equiv", int(pv.tost_equivalent.sum()), "v8_primary_pvalues_full.tsv")
pos = pv[pv["mean"] > 0].sort_values("p_one_sided")
rec("pval.weakest_arm", f"{pos.iloc[-1].network} x {pos.iloc[-1].label}", "v8_primary_pvalues_full.tsv")
rec("pval.weakest_p", float(pos.iloc[-1].p_one_sided), "v8_primary_pvalues_full.tsv")
rec("pval.weakest_qby", float(pos.iloc[-1].q_BY), "v8_primary_pvalues_full.tsv")
b = pd.read_csv(T / "v8_pathway_background_network.tsv", sep="\t")
b = b[b.n_hit > 0]
for bg, tag in [("global_reactome", "global"), ("eligible_pool", "elig")]:
    for net, lab, sc, key in [
        ("reactome", "ot_all", "the prior", "react_otall_prior"),
        ("reactome", "ot_all", "degree", "react_otall_degree"),
        ("reactome", "ot_nolit", "the prior", "react_otnolit_prior"),
        ("reactome", "ot_nolit", "degree", "react_otnolit_degree"),
        ("reactome", "intogen2024", "the prior", "react_intogen_prior"),
        ("reactome", "intogen2024", "degree", "react_intogen_degree")]:
        r = b[(b.background == bg) & (b.network == net) & (b.label == lab) & (b.scorer == sc)].iloc[0]
        rec(f"pathbg.{tag}.{key}.hits", int(r.n_hit), "v8_pathway_background_network.tsv")
        rec(f"pathbg.{tag}.{key}.driver", int(r.n_driver_hit), "v8_pathway_background_network.tsv")
        rec(f"pathbg.{tag}.{key}.share", float(r.precision), "v8_pathway_background_network.tsv")
bo = pd.read_csv(T / "v8_pathway_background_overall.tsv", sep="\t")
for bg, tag in [("global_reactome", "global"), ("eligible_pool", "elig")]:
    for lab, sc, key in [("ot_all", "the prior", "otall_prior"), ("ot_all", "degree", "otall_degree"),
                          ("ot_nolit", "the prior", "otnolit_prior"), ("ot_nolit", "degree", "otnolit_degree"),
                          ("intogen2024", "the prior", "intogen_prior"), ("intogen2024", "degree", "intogen_degree")]:
        r = bo[(bo.background == bg) & (bo.label == lab) & (bo.scorer == sc)].iloc[0]
        rec(f"pathbg.{tag}.pooled.{key}", float(r.pooled_precision), "v8_pathway_background_overall.tsv")
dg = pd.read_csv(T / "v8_pathway_background_diag.tsv", sep="\t")
rec("pathbg.folds_total", int(dg.n_folds_total.sum()), "v8_pathway_background_diag.tsv")
rec("pathbg.folds_skipped", int(dg.n_folds_skipped.sum()), "v8_pathway_background_diag.tsv")
rec("pathbg.M_min", int(dg.M_min.min()), "v8_pathway_background_diag.tsv")
rec("pathbg.M_max", int(dg.M_max.max()), "v8_pathway_background_diag.tsv")

df = pd.DataFrame(rows)
df.to_csv(OUT / "ground_truth_v8.tsv", sep="\t", index=False)
(OUT / "ground_truth_v8.json").write_text(json.dumps(dict(zip(df.quantity, df.value)), indent=2),
                                          encoding="utf-8")
print(f"wrote {len(df)} quantities to review/ground_truth_v8.tsv")
