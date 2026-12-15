# v4 revision notes (15 December 2026)

This file records the analyses added or corrected for the v4 manuscript. All
outputs are new files; the released v3 tables are not overwritten.

## Corrected analyses

| Analysis | Script | Output |
|---|---|---|
| Rewiring null with matched full-fold statistic T, add-one empirical p, effect-size z, BH q | `scripts/run_v4_rewiring_empirical.py` | `results/tables/v4_rewiring_empirical.tsv` |
| Nested supervised gain (outer 5-fold, inner 5-fold OOF RWR features, outer-test evaluation, C = 1.0) | `scripts/run_v4_supervised_gain.py` | `v4_supervised_gain_folds.tsv`, `v4_supervised_gain_arms.tsv`, `v4_supervised_gain_summary.tsv` |
| Same-budget top-K candidate comparison (K = 50/100/500) and RWR-only candidate table | `scripts/run_v4_candidate_gain.py` | `v4_candidate_gain_repeat.tsv`, `v4_candidate_gain_arms.tsv`, `v4_candidate_unique_genes.tsv` |
| Pathway analysis with corrected random-pool mapping, BH q < 0.05 per draw, 20% draw-frequency hit rule; primary and unique-set collections | `scripts/run_v4_pathway.py` | `v4_pathway_driver_enrichment.tsv`, `v4_pathway_counts.tsv`, `v4_pathway_landing_*.tsv` |
| Matched node deletion (target k matched per fold; protected vertices retained, zero-score if isolated; all folds kept) | `scripts/run_v4_node_perturbation.py` | `v4_node_perturbation_folds.tsv`, `v4_node_perturbation_summary.tsv` |
| Secondary endpoints (AUPRC, precision@50/100/500) from score dumps | `scripts/run_v4_secondary.py` | `v4_secondary_endpoints.tsv` |
| H2 provenance test with the pre-registered class assignment | `scripts/run_v4_h2_provenance.py` | `v4_h2_provenance_summary.tsv`, `v4_h2_provenance_observations.tsv` |
| v4 figures | `scripts/make_v4_figures.py` | `figures/v4/fig1_main_endpoints.png`, `fig2_nulls_and_perturbation.png`, `fig3_pathway_landing.png` |

## Key numerical changes

- Rewiring: 22/24 empirical p < 0.05 and BH q < 0.05; 19/24 effect z > 5
  (previously 23/24 with z > 5 and a null-SE denominator).
- Nested supervised gain: 18/24 arms positive and 95% CI > 0, median +0.0077
  (previously in-sample +0.0097, 23/24).
- Same-budget candidates at K = 100: 20/24 arms recover more label positives
  (median +7.2 per fold); RWR-only candidates have median degree percentile
  0.815 and 15.6% in the bottom half.
- Pathway landing: under the common rule the RWR prior makes fewer hit
  pathways than degree (58.2 vs 84.2 per network for Open Targets all) but a
  higher share are catalogue driver pathways (pooled precision 0.825 vs
  0.384); random picks produce no hits. Hits occur in 3/6 networks for Open
  Targets and 1/6 for IntOGen 2024.
- H2 with the pre-registered grouping: F = 0.545, permutation p = 0.594
  (11 networks); F = 0.020, p = 0.984 (6 networks). Previously F = 4.129,
  p = 0.087 under the mis-assigned classes.
- Node perturbation: target k matched; margin changes within [-0.021, +0.016]
  for hub 5%/10% and [-0.003, 0.000] for random 5%; all folds retained.

## Analysis roles

The same-budget candidate analysis, nested supervised gain, corrected pathway
rules, matched node perturbation and the H2 adjusted test are exploratory in
v4. The rewiring test is a corrected re-analysis of a pre-registered control.
The primary H1 endpoint remains the pre-registered comparison, with the
5 x 40 design and repeat-level interval recorded as amendments.

## Reproducibility caveat

`scripts/verify_claims.py` and the v3 verification counts refer to the v3
tables, not to the v4 tables added here. The v4 manuscript does not cite the
old verification counts. Each v4 number in the manuscript is traceable to the
tables listed above through the scripts named above.
