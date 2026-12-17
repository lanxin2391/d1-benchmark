# v7 revision notes

**Release:** tag `v3.0-rc2` (annotated, unsigned), built on v6 commit `991b5a0`.
**Date:** 2026-12-17. No new biological datasets were added; the changes correct
methods reporting, endpoint generation, diagnostics, interpretation and release
traceability.

| Item | v7 change | Evidence / location |
|---|---|---|
| R1 rewiring diagnostics | Replaced the invalid full-mixing edge expectation with a configuration-model reference explicitly labelled approximate; added exact four-node matching enumeration; corrected the neighbour field to the complement; added 2×/5×/10× and 2-seed diagnostics, components and assortativity; removed the claim that residual edges make the test conservative; limited inference to the executed finite-swap scheme. | `scripts/verify_rewiring_mixing.py`, `scripts/test_rewiring_mixing.py`, `results/tables/rewiring_mixing_check*.tsv`, `review/rewiring_mixing_summary_v7.tsv`, §2.7, §3.4, §4.3 |
| R2 methods and intervals | Stated the actual nested design (four original folds reused as inner partitions; inner feature from three; outer-test feature from four); named primary/secondary intervals as split-repeat percentile bootstrap and supervised/candidate intervals as 95% t intervals; expanded Table 2 with sampling units; Figure 2 labels and caption now distinguish the interval types and centred scale. | §2.6, §2.8, §2.9, Table 2, Fig. 2 |
| R3 endpoints and alpha | Added one shared top-K function (descending score, tie by gene symbol, effective K); both secondary and candidate endpoints use it and locate α = 0.5 explicitly; recomputed both tables; identity K_eff × Δprecision = Δpositives holds exactly; regenerated score manifest with actual alpha = 0.5 and SHA-256. | `d1/engine/ranking.py`, `scripts/run_v4_secondary.py`, `scripts/run_v4_candidate_gain.py`, `scripts/refresh_scores_manifest.py`, `results/tables/v4_secondary_endpoints.tsv`, `v4_candidate_gain_*.tsv`, `stats_per_gene_scores_manifest.tsv` |
| R4 timeline | §2.13 states that the split-repeat interval choice followed seeing 23/24 → 24/24; H1 remains not confirmed; a dated status register was appended to `docs/pre_registration_amendments.md`; old interpretations are explicitly superseded. | §2.13, `docs/pre_registration_amendments.md` §A7 |
| R5 curator lag | Replaced "supported/best explanation" with a hypothesis compatible with the pattern; stated the limits of the three sensitivity controls and competing structural/label explanations. | §3.1, §3.9, §4.2, Table 9 |
| R6 pathway | Added network × label × scorer numerators/denominators and precision in Table 7; distinguished undefined 0/0 (no hits) from zero under an empty reference; added annotation to Fig. 4; rewrote interpretation of pooled versus Reactome-only comparisons. | §2.10, §3.7, Table 7, Fig. 4 |
| R7 node deletion | Restricted matched comparison to hub 5% vs random 5%; labelled hub 10% a dose sensitivity; corrected k definition; reported target k, realised nodes, undirected edges and isolated test/seed counts separately; corrected isolated-seed restart wording; removed mis-cited Fig. 2C. | §2.11, §3.6, Table 8, Fig. 3B, `scripts/run_v4_node_perturbation.py` |
| R8 release/verification | Archived manuscript v7, figures, tables, scripts, input manifest, provenance note, AI log, correction register and verification in one tagged release; verification now checks shared top-K identities, alpha metadata, mixing complements, figure hashes and DOCX hash; data provenance uncertainties stated. | `review/input_manifest_v7.tsv`, `review/ground_truth_v7.tsv`, `review/verification_report_v7.txt`, `scripts/verify_v7_claims.py` (76 PASS / 0 FAIL), `docs/v7_input_provenance.md`, `docs/ai_use_log_v7.md` |

**Number changes that matter.** Secondary precision medians moved slightly
(Δprecision@50 +0.0630, @100 +0.0721, @500 +0.0223; @500 positive arms 23/24)
because precision and positive counts now share one top-K list. K = 500 is now
consistent in sign with the positive-count endpoint. Rewiring mixing values are
3.8–11.2% shared edges and 19.5–53.6% of nodes with a shared neighbour at 2×
swaps (10×: 2.0–10.2% and 10.7–36.2%). Node deletion counts now report undirected
edges and separate isolated seeds/test vertices.


## v3.0-rc2 figure-only correction

Moved the red `z = 5` annotation in Figure 3A above the first bar and added top-axis
headroom so the label sits between the top bar and the panel title. No numbers,
tables, analysis code or manuscript claims changed. Tag `v3.0-rc2` supersedes
`v3.0-rc1` for the final Word file and figure hash; the verification report and
DOCX SHA-256 were regenerated.
