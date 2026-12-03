# Item 18 -- cgc_tier1 as a fifth, independently curated driver catalogue

**Date:** 2026-12-03  
**Script:** `scripts/run_item18_clingen.py` (run with --fifth cgc_tier1)  
**Status:** EXPLORATORY (amendment 4). The 24-arm pre-registered endpoint, all released `results/tables/` files and `release/*.zip` are untouched.

## The question (H4)

Are the four canonical catalogues four independent pieces of evidence, or roughly one curation dimension? The released answer is the latter: label main effect 34.78% of the between-arm spread, and a single difficulty axis explains ~97.8% of the label factor. A proper test needs a fifth catalogue curated by a DIFFERENT mechanism.

## Why cgc_tier1 is admissible

`data/processed/labels/cgc_tier1.tsv` = 593 genes: the COSMIC/CGP Cancer Gene Census tier 1: the high-confidence cancer gene set, curated by somatic-mutation evidence rather than by reading the literature, which is a different curation mechanism from the four canonical catalogues. Max Jaccard vs the four canonical labels = **0.467** (below the plan's 0.5 independence threshold). It is NOT the DepMap functional answer key (Control 30) and NOT the NCG arbitration set.

## Three limitations that must be stated

1. **593 genes** -- a mid-sized label: more power than the ClinGen arm, less than the four canonical ones.
2. **Not the pre-registered fifth catalogue.** It is registered as `Optional (B-side, optional)` (`docs/pre_registration.md:126`); it can answer H4 but must not be called "the pre-registered independent driver catalogue".
3. **A new catalogue, so there is no old arm to concatenate.** The six arms were run from scratch with the v40 engine (the same engine as the released 24 arms) into `results/runs_v40_cgc/`.

## Results

- Six v40 cgc arms: median ΔAUROC (alpha=0.5) = **+0.0934**; all arms positive = True.
- Label main effect: **34.78%** (24 arms) -> **31.35%** (cgc 30 arms) = **-3.43 pp**.
- `rwr_auroc` label-factor share: **97.8%** (24) -> **97.9%** (cgc 30); F-test p 0.382 -> 0.544.

## Reading (what this does and does NOT say)

Adding a catalogue curated by a genuinely different mechanism tests whether the label factor is one difficulty axis. If the share stays high, the "one axis" reading is strengthened; if it drops materially, the fifth catalogue brings a genuinely new dimension. **This is an exploratory extension (593 genes): it does not close the pre-registered H4, does not prove four independent pieces of evidence, and does not change the pre-registered 24-arm endpoint.**
With two fifth catalogues of different curation mechanisms -- ClinGen (84 genes, clinical validity) and the CGC Cancer Gene Census tier 1 (593 genes, somatic-mutation driven) -- the label-factor share stays at 97.9 % (the ClinGen arm gives 98.2 %), while the label main effect falls only slightly (34.78 % -> 31.35 %, and 24.20 % with ClinGen). The reading is therefore strengthened: a fifth catalogue curated by a different mechanism behaves like the same single difficulty axis, not like a new independent vote.

## Outputs

`results/tables/item18_cgc_arms.tsv`, `item18_label_overlap_matrix.tsv`, `item18_label_jaccard_matrix.tsv`, `item18_variance_decomp_comparison.tsv`, `item18_label_difficulty_*.tsv`; `runs_v40_cgc/a4_combined_cgc.tsv`.

## Red lines (A7)

- 24-arm pre-registered endpoint: NOT touched.
- Released `results/tables/*` (a4_table1_delta_auroc_v2.tsv, stats_variance_decomp*.tsv, label_difficulty_*.tsv, c2_label_*_matrix.tsv): NOT touched; all outputs are new `item18_*` names.
- `release/*.zip`: NOT touched.
- Do NOT write "four independent pieces of evidence", "H4 disproved/confirmed", or "the fifth catalogue is validated".
