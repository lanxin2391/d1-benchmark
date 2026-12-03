# Item 18 / path A -- ClinGen as a fifth, independently curated driver catalogue

**Date:** 2026-12-02  
**Script:** `scripts/run_item18_clingen.py`  
**Status:** EXPLORATORY (amendment 4). The 24-arm pre-registered endpoint, all released `results/tables/` files and `release/*.zip` are untouched.

## The question (H4)

Are the four canonical catalogues four independent pieces of evidence, or roughly one curation dimension? The released answer is the latter: label main effect 34.78% of the between-arm spread, and a single difficulty axis explains ~97.8% of the label factor. A proper test needs a fifth catalogue curated by a DIFFERENT mechanism.

## Why ClinGen is admissible

`data/processed/labels/clingen_label.tsv` = 84 genes, ClinGen clinical gene-disease validity (manual curation), max Jaccard vs the four canonical labels = **0.138**, far below the plan's 0.5 independence threshold. It is NOT the DepMap functional answer key (Control 30) and NOT the NCG arbitration set.

## Three limitations that must be stated

1. **Only 84 genes** -- the smallest of the five labels; low power.
2. **Not the pre-registered fifth catalogue.** It is registered as `Optional (B-side, optional)` (`docs/pre_registration.md:126`); it can answer H4 but must not be called "the pre-registered independent driver catalogue".
3. **Old vs v40 pipeline.** The released clingen arms are in `results/runs/clingen/` (W3 add-on); the 30-arm v2 tables use the v40 engine. They cannot be concatenated. This script re-runs all six clingen arms with the v40 engine into `results/runs_v40_clingen/`.

## Results

- Six v40 clingen arms: median ΔAUROC (alpha=0.5) = **+0.1049**; all arms positive = True.
- Label main effect: **34.78%** (24 arms) -> **24.20%** (ClinGen 30 arms) = **-10.58 pp**.
- `rwr_auroc` label-factor share: **97.8%** (24) -> **98.2%** (ClinGen 30); F-test p 0.382 -> 0.794.

## Reading (what this does and does NOT say)

Adding a catalogue curated by a genuinely different mechanism tests whether the label factor is one difficulty axis. If the share stays high, the "one axis" reading is strengthened; if it drops materially, the fifth catalogue brings a genuinely new dimension. **This is an exploratory, underpowered (84 genes) extension: it does not close H4, does not prove four independent pieces of evidence, and does not change the pre-registered 24-arm endpoint.**

## Outputs

`results/tables/item18_clingen_arms.tsv`, `item18_label_overlap_matrix.tsv`, `item18_label_jaccard_matrix.tsv`, `item18_variance_decomp_comparison.tsv`, `item18_label_difficulty_*.tsv`; `results/runs_v40_clingen/a4_combined_clingen.tsv`.

## Red lines (A7)

- 24-arm pre-registered endpoint: NOT touched.
- Released `results/tables/*` (a4_table1_delta_auroc_v2.tsv, stats_variance_decomp*.tsv, label_difficulty_*.tsv, c2_label_*_matrix.tsv): NOT touched; all outputs are new `item18_*` names.
- `release/*.zip`: NOT touched.
- Do NOT write "four independent pieces of evidence", "H4 disproved/confirmed", or "the fifth catalogue is validated".
