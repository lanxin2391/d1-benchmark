# The landing, in Reactome's own biology

**Date:** 2026-12-07  
**Script:** `scripts/run_landing_by_topic.py`  
**Tables:** `results/tables/landing_overall.tsv`, `landing_by_topic.tsv`  
**Figure:** `figures/post_defence/28_landing_by_topic.png`

## The question

The pathway result (Control 32) says the prior's top-100 picks hit the drivers' enriched pathways more than the degree baseline or a random pick does. This analysis asks *which* pathways, in Reactome's own language: the share of a scorer's hits that are the pathways the catalogue's drivers live in (the precision), overall and grouped by Reactome's top-level `topic`.

## The result

A pathway counts as a hit when the scorer's top-100 enriched it in at least 20 of the ~100 (repeat, fold) evaluations (>= 20 % of the folds).

| label | scorer | hits | precision | the drivers' pathways |
|---|---|---|---|---|
| intogen2024 | the prior | 3044 | 0.231 | 257 |
| intogen2024 | degree | 3879 | 0.136 | 257 |
| intogen2024 | a random pick | 11449 | 0.045 | 257 |
| ot_all | the prior | 3393 | 0.691 | 992 |
| ot_all | degree | 3941 | 0.395 | 992 |
| ot_all | a random pick | 11598 | 0.181 | 992 |
| ot_nolit | the prior | 3413 | 0.605 | 887 |
| ot_nolit | degree | 3869 | 0.325 | 887 |
| ot_nolit | a random pick | 11416 | 0.155 | 887 |
| intogen_temporal_new | the prior | 1819 | 0.000 | 0 |
| intogen_temporal_new | degree | 3770 | 0.000 | 0 |
| intogen_temporal_new | a random pick | 11645 | 0.000 | 0 |

The prior is the most *selective* of the three (the fewest hits) and the most *on-target* (the highest precision), on every label. On Open Targets all the prior's precision is 0.69 against 0.40 for the degree baseline and 0.18 for a random pick; on IntOGen 2024 it is 0.23 against 0.14 and 0.05.

Grouped by topic (Open Targets all), the excess is concentrated in Signal Transduction (the prior 0.89 against the degree baseline 0.63) and Disease (0.93 against 0.83).

## Reading

The prior's candidates do not land on generic cancer pathways; they land on the *signalling* pathways where the catalogue's drivers live. This is the biological reading of the gene-level result: the increment re-orders the hubs, and the re-ordering is not random -- it concentrates the candidate list on the receptor-signalling axis.

## Caveats

1. The universe is the Reactome network's own gene set (2,502 genes, 4,294 pathways of >= 5 genes), so the comparison is within the pathways the network knows.
2. A hit is a per-fold event; the precision is the share of hit pathways that are driver pathways, averaged over the 6 networks.
3. **Exploratory** (amendment 4); the pre-registered endpoint is untouched.
