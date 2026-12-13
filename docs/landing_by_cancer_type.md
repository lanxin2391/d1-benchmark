# The landing, per cancer type (the gene-level view)

**Date:** 2026-12-07  
**Script:** `scripts/run_landing_by_cancer_type.py`  
**Table:** `results/tables/landing_by_cancer_type.tsv`  
**Figure:** `figures/post_defence/29_landing_by_cancer_type.png`

## The question

Does the prior's advantage depend on the cancer type? For each cancer type the NCG catalogue annotates (with >= 25 known drivers), where do the type's drivers sit in the prior's ranking against the degree baseline's, over the six networks?

## The result

The prior ranks the type's drivers higher than the degree baseline does in **26 of 26** cancer types.

| cancer type | drivers | the prior's median rank | the degree baseline's | the share of drivers the prior ranks higher |
|---|---|---|---|---|
| pancreatic_cancer_(all_histologies) | 25 | 0.1640 | 0.2182 | 0.88 |
| lung_adenocarcinoma | 45 | 0.1705 | 0.2286 | 0.89 |
| hepatocellular_carcinoma | 39 | 0.1705 | 0.2170 | 0.92 |
| nasopharyngeal_carcinoma | 36 | 0.1731 | 0.2398 | 0.97 |
| prostate_cancer | 45 | 0.1743 | 0.2374 | 0.98 |
| triple_negative_breast_cancer | 62 | 0.1791 | 0.2386 | 0.92 |
| anaplastic_thyroid_carcinoma | 28 | 0.1814 | 0.2210 | 0.82 |
| acute_lymphoblastic_leukemia | 40 | 0.1843 | 0.2179 | 0.85 |
| lung_cancer_(all_histologies) | 47 | 0.1883 | 0.2322 | 0.91 |
| biliary_tract_cancer | 25 | 0.1887 | 0.2365 | 0.88 |
| T-cell_leukemia/lymphoma | 31 | 0.1897 | 0.2555 | 0.81 |
| squamous_head_and_neck_cancer | 28 | 0.1906 | 0.2428 | 0.89 |
| acute_myeloid_leukemia | 30 | 0.1911 | 0.2478 | 0.83 |
| bladder_cancer | 50 | 0.1911 | 0.2343 | 0.88 |
| breast_cancer | 104 | 0.1927 | 0.2617 | 0.88 |
| ampullary_adenocarcinoma | 29 | 0.1939 | 0.2388 | 0.97 |
| chronic_lymphocytic_leukemia | 34 | 0.1985 | 0.2555 | 0.82 |
| pan-glioma | 35 | 0.1997 | 0.2713 | 0.74 |
| melanoma | 41 | 0.1997 | 0.2468 | 0.80 |
| colorectal_adenocarcinoma | 45 | 0.2007 | 0.2763 | 0.91 |
| glioblastoma | 24 | 0.2047 | 0.2799 | 0.79 |
| pancreatic_ductal_adenocarcinoma | 35 | 0.2109 | 0.2388 | 0.86 |
| endometrial_cancer | 36 | 0.2279 | 0.2495 | 0.81 |
| cholangiocarcinoma | 36 | 0.2297 | 0.2661 | 0.86 |
| diffuse_large_B-cell_lymphoma | 38 | 0.2346 | 0.2864 | 0.87 |
| chronic_myelomonocytic_leukemia | 29 | 0.2789 | 0.3765 | 0.83 |

## Why the gene level, and not the pathway level

The per-cancer-type *pathway* landing cannot be measured here: the NCG per-type driver sets are at most ~23 genes and almost all of them fall outside the Reactome pathway universe (2,502 genes), so a per-type pathway enrichment has no power. The pathway landing is therefore reported in the aggregate (`landing_by_topic.tsv`, the ERBB2/EGFR -> RAS -> RAF -> MAPK cascade), and the per-type question is answered at the gene level, which is the same question on the full network universe. A per-type pathway figure needs a per-type driver set that is large enough to enrich pathways (roughly >= 100 drivers per type), which the four catalogues do not carry.

## Caveats

1. The percentile ranks are the mean over the arms of each network, so the comparison is descriptive.
2. The NCG cancer-type annotation is itself curated and incomplete, so the strata are not exhaustive.
3. **Exploratory** (amendment 4); H1 untouched.
