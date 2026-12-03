# Control 37 / route B -- NetMix2 without a commercial solver

**Date:** 2026-12-03  
**Script:** `scripts/run_netmix2_milp.py`  
**Command:** `--max-nodes 700 --num-edges 175000 --time-limit 600`  
**Family:** exploratory (amendment 4). The 24-arm pre-registered endpoint, the released tables and `release/*.zip` are untouched.

## What this is

NetMix2's subnetwork step is a MIQCP (the edge-density constraint multiplies two binary variables) and the size-limited Gurobi licence refuses it.  Here the same program is written as a MILP (McCormick envelopes for the binary products) and solved with HiGHS through `scipy.optimize.milp`, which needs no licence.  The rest of the pipeline is the published one: the mutation heat -> the Poisson p-values of the mutation count against the background rate, the local FDR (the upstream's own implementation), the PPR kernel, the similarity threshold, the same alpha and rho.

**What it is not:** it is not the original Gurobi run, and the McCormick relaxation of a bilinear term is an approximation.  Every number below must be read as "the NetMix2 objective solved without a commercial solver", not as "NetMix2 as published".

## The solves

| network | the nodes used | the non-null genes | G_delta edges | the vertices selected | the solver | the seconds |
|---|---|---|---|---|---|---|
| funmap | 9,454 | 1,944 (the local FDR) | 175,000 | 1,944 | 0 (Optimization terminated successfully. (HiGHS Status 7: Optimal)) | 3 |
| intact | 16,287 | 3,486 (the local FDR) | 175,000 | 2,008 | 0 (Optimization terminated successfully. (HiGHS Status 7: Optimal)) | 2 |
| reactome | 3,760 | 956 (the local FDR) | 175,000 | 956 | 0 (Optimization terminated successfully. (HiGHS Status 7: Optimal)) | 2 |
| rna_coexp | 8,249 | 2,213 (the local FDR) | 175,000 | 2,213 | 0 (Optimization terminated successfully. (HiGHS Status 7: Optimal)) | 2 |
| string_full700 | 14,652 | 3,145 (the local FDR) | 175,000 | 2,226 | 0 (Optimization terminated successfully. (HiGHS Status 7: Optimal)) | 2 |
| string_phys700 | 9,140 | 2,174 (the local FDR) | 175,000 | 2,174 | 0 (Optimization terminated successfully. (HiGHS Status 7: Optimal)) | 3 |

## The comparison

| network | label | the positives | the NetMix2-MILP AUROC | the degree AUROC | the difference |
|---|---|---|---|---|---|
| funmap | intogen2024 | 461 | 0.6784 | 0.5205 | +0.1579 |
| funmap | intogen_temporal_new | 104 | 0.6659 | 0.5359 | +0.1300 |
| funmap | ot_all | 394 | 0.6001 | 0.5764 | +0.0237 |
| funmap | ot_nolit | 374 | 0.5925 | 0.5705 | +0.0220 |
| intact | intogen2024 | 623 | 0.6332 | 0.7089 | -0.0757 |
| intact | intogen_temporal_new | 150 | 0.6048 | 0.6356 | -0.0308 |
| intact | ot_all | 589 | 0.5685 | 0.7013 | -0.1328 |
| intact | ot_nolit | 585 | 0.5649 | 0.6684 | -0.1035 |
| reactome | intogen2024 | 373 | 0.6462 | 0.6802 | -0.0340 |
| reactome | intogen_temporal_new | 63 | 0.5626 | 0.5988 | -0.0362 |
| reactome | ot_all | 371 | 0.5896 | 0.7032 | -0.1136 |
| reactome | ot_nolit | 351 | 0.5737 | 0.6815 | -0.1078 |
| rna_coexp | intogen2024 | 385 | 0.7087 | 0.5876 | +0.1211 |
| rna_coexp | intogen_temporal_new | 89 | 0.6559 | 0.5306 | +0.1253 |
| rna_coexp | ot_all | 362 | 0.5985 | 0.5456 | +0.0528 |
| rna_coexp | ot_nolit | 349 | 0.5828 | 0.5307 | +0.0521 |
| string_full700 | intogen2024 | 613 | 0.6706 | 0.7277 | -0.0571 |
| string_full700 | intogen_temporal_new | 145 | 0.6416 | 0.6265 | +0.0151 |
| string_full700 | ot_all | 594 | 0.5811 | 0.7814 | -0.2003 |
| string_full700 | ot_nolit | 587 | 0.5714 | 0.7570 | -0.1856 |
| string_phys700 | intogen2024 | 544 | 0.6797 | 0.6624 | +0.0173 |
| string_phys700 | intogen_temporal_new | 116 | 0.6411 | 0.5686 | +0.0725 |
| string_phys700 | ot_all | 538 | 0.5915 | 0.6778 | -0.0863 |
| string_phys700 | ot_nolit | 519 | 0.5836 | 0.6522 | -0.0685 |

## Caveats

1. The trimmed network (the top-degree core) is the same trimming the project's trimmed-network variant used, so the subnetwork is selected on a smaller universe; the evaluation is still over the full network's genes.
2. The McCormick relaxation is exact for the binary products only at the integer points; the solver's incumbent can be fractional at the time limit.
3. The upstream's local FDR is used from its own checkout (GPL); nothing is copied into this repository.
4. Exploratory family (amendment 4): the pre-registered endpoint is untouched.
