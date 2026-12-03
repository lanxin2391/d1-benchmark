# The network-perturbation experiment

**Date:** 2026-12-02  
**Script:** `scripts/run_node_perturbation.py`  
**Tables:** `node_perturbation.tsv`, `node_perturbation_summary.tsv`

## The question

Control 14 perturbs the input of the prior (it drops a fraction of the training seeds).  This one perturbs the **map**: the top 1 %, 5 % and 10 % degree nodes are deleted, and a random set of nodes of the same size as the 5 % hub set is deleted as the size-matched control.  The seeds and the test genes are never deleted, so only the network changes.

## The design

3 networks (funmap = protein, rna_coexp = RNA, reactome = curated), 2 catalogues (intogen2024, ot_all), 10 of the 40 released repeats (50 folds per arm), the locked learner (RWR, alpha = 0.5) and the released splits.  Exploratory family (amendment 4): the pre-registered endpoint is not touched.

## The result

| network | label | perturbation | nodes removed | the margin | the change vs the unperturbed map | the rank correlation | the top-100 overlap |
|---|---|---|---|---|---|---|---|
| funmap | intogen2024 | hub 1 % | 74 | +0.1045 | +0.0047 | 0.999 | 0.94 |
| funmap | intogen2024 | hub 10 % | 819 | +0.1125 | +0.0126 | 0.983 | 0.77 |
| funmap | intogen2024 | hub 5 % | 400 | +0.1117 | +0.0119 | 0.990 | 0.82 |
| funmap | intogen2024 | none | 0 | +0.0998 | +0.0000 | 1.000 | 1.00 |
| funmap | intogen2024 | random 5 % | 440 | +0.1008 | +0.0010 | 0.987 | 0.96 |
| funmap | ot_all | hub 1 % | 80 | +0.0865 | +0.0019 | 0.999 | 0.93 |
| funmap | ot_all | hub 10 % | 819 | +0.0944 | +0.0098 | 0.987 | 0.74 |
| funmap | ot_all | hub 5 % | 406 | +0.0939 | +0.0092 | 0.992 | 0.81 |
| funmap | ot_all | none | 0 | +0.0846 | +0.0000 | 1.000 | 1.00 |
| funmap | ot_all | random 5 % | 446 | +0.0894 | +0.0047 | 0.985 | 0.97 |
| reactome | intogen2024 | hub 1 % | 34 | +0.0460 | +0.0024 | 0.993 | 0.97 |
| reactome | intogen2024 | hub 10 % | 355 | +0.0468 | +0.0032 | 0.957 | 0.87 |
| reactome | intogen2024 | hub 5 % | 173 | +0.0471 | +0.0035 | 0.972 | 0.92 |
| reactome | intogen2024 | none | 0 | +0.0436 | +0.0000 | 1.000 | 1.00 |
| reactome | intogen2024 | random 5 % | 161 | +0.0422 | -0.0014 | 0.993 | 0.98 |
| reactome | ot_all | hub 1 % | 26 | +0.1124 | +0.0034 | 0.993 | 0.98 |
| reactome | ot_all | hub 10 % | 338 | +0.1012 | -0.0078 | 0.951 | 0.91 |
| reactome | ot_all | hub 5 % | 168 | +0.1102 | +0.0012 | 0.971 | 0.94 |
| reactome | ot_all | none | 0 | +0.1090 | +0.0000 | 1.000 | 1.00 |
| reactome | ot_all | random 5 % | 160 | +0.1072 | -0.0019 | 0.991 | 0.97 |
| rna_coexp | intogen2024 | hub 1 % | 65 | +0.0529 | +0.0030 | 0.997 | 0.95 |
| rna_coexp | intogen2024 | hub 10 % | 785 | +0.0661 | +0.0162 | 0.970 | 0.85 |
| rna_coexp | intogen2024 | hub 5 % | 386 | +0.0656 | +0.0158 | 0.982 | 0.86 |
| rna_coexp | intogen2024 | none | 0 | +0.0498 | +0.0000 | 1.000 | 1.00 |
| rna_coexp | intogen2024 | random 5 % | 408 | +0.0501 | +0.0003 | 0.986 | 0.98 |
| rna_coexp | ot_all | hub 1 % | 74 | +0.0766 | -0.0013 | 0.996 | 0.93 |
| rna_coexp | ot_all | hub 10 % | 821 | +0.0875 | +0.0095 | 0.968 | 0.78 |
| rna_coexp | ot_all | hub 5 % | 412 | +0.0842 | +0.0062 | 0.980 | 0.81 |
| rna_coexp | ot_all | none | 0 | +0.0780 | +0.0000 | 1.000 | 1.00 |
| rna_coexp | ot_all | random 5 % | 407 | +0.0785 | +0.0005 | 0.988 | 0.98 |

## Caveats

1. A reduced design (10 of the 40 repeats, 3 of the 6 networks, 2 of the 4 catalogues); it is a first look, not the full grid.
2. Deleting nodes changes the network size, so the degree baseline changes too; that is why the endpoint is the margin over degree recomputed on the same perturbed map.
3. A node that is a seed or a test gene of the fold is never deleted, so the input of the learner and the evaluation set are identical across the perturbations.
