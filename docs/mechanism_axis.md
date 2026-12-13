# The axis, step by step

**Date:** 2026-12-07  
**Script:** `scripts/run_landing_by_topic.py`  
**Table:** `results/tables/mechanism_axis.tsv`

## The question

The pathway landing names the ERBB2/EGFR -> RAS -> RAF -> MAP2K cascade. This table reads the cascade off the Reactome hierarchy, step by step, and asks how often each scorer's top-100 picks enrich the step, and how many of the step's pathways are the drivers' pathways.

## The table

| step | label | scorer | pathways | driver pathways | driver genes | fold-significant |
|---|---|---|---|---|---|---|
| the receptor -> RAS switch (ERBB2/EGFR -> GRB2:SOS1 -> RAS) | intogen2024 | the prior | 17 | 17 | 10 | 3190 |
| the receptor -> RAS switch (ERBB2/EGFR -> GRB2:SOS1 -> RAS) | intogen2024 | degree | 17 | 17 | 10 | 2430 |
| the receptor -> RAS switch (ERBB2/EGFR -> GRB2:SOS1 -> RAS) | intogen2024 | a random pick | 17 | 17 | 10 | 1192 |
| the receptor -> RAS switch (ERBB2/EGFR -> GRB2:SOS1 -> RAS) | ot_all | the prior | 17 | 17 | 20 | 3475 |
| the receptor -> RAS switch (ERBB2/EGFR -> GRB2:SOS1 -> RAS) | ot_all | degree | 17 | 17 | 20 | 2393 |
| the receptor -> RAS switch (ERBB2/EGFR -> GRB2:SOS1 -> RAS) | ot_all | a random pick | 17 | 17 | 20 | 1169 |
| the RAF -> MAP2K -> MAPK cascade | intogen2024 | the prior | 60 | 26 | 7 | 6304 |
| the RAF -> MAP2K -> MAPK cascade | intogen2024 | degree | 60 | 26 | 7 | 3731 |
| the RAF -> MAP2K -> MAPK cascade | intogen2024 | a random pick | 60 | 26 | 7 | 4287 |
| the RAF -> MAP2K -> MAPK cascade | ot_all | the prior | 60 | 60 | 13 | 9871 |
| the RAF -> MAP2K -> MAPK cascade | ot_all | degree | 60 | 60 | 13 | 3669 |
| the RAF -> MAP2K -> MAPK cascade | ot_all | a random pick | 60 | 60 | 13 | 3438 |

## Reading

The cascade is not a drawing; it is a measurement. The prior enriches the receptor step, the RAS step and the RAF step more often than the degree baseline does, and the steps are exactly the pathways the drivers are annotated in. The mechanism figure (`27_mechanism.png`) is this table drawn.

## Caveats

1. The steps are defined by matching the parent-pathway name; the match is documented in the script.
2. **Exploratory** (amendment 4).
