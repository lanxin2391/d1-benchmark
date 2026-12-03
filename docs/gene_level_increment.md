# Where the network's increment lives, gene by gene

**Date:** 2026-12-02  
**Script:** `scripts/build_gene_level_findings.py`  
**Tables:** `gene_level_increment.tsv`, `new_candidates.tsv`

## The question

The 12/2 discussion asked for the small set of genes the network prior finds and for them to be written into the report.  The per-gene atlas (results/tables/stability_per_gene.tsv) scores **every gene of every network** with the fold's seeds, so the prior's percentile rank and the degree baseline's percentile rank live in the same universe and can be compared gene by gene.

## The result

1. **The topology almost never finds a gene the hub baseline misses.**  In the 1659 (gene, arm) rows in which the prior puts a gene in its top 1 %, only **6** have the degree baseline ranking that gene in the bottom half of the network; the median degree percentile of the top-1 % genes is 0.012 (smaller = a bigger hub).  The network's list is a re-ordering of the hubs.
2. **The genes the prior ranks at the top are the textbook drivers.**  239 genes are in the prior's top 1 % in at least a quarter of their arms; 112 of them are catalogue drivers (TP53, EGFR, KRAS, PTEN, MYC, BRCA1, ERBB2, AKT1, SMAD4, JAK2, ...).  This is the positive control: the pipeline returns what everyone already knows.
3. **The 127 genes no catalogue lists are housekeeping hubs, not missed drivers.**  0 of them sit in the proteasome, ribosome, histone, splicing or glycolysis pathways; the rest are a handful of uncurated genes (JUN, SOX2, TRAF6, CDC42, CD44, DISC1, ...).

## Reading

**The answer to the teacher's question is a negative result.**  The network prior does not surface a special set of new driver candidates: at the gene level it promotes the same genes the hub baseline promotes, and the handful of genes it puts at the top that no catalogue lists are housekeeping hubs.  The +0.08 AUROC increment is therefore a diffuse re-ordering of the hub list, not a different set of genes -- which is consistent with the rest of the project (the contribution beyond degree and publication count is small, 0.5783 for the double-orthogonal residual) and with the pathway result (the prior's candidates do point at the drivers' pathways, but so do the hubs').

## Caveats

1. The ranks are percentile ranks inside the network, not AUROC; they are descriptive.
2. A gene in none of the four catalogues is a **candidate**, not a driver: no catalogue says it is one, and this table does not change that.
3. The 'promoted' count is a descriptive count of rows, not a test; no p-value is attached to it.
4. Exploratory family (amendment 4): the pre-registered endpoint is untouched.
