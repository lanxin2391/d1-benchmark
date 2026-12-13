# The paper as a biological story: what to change, and why

**Date:** 2026-12-07
**Why:** the supervisor's 12-2 point 5 — 「这些网络最终的输出，在生物学过程或者生物学意义是什么？要回到肿瘤这个点上」—
and point 8 — 「把所有分析过程中产出的数据串成一个完整的故事」. The current manuscript is a
measurement paper with one paragraph of biology in it (§3.28). The biology is currently the
footnote; it has to be the spine.

---

## 1. What the exemplar papers do (learned from the downloaded set)

| the paper | how the story is built | the figure that carries it |
|---|---|---|
| **FunMap** (Nat Cancer 2025) | premise first (co-expression predicts co-functionality, Fig. 1) → the network's properties (Fig. 2) → **modules ↔ cancer hallmarks ↔ clinical phenotype, log-rank and hazard ratios** (Figs. 3–5) → which mutations drive which module (Fig. 6) → new functions (Fig. 7) → new drivers (Fig. 8) | every figure ends in a biological object: a module, a hallmark, a survival curve, a protein |
| **Ertén 2021** (BetweenNet) | algorithm (Fig. 1) → per-cancer-type performance (Figs. 2–4) → **GO consistency and Reactome pathway consistency against the known drivers, compared across methods** (Figs. 5–6) | the pathway-level comparison *is* the biological result |
| **Bashashati 2012** (DriverNet) | one concrete patient (EGFR amplification, the genes it drags out of the influence graph) → benchmarking → **oncogenic and metabolic pathways co-modified** (EnrichmentMap) | a patient and a pathway pair, not a table of AUROCs |
| **Hou 2014** (DawnRank) | method → benchmarking → **personalised drivers per patient** (Fig. 5) → rare vs common drivers across subtypes (Fig. 6) | a per-patient heatmap |
| **Bailey 2018** (IntOGen) | what a driver is → how to find them → power → what the drivers tell us biologically | a discovery-strategy figure, then biology |
| **Picart-Armada 2019** (a benchmark paper like ours) | biological framing first (22 diseases, drug targets) → performance → **which methods find which *novel* predictions** (Fig. 6) | the "what is actually new" figure is what makes it biological |
| **Nourbakhsh 2024** (a review) | the "silos" argument: tools live in silos → the integrated workflow | Fig. 7, current vs suggested workflow |

**The pattern, five points.**
1. **The first figure is not a method box — it is the biological object** (a cascade, a module, a
   patient, a hallmark), or at least the biological question drawn.
2. **Every method paper pays for its method with a biological payoff figure**: pathways/hallmarks/
   GO consistency, a survival curve, a per-patient map, an enrichment map.
3. **The biological claim is a comparison, not a number**: "my genes live in the same pathways as
   the drivers, more than the alternatives do" (Ertén) or "my genes sit on the ERBB2 axis" (FunMap).
4. **Negative results are stated as biology, not as failure**: "the network does not find new
   genes" is a *usable* statement about what the method is for.
5. **The title and the figure titles are conclusions in the field's language**, not in ours.

---

## 2. What we actually have — the biological result is already in the data

Three of our own results form one biological sentence, and the paper currently scatters them
across §3.8, §3.13, §3.28 and §3.30b:

1. **The gene level (ours, §3.30b):** the network prior adds **no new driver genes**. Of the 1,659
   (gene, arm) rows in which the prior puts a gene in its top 1 %, only **6** have the degree
   baseline ranking that gene in the bottom half of the network; the 127 genes no catalogue lists
   are hubs, not missed drivers.
2. **The pathway level (ours, §3.28):** the prior's top-100 picks hit **97.4** of the driver's
   enriched pathways, against **63.7** for the hub baseline and **6.7** for a random pick.
3. **The landing (ours, new computation today):** the prior's hits *are* the driver's pathways at
   a much higher rate than the hub baseline's hits:

   | the label | the share of a scorer's pathway hits that are driver pathways | the prior | the degree baseline | a random pick |
   |---|---|---|---|---|
   | Open Targets all | overall | **0.691** | 0.395 | 0.181 |
   | | Signal Transduction | **0.892** | 0.625 | 0.306 |
   | | Disease | **0.934** | 0.831 | 0.528 |
   | IntOGen 2024 | overall | **0.231** | 0.136 | 0.045 |
   | | Signal Transduction | **0.399** | 0.250 | 0.094 |

   and the prior is also the most *selective*: 3,044 (arm, pathway) hits against the degree's 3,879
   and the random pick's 11,449.
4. **The axis (ours, today):** the most-hit pathways are, in order, the receptor-signalling chain:
   *RAS guanyl-nucleotide exchange mediated by SOS1* → *RAS activation by SOS1 bound to
   phosphorylated ERBB2/EGFR* → *SOS-mediated nucleotide exchange of RAS (GRB2:SOS1)* →
   *MAP2Ks phosphorylate MAPKs* → *activated RAF:scaffold:MAP2K:MAPK complex*, with the parents
   `SHC1 events in ERBB2 signaling`, `Signaling by ERBB2 KD/TMD/JMD/ECD mutants`,
   `Signaling by RAF1 mutants`, `MAP2K and MAPK activation`.

### The story in one sentence
> **A network topology does not find new cancer genes — it re-orders the hub list, and the
> re-ordering is not random: it concentrates the candidate list on the receptor-signalling axis
> (ERBB2/EGFR → RAS → RAF → MAP2K/MAPK) where the catalogue's drivers actually live. That is why
> the increment is real but small, why it survives every perturbation, and why it fades exactly
> where the catalogue is newest (curator lag).**

### The one-sentence answer to "so what"
> **Use a network prior as a pathway-level re-ranker, not as a gene finder.** It will not give you
> a new driver; it will tell you which axis your candidate list is sitting on.

---

## 3. The three analyses to add (all local, no new downloads, no new pre-registration)

**A. The landing, in Reactome's own biology (1–2 hours).**
`results/tables/c32_pathway_name_map.tsv` carries Reactome's hierarchy and **topic** (Signal
Transduction, Disease, Immune System, …). For every (network, label, scorer) compute the topic
composition of the hits and the driver's topic composition, and report the precision table above.
*New figure:* "Where the candidates land, in Reactome's own biology" — a dot plot: the topic on
the y-axis, the share of the hits that are driver pathways on the x-axis, three markers (the prior,
the degree baseline, a random pick) and the driver's own composition as a reference bar.
*New text:* one paragraph in the Results + one row in the "what the method is for" table.

**B. Does each tumour type get its own axis? (half a day).**
`data/processed/labels/ncg.tsv` carries the **per-cancer-type driver lists** (26 types, the ones
the arbitration test already covers), `gene_level_increment.tsv` carries the prior's and the
degree baseline's per-gene percentile in every network, and `c32_pathway_gene_sets.tsv` carries the
pathway gene sets. For each cancer type: take the prior's top 1 % genes (per network), test the
hypergeometric enrichment in that cancer type's enriched pathways, and compare with the degree
baseline's top 1 % and with a random pick.
*New figure:* the Erten-style per-cancer-type panel: one small panel per cancer type, the prior's
enrichment against the degree's, with the axis the type is known for named.
**This is the figure that turns a measurement paper into a biological one**: "for breast cancer the
prior lands on the ERBB2 axis, for colorectal on WNT/APC, for lung on KRAS".
*Honest risk:* it may come out flat for some types. That is still biology (and it is exactly the
kind of result the curator-lag account predicts), so it must be reported either way.

**C. The axis, step by step (1 hour).**
Turn the mechanism figure into a table: each step of the ERBB2 → RAS → RAF → MAP2K chain, the
pathway's fold-significant rate for the prior / the degree baseline / a random pick, the catalogue
drivers inside it, and the prior's rank per gene. This is what makes the mechanism figure a
measurement rather than a drawing, and it gives the text its "step 1, step 2, step 3" narration.

*(A and C are safe and cheap. B is the one with a real biological payoff and a real risk.)*

---

## 4. The restructure: what moves where

### The title and the abstract
* Title: from *"Quantitative decomposition of the contribution of network priors to cancer-driver
  gene prioritisation"* to something like ***"What a network topology adds to cancer-driver
  prioritisation: a re-ordering of the hubs that lands on the driver's signalling axis"***.
* The abstract's first sentence becomes the biological claim; the measurement follows as the thing
  that makes the claim credible, not as the headline.

### The Introduction (now 3 paragraphs)
1. **The biology:** cancer drivers are not isolated genes — they occupy signalling axes
   (ERBB2 → RAS → MAP2K/MAPK is the archetype), which is why network-based prioritisation is
   plausible at all.
2. **The gap:** the field measures whether network methods beat baselines, never *what the network
   says about the tumour* once the hubs are removed.
3. **The question:** when a topology is used to prioritise driver candidates, does it contribute
   (a) new genes, (b) new pathways, or (c) only a re-ordering of the hubs? — and what should a
   practitioner do with the answer?

### The Results, in a new order (biology first, statistics second)
| the new order | the content | the old place |
|---|---|---|
| 3.1 | **Where the candidates land** (the new analysis A + C + the ERBB2 axis) | §3.28, §3.30b |
| 3.2 | **The increment adds no new genes** (the honest negative) + the positive control | §3.30b, §3.16 |
| 3.3 | **The increment is small but real** (the primary endpoint, the two nulls) | §3.1–§3.4 |
| 3.4 | **The increment survives every perturbation** (seeds, the map, the learner) | §3.5, §3.19, §3.30 |
| 3.5 | **The catalogues are one curation dimension** (+ the H2 test) | §3.13, §3.8, §3.18 |
| 3.6 | **The external methods** (mutation-first, GraphSAGE) | §3.22, §3.31 |
| 3.7 | **The curator lag** (the decay with the catalogue's age) | §3.32, §3.7 |
| 3.8 | **The functional layer cannot arbitrate** (the boundary) | §3.21, §3.16 |
| 3.9 | **What the method is for** (a short "practice" table: use it as X, do not use it as Y) | new |

### The new figure order (a reader meets the biology in the first three figures)
1. **Fig. 1 = the ERBB2–RAS–MAPK cascade with the prior's ranks and the catalogue's drivers**
   (the hook: the biological object, the same object FunMap's Fig. 3–5 and Ertén's Fig. 6 are).
2. **Fig. 2 = the landing in Reactome's own biology** (the new analysis A).
3. **Fig. 3 = the study design** (the current Fig. 1, retitled in biological language).
4. **Fig. 4 = the story in one figure** (the current hero, reordered so that the landing is panel B).
5. **Fig. 5 = the gene-level negative** + the positive control (the current Fig. 4).
6. **Fig. 6 = the per-cancer-type landing** (the new analysis B).
7. **Fig. 7 = the increment is not degree and not attention** (the current Fig. 3).
8. **Fig. 8 = the robustness** (the current Fig. 5).
9. **Fig. 9 = the label dimension + the H2 test** (the current Fig. 7).
10. **Fig. 10 = the external methods** (the current Fig. 10).
11. **Fig. 11 = the curator lag / the temporal decay** (the current Fig. 9).

### What is demoted (not deleted)
* The pre-registration, the amendments, the audit scripts, the release manifest, the verification
  counts → **one paragraph in the Methods ("rigour") + an appendix table**. The teacher is right:
  none of it is the science. It stays as insurance against "you did it post hoc".
* The 30+ control sub-sections → a **"controls" figure with 6–8 panels** plus the tables in the
  supplement. The controls are the *insurance*, not the story.
* The per-cancer-type arbitration, the stability analysis, the cross-method overlap → the
  supplement, with one sentence each in the Results.

### The Discussion, in three moves
1. **What a biologist should now believe** (the three bullets: no new genes; the landing on the
   signalling axis; the curator lag) and **what to do** (use it as a pathway-level re-ranker).
2. **Why the increment is small** (the decomposition, the label dimension, the learner dependence)
   — the statistical honesty, but now as the *explanation* of the biological result.
3. **The limits** (the functional layer, the newest drivers, the one negative cell, the label
   dependence) and **what would change the conclusion**.

---

## 5. The risks, stated honestly

1. **The biology could be thinner than it looks.** The landing is measured against *the catalogue's*
   pathways; a critic can say the network is enriched for the pathways the *seeds* are in (the
   seeds are the catalogue's drivers, after all). **This must be answered head-on**: the seed
   perturbation (Control 14) and the hub-deletion experiment already give the answer — if the
   landing survived deleting the seeds and deleting the hubs, it is not a seed artefact. The
   pathway-level version of those two controls (pathway landing under seed/hub perturbation) is
   cheap to add and closes the gap. **Add it to the plan.**
2. **The per-cancer-type landing may be flat.** Then it is reported as flat, and the story rests on
   the aggregate landing plus the curator lag.
3. **A biology-first paper is more exposed.** Every biological claim needs its own measurement, and
   we have three. We should not claim more than the three.

---

## 6. The order of work (2 weeks, the exam is 12-21)

1. **The pathway landing under perturbation** (the seed and the hub controls at the pathway level)
   → this is the robustness of the *biological* claim, and it must come first.
2. **Analysis A** (the topic/family landing) → Fig. 2, one Results paragraph.
3. **Analysis C** (the axis table) → the text of Fig. 1 and the mechanism figure's numbers.
4. **Analysis B** (the per-cancer-type landing) → Fig. 6, or a negative result reported.
5. **The restructure**: the title, the abstract, the Introduction, the Results order, the Discussion.
6. **The figures in the new order**, with the captions rewritten as "question → answer → number".
7. **The demotion**: the appendix table for the rigour, the supplement for the controls.
8. **Re-verify** (verify_claims / verify_report / the ground truth) and re-issue the docx + PDF.

**What I would not do:** new downloads, new pre-registration, new large experiments, or any
rewriting of the pre-registered endpoint. The biology comes from the data we already have.
