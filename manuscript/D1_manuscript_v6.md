# Random-walk propagation over a degree baseline for cancer-driver prioritisation: a multi-network benchmark

Lanxin Cui¹, Yujie He¹, Honglin Yi¹, Yujie Lin¹

¹ Shenzhen University of Advanced Technology

**Pre-registration:** Zenodo DOI 10.5281/zenodo.23121762. The pre-registered analysis plan and all amendments are documented in the repository.

**Code and data:** https://github.com/lanxin2391/d1-benchmark (release tag `v2.0-rc5`).

## Abstract

**Background.** Cancer-driver genes cluster on signalling axes, and network propagation is widely used to rank candidate drivers. How much of its gain over a hub ranking reflects seeding with known drivers, requires specific wiring, or supports biological claims remains unclear.

**Methods.** We compared random walk with restart (RWR; α = 0.5, untuned) with degree on identical folds across six networks and four driver catalogues (24 arms; 5-fold × 40 repeats, amended from 5 × 10). The primary endpoint was paired ΔAUROC. Four design features guard against known artefacts: a matched full-fold rewiring statistic; nested cross-validation for supervised gain; same-budget top-K candidate comparison; and a common BH-controlled pathway rule with a correctly mapped random-gene pool.

**Results.** Median ΔAUROC was +0.081 (range −0.0125 to +0.171). Twenty-three of 24 arms were positive; 20 of 24 under the pre-registered gene-cluster interval, with one arm significantly negative and six equivalent to zero at ±0.05. The pre-registered H1 conjunction was not confirmed. Against the strongest classical baseline in each arm (closeness or eigenvector), the median margin was +0.046 (19/24 positive), about 43% smaller than against degree. Secondary endpoints agreed in direction (median ΔAUPRC +0.054; Δprecision@100 +0.072). At K = 100, RWR recovered 7.2 more catalogue positives per fold than degree (20/24 arms), but RWR-only candidates were mostly high-degree (median degree percentile 0.815). A degree-preserving rewiring null gave p < 0.05 in 22 of 24 arms (19/24 standardized distance z > 5; 20 at the p-value floor), with both failures on the newest-driver label. Adding RWR to degree and visibility improved outer-test AUROC in 18 of 24 arms (median +0.0077), none of six newest-driver arms. Under the common pathway rule RWR made fewer significant calls than degree but a higher share were driver pathways (pooled precision 0.825 versus 0.384; random 0 hits).

**Conclusions.** Seeded RWR gives a modest, label-dependent retrieval margin over degree, mostly by re-ordering high-degree candidates. It does not establish new-driver discovery, an independent pathway mechanism, or provenance-class equivalence; use it to re-order and annotate an existing candidate list.

**Keywords:** cancer driver genes; network propagation; random walk with restart; benchmarking; leakage control; pathway enrichment; negative results

## 1. Introduction

Cancer drivers are not isolated points. Many occupy the signalling axes on which a tumour depends, and the receptor-tyrosine-kinase cascade from ERBB2 and EGFR through RAS, RAF and MAP2K/MAPK is the canonical example. Genes on such axes are often recurrently mutated, clinically actionable and densely interconnected. The same observation motivates guilt-by-association prioritisation: if two genes interact, or their transcripts co-vary, they are more likely to share driver status than two genes drawn at random. The principle has been formalised as random walk with restart (RWR) [1,2], as network propagation more generally [3], and as graph representation learning [4,5,30].

Three questions are usually conflated when such methods are evaluated. First, a propagation score starts from the training-fold driver positives, whereas a degree ranking uses no label information at all. The difference between them therefore measures the practical increment of a seeded propagation ranking over an unseeded structural baseline; it is not a test of "topology versus no topology", because degree is itself a topological property. Second, keeping the seeds fixed and changing the graph asks a different question: does the specific wiring contribute beyond the degree sequence? Third, even if a score improves retrieval of catalogue positives, it is not thereby a mechanism or a discovery tool: the catalogue is both the source of the seeds and the reference standard.

Earlier benchmarks have compared network algorithms, baselines and study bias [6–11], including leakage-aware evaluations and pathway-level endpoints [34,35]. We do not claim that no prior work has examined these issues. Our narrower contribution is a fixed-learner, multi-network, multi-catalogue benchmark that separates the practical margin over degree from the topology-conditional and learner-conditional components, and that follows the candidate list to same-budget comparisons and pathway annotations. The v4 revision additionally corrects computational problems identified in the previous version and removes claims that the corrected analyses do not support.

The task studied here is deliberately bounded. Each evaluation is a transductive in-graph task: the network and a fixed gene universe are known, training-fold positives seed the walk, and held-out genes from the same universe are scored. Test nodes are present in the graph by construction; this is not leakage, but neither is it inductive generalisation to genes or networks not seen at training time. The baseline is node degree. The learner is RWR with α = 0.5, fixed in advance and never tuned. All biological interpretation is conditional on the catalogues, the network panel and this learner.

## 2. Methods

### 2.1 What is compared

For each arm (network × label), a training fold supplies the positive seeds. RWR scores every gene in the network's largest connected component; the degree baseline ranks the same genes by degree. AUROC is computed on the test fold, so RWR and degree are compared on identical genes and labels. The primary endpoint is the paired difference ΔAUROC = AUROC(RWR) − AUROC(degree). A positive value means that propagation retrieves the fold's catalogue positives better than degree alone under this protocol. It does not, on its own, attribute the difference to specific edges or exclude a role for publication visibility, label construction or seed identity.

### 2.2 Networks and provenance

Six networks formed the pre-registered panel and five further networks were used for sensitivity and provenance analyses (Table 1). Genes were restricted to the RefSeq protein-coding universe and mapped to HGNC symbols [17–19]. Every network was reduced to its largest connected component, made undirected and unweighted, de-duplicated and stripped of self-loops. The provenance classes are the assignment frozen in the pre-registration: FunMap, IntAct and STRING physical ≥ 700 are protein-derived; STRING full at ≥ 700, ≥ 400 and ≥ 900 and Reactome are curated/literature; the three RNA co-expression networks are RNA-derived. Provenance is an operational label for how the edges were generated (measured interaction, pathway curation, text-mined/curated full-channel evidence, or expression correlation), not a claim that a network is a pure molecular layer. FunMap integrates proteogenomic measurements with curated interaction knowledge [12]; STRING full includes literature and database channels [15,16]; Reactome is a curated pathway database [14]; IntAct is a curated interaction database [13]. The five sensitivity networks are not independent replicates of the six-network panel: two are STRING threshold variants and two are denser RNA co-expression networks. This dependence limits the provenance permutation test and is treated as such below.

| Network | Provenance class | Panel | Nodes | Edges | Coverage | Median margin |
|---|---|---|---:|---:|---:|---:|
| FunMap | protein | primary | 10,189 | 196,605 | 0.673 | +0.082 |
| IntAct | protein | primary | 17,918 | 564,706 | 0.982 | +0.072 |
| STRING phys. 700 | protein | primary | 9,830 | 85,576 | 0.846 | +0.139 |
| STRING full 700 | curated/literature | primary | 15,882 | 236,712 | 0.973 | +0.117 |
| Reactome | curated/literature | primary | 3,953 | 20,143 | 0.552 | +0.071 |
| RNA co-exp. | RNA | primary | 9,152 | 196,172 | 0.595 | +0.064 |
| STRING full 400 | curated/literature | sensitivity | 19,486 | 929,471 | 0.995 | +0.074 |
| STRING full 900 | curated/literature | sensitivity | 11,693 | 100,383 | 0.899 | +0.143 |
| RNA co-exp. 150k | RNA | sensitivity | 8,091 | 149,330 | 0.538 | +0.078 |
| RNA co-exp. 250k | RNA | sensitivity | 10,103 | 249,390 | 0.646 | +0.057 |
| BioGRID curated | curated/literature | sensitivity | 15,218 | 190,285 | 0.890 | +0.045 |

**Table 1.** Network panel and provenance classes. Coverage is the share of the label panel's positives in the network's largest connected component. Median margin is the median of ΔAUROC over the four catalogues. The first six rows are the pre-registered panel; the remaining rows are sensitivity networks.

### 2.3 Labels

The four pre-registered catalogues span different evidence semantics rather than four independent votes: IntOGen 2024 (somatic mutation recurrence) [20]; Open Targets 26.06 with all evidence channels [21]; Open Targets with the literature channel removed; and the 152 drivers newly reported by IntOGen between 2020 and 2024. The last is a temporal label, not an independent validation set. Two exploratory catalogues were also available: ClinGen gene–disease validity [22] and the COSMIC Cancer Gene Census tier-1 set [23]. The Network of Cancer Genes (NCG) catalogue [24] supplied an external known-driver set and per-cancer-type lists. These resources differ in what they assert: somatic driver status, target–disease association, germline clinical validity and curated cancer-gene evidence are not interchangeable. Open Targets aggregates several of the other resources, so removing its literature channel does not remove all curated or catalogue-derived information. Genes absent from a catalogue are treated as unlabelled background, not as known non-drivers.

### 2.4 The learner, endpoints and cross-validation

The learner is random walk with restart on the unweighted graph, with transition matrix W = D⁻¹A and iteration P ← αP₀ + (1 − α)WᵀP. The restart probability α is 0.5 in the primary analysis, with α ∈ {0.3, 0.7} as sensitivity settings. Iteration stops when the largest column-wise L1 change is below 10⁻⁸ or after 200 iterations. Seeds are the training-fold positives with uniform weights. The baseline is node degree. As an exploratory baseline-family sensitivity, we also scored closeness centrality (harmonic centrality, approximated from 256 random landmarks), eigenvector centrality and PageRank [38–40] on identical folds, and defined the per-arm strongest classical baseline as the higher-scoring of closeness and eigenvector in that arm; this sensitivity does not alter the pre-registered primary endpoint.

The primary endpoint is ΔAUROC at α = 0.5. Secondary endpoints are ΔAUPRC (average precision) and Δprecision@50, @100 and @500 on the test fold; when a test fold contains fewer than K genes, K is capped at the number of test genes. Cross-validation is stratified 5-fold repeated 40 times with locked base seeds, giving 200 paired fold evaluations and 40 repeat means per arm. The pre-registration specified 5 × 10 repeats; the 5 × 40 design is documented as Amendment 2 (dated 2026-10-29) in the repository. Each repeat uses the same genes, labels and network, so the 40 repeats measure split-to-split variability, not independent biological sampling. Splits are stored as release files in the repository (Data and code availability).

### 2.5 Leakage controls and the information boundary

Complex-aware splits were used because protein complexes can link a training positive to a held-out positive [25]. A prior audit found that complex linkage is common on both sides and roughly symmetric; rebuilding the splits to account for complexes changed the median absolute relative ΔAUROC by 0.142 with no sign flips across 24 arms. The complex resource covers 18.3% of panel genes, so this is an audit of a subset of possible complex-mediated similarity, not a complete account of biological relatedness.

The label-permutation audit fixes the number of positives and the gene set inside every (repeat, fold) group, permutes the labels, and re-runs the whole pipeline, including seed selection. It asks whether the pipeline manufactures a margin from random labels. Its null is centred near zero in all 24 arms, and the observed margin lies outside the null's 95% interval in 19 of 24 arms; the five exceptions are all the newest-driver label. This audit calibrates the pipeline; it does not prove that all sources of leakage or shared knowledge have been removed.

### 2.6 Resampling units, intervals and multiplicity

Each arm yields 200 paired fold differences. We report the split-repeat percentile bootstrap as the primary interval, because the 40 repeat means are the relevant units for split-to-split variability. We call it the split-repeat interval, not a confidence interval for a biological effect: resampling partitions of the same fixed genes, labels and scores does not include gene sampling, label uncertainty or measurement error. The interval is therefore narrow (typically about 0.002 AUROC) and must not be read as a precise biological estimate. The fold-level interval, the pre-registered gene-cluster bootstrap, the split-repeat t interval and the BCa interval are reported alongside it. In the repository's conditional coverage simulation, fold-level intervals were conservative (coverage near 1.00), whereas split-repeat intervals were close to nominal (for example 0.936 for the percentile interval and 0.946–0.950 for the t interval in this design); these coverage values are properties of that simulation, not of a biological population. The gene-cluster bootstrap resamples or reweights genes while holding the already-computed cross-validation scores fixed; it does not rebuild seeds or retrain the pipeline, and neighbouring genes in a network may remain dependent. It is therefore a conditional gene-composition interval, not a full refit interval.

Amendment 2 (dated 2026-10-29; repository) records the coverage simulation, the selection of the split-repeat percentile interval at 40 repeats and the H1 verdict under each interval. The pre-registered gene-cluster interval is reported alongside it, and the H1 wording below uses both counts rather than treating either as the sole decision rule.

The 24 arms share networks, catalogues and genes. The DerSimonian–Laird random-effects mean [27,29] is reported for description, but it does not add the sampling covariances induced by that sharing and is not called an "honest" interval. We therefore treat the median and range of the 24 arm estimates, together with the per-arm intervals, as the primary summary and do not use a pooled interval to carry the main claim. Multiplicity across the 24 arms is controlled by Benjamini–Hochberg [26] at q = 0.05; because arms share positives, the p-values are positively dependent, and the Benjamini–Yekutieli correction [37] would be the conservative alternative under arbitrary dependence. Equivalence is assessed by two one-sided tests (TOST) at a prespecified margin of ±0.05 [28]; a TOST result supports practical equivalence within that margin, not an exact zero effect and not the absence of a small negative effect.

### 2.7 Rewiring null: matched statistic

For the observed graph and for every random graph, the statistic T is the mean paired ΔAUROC across all folds of the same splits. With B random graphs, the add-one empirical p-value is p = (1 + #{T_b ≥ T_obs}) / (B + 1) [36]. A standardized distance z is reported separately as (T_obs − mean T_null) / SD(T_null); it is not a Monte Carlo standard-error z and, because the null mean is negative in most arms, z mostly measures how far a positive observation lies from a negative null rather than a biological effect size. We therefore report the null mean and standard deviation in Table 8 and describe z as a standardized distance.

Random graphs were generated by degree-preserving double-edge swaps with 2|E| swaps per rewiring; the pre-registration specified 10|E|, and this deviation is documented in the repository. Mixing diagnostics showed that after 2|E| swaps, 3.5–11.2% of original edges remained (2.0–10.1% after 10|E| swaps; 0.04–0.14% expected under full mixing), and 46–79% of nodes retained at least one original neighbour (63–89% after 10|E|). Residual edge sharing leaves some original signal in the null, so the null mean is biased upward and the observed-versus-null separation is conservative (understated), not inflated. The null is therefore a partial degree-preserving rewiring null; this limitation is carried to §4.3. B was 100 in 20 arms and 98 in four arms after filtering. Multiplicity over the 24 arms is controlled by Benjamini–Hochberg. The resolution is limited by B: the smallest attainable p-value is 1/(B + 1), about 0.0099 (0.0101 for B = 98), and the smallest attainable BH q-value over 24 arms is about 0.012. Twenty of the 22 arms with p < 0.05 sit at this floor (17 at p = 0.0099 with B = 100 and 3 at p = 0.0101 with B = 98), and two arms have p = 0.0396; "22/24 significant" therefore mostly means "22/24 at or near the attainable floor", not 22 independent precise p-values. The configuration-model null preserves the degree sequence, so rejection indicates that the observed graph produces a larger T than degree-matched random graphs under this rewiring scheme; it does not identify which higher-order topological feature is responsible.

### 2.8 Nested supervised gain

To ask whether the RWR score adds predictive information over degree and publication visibility without using test labels for fitting, we used nested cross-validation. In each outer fold, an outer-training set was split into five inner folds; RWR scores for the outer-training genes were generated out-of-fold from inner-training seeds, and a logistic regression was fitted on the outer-training genes with features log(1 + degree), publication visibility and (for the extended model) the RWR score. Features were standardised and the model, including the intercept, was fitted only on outer-training data. The fitted model was then evaluated on the untouched outer-test fold. The penalty C = 1.0 was fixed, not tuned. For the outer-test genes, the RWR feature was generated from all outer-training positives, matching the information used by the primary benchmark. The reported gain is the paired outer-test ΔAUROC between the extended and base models, averaged per repeat with a split-repeat bootstrap interval. Publication count is treated as a covariate, not as a causal isolation of "bias": it can proxy true biological importance, database accumulation and citation behaviour simultaneously, so the residualisation analyses are descriptive.

### 2.9 Same-budget candidate comparison

The degree percentile of RWR top-1% rows does not compare equal candidate budgets. For each fold and each K ∈ {50, 100, 500}, we took the top-K test genes by RWR and by degree (ties ordered by gene symbol), measured the overlap, the RWR-only and degree-only candidates, the number of label-positive genes recovered by each, and the paired difference Δpositives = positives(RWR top-K) − positives(degree top-K). Arm summaries use 40 repeat means with a split-repeat bootstrap interval. For K = 100 we also recorded every RWR-only (network, label, gene) row, its label status, degree percentile and publication count. These are candidate lists against the same catalogues used as labels, so recovery is catalogue retrieval, not validated discovery of previously unknown drivers; the unlabelled RWR-only genes remain unvalidated candidates.

### 2.10 Pathway analysis under common rules

Pathway annotations came from the Reactome interaction-context file: 4,294 gene sets of at least five genes over 3,953 genes, with a unique-set sensitivity analysis of 1,756 distinct sets after collapsing identical memberships. Catalogue driver-enriched sets were defined by hypergeometric enrichment of the catalogue's positives with Benjamini–Hochberg q < 0.05: 257 sets for IntOGen 2024, 992 for Open Targets (all), 887 for Open Targets (no literature) and none for the newest-driver label in the primary annotation; the corresponding unique-set counts were 121, 384, 331 and none.

For each fold and scorer, the top-100 test genes were tested against each gene set by the hypergeometric test, with BH q < 0.05 across gene sets within that draw. Three scorers were compared: the RWR prior, degree, and a random pick of 100 eligible test genes. Random picks are drawn uniformly without replacement from the test genes present in the Reactome annotation universe, with 20 random draws per fold and 2,000 draws per arm. A gene set is a hit when it is significant at q < 0.05 in at least 20% of the draws contributed by that scorer: 20 of 100 draws for the prior and degree, and 400 of 2,000 for random. This rule is identical across scorers in proportional terms. Because the random scorer has more draws, its hit frequency has a different Monte Carlo resolution; results are reported with the effective draws and the number of networks contributing hits. Landing precision is the share of a network's hit sets that are catalogue driver-enriched sets, pooled across contributing networks (and also averaged over networks with at least one hit). Reactome pathways are hierarchically nested and share members, so 4,294 sets are not 4,294 independent biological modules.

### 2.11 Matched node deletion

The node-perturbation experiment deleted high-degree nodes from a reduced design (FunMap, RNA co-expression and Reactome; IntOGen 2024 and Open Targets all evidence; 10 repeats × 5 folds = 50 folds per arm). Seeds and test genes were protected. For a deletion fraction f, the target number of deletions was k = round(fN) computed from the deletable pool, and the hub condition deleted the k highest-degree deletable nodes. The matched random condition sampled k nodes uniformly without replacement from the same deletable pool. After deletion, non-protected isolated vertices were removed iteratively; a protected vertex that became isolated was retained as an isolated vertex, recorded, and assigned a zero score, so that the evaluation set was unchanged. RWR used the same restart rule with zero rows for isolated vertices; the degree baseline assigned zero to them. All 50 folds were retained. We report the actual numbers of nodes and edges removed, the number of protected high-degree nodes among the top-k, and the change in ΔAUROC relative to the unperturbed map, paired by fold. The perturbation tests robustness to deletion of a subset of non-protected high-degree vertices; it does not remove protected seeds, test nodes or all hub effects.

### 2.12 Provenance hypothesis (H2)

H2 was pre-registered as an invariance hypothesis: the contribution should not differ by network provenance. The operational test was specified in a later amendment as an OLS regression of the per-network median margin on log₁₀(nodes), coverage and provenance class, with a partial F test for the class term and 10,000 permutations of class labels preserving class sizes (seed 20261203). Because the test was added after the original pre-registration, it is reported as an exploratory follow-up rather than a confirmatory test. With the pre-registered grouping, the 11-network panel has class sizes 3 protein / 5 curated-literature / 3 RNA, and the six-network panel has 3 protein / 2 curated-literature / 1 RNA. We also report a sensitivity assignment in which all STRING full-channel networks are counted as protein. A non-significant class term means that a class effect is not detectable on this panel and model; it does not establish invariance or equivalence, especially because provenance is confounded with network family, coverage and construction.

### 2.13 Pre-registration and exploratory analyses

The study was pre-registered at Zenodo (DOI 10.5281/zenodo.23121762). The pre-registration specified a 5-fold × 10-repeat design and a bootstrap decision rule; Amendment 2 (dated 2026-10-29; repository) records the coverage simulation, the 5 × 40 design, the choice of the split-repeat percentile interval and the H1 verdict under each interval. The adjusted provenance test (H2) was specified in a later amendment and is therefore reported as exploratory. Table 2 lists which components are confirmatory, which are documented amendments, and which are exploratory; exploratory analyses are also labelled where they appear.

| Component | Pre-registration status | Role in this study |
|---|---|---|
| Primary endpoint (ΔAUROC, α = 0.5, 24 arms) | Pre-registered | Confirmatory, reported in full |
| Cross-validation design | Pre-registered 5 × 10; amended to 5 × 40 (Amendment 2) | Confirmatory, amended |
| Primary interval | Split-repeat percentile interval selected by Amendment 2 after the coverage simulation | Primary interval; all interval families reported |
| H1 decision rule | Pre-registered conjunction over arms | Not confirmed: 23/24 positive under the split-repeat interval, one arm significantly negative; 20/24 positive under the pre-registered gene-cluster interval; six arms equivalent to zero at ±0.05 |
| H2 provenance invariance | Pre-registered; adjusted partial-F test specified in a later amendment (10,000 permutations, 11 networks) | Exploratory follow-up; pre-registered class assignment; no class effect detectable |
| H3 literature attention | Pre-registered | Not tested confirmatorily; visibility analyses are descriptive |
| Rewiring null | Pre-registered control 3 | Exploratory sensitivity; partial null (2× edge count swaps vs pre-registered 10×), with mixing diagnostics reported |
| Label-permutation audit | Pre-registered control | Supporting calibration of the pipeline |
| Degree-matched seed null | Pre-registered control | Supporting control on the 40-repeat design |
| Classical baseline family | Exploratory sensitivity | Reported in §3.1 and Table 4 |
| Temporal sensitivity controls | Exploratory | Seed resampling, equal positive-set-size cap and shared-universe restriction; reported in §3.9 |
| Nested supervised gain | Exploratory | Reported in §3.5 and Table 8 |
| Same-budget candidate comparison | Exploratory | Reported in §3.3 and Table 6 |
| Pathway analysis | Exploratory | Common rule with random picks from the annotated test-gene pool; reported in §3.7 |
| Matched node perturbation | Exploratory | Reported in §3.6 and Table 8 |
| Label-difficulty decomposition | Not used as an explanation | Not fitted; an in-sample score would share outcomes with the response |
| External methods (HotNet2, NetMix2, GraphSAGE) | Exploratory, implementation-specific | Restricted to the implementations tested (§3.9) |

**Table 2.** Analysis roles and status of pre-registered, amended and exploratory components.

### 2.14 Software, reproducibility and AI use

All analyses are implemented in the analysis and figure scripts archived with the repository. The verification pipeline recomputes every headline number from the result tables, checks the manuscript source against those values, audits citations and figure existence, and records the manuscript DOCX hash in the repository. The pre-registration amendments are archived alongside the code.

Large language models were used in three traceable ways: (i) literature triage; (ii) adversarial reading of the manuscript's claims against the repository's result tables and verification outputs; and (iii) assistance with analysis and figure-generation scripts, whose outputs are version-controlled and recomputed by the verification scripts. All reported numbers are produced by the scripts from the input tables and were reviewed by the authors, who take full responsibility for the content.

## 3. Results

### 3.1 The primary margin is positive in most arms but not uniform

Across the 24 pre-registered arms at α = 0.5, ΔAUROC had a median of +0.0809 and a mean of 0.0787, ranging from −0.0125 (Reactome × newest-driver label) to +0.1711 (STRING physical 700 × Open Targets without the literature channel). Twenty-three of 24 arms had a positive point estimate (Table 3; Fig. 1A). The split-repeat interval, which measures split-to-split variability only, excluded zero in all 24 arms (Fig. 2A), but the Reactome × newest-driver interval lay entirely below zero [−0.015, −0.010]; 23 of 24 arms therefore had a positive estimate with an interval above zero, and one arm was significantly negative. Under the pre-registered gene-cluster interval, 20 of 24 intervals excluded zero, all in the positive direction; the four failures were the newest-driver arms of FunMap, IntAct, RNA co-expression and Reactome. The two remaining newest-driver arms, STRING full 700 and STRING physical 700, had positive intervals in both constructions. Benjamini–Hochberg q < 0.05 was reached in 23 of 24 arms under the split-repeat p-values, the exception again being the negative Reactome × newest-driver arm. Six arms were practically equivalent to zero at the ±0.05 TOST margin: the newest-driver arms of FunMap, IntAct, RNA co-expression, Reactome and STRING physical 700, and Reactome × IntOGen 2024. Equivalence within this margin does not contradict the small positive point estimates, and it does not turn the negative Reactome arm into a positive result.

| Network | Label | ΔAUROC | Split-repeat 95% interval (primary) | Gene-cluster 95% interval | Sign |
|---|---|---:|---|---|---|
| FunMap | IntOGen 2024 | +0.100 | [+0.099, +0.101] | [+0.082, +0.118] | + |
| IntAct | IntOGen 2024 | +0.065 | [+0.065, +0.066] | [+0.057, +0.074] | + |
| Reactome | IntOGen 2024 | +0.043 | [+0.042, +0.044] | [+0.023, +0.061] | + |
| RNA co-exp. | IntOGen 2024 | +0.052 | [+0.050, +0.054] | [+0.036, +0.067] | + |
| STRING full 700 | IntOGen 2024 | +0.113 | [+0.113, +0.114] | [+0.101, +0.125] | + |
| STRING phys. 700 | IntOGen 2024 | +0.119 | [+0.118, +0.120] | [+0.104, +0.134] | + |
| FunMap | Open Targets (all) | +0.085 | [+0.084, +0.087] | [+0.068, +0.104] | + |
| IntAct | Open Targets (all) | +0.084 | [+0.083, +0.085] | [+0.073, +0.095] | + |
| Reactome | Open Targets (all) | +0.110 | [+0.109, +0.112] | [+0.092, +0.129] | + |
| RNA co-exp. | Open Targets (all) | +0.077 | [+0.075, +0.078] | [+0.057, +0.096] | + |
| STRING full 700 | Open Targets (all) | +0.120 | [+0.119, +0.121] | [+0.108, +0.131] | + |
| STRING phys. 700 | Open Targets (all) | +0.158 | [+0.157, +0.159] | [+0.142, +0.174] | + |
| FunMap | Open Targets (no lit.) | +0.078 | [+0.076, +0.080] | [+0.060, +0.095] | + |
| IntAct | Open Targets (no lit.) | +0.078 | [+0.078, +0.079] | [+0.067, +0.091] | + |
| Reactome | Open Targets (no lit.) | +0.100 | [+0.099, +0.101] | [+0.078, +0.122] | + |
| RNA co-exp. | Open Targets (no lit.) | +0.083 | [+0.081, +0.085] | [+0.062, +0.103] | + |
| STRING full 700 | Open Targets (no lit.) | +0.127 | [+0.126, +0.127] | [+0.113, +0.139] | + |
| STRING phys. 700 | Open Targets (no lit.) | +0.171 | [+0.170, +0.172] | [+0.152, +0.189] | + |
| FunMap | New drivers 2020-24 | +0.020 | [+0.016, +0.023] | [-0.003, +0.044] | + |
| IntAct | New drivers 2020-24 | +0.007 | [+0.005, +0.009] | [-0.010, +0.027] | + |
| Reactome | New drivers 2020-24 | -0.012 | [-0.015, -0.010] | [-0.059, +0.037] | − |
| RNA co-exp. | New drivers 2020-24 | +0.013 | [+0.009, +0.017] | [-0.015, +0.042] | + |
| STRING full 700 | New drivers 2020-24 | +0.060 | [+0.058, +0.063] | [+0.033, +0.085] | + |
| STRING phys. 700 | New drivers 2020-24 | +0.038 | [+0.036, +0.040] | [+0.006, +0.073] | + |

**Table 3.** Primary endpoint at α = 0.5 for the 24 arms. The split-repeat interval is the percentile bootstrap over 40 repeat means; it reflects split-to-split variability only and does not include gene sampling, label uncertainty or measurement error. The gene-cluster interval resamples genes and is conditional on the fixed cross-validation scores. Arm median +0.081, range −0.0125 to +0.171 are reported as summary statistics of equal standing. The sign column is the sign of the point estimate.

![Figure 1](figures/v5/fig1_main_endpoints.png)

**Figure 1.** Point estimates for the main endpoints. (A) ΔAUROC (RWR − degree) for the 24 arms. (B) Nested supervised gain from adding the RWR score to degree and publication visibility (outer-test ΔAUROC). (C) Same-budget candidate recovery at K = 100: difference in the number of label-positive test genes in the top-100 lists of RWR and degree. The split-repeat intervals are too narrow to resolve on these scales and are shown separately in Fig. 2 and listed in Table 3.

![Figure 2](figures/v5/fig2_intervals.png)

**Figure 2.** Split-repeat 95% intervals for the quantities in Fig. 1: (A) primary ΔAUROC, (B) nested supervised gain, (C) same-budget candidate recovery at K = 100. Each row is centred on its point estimate: the horizontal segment runs from lower bound minus estimate to upper bound minus estimate, with vertical caps at both bounds and a tick at zero (the estimate). The segment length equals the full interval width. These intervals reflect split-to-split variability only and do not include gene sampling, label uncertainty or measurement error.

The pre-registered H1 decision rule was a conjunction over all arms. Under the split-repeat interval the rule "every arm's 95% interval excludes zero" is numerically satisfied (24/24), but one arm is significantly negative, the positive-direction count is 23/24, and under the pre-registered gene-cluster interval only 20/24 are positive; six arms are equivalent to zero at ±0.05. The same Reactome arm is negative by the split-repeat interval, includes zero by the gene-cluster interval and is equivalent to zero at ±0.05 by TOST; these statements concern different intervals and tests and can coexist. **H1 is therefore not confirmed.** We do not read the one negative arm as evidence against the method in general: Reactome's largest connected component contains only 41% of the 152 new drivers, so that arm is measured on a universe that lacks many of the genes it is asked to retrieve, and Reactome is positive on the older catalogues. As reported in §3.9, the negative Reactome temporal arm survives the 1,605-gene shared-universe control, the equal-positive-size control and the seed-resampling control; coverage and evaluation-universe differences are therefore not sufficient explanations, and curator lag is a supported explanation among the alternatives tested (though not measured directly).

**Classical baselines.** The per-arm strongest classical baseline was closeness in 15 of 24 arms and eigenvector in 9 of 24; degree was never the strongest baseline of an arm (Table 4). Against this strongest baseline, RWR was positive in 19 of 24 arms with a median margin of +0.0461 (range −0.0245 to +0.1229), about 43% smaller than the +0.0809 margin against degree. Closeness alone beat degree in 24 of 24 arms (median +0.0312), so much of the apparent degree margin is already captured by a classical centrality baseline; RWR still beat closeness in 20 of 24 arms (median +0.0528) and RWR with restart 0.15 beat degree in 23 of 24 arms (median +0.0571). Because the strongest baseline is selected by its observed performance in each arm, the +0.0461 comparison is an optimistic comparator and a conservative lower-bound framing of the RWR increment.

| Comparison (24 primary arms) | Arms positive | Median ΔAUROC | Range |
|---|---:|---:|---|
| RWR (α = 0.5) − degree (headline) | 23/24 | +0.0809 | [−0.0125, +0.1711] |
| RWR (restart 0.15) − degree | 23/24 | +0.0571 | [−0.0051, +0.1552] |
| Closeness − degree | 24/24 | +0.0312 | [+0.0011, +0.0733] |
| Eigenvector − degree | 16/24 | +0.0098 | [−0.0450, +0.0603] |
| PageRank − degree | 1/24 | −0.1537 | [−0.2946, +0.0032] |
| RWR − closeness | 20/24 | +0.0528 | [−0.0245, +0.1229] |
| RWR − per-arm strongest classical baseline | 19/24 | +0.0461 | [−0.0245, +0.1229] |

**Table 4.** Classical baseline family (exploratory). Each arm contributes 200 paired fold evaluations; values summarise the 40 repeat means. The per-arm strongest baseline is the better of closeness and eigenvector in that arm (closeness 15/24 arms, eigenvector 9/24; degree never the strongest). Range is the range of arm means, not a confidence interval.

### 3.2 Secondary endpoints

The secondary endpoints were consistent with the primary endpoint in direction (Table 5). Median ΔAUPRC was +0.0536, positive in 21 of 24 arms with 21 intervals above zero. Median Δprecision@50 was +0.0629 (22/24 positive), Δprecision@100 +0.0721 (20/24) and Δprecision@500 +0.0222 (22/24). The negative or non-positive arms were again concentrated in the newest-driver label. These are finite-budget retrieval endpoints and are more directly informative about candidate-list use than AUROC alone, though they inherit the same label, seed and transductive boundary.

| Endpoint | Arms positive | Arms with split-repeat 95% interval > 0 | Median Δ | Range |
|---|---:|---:|---:|---|
| ΔAUPRC | 21/24 | 21/24 | +0.0536 | [-0.0039, +0.2801] |
| Δprecision@50 | 22/24 | 22/24 | +0.0629 | [-0.0160, +0.4407] |
| Δprecision@100 | 20/24 | 20/24 | +0.0721 | [-0.0057, +0.3574] |
| Δprecision@500 | 22/24 | 22/24 | +0.0222 | [-0.0018, +0.0661] |

**Table 5.** Secondary endpoints at α = 0.5. Values are Δ (RWR − degree) across folds, summarised over the 40 repeat means per arm. The final column counts arms whose split-repeat 95% interval lies entirely above zero; this interval reflects split-to-split variability only, as in Table 3.

### 3.3 The same-budget candidates are mostly high-degree genes, but RWR recovers more catalogue positives

A same-budget comparison is needed because the degree percentile of RWR top-1% rows does not compare equal-sized candidate lists (Table 6; Fig. 1C). At K = 100, the two lists overlapped by a median of 40.6 genes; RWR contributed a median of 59.4 RWR-only candidates and recovered a median of 16.8 label-positive genes versus 7.2 for degree, a paired difference of +7.2 positive genes per fold (20/24 arms with a positive mean difference). At K = 50 the difference was positive in 22/24 arms (median +3.15), and at K = 500 in 23/24 (median +11.13). The four negative arms at K = 100 were all newest-driver arms (FunMap −0.58, IntAct −0.54, Reactome −0.43, RNA co-expression −0.05); the STRING arms were slightly positive on that label.

The composition of the RWR-only candidates qualifies any discovery reading. Across the 11,348 (network, label, gene) RWR-only rows at K = 100, there were 4,367 unique genes; 2,166 rows (646 unique genes) were label-positive. Their degree percentile was high: the median was 0.815 and 15.6% were in the bottom half of the network by degree. Thus RWR is not simply promoting obscure low-degree genes; it tends to exchange top-degree genes for slightly lower-degree genes that are more often catalogue positives. The 646 label-positive genes are catalogue hits, not newly validated drivers, and the remaining unlabelled genes have no independent validation here. The defensible conclusion is therefore: at the same budget RWR recovers more catalogue positives than degree, while most of its RWR-only candidates still come from the higher-degree part of the network; this study does not establish new-driver discovery, nor does it show that discovery is impossible.

| K | Arms with Δpositives > 0 | Median overlap | Median RWR-only | Median Δ positives | Range of Δ positives |
|---:|---:|---:|---:|---:|---|
| 50 | 22/24 | 13.6 | 36.4 | +3.15 | [-0.78, +21.99] |
| 100 | 20/24 | 40.6 | 59.4 | +7.21 | [-0.57, +35.73] |
| 500 | 23/24 | 342.0 | 158.0 | +11.13 | [-0.87, +33.17] |

**Table 6.** Same-budget candidate comparison. Overlap and RWR-only counts are means over folds within each arm, summarised as the median across the 24 arms. Δ positives is RWR minus degree within the same fold.

### 3.4 Null models: label permutation, seed degree and rewiring

The label-permutation audit placed the pipeline's random-label null near zero in all 24 arms; the observed margin exceeded the null's 95% interval in 19 of 24 arms, with all five exceptions in the newest-driver family. The null standard deviation ranged from 0.0043 to 0.0348, so a margin near +0.01 is not by itself distinguishable from pipeline noise, and the smallest observed margin clearing its own null was +0.0429. The degree-matched seed null, in which training seeds are replaced by non-driver genes of matched degree, was evaluated on the 40-repeat design: the observed ΔAUROC exceeded the degree-matched seed null in all 24 arms (z = 3.09–226.9; 23/24 z > 5, the exception being Reactome × newest drivers at z = 3.09, p = 1.0 × 10⁻³), and the null mean ranged from −0.052 to +0.005. This supports the margin not being only a seed-degree artefact, with the same caveat that it does not establish specific-edge causality. The seed-null z uses the SD of the per-resample mean ΔAUROC across 100 resamples, whereas the rewiring z below uses the SD of the full-fold mean T across B random graphs; the two standardized distances have different nulls and denominators and are not comparable in magnitude (Table 8 note).

The rewiring null is shown in Fig. 3A and Table 8. With T defined as the full-fold mean ΔAUROC and compared with B = 98–100 degree-preserving random graphs, the empirical p-value was below 0.05 and the BH q-value below 0.05 in 22 of 24 arms. Because of the B ≤ 100 resolution, 20 of these 22 arms sit at the attainable p-value floor (17 at 0.0099 with B = 100, 3 at 0.0101 with B = 98), and two arms have p = 0.0396. The standardized distance z = (T_obs − mean T_null)/SD(T_null) exceeded 5 in 19 of 24 arms, with a median of 17.1 and a maximum of 37.3; the null mean ranged from −0.0165 to +0.0003 and the null SD from 0.0037 to 0.0225, so z mostly measures the distance between a positive observation and a null with negative mean and is not an effect size on a biological scale. The two non-significant arms were both newest-driver arms: FunMap × newest-driver (observed T = +0.0172, empirical p = 0.069, q = 0.072, z = 1.78) and Reactome × newest-driver (observed −0.0112, p = 0.424, q = 0.424, z = 0.08). In summary, 22 of 24 arms reach p < 0.05, 19 of 24 reach standardized distance z > 5, and 20 arms sit at the p-value floor.

The label-permutation audit and the rewiring null answer different questions and should not be expected to agree arm by arm: permutation keeps the network fixed and randomises labels, whereas rewiring keeps seeds and labels fixed and changes the graph. That rewiring rejects in 22/24 arms while permutation separates in 19/24 arms is consistent with the permutation test having a different null and lower power, not with one test being "more honest" than the other. Both tests fail most often on the newest-driver label. Coverage, label maturity and the construction of Reactome are candidate explanations for why that label behaves differently, but the present design does not separate them.

### 3.5 Nested supervised gain is modest and absent for the newest-driver label

When the RWR score was added to a logistic model that already contained degree and publication visibility, outer-test AUROC improved in 18 of 24 arms, with 18 of 24 split-repeat intervals entirely above zero (median +0.0077; range −0.0122 to +0.0969; Table 8; Fig. 1B). The improvement was present in all 18 arms based on IntOGen 2024, Open Targets (all) or Open Targets (no literature), with the largest gains in the STRING and Reactome arms. It was absent in all six newest-driver arms: five point estimates were negative and one (STRING full 700) was −0.0008 with an interval crossing zero. A model fitted and evaluated on the same test genes would be in-sample and could not support an out-of-sample predictive claim; the nested estimate is therefore the relevant one. The nested result supports a small conditional predictive contribution beyond degree and publication count in established catalogues. It does not decompose publication bias causally: visibility can reflect real biological importance as well as research attention, and the model conditions on it rather than removing it from the world.

### 3.6 The margin is stable to seed subsampling and to matched deletion of non-protected hubs

Halving the training seeds reduced the margin by about 12% in the seed-perturbation experiment, and the margin was similar across seed-degree terciles (mean ΔAUROC +0.053, +0.061 and +0.054 from low to high seed degree; exploratory). These results address the input side; they are reported as robustness summaries, not as exclusions of every seed-related explanation.

The matched node-deletion experiment retained all 50 folds per arm and all protected seeds and test genes (Table 8; Fig. 3B; Fig. 2C). Deleting the top 5% or 10% of deletable hubs changed the margin by at most +0.016 or −0.021 (FunMap and RNA co-expression slightly increased, Reactome on Open Targets decreased from 0.109 to 0.088), while deletion of a matched random 5% sample changed it by between −0.0027 and 0.000. All perturbed arms remained positive. The actual numbers of nodes removed after connectivity pruning averaged 448 for hub 5% and 428 for random 5% (881 for hub 10%) across the 300 folds of each condition; the target k was matched per fold, but pruning of newly isolated non-protected vertices made the realised counts differ slightly. Protected vertices that became isolated were retained as zero-score vertices (mean 18.5 at hub 5%, 32.4 at hub 10%, 12.5 at random 5%). The previous 10%-hub versus 5%-random comparison is therefore replaced by a matched-target comparison. The result says that deleting a subset of non-protected high-degree nodes does not abolish the margin; it does not exclude a role for the protected seeds or test nodes, nor for all hub-related structure.

![Figure 3](figures/v5/fig3_nulls_and_perturbation.png)

**Figure 3.** Nulls and perturbation. (A) Partial degree-preserving rewiring null (2|E| swaps; 3.5–11.2% residual original edges): standardized distance z = (T_obs − mean T_null)/SD(T_null) for each arm, where T is the full-fold mean ΔAUROC; blue bars are BH q < 0.05 (22/24), grey are not significant (2/24); the dotted line is z = 5. (B) Matched node deletion: change in ΔAUROC relative to the unperturbed map for hub 5%, hub 10% and random 5% deletion. Target k is matched per fold; protected seeds and test genes are retained.

### 3.7 Pathway calls are sparse and selective, not a broad pathway advantage

Under the common rule, pathway hits were sparse (Table 7; Fig. 4). For Open Targets (all), the RWR prior reached the hit criterion in 3 of 6 networks (349 hit pathways in total, 288 of them catalogue driver pathways; pooled precision 0.825), degree reached it in 1 of 6 networks (505 hits, 194 driver pathways; precision 0.384), and the random pick reached it in none of the 6 networks (0 hits). For Open Targets (no literature), the prior again reached the criterion in 3 of 6 networks (330 hits, 289 driver; precision 0.876), degree in 1 of 6 (531 hits, 242 driver; precision 0.456), and random in none. For IntOGen 2024, both the prior and degree reached the criterion only in Reactome (prior 66 hits, 25 driver, precision 0.379; degree 501 hits, 31 driver, precision 0.062); random again produced no hits. For the newest-driver label, prior and degree each produced hits only in Reactome, and none of those hits were catalogue driver pathways (40 and 536 hits, precision 0). The unique-set sensitivity analysis gave the same pattern with fewer hits (for Open Targets all: prior 161 hits, precision 0.820 versus degree 216 hits, precision 0.394; for IntOGen 2024: prior 35 hits, precision 0.486 versus degree 217, precision 0.120; random 0 hits).

Three features of this table matter for interpretation. First, the prior makes fewer pathway calls than degree on every label (58.2 versus 84.2 hits per network for Open Targets all; 55.0 versus 88.5 for Open Targets no literature; 11.0 versus 83.5 for IntOGen 2024), but conditional on a pathway being called, it is more often a catalogue driver pathway. Second, the pooled precision is dominated by the networks that reach the hit criterion (Reactome and, for the Open Targets labels, the two STRING networks); FunMap, IntAct and RNA co-expression produced no q-significant hit at the 20% threshold. Third, the random scorer produced zero hits under the same rule, so its precision is undefined and it cannot be used as a quantitative contrast; random picks rarely reached BH significance at all with 20 draws per fold. These results support a narrow annotation-consistency statement: where RWR produces significant pathway calls, those calls are concentrated on pathways already enriched for the catalogue's drivers. They do not show that RWR lands on more driver pathways than degree, that the pathway signal is independent of the seed catalogue, or that it generalises across cancer types or to experimental mechanism. Reactome is both a network in the panel and the annotation source, and the reference pathway sets are derived from the same catalogues that supply the seeds, so this is knowledge recovery, not independent validation.

| Label | Scorer | Networks with hits | Hit pathways | Driver pathways | Pooled precision |
|---|---|---:|---:|---:|---:|
| IntOGen 2024 | RWR prior | 1/6 | 66 | 25 | 0.379 |
| IntOGen 2024 | degree | 1/6 | 501 | 31 | 0.062 |
| IntOGen 2024 | a random pick | 0/6 | 0 | 0 | — |
| Open Targets (all) | RWR prior | 3/6 | 349 | 288 | 0.825 |
| Open Targets (all) | degree | 1/6 | 505 | 194 | 0.384 |
| Open Targets (all) | a random pick | 0/6 | 0 | 0 | — |
| Open Targets (no lit.) | RWR prior | 3/6 | 330 | 289 | 0.876 |
| Open Targets (no lit.) | degree | 1/6 | 531 | 242 | 0.456 |
| Open Targets (no lit.) | a random pick | 0/6 | 0 | 0 | — |
| New drivers 2020-24 | RWR prior | 1/6 | 40 | 0 | 0.000 |
| New drivers 2020-24 | degree | 1/6 | 536 | 0 | 0.000 |
| New drivers 2020-24 | a random pick | 0/6 | 0 | 0 | — |

**Table 7.** Pathway hits under the common rule (primary annotation). A hit is a gene set significant at BH q < 0.05 in at least 20% of the draws contributed by that scorer. Precision is the pooled share of hit pathways that are catalogue driver-enriched. Random picks produced zero hits in all conditions.

![Figure 4](figures/v5/fig4_pathway_landing.png)

**Figure 4.** Pathway analysis under the common rule. (A) Hit pathways per network (mean over the six networks; zero if no network reaches the criterion) for RWR prior, degree and random pick. (B) Pooled precision of hit pathways for RWR prior and degree; conditions with no hit pathway are marked "no hits". For the newest-driver label both scorers produce hits only in Reactome, none of which are catalogue driver pathways.

### 3.8 Provenance: no class effect is detectable under the pre-registered grouping

With the pre-registered class assignment, the class term in the size- and coverage-adjusted model was F = 0.545 with permutation p = 0.594 on the 11-network panel, and F = 0.020 with p = 0.984 on the six-network panel (Table 8). In the sensitivity assignment that counts all STRING full-channel networks as protein, the class term was F = 5.949, p = 0.051 on 11 networks, and F = 2.928, p = 0.598 on the six-network panel. No assignment produced a class effect significant at 0.05. With three to five networks per class, provenance confounded with network construction and coverage, and non-independence among the STRING and RNA variants, this is a null result on a small, unbalanced panel; it is not evidence that provenance is irrelevant, nor that the classes are equivalent.

### 3.9 Exploratory analyses and the boundary of their claims

Several exploratory analyses are reported with an explicit scope.

*Label difficulty.* We do not fit or interpret a one-dimensional label-difficulty score. A label-level score constructed from the same RWR outcomes it is meant to explain would be in-sample and could not support a claim about the latent structure of curation.

*Publication visibility.* Publication count alone predicts catalogue membership well, and residualisation changes the score's AUROC; these are descriptive conditional associations, not causal shares. The nested supervised analysis (§3.5) is the only analysis here that evaluates added predictive information on held-out labels, and it conditions on visibility rather than isolating it.

*External methods.* The mutation-first comparisons (HotNet2 [31] single-arm feasibility; NetMix2 re-implemented as a mixed-integer program) and the GraphSAGE comparison [5] were run under task and information constraints that are not equivalent across methods. In the implementation tested, NetMix2 had a median margin over degree of −0.032 and beat degree in 11 of 24 arms (positive only on the two proximity networks); the GraphSAGE arm was a self-supervised link-prediction model with two-layer mean aggregation, not a supervised driver classifier, and beat degree in 13 of 24 arms. These are implementation-specific exploratory results, not evidence that a method family cannot solve the task.

*Cancer types.* Using NCG known drivers, the global RWR ranking placed a cancer type's driver set higher than degree in 26 of 26 cancer types. That is a gene-level stratified description of one global ranking, not 26 independently trained models or 26 independent validations, and it does not establish a shared pathway mechanism across cancer types. The per-cancer-type pathway landing remains unmeasured because the available per-type catalogues are too small and too sparsely covered by Reactome.

*Temporal labels and sensitivity controls.* The 35/36 positive cells of the exploratory temporal matrix are descriptive. Three exploratory controls bear on the negative Reactome × newest-driver arm: a seed-resampling control (50 effective seed sets per cell), a positive-set-size control that caps each network's positive set to its minimum, and a shared-universe control that restricts every network to the 1,605 shared genes (321 test genes per fold, 40 repeats). Under the shared-universe control, Reactome × newest-driver remains negative (−0.0360) and IntAct is also negative (−0.0150), while the other 22 of 24 shared-universe arms are positive. Under the positive-set-size control, Reactome is negative on IntOGen 2024 (−0.0110) and on newest-driver (−0.0125), with the other 22 arms positive. Under the seed-resampling control, Reactome is the only negative network on the temporal label (−0.0095 ± 0.0116 at α = 0.5), while the other five are positive (+0.0247 to +0.0923). These controls remove evaluation-universe, positive-set-size and single-seed-draw explanations for the Reactome temporal failure and make curator lag a supported explanation among the alternatives tested. They do not measure Reactome curation dates or pathway release times directly, and because the positive-set-size control also turns Reactome × IntOGen 2024 negative, temporal specificity is not established; curator lag is a supported, not proven, explanation.

*DepMap.* The functional layer [32,33] did not adjudicate between RWR and degree at the gene level within the candidate pool, and the published degree figure for that task behaves like a stratum-composition effect. This does not show that there is no gene-level functional signal; it shows that this endpoint, on this candidate pool, could not resolve the comparison.

| Analysis | Unit | Result | Range / detail |
|---|---|---|---|
| Rewiring null (matched T) | 24 arms, B = 98–100 | 22/24 empirical p < 0.05 (BH q < 0.05), 20 of them at the p-value floor; 19/24 standardized distance z > 5 | 2× edge count swaps (pre-registered 10× edge count); 3.5–11.2% residual original edges; z range 0.08–37.3 (median 17.1); null mean −0.0165 to +0.0003, null SD 0.0037–0.0225; 2 non-significant arms both newest-driver label |
| Degree-matched seed null | 24 arms, 100 resamples | 24/24 observed > null; 23/24 z > 5 | z range 3.09–226.9; exception Reactome × newest drivers (z = 3.09, p = 1.0 × 10⁻³); null mean −0.052 to +0.005 |
| Classical baseline family | 24 arms | 19/24 RWR > per-arm strongest baseline; median +0.0461 | closeness − degree 24/24 (median +0.0312); degree strongest in 0/24 arms |
| Nested supervised gain (outer test) | 24 arms × 40 repeats | 18/24 ΔAUROC > 0 and 18/24 split-repeat 95% interval > 0 | median +0.0077, range [-0.0122, +0.0969]; 0/6 newest-driver arms positive |
| Node perturbation (matched k) | 6 arms × 50 folds | margin changes within ±0.021 | hub 5% [-0.0069, +0.0161]; random 5% [-0.0027, -0.0000] |
| H2 provenance (pre-registered grouping) | 11 networks | F = 0.545, permutation p = 0.594 | six-network panel: F = 0.020, p = 0.984 |

**Table 8.** Robustness and exploratory analyses. Intervals and ranges are as defined in Methods; B is the number of random graphs per arm. Two standardized distances appear and are not comparable: the rewiring z uses SD(T_null) of the full-fold mean T across B = 98–100 random graphs (null mean −0.0165 to +0.0003, SD 0.0037–0.0225), whereas the seed-null z uses the SD of the per-resample mean ΔAUROC across 100 resamples (null mean −0.052 to +0.005). Neither is an effect size on a biological scale.

### 3.10 What the evidence supports

Table 9 summarises each claim against the evidence reported here. The strongest supported statement is a retrieval margin of seeded RWR over degree on this fixed panel: it is positive in 23 of 24 arms, has a median of about 0.08 AUROC, and survives the matched rewiring null in 22 of 24 arms. The same-budget analysis shows that this margin corresponds to recovering more catalogue positives at fixed K, not to rediscovering only obscure genes. The supervised and pathway analyses add two qualifications: the increment beyond degree and visibility is small and absent for the newest-driver label, and the pathway signal is sparse, selective and not independent of the catalogue. No analysis in this study establishes new-driver discovery, a provenance effect, a one-dimensional curation structure, a per-cancer-type pathway mechanism or a method-family conclusion.

| Claim | Evidence | Status and remaining interpretation |
|---|---|---|
| RWR beats degree on the fixed panel | 23/24 arms positive; median ΔAUROC +0.081; 23/24 split-repeat intervals above 0; 20/24 gene-cluster intervals above 0; 1 arm significantly negative; 6 arms equivalent to zero at ±0.05 | Supported vs degree in 23/24 arms as a modest retrieval margin; qualified by the baseline-family row below; the pre-registered H1 conjunction is not confirmed |
| RWR beats the strongest classical baseline | 19/24 arms positive; median +0.0461 (range −0.0245 to +0.1229), about 43% smaller than against degree; closeness alone beats degree 24/24 (median +0.0312) | Supported as a smaller increment than the degree comparison suggests; the per-arm strongest comparator is oracle-optimistic, so this is conservative |
| The contribution requires specific wiring beyond the degree sequence | 22/24 arms empirical p < 0.05 (BH q < 0.05), 20 at the p-value floor; 19/24 standardized distance z > 5; both failures on the newest-driver label | Supported in most arms against one configuration-model null; resolution limited (B ≤ 100); topological feature not identified |
| The prior carries predictive information beyond degree and visibility | Nested outer-test gain 18/24 arms (median +0.0077); 0/6 newest-driver arms positive | Supported as a small conditional predictive contribution for established catalogues; no causal bias decomposition |
| The prior adds new driver genes | Same-budget K = 100: 20/24 arms recover more catalogue positives (median +7.2 per fold); RWR-only candidates have median degree percentile 0.815 and 15.6% in the bottom half | Not established: same-budget catalogue retrieval improves, but RWR-only candidates remain mostly high-degree and unvalidated as new drivers |
| The prior has a decisive pathway-level advantage | Common rule: prior makes fewer hit pathways than degree (58.2 vs 84.2 per network for Open Targets all) but a higher share are driver pathways (pooled precision 0.825 vs 0.384); hits in 3/6 networks; random 0 hits | Narrowed to annotation consistency conditional on a hit; not a broad pathway advantage, not independent of the catalogue, not a per-cancer-type mechanism |
| The four catalogues form one curation dimension | Not tested; a label-level difficulty score sharing the RWR outcomes with the response would be in-sample | Not supported and not used as an explanatory decomposition |
| Provenance has no effect | Pre-registered grouping: F = 0.545, p = 0.594 (11 networks); F = 0.020, p = 0.984 (6 networks) | No class effect detectable on a small, unbalanced, confounded panel; not equivalence or invariance |
| Curator lag explains the Reactome temporal failure | Shared-universe control: Reactome −0.0360 and IntAct −0.0150, 22/24 positive; positive-set-size control: Reactome negative on two labels; seed-resampling control: Reactome only negative network (−0.0095 ± 0.0116) | Supported explanation among the tested alternatives (universe, positive-set size, seed draw); curation dates not measured; temporal specificity not established |
| Every cancer type lands on the same signalling axis | A gene-level stratified summary of one global ranking is descriptive in direction (26/26 types) | Not supported as stated; no cancer-type pathway landing was measured |
| External method families fail on this task | NetMix2 median −0.032 and 11/24 arms; self-supervised GraphSAGE 13/24 arms | Implementation- and task-specific exploratory results; no family-level conclusion |
| DepMap provides no gene-level functional signal | The functional endpoint did not resolve scores within the candidate pool | Narrowed: this endpoint on this pool did not adjudicate; not evidence of no functional signal |


**Table 9.** Claim–evidence assessment of this study.

## 4. Discussion

### 4.1 What the benchmark now establishes

A seeded random-walk prior adds a modest and reproducible retrieval margin over a degree-only ranking on the fixed panel studied here. The median arm margin is +0.081 AUROC, with 23 of 24 arms positive; the result is not carried by an equal-degree random graph in 22 of 24 arms, and the same-budget analysis shows that at K = 100 the prior recovers about seven more catalogue positives per fold than degree. These are the results supported by the analyses. They are consistent with the original biological intuition that propagating from known drivers along a network can help rank other genes, and they are also consistent with a much less romantic mechanism: most of the contribution is a re-ordering of high-degree candidates, seeded by known drivers, with publication visibility and catalogue construction contributing to the label side.

The re-ordering is not random. Where RWR produces significant pathway calls, those calls are more often catalogue driver pathways than degree's calls (pooled precision 0.825 versus 0.384 on Open Targets all evidence), and the pathway hits concentrate in Reactome and the STRING networks. However, RWR produces fewer hit pathways than degree. Under common rules, "more" is not supported; what is supported is "more selective conditional on a hit", on a subset of networks, against a catalogue-derived reference. That is an annotation-consistency statement about recovery of existing knowledge, not a mechanism.

The nested supervised analysis gives a similarly bounded answer. In established catalogues, adding the RWR score to degree and publication count improves outer-test AUROC in 18 of 24 arms, but the median gain is only +0.0077 and the newest-driver arms show no gain. This is compatible with the prior carrying a small amount of conditional information about established drivers; it is not compatible with a strong claim that the prior captures biology beyond degree and attention, and it says nothing causal about how much of the degree/visibility association is "bias".

### 4.2 Competing explanations that remain open

Four explanations are consistent with these results and are not separated by the current design. (i) Neighbourhood information: the walk from known drivers brings information about genes near them, over and above degree sequence; the rewiring rejection supports this, but it does not distinguish one-hop, two-hop or global diffusion, and the rewiring null is only one null. (ii) Label and visibility construction: catalogues are curated products, publication count predicts membership, and "driver" labels mix somatic evidence, target–disease association and clinical validity; the nested model conditions on visibility but cannot tell whether visibility is a cause, a consequence of biological importance, or a marker of database accumulation. (iii) Shared knowledge between network construction and labels: Reactome is both a network and the pathway annotation; FunMap uses curated interaction knowledge and proteogenomic data; STRING full includes text-mining; external catalogues such as NCG and CGC share sources with Open Targets. The pathway "landing" and the cross-catalogue agreement therefore partly reflect shared provenance, not independent confirmation. (iv) Coverage and temporal accumulation: networks cover the newest drivers unevenly, Reactome least. The shared-universe control shows that unequal coverage of the evaluation universe does not explain the negative Reactome temporal arm, and the positive-set-size and seed-resampling controls remove positive-set size and single-seed-draw explanations; these controls support curator lag (Reactome knowledge trailing the newer driver catalogue) as the best current explanation among those tested, but curation dates were not measured and the positive-set-size control also turns Reactome × IntOGen 2024 negative. These explanations are not mutually exclusive, and the present analyses do not justify replacing one with another.

### 4.3 Limitations

The network panel is a convenience panel, not a random sample; the provenance classes are small, unbalanced and confounded with construction and coverage, so the H2 null cannot be read as equivalence or as a general statement about molecular layers. The labels are curation products, not ground truth, and the unlabelled background is not a set of confirmed non-drivers. The evaluation is transductive and fixed-learner: the magnitude is specific to RWR at α = 0.5 and does not establish inductive performance on new genes, new networks or new catalogues. The 40 repeats quantify split variability on fixed data, not biological sampling variability. The gene-cluster bootstrap is conditional on fixed scores, the complex-leakage audit covers only annotated complexes, and the label-permutation null calibrates the pipeline rather than proving absence of all leakage. The rewiring null has B ≤ 100 per arm, uses 2|E| swaps rather than the pre-registered 10|E|, and retains 3.5–11.2% of original edges and at least one original neighbour for 46–79% of nodes; it is a partial degree-preserving null, and residual edge sharing biases the null mean upward and the separation conservative. Small p-values are bounded by 0.0099 and the result is model-conditional. The nested supervised model uses one fixed learner and one fixed penalty; the candidate analysis covers K = 50, 100 and 500 only; the pathway analysis uses a single annotation source with nested, overlapping gene sets, no direct seed-enrichment baseline and no per-cancer-type pathway test. The node perturbation protects seeds and test genes and deletes only non-protected vertices, so it does not test all hub-related explanations. Several analyses (same-budget candidates, nested gain, the common pathway rule, node perturbation and the adjusted H2 test) are exploratory and were specified after the original pre-registration; they cannot carry confirmatory weight. Finally, the random scorer produced zero pathway hits under the common rule, so the pathway comparison is effectively between RWR and degree on the networks that reach the hit criterion, not a three-way comparison.

### 4.4 What would change the conclusions

A preregistered, larger panel of networks with a balanced design and an independent measure of edge provenance would give H2 real power. A pathway analysis with a prespecified non-overlapping gene-set collection, a direct seed-enrichment baseline, and a hit rule calibrated for unequal Monte Carlo draws would test whether RWR adds pathway information beyond the seeds themselves. An external validated set of newly discovered drivers, independent of all catalogues used here, would be needed to test discovery. A direct audit of curation dates and pathway release times against driver discovery dates would test curator lag directly rather than by elimination, and a larger temporal panel would test whether the Reactome exception is network-specific. A supervised graph model with the same seeds and labels would separate learner-specific from family-level conclusions. None of these is required to make the present negative and bounded results valid; they are what would be required to support the stronger claims that these data do not establish.

## 5. Conclusion

On the fixed panel studied here, a seeded random-walk prior adds a modest retrieval margin over a degree-only ranking: median ΔAUROC +0.081, 23 of 24 arms positive, and a degree-preserving rewiring null rejected in 22 of 24 arms (20 at the attainable p-value floor). At the same candidate budget it recovers more catalogue positives than degree, while most of its RWR-only candidates remain high-degree genes. The margin is small, learner-specific, label-dependent and absent for the newest-driver label in the nested supervised analysis; its pathway-level expression is a sparse and selective annotation consistency rather than an independent mechanism. Against the strongest classical baseline in each arm (closeness or eigenvector), the median margin is +0.046 (19/24 positive), about 43% smaller than the margin against degree. We therefore recommend the prior as a re-ranker and hypothesis-generating annotation tool for an existing candidate list. We do not recommend it as evidence of new-driver discovery, as a test of provenance effects, or as a standalone pathway-discovery method. The pre-registered H1 conjunction is not confirmed: one arm is significantly negative and only 20 of 24 are positive under the pre-registered gene-cluster interval. The main contribution of this study is to make the boundary of those claims explicit and reproducible.

## Data and code availability

All code, cross-validation splits, result tables, figures and verification outputs are available at https://github.com/lanxin2391/d1-benchmark (release tag `v2.0-rc5`). The pre-registration is archived at Zenodo DOI 10.5281/zenodo.23121762; the pre-registered analysis plan and amendments are documented in the repository. Third-party inputs are public releases: FunMap v1.0 and its Zenodo expression matrices, IntAct 2024-09, STRING v12.0, Reactome content version 86, IntOGen driver releases 2020-02-01 / 2023-05-31 / 2024-09-20, Open Targets Platform 26.06, ClinGen gene–disease validity, the NCG supplementary files, HGNC, NCBI gene2pubmed, ComplexPortal through UniProtKB, and the DepMap CRISPR gene-effect releases.

## Ethics statement

This study re-analyses published, publicly available data and produces no new sequencing, animal or human-subject data. No ethics approval was required.

## Author contributions

Lanxin Cui: Conceptualisation, Methodology, Software (networks and engine), Formal analysis, Visualisation, Writing — original draft, Writing — review and editing. Yujie He: Methodology, Software (labels and splits), Data curation, Formal analysis, Writing — original draft, Writing — review and editing. Honglin Yi: Validation, Investigation, Visualisation, Writing — review and editing. Yujie Lin: Validation, Investigation, Data curation, Writing — review and editing. All authors read and approved the final manuscript.

## Competing interests

The authors declare no competing interests.

## Funding

No specific funding was received for this work.

## Use of AI tools

Large language models were used in three traceable ways: (i) literature triage; (ii) adversarial reading of the manuscript's claims against the repository's result tables and verification outputs; and (iii) assistance with analysis and figure-generation scripts, whose outputs are version-controlled and recomputed by the verification scripts. All reported numbers are produced by the scripts from the input tables and were reviewed by the authors, who take full responsibility for the content.

## References

1. Köhler S, Bauer S, Horn D, Robinson PN. Walking the interactome for prioritization of candidate disease genes. Am J Hum Genet. 2008;82:949–58. doi:10.1016/j.ajhg.2008.02.013
2. Vanunu O, Magger O, Ruppin E, Shlomi T, Sharan R. Associating genes and protein complexes with disease via network propagation. PLoS Comput Biol. 2010;6:e1000641. doi:10.1371/journal.pcbi.1000641
3. Ghiassian SD, Menche J, Barabási AL. A DIseAse MOdule Detection (DIAMOnD) algorithm derived from a systematic analysis of connectivity patterns of disease proteins in the human interactome. PLoS Comput Biol. 2015;11:e1004120. doi:10.1371/journal.pcbi.1004120
4. Kipf TN, Welling M. Semi-supervised classification with graph convolutional networks. International Conference on Learning Representations. 2017. arXiv:1609.02907
5. Hamilton WL, Ying R, Leskovec J. Inductive representation learning on large graphs. Advances in Neural Information Processing Systems. 2017. arXiv:1706.02216
6. Hill S, Gleim S, Kiefer J, Sigoillot F, Loureiro J, Jenkins L, et al. Benchmarking network algorithms for contextualizing genes of interest. PLoS Comput Biol. 2019;15:e1007403. doi:10.1371/journal.pcbi.1007403
7. Wright SN, Colton S, Schaffer LV, Pillich RT, Churas C, Pratt D, Ideker T. State of the interactomes: an evaluation of molecular networks for generating biological insights. Mol Syst Biol. 2025;21:1–29. doi:10.1038/s44320-024-00077-y
8. Guala D, Sonnhammer ELL. A large-scale benchmark of gene prioritization methods. Sci Rep. 2017;7:46598. doi:10.1038/srep46598
9. Boutros PC, Margolin AA, Stuart JM, Califano A, Stolovitzky G. Toward better benchmarking: challenge-based methods assessment in cancer genomics. Genome Biol. 2014;15:462. doi:10.1186/s13059-014-0462-7
10. Schaefer MH, Serrano L, Andrade-Navarro MA. Correcting for the study bias associated with protein–protein interaction measurements reveals differences between protein degree distributions from different cancer types. Front Genet. 2015;6:260. doi:10.3389/fgene.2015.00260
11. Zhang H, Ferguson A, Robertson G, et al. Benchmarking network-based gene prioritization methods for cerebral small vessel disease. Brief Bioinform. 2021;22:bbab006. doi:10.1093/bib/bbab006
12. Shi Z, Lei JT, Elizarraras JM, Zhang B. Mapping the functional network of human cancer through machine learning and pan-cancer proteogenomics. Nat Cancer. 2025;6:205–22. doi:10.1038/s43018-024-00869-z
13. del Toro N, Shrivastava A, Ragueneau E, Meldal B, Combe C, Barrera M, Perfetto L, et al. The IntAct database: efficient access to fine-grained molecular interaction data. Nucleic Acids Res. 2022;50:D648–53. doi:10.1093/nar/gkab1006
14. Milacic M, Beavers D, Conley P, Gong K, Gillespie M, Griss J, Haw R, et al. The Reactome Pathway Knowledgebase 2024. Nucleic Acids Res. 2024;52:D672–8. doi:10.1093/nar/gkad1025
15. Szklarczyk D, Kirsch R, Koutrouli M, Nastou K, Mehryary F, Hachilif R, Gable AL, et al. The STRING database in 2023: protein–protein association networks and functional enrichment analysis for any sequenced genome of interest. Nucleic Acids Res. 2023;51:D638–46. doi:10.1093/nar/gkac1000
16. Szklarczyk D, Nastou K, Koutrouli M, Kirsch R, Mehryary F, Hachilif R, Hu Y, et al. The STRING database in 2025: protein networks with directionality of regulation. Nucleic Acids Res. 2025;53:D730–7. doi:10.1093/nar/gkae1113
17. Seal RL, Braschi B, Gray K, Jones TEM, Tweedie S, Haim-Vilmovsky L, Bruford EA. Genenames.org: the HGNC resources in 2023. Nucleic Acids Res. 2023;51:D1003–9. doi:10.1093/nar/gkac888
18. Seal RL, Braschi B, Gray K, McClay A, Tweedie S, Bruford EA. Genenames.org: the HGNC and PGNC resources in 2026. Nucleic Acids Res. 2026;54:D1098–107. doi:10.1093/nar/gkaf1229
19. O'Leary NA, Wright MW, Brister JR, Ciufo S, Haddad D, McVeigh R, Rajput B, et al. Reference sequence (RefSeq) database at NCBI: current status, taxonomic expansion, and functional annotation. Nucleic Acids Res. 2016;44:D733–45. doi:10.1093/nar/gkv1189
20. Martínez-Jiménez F, Muiños F, Sentís I, Deu-Pons J, Reyes-Salazar I, Arnedo-Pac C, et al. A compendium of mutational cancer driver genes. Nat Rev Cancer. 2020;20:555–72. doi:10.1038/s41568-020-0290-x
21. Ochoa D, Hercules A, Carmona M, Suveges D, Baker T, Malangone R, Lopez J, et al. The next-generation Open Targets Platform: reimagined, redesigned, rebuilt. Nucleic Acids Res. 2023;51:D1353–9. doi:10.1093/nar/gkac1046
22. Rehm HL, Berg JS, Brooks LD, Bustamante CD, Evans JP, Landrum MJ, et al. ClinGen — the Clinical Genome Resource. N Engl J Med. 2015;372:2235–42. doi:10.1056/NEJMsr1406261
23. Sondka Z, Bamford S, Cole CG, Ward SA, Dunham I, Forbes SA. The COSMIC Cancer Gene Census: describing genetic dysfunction across all human cancers. Nat Rev Cancer. 2018;18:696–705. doi:10.1038/s41568-018-0060-1
24. Repana D, Nulsen J, Dressler L, Bortolomeazzi M, Venkata SK, Tourna A, et al. The Network of Cancer Genes (NCG): a comprehensive catalogue of known and candidate cancer genes from cancer sequencing screens. Genome Biol. 2019;20:1. doi:10.1186/s13059-018-1612-0
25. Meldal BHM, Forner-Martinez O, MacDougall J, Su J, Dumousseau M, Duesbury M, et al. The Complex Portal — an encyclopaedia of macromolecular complexes. Nucleic Acids Res. 2015;43:D479–84. doi:10.1093/nar/gku975
26. Benjamini Y, Hochberg Y. Controlling the false discovery rate: a practical and powerful approach to multiple testing. J R Stat Soc Series B. 1995;57:289–300. doi:10.1111/j.2517-6161.1995.tb02031.x
27. Laird NM, Ware JH. Random-effects models for longitudinal data. Biometrics. 1982;38:963–74. doi:10.2307/2529876
28. Schuirmann DJ. A comparison of the two one-sided tests procedure and the power approach for assessing the equivalence of average bioavailability. J Pharmacokinet Biopharm. 1987;15:657–80. doi:10.1007/BF01068419
29. DerSimonian R, Laird N. Meta-analysis in clinical trials. Control Clin Trials. 1986;7:177–88. doi:10.1016/0197-2456(86)90046-2
30. Grover A, Leskovec J. node2vec: scalable feature learning for networks. Proceedings of the 22nd ACM SIGKDD International Conference on Knowledge Discovery and Data Mining. 2016:855–64. doi:10.1145/2939672.2939754
31. Leiserson MDM, Vandin F, Wu HT, Dobson JR, Eldridge JV, Thomas JB, et al. Pan-cancer network analysis identifies combinations of rare somatic mutations across pathways and protein complexes. Nat Genet. 2015;47:106–14. doi:10.1038/ng.3168
32. Tsherniak A, Vazquez F, Montgomery PG, Weir BA, Kryukov G, Cowley GS, et al. Defining a cancer dependency map. Cell. 2017;170:564–76. doi:10.1016/j.cell.2017.06.010
33. Meyers RM, Bryan JG, McFarland JM, Weir BA, Sizemore AE, Xu H, et al. Computational correction of copy number effect improves specificity of CRISPR–Cas9 essentiality screens in cancer cells. Nat Genet. 2017;49:1779–84. doi:10.1038/ng.3984
34. Picart-Armada S, Barrett SJ, Willé DR, Perera-Lluna A, Gutteridge A, Dessailly BH. Benchmarking network propagation methods for disease gene identification. PLoS Comput Biol. 2019;15:e1007276. doi:10.1371/journal.pcbi.1007276
35. Erten C, Houdjedj A, Kazan H. Ranking cancer drivers via betweenness-based outlier detection and random walks. BMC Bioinformatics. 2021;22:62. doi:10.1186/s12859-021-03989-w
36. Phipson B, Smyth GK. Permutation p-values should never be zero: calculating exact p-values when permutations are randomly drawn. Stat Appl Genet Mol Biol. 2010;9:Article 39. doi:10.2202/1544-6115.1585
37. Benjamini Y, Yekutieli D. The control of the false discovery rate in multiple testing under dependency. Ann Stat. 2001;29:1165–88. doi:10.1214/aos/1013699998
38. Freeman LC. Centrality in social networks conceptual clarification. Soc Networks. 1978;1:215–39. doi:10.1016/0378-8733(78)90021-7
39. Bonacich P. Factoring and weighting approaches to status scores and clique identification. J Math Sociol. 1972;2:113–20. doi:10.1080/0022250X.1972.9989806
40. Brin S, Page L. The anatomy of a large-scale hypertextual web search engine. Comput Netw ISDN Syst. 1998;30:107–17. doi:10.1016/S0169-7552(98)00110-X

