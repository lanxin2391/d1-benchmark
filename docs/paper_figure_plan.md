# The paper's figures: the story, the order, and what is missing

**Date:** 2026-12-03
**Why:** the supervisor's 12-2 point -- a reviewer reads the figures first,
so the figures have to carry the argument on their own; the course
reference (`Week11_Real-World Mult-omics Case Study.pdf`) shows what that
means in practice: Fig. 1 is a design schematic, the figure titles are
conclusions, the panels are lettered, and every figure answers one
question.

## 1. The story in one sentence

> A network-topology prior does carry a real increment over the hub
> baseline on curated driver catalogues (median ΔAUROC +0.0809, 23 of 24
> arms positive), but that increment is a **re-ordering of the hub list
> rather than a set of new genes**, it is **robust to perturbation** of
> both the seeds and the map, it **lands on the ERBB2-RAS-MAPK axis** where
> the catalogue's drivers live, and the four catalogues themselves are
> **one curation dimension**, not four independent votes.

## 2. The figure order of the paper

| the paper's figure | what it does | the source |
|---|---|---|
| **Fig. 1** | the study design: the question, the inputs, the locked learner, the endpoint, the seven controls, the landing | **NEW schematic** (`figures/post_defence/25_study_design.png`) |
| **Fig. 2** | the story in one figure: the workflow strip, the headline margin, the pathway landing, the two numbers that bound the claim | **NEW hero figure** (`26_hero.png`) |
| **Fig. 3** | the increment is not degree and not attention: the decomposition (the publication count is the strongest single predictor; the network's own part is 0.586) and the degree-preserving rewiring null (24/24 arms, median z +10.16) | `10_decomposition.png`, `05_rewiring.png` |
| **Fig. 4** | the increment is a re-ordering, not new genes: the textbook drivers the pipeline recovers, and the gene-level case (one driver, six maps) | `20_new_candidates.png`, `14_gene_case.png` |
| **Fig. 5** | the increment is robust: halving the seeds costs 12 % of the margin; deleting the top 10 % of the hubs does not break it (it even rises, +0.081 -> +0.091) | `16_perturbation.png`, `21_node_perturbation.png` |
| **Fig. 6** | the function layer cannot arbitrate: inside the candidate pool every score is at 0.5, and the published "degree 69.2 %" is a stratum-composition effect (the same-layer random pick reaches 81.7-96.6 %) | `02_functional.png` (+ the c24 numbers) |
| **Fig. 7** | the catalogues are one curation dimension: the Jaccard matrix, a fifth catalogue of a different mechanism (the CGC census), and the H2 class test closed by a frozen permutation test | `22_label_dimension.png`, `23_h2_adjusted_test.png` |
| **Fig. 8** | the biological landing: the pathway bubble (the prior's picks concentrate on the ERBB2/RAS/MAPK pathways) and the mechanism map with the named genes | `18_pathway_bubble.png`, **NEW mechanism figure** (`27_mechanism.png`) |
| **Fig. 9** | the increment decays with the catalogue's age but survives it (four generations, 35/36 cells positive) | `12_temporal.png` |
| **Fig. 10** | the external methods: the mutation-first methods do not recover the catalogue positives (HotNet2; NetMix2 re-implemented as a licence-free MILP), and a real GraphSAGE does not rescue the GNN arm | `24_netmix2_milp.png`, `03_mutation_vs_network.png`, `11_graphsage.png` |
| **Fig. 11** | the split design and the permutation audit (the design does not change the verdict; the machine does not manufacture the margin) | `01_split_design.png`, `04_permutation.png` |
| the graphical abstract | the whole story on one page | `15_graphical_abstract.png` (to be redrawn) |
| the supplement | the remaining working figures: the topology suite, the cross-method overlap, the DepMap functional label, the H2 class effect, the label dimension detail, the node perturbation | `06`, `07`, `08`, `13`, `22`, `21` |

The rule: **the main figures carry the argument, the supplement carries the
evidence.** Every main figure must be readable without the text.

## 3. What the reference and the field's papers require of a figure

Checked against `Week11_Real-World Mult-omics Case Study.pdf` and the
downloaded papers (`35_zhang_2021` -- "Figure 1. Benchmarking workflow of
network-based gene prioritization in cSVD"; `42_bashashati_2012` -- "Figure 1
A schematic showing how DriverNet works"; `39_erten_2021` -- "Fig. 1 Main
steps of the BetweenNet algorithm"; `15_bailey_2018` -- "Figure 1. Cancer
driver gene discovery strategy"; `P1_funmap`, `P5_intogen`):

1. **Figure 1 is the design schematic.** In every one of those papers the
   first figure is the workflow. We have none -- the biggest gap.
2. **The title is a conclusion**, not a description of the axes.
   Ours already are; keep it.
3. **Panels are lettered** (A, B, ...) and the caption explains each.
   Ours are lettered from fig16 on; the older ones have a single panel.
4. **The caption carries the numbers and the source**, so the figure is
   self-contained.
5. **One message per figure.** Where two figures say the same thing
   (fig09 the three bars vs fig18 the bubble; fig13 the H2 class medians
   vs fig23 the permutation test) the weaker one moves to the supplement.
6. **A consistent semantic palette** across the whole set: the same
   colour must mean the same method everywhere.
7. **Legible at the final size** (the body text no smaller than 8 pt
   after the figure is placed on the page).
8. **The story order above**, with the schematics in place.

## 4. The semantic palette (to be applied everywhere)

| the series | the colour | where |
|---|---|---|
| the network prior (RWR) | violet `#4a3aa7` | every figure where the prior is a series |
| the degree baseline | blue `#2a78d6` | ditto |
| a random pick | grey `#9aa0a6` | ditto |
| the mutation score | orange `#eb6834` | fig03, fig24 |
| the residual (prior with degree and the publication count removed) | aqua `#1baf7a` | fig10 |
| the publication count | yellow `#eda100` | fig10 |
| the catalogues | IntOGen 2024 = blue, OT all = aqua, OT no-lit = yellow, OT temporal = magenta `#e87ba4` | fig18, fig24 |

Where a figure uses a colour for a different quantity (fig22's label
main effect vs the label-factor share), the caption must say so.

## 5. The three schematics to build

1. **25_study_design.png** -- the "Experimental Design" figure: the
   scientific question, then five boxes (the inputs; the locked learner;
   the endpoint; the seven controls; the biological landing), each with
   the numbers that belong to it.
2. **26_hero.png** -- the story in one figure: (A) the workflow strip,
   (B) the headline margin across the 24 arms, (C) the pathway landing,
   (D) the two bounds on the claim (the function layer, the label
   dimension).
3. **27_mechanism.png** -- the mechanism map: the ERBB2-RAS-MAPK cascade
   drawn with the gene names, the catalogue drivers marked, the prior's
   ranks on each gene, and the statement that 16 of 24 arms carry at
   least four of these genes in the prior's top 1 %.
