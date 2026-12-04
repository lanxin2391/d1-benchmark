# The figure audit: every figure against the checklist

**Date:** 2026-12-04
**The checklist** (from the course reference and the downloaded papers):
the title is a conclusion; the panels are lettered; the axes carry units
and the sample size is stated; a legend whenever there are two or more
series; the caption carries the numbers and the source; one message per
figure; the semantic colour is consistent; the text is at least 8 pt at
the final size; the figures are in the paper's story order; the set
contains the design and mechanism schematics.

## The working figures (27 drawn + the released set `P01`-`P16` in
`figures/post_defence/`)

| # | the figure | the checklist | the action |
|---|---|---|---|
| 01 | the split design | title ok; no units needed; the caption is short | keep (main Fig. 11) |
| 02 | the functional layer | title ok; **the prior is violet but the residual is a second blue** | fix the palette; add "n = 24 arms, 200 folds each" to the caption |
| 03 | mutation vs network | title ok; the colour encodes the universe, not the method -- say so in the caption | keep |
| 04 | the permutation audit | title ok; **the 24 arms are ordered but not labelled** | label the five weak arms; keep (main Fig. 11) |
| 05 | the rewiring null | title ok | keep (main Fig. 3) |
| 06 | the topology suite | title ok; many bars -> needs the method labels | move to the supplement |
| 07 | the DepMap functional label | title ok | move to the supplement |
| 08 | the cross-method overlap | title ok | move to the supplement |
| 09 | the pathway hits (3 bars) | **the same message as fig18 but weaker** | move to the supplement; fig18 replaces it |
| 10 | the decomposition | title ok; the colours are per-figure arbitrary | apply the palette (fig10) |
| 11 | GraphSAGE | title ok | keep (main Fig. 10) |
| 12 | the temporal decay | title ok; **the x-axis is a gap, not a label** -- add the four generation pairs | keep (main Fig. 9) |
| 13 | the H2 class effect | **superseded by fig23** (the frozen permutation test) | move to the supplement |
| 14 | the gene case | title ok | keep (main Fig. 4) |
| 15 | the graphical abstract | **four boxes, no perturbation, no question, no numbers** | redraw (the paper's graphical abstract) |
| 16 | the seed perturbation | title ok; the panels are lettered | keep (main Fig. 5) |
| 17 | the positive controls | title ok; the two panels answer two questions | keep (main Fig. 7) |
| 18 | the pathway bubble | title ok; **no panel letter** | keep (main Fig. 8) |
| 19 | the pathway map | title ok; the layout is a force-directed graph that collapsed | replace by fig27 (the mechanism map) |
| 20 | the gene-level check | title ok | keep (main Fig. 4) |
| 21 | the node perturbation | title ok | keep (main Fig. 5) |
| 22 | the label dimension | title ok | keep (main Fig. 7) |
| 23 | the H2 permutation test | title ok | keep (main Fig. 7) |
| 24 | the NetMix2 arm | title ok; the catalogue colours clash with the method colours | apply the palette (fig24) |
| 25 | the study design | **new**: the question, five boxes, the numbers, the three limits | keep (main Fig. 1) |
| 26 | the hero figure | **new**: the design, the margin, the landing, the bounds | keep (main Fig. 2) |
| 27 | the mechanism map | **new**: the ERBB2-RAS-MAPK cascade with the gene names and the prior's ranks | keep (main Fig. 8B) |

## The gaps the audit exposed -- and what was done about them

1. **No design schematic** -- the single biggest gap, and the one the
   reference examples all have as Figure 1. **Closed:** `25_study_design.png`
   (Fig. 1), a full-page figure: the question, the five boxes with their
   numbers, the landing, and the three things the measurement rules out.
2. **No hero figure** -- no single figure a reviewer can read to get the
   whole argument. **Closed:** `26_hero.png` (Fig. 2).
3. **No mechanism figure with named genes** -- **Closed:** `27_mechanism.png`
   (Fig. 8B), the ERBB2-RAS-MAPK cascade drawn with the gene names, the
   catalogue drivers marked and the prior's rank on each gene.
4. **The colour semantics drift** between figures. **Closed:** one
   semantic palette across the whole set (the purple of the course
   slides): the prior `#6E4799`, the degree baseline `#472B66`, a random
   pick `#A9A4B0`, the catalogues in `#9B7BB5` / `#B76A8A` / `#C9A227` /
   `#C9B2D8`, the grids `#E8E4EE`, the ink `#241F2B`, the muted `#6E6878`.
5. **Two pairs of figures say the same thing** (09 vs 18, 13 vs 23) --
   **Closed:** 09 and 13 are in the supplement, 18 and 23 are in the main
   set.
6. **A few captions omit the sample size** (the number of arms and folds).
   **Closed:** the captions carry the design (the arms, the folds, the
   seeds).
7. **The captions named files on our machine.** **Closed:** the caption
   helper strips the source line; the provenance lives in
   `results/tables/figure_provenance.tsv` and in the manuscript's figure
   legend.
8. **Text overlapping text.** **Closed:** the caption is measured and the
   panels are moved up to make room for it (`finish()` in
   `scripts/make_post_defence_figures.py`); the page-width legibility
   check (`scripts/audit_figure_legibility.py`) reports no figure whose
   text falls below 8 pt.

## The plan

`docs/paper_figure_plan.md` -- the story, the order, the palette and the
three schematics. All of it is built: the schematics as
`25_study_design.png`, `26_hero.png` and `27_mechanism.png`, the
graphical abstract redrawn, the palette applied, the captions rewritten
for a reader and the legibility check run.
