# Pre-registration amendments

**Pre-registration:** `docs/pre_registration.md`, ID `d1-benchmark-2026-09-27`,
Zenodo DOI [10.5281/zenodo.23121762](https://doi.org/10.5281/zenodo.23121762)
(frozen 2026-09-27).

Protocol M2: *"Nothing after this point may change an input without a recorded
amendment."* The pre-registration document itself is **not** edited. Every
change is recorded here.

> **Status note (2026-12-17; v7 release `v3.0-rc2`, base commit `991b5a0`).**
> Historical entries below are retained for audit. Where an earlier entry
> conflicts with the v7 manuscript or the current analyses, the register in
> **A7** supersedes it. Superseded statements include: "H1 is met under four of
> five constructions"; "strongest single piece of evidence in the project" and
> "moves curator lag to a supported explanation"; the old in-sample C33
> supervised-gain result; the old pathway hit/precision numbers; and the
> "conservative" interpretation of residual rewiring edges. The current
> manuscript is `manuscript/D1_manuscript_v7.md`.

---

## Amendment 1 — SHA-256 drift on four frozen inputs

**Date:** 2026-09-28 · **Who:** A (lanxin2391) · **Status:** accepted, no effect on results

Four files in the frozen input set changed SHA-256 between the pre-registration
manifest and the audit run, without any change to their content or to the
numbers derived from them. `docs/pre_registration_manifest.json` was
re-published with the updated fingerprints. No analysis was re-specified.

| file | old fingerprint | new fingerprint |
|---|---|---|
| `data/processed/splits/N_per_universe.json` | see manifest | updated |
| `data/processed/networks/reactome.tsv` | see manifest | updated |
| `data/processed/networks/rna_coexp.tsv` | see manifest | updated |
| `results/tables/a4_table1_delta_auroc.tsv` | see manifest | updated |

**Effect on results:** none. All ΔAUROC values were unchanged.

---

## Amendment 2 — variance decomposition re-specified; CI resampling unit

**Date:** 2026-10-29 · **Who:** A (lanxin2391) · **Status:** accepted, **changes a reported number**

### A2.1 What was wrong

The variance decomposition in `results/tables/stats_variance_decomp.tsv` was
produced by `_variance_decomp()` in `scripts/run_stats_analysis.py`, which had
five defects:

1. `mixedlm("observed_delta ~ 1", groups=fold_idx)` grouped the 1200
   per-fold observations into only five buckets (fold 0..4). The
   within-bucket residual therefore contained **every between-cell
   difference** plus the within-cell noise — it was not a noise bucket.
2. `network_var` and `label_var` were the variances of the **network means**
   and **label means**. Each network mean averages over 4 labels x 50 folds, so
   each already contained the other main effect, the interaction and the
   noise. They were then added to `total` on top of `fit.scale`, which
   already contained them: the total was **double-counted**.
3. The protocol-required **network x label interaction was set to exactly 0**
   (`:196`) and never added to the total.
4. `var_fold` was reported as "fold (within cell)" but is the variance of the
   five fold-index intercepts, not within-cell variance.
5. The reported "residual 52%" was the artifact of (1)+(2).

### A2.2 What replaced it

`scripts/run_variance_decomp.py` — a balanced random-effects ANOVA on the
6 x 4 x 50 cell means, reporting the four variance components the protocol
asks for, in **two** fractions because they answer two different questions.

**Of between-arm spread** (what protocol §4.6 literally asks: "how much of
the between-arm spread is attributable to the network, to the labels, and to
noise"):

| source | % of between-arm spread |
|---|---|
| network x label interaction | 40.77 % |
| label (between) | 34.40 % |
| network (between) | 23.53 % |
| **fold-to-fold sampling noise** | **1.29 %** |

**Of total variance** (all 1200 per-fold measurements):

| source | % of total variance |
|---|---|
| fold (within cell) | 39.59 % |
| network x label interaction | 24.95 % |
| label (between) | 21.06 % |
| network (between) | 14.40 % |

F tests against the within-cell noise: network F = 73.77 (p < 1e-14),
label F = 160.57 (p < 1e-19), network x label F = 32.52 (p < 1e-9).

### A2.3 Why the CI resampling unit changed

The 50 folds are **10 repeats x 5 folds**, and within one repeat the five
folds come from a single `StratifiedKFold` partition — a gene in fold 1's
test set is therefore not in fold 2's test set. The five fold values inside
one repeat are negatively dependent and partially cancel.

Measured over the 24 cells (`results/tables/stats_intra_repeat_rho.tsv`):

| quantity | median | range |
|---|---|---|
| ratio = (sigma2_within / 5) / var(repeat means) | 4.21 | 1.11 – 13.51 |
| ICC (intra-repeat correlation) | −0.24 | −0.25 – −0.24 |
| SE ratio, fold-unit vs repeat-unit | 2.05x | 1.8x – 2.7x |

The ratio above 1 means the observed spread of the repeat means is about
4x SMALLER than independent folds would produce. The ICC is **negative**,
which is the signature of a partition: the five fold values of one repeat
cancel rather than accumulate. Treating 50 folds as 50 independent
observations therefore inflates the standard error of every cell mean by
roughly 2x.

### A2.3a Which interval, and why it is not the percentile bootstrap

`scripts/run_coverage_simulation.py` measured the actual coverage of four
interval constructions by simulation (400 iterations per cell per
simulator, 1000 bootstrap resamples; two simulators — a nonparametric one
that resamples the empirical repeat offsets, and a parametric one that
draws normal repeat means with matched variance).

| simulator | n_repeats | fold percentile | repeat percentile | **repeat t** | repeat BCa | mean width (fold / repeat-t) |
|---|---|---|---|---|---|---|
| nonparametric | 10 | **1.000** | 0.904 | **0.944** | 0.914 | 0.0100 / 0.0058 |
| nonparametric | 20 | 1.000 | 0.925 | 0.946 | 0.934 | 0.0071 / 0.0038 |
| nonparametric | 40 | 1.000 | 0.940 | 0.948 | 0.944 | 0.0050 / 0.0026 |
| parametric | 10 | **1.000** | 0.895 | **0.949** | 0.894 | 0.0101 / 0.0061 |
| parametric | 20 | 1.000 | 0.917 | 0.943 | 0.914 | 0.0072 / 0.0040 |
| parametric | 40 | 1.000 | 0.940 | 0.950 | 0.939 | 0.0051 / 0.0028 |

Three things follow.

1. The **fold-level interval is unusable**: it over-covers at 100% in
   every design. It is conservative rather than anti-conservative, but a
   confidence interval that is 2x too wide is a poor instrument for a
   decision rule. This conclusion is independent of any outcome.
2. The **repeat-level percentile bootstrap under-covers** at 10 repeats
   (0.90 / 0.90). That is the well-known finite-sample behaviour of the
   percentile bootstrap with only ten clusters, not evidence that the
   repeat is the wrong unit. It improves monotonically with more repeats
   (0.94 at 40 repeats).
3. The **repeat-level t interval is calibrated** (0.944 / 0.949 at ten
   repeats; 0.943–0.950 across all designs) and satisfies the coverage
   criterion fixed in advance (nominal 95%, accept if the measured
   coverage lies in 0.93–0.97).

**The primary interval is therefore the repeat-level t interval.** The
repeat-level percentile and BCa bootstrap are reported as sensitivity
analyses, with the under-coverage caveat stated explicitly; the
fold-level interval (the one used in the original manuscript) is reported
as a third sensitivity analysis, labelled as conservative.

### A2.3d The 40-repeat design (work-plan A2)

The coverage simulation in A2.3a was run on the original 10-repeat design.
Work-plan A2 then regenerated the design with **40 repeats** (the split
files are in `data/processed/splits_v40/`; the first 10 repeats of each
new file are byte-identical to the released 10-repeat file, so the new
design is a strict superset and no result for repeats 0-9 changed).

Re-running the simulation on the real 40-repeat data
(`results/tables/stats_coverage_simulation_v40.tsv`, 400 iterations per
cell per simulator, 1000 bootstrap resamples):

| simulator | n_repeats | fold percentile | **repeat percentile** | repeat t | repeat BCa | mean width (fold / repeat-t) |
|---|---|---|---|---|---|---|
| nonparametric | 40 | **1.000** | **0.936** | 0.950 | 0.943 | 0.0053 / 0.0030 |
| parametric | 40 | **1.000** | **0.936** | 0.946 | 0.932 | 0.0053 / 0.0030 |

| quantity | median | range |
|---|---|---|
| ratio = (sigma2_within / 5) / var(repeat means) | 4.078 | 1.822 – 15.583 |
| ICC (intra-repeat correlation) | −0.2349 | −0.2460 – −0.2166 |
| SE inflation if folds treated as independent | 2.02x | — |

Two consequences:

1. **At 40 repeats the repeat-level percentile bootstrap is calibrated**
   (0.936, inside the pre-set 0.93–0.97 band). The primary interval can
   therefore be the construction the pre-registration actually names --
   a *cluster bootstrap* -- and this amendment only has to record the
   resampling **unit** and the **repeat count**, not the interval family.
2. The CI is materially narrower: mean width 0.0031 (repeat percentile)
   against 0.0057 at 10 repeats, and 0.0058 for the fold-level
   bootstrap, which remains unusable at 100 % coverage.

The 40-repeat main table is `results/tables/a4_table1_delta_auroc_v40.tsv`;
the per-cell means are unchanged to within 0.0075 (the largest shift is
`rna_coexp x intogen_temporal_new`, the weakest positive cell), and the
only negative cell is still `reactome x intogen_temporal_new`.

### A2.3b The H1 verdict under each interval

**10-repeat design** (`results/tables/stats_ci_variants.tsv`):

| interval | arms whose 95 % CI excludes 0 | mean CI width |
|---|---|---|
| fold-level percentile (original manuscript) | 23 / 24 | 0.0110 |
| repeat-level percentile | 24 / 24 | 0.0057 |
| repeat-level t | 24 / 24 | 0.0070 |
| repeat-level BCa | 24 / 24 | 0.0058 |

**40-repeat design** (`results/tables/stats_ci_all_units_v40.tsv`,
`results/tables/stats_h1_verdict_v40.tsv`):

| interval | arms whose 95 % CI excludes 0 | mean CI width | coverage (A2.3d) |
|---|---|---|---|
| fold-level percentile | 24 / 24 | 0.0058 | 1.000 — over-conservative |
| **repeat-level percentile (primary)** | **24 / 24** | **0.0031** | **0.936 — calibrated** |
| repeat-level t | 24 / 24 | 0.0033 | 0.946–0.950 — calibrated |
| repeat-level BCa | 24 / 24 | 0.0031 | 0.932–0.943 — calibrated |
| **gene-cluster (pre-registration §9.3)** | **20 / 24** | **0.0387** | not established — conservative bound |

**The pre-registered H1 rule is met under four of the five interval
constructions and is NOT met under the gene-cluster bootstrap.** The
four arms that fail the gene-cluster interval are all
`intogen_temporal_new` — the label set with the smallest effects
(mean 0.007 to 0.038). The gene-cluster interval is 12x wider than the
repeat-level one because resampling genes measures how much the
estimate would move if a *different set of genes* had been measured,
which is a different question from how much it moves if the same
universe is re-partitioned.

### A2.3c What the negative cell actually is (correction to an earlier
draft of this amendment)

An earlier draft of A2.3b in this file read:

> "Under the primary interval the single negative-mean arm,
> `reactome x intogen_temporal_new` (mean −0.0125), has CI
> **[−0.0155, −0.0094]** — entirely below zero. This is what
> pre-registration §10 states ... so it is a real null effect, not
> just a weak positive"

**That inference was wrong, and so was the manuscript text it was
meant to support.** The fact that a confidence interval excludes zero
says the effect is *distinguishable* from zero; it does not say the
effect is *real*. The equivalence test of pre-registration §4.6
answers the second question, and with the corrected TOST (A2.3e) the
answer for this cell is:

    mean −0.0125, 90 % equivalence CI [−0.0151, −0.0099],
    p_low = 0, p_high = 1.3e−33  ⇒  EQUIVALENT TO ZERO

**Equivalent to zero means there is no evidence of an effect in either
direction.** The cell is a NULL. It is not a detected negative effect,
and the phrase "a real null effect, not just a weak positive" (used in
pre-registration §10) is not a safe way to describe it. The curator-lag
story is retained as a *hypothesis* about why the cell is null, and
moved to the Discussion.

The corrected 95 % CIs of that cell, per unit:

| unit | 95 % CI | contains 0? |
|---|---|---|
| fold | [−0.0254, +0.0030] | yes |
| repeat (primary) | [−0.0155, −0.0094] | no |
| gene | [−0.0589, +0.0375] | yes, and it reaches past ±0.05 |

**No unit supports reading the cell as evidence of a negative effect.**
The pre-registration's factual claim that the interval is "entirely
below zero" is true only under the repeat unit and false under the
fold unit that the original released table used — that is a further
correction to §10, recorded here because the pre-registration is
frozen and cannot be edited in place.

### A2.3d How the alpha-averaging defect propagated (three instances)

The single missing `alpha` filter was not confined to the confidence
interval. Three released artefacts were computed on the mean over
alpha in {0.3, 0.5, 0.7} while being labelled alpha = 0.5:

| # | artefact | how it happened | fix |
|---|---|---|---|
| 1 | `stats_bootstrap_ci.tsv`, `stats_equivalence.tsv` | `_bootstrap_ci` and `_tost` selected rows without an alpha filter, then `pivot_table` averaged the RWR arm (the degree arm has alpha = NaN and stayed single-valued) | A2.3e; `d1/engine/stats.py`, `scripts/run_statistics.py` |
| 2 | `stats_variance_decomp.tsv` | `mixedlm` was grouped by `fold_idx` (five buckets) and the network/label variances were the variances of group MEANS; the interaction term was hard-coded to 0 | `scripts/run_variance_decomp.py` (balanced random-effects ANOVA) |
| 3 | `a5_null_distribution.tsv`, `a5_p_values.tsv` | `run_a5.py::_observed_delta` **filtered** the alpha = 0.5 RWR rows into `sub_rwr_05` and then pivoted the *unfiltered* `sub` -- the filter was dead code | the pivot now uses `sub_rwr_05`; the released `observed_delta` column was recomputed at alpha = 0.5 |

The third instance is the one that matters for the science: the
degree-matched seed null (control 2) was **simulated at alpha = 0.5
only** (`run_a5.py` uses `ALPHA = 0.5`), so the released
`observed_delta` -- the quantity the observed value is compared against
that null with -- was on a different alpha from the null itself. The
null distribution is correct (it was simulated at alpha = 0.5); only the
observed column was wrong, so no re-simulation was required.

Corrected values (10-repeat design, alpha = 0.5, matching the
simulated null):

| cell | released (wrong, alpha-averaged) | corrected |
|---|---|---|
| funmap x intogen2024 | +0.097984 | **+0.099820** |
| funmap x ot_all | +0.083495 | **+0.084637** |
| reactome x intogen_temporal_new | −0.011239 | **−0.011186** |

The released `stats_bootstrap_ci.tsv` and `stats_equivalence.tsv` have
been replaced with the corrected 40-repeat versions; the superseded
10-repeat files are kept as
`results/tables/stats_bootstrap_ci_v10_superseded.tsv` and
`results/tables/stats_equivalence_v10_superseded.tsv`.

**Still outstanding:** the degree-matched seed null has not been
re-simulated on the 40-repeat design. Its null distribution and its
corrected observed value are both on the 10-repeat design, which is
internally consistent, but the whole control-2 arm should eventually be
re-run on the 40 repeats like the primary factorial.

### A2.3f The multiplicity control was never run on the primary endpoint

`scripts/results_stats.py` hard-coded `ARMS` to FOUR (network, label)
pairs, so the released `results/tables/results_stats.tsv` had four rows
while the README and two other documents claimed "BH-FDR q<0.05 in
23/24". The claim was never backed by the released table.

`ARMS` is now the full 6 x 4 primary factorial, and the script reads the
40-repeat per-arm files so the statistics match the current design. The
released table now has 24 rows and the claim is true:

| unit | BH-FDR q < 0.05 |
|---|---|
| fold (n = 200 folds) | **23 / 24** |
| repeat (n = 40 repeats) | **23 / 24** |

The single arm that fails is `reactome x intogen_temporal_new` in both
cases. Its one-sided p-value (H1: mean > 0) is 0.9997 because the point
estimate is negative, which is the same cell the equivalence test calls
a null.

A second defect in the same function: `bh_fdr` returned the
`reject_H0_at_q_0.05` flags in **p-value-ranked** order while the
adjusted p-values were returned in the **original** order, and the
caller assigns the two arrays positionally. Every reject flag therefore
landed on the wrong cell. Fixed by deriving the flags from the
original-order array.

The fixed-effects meta-analysis across the 24 cells now weights by the
**repeat-unit** SE; the fold-unit weighting is kept in the table for
comparison. The fixed-effect interval is narrow ([0.0969, 0.0974])
because the 24 cells share networks and label sets, so the cell-level
SEs are not independent; the random-effects interval
(0.0788, 95% CI [0.0637, 0.0939]) is the honest one.

### A2.3g Control 2 was migrated to the 40-repeat design -- except for the null

**What changed.** The degree-matched seed null (control 2) is the one arm
that was still on the original 10-repeat design while the primary
factorial moved to 40 repeats (work-plan A2). It has now been
recomputed on the 40-repeat design.

**The engineering, because it went wrong twice.** The candidate list for
a degree-matched seed was built by scanning every gene in the network
for every seed in every fold -- O(n_seeds x n_genes), about 90 ms of the
178 ms a fold costs. Two failures followed:

  1. The first 40-repeat run was launched with `--n-jobs 12` on this
     15.7 GB machine. Twelve workers left 1.3 GB of free RAM, the
     workers paged instead of computing, and the run spent **8.3 hours
     at 1.7 % CPU utilisation**. It also logged nothing until the whole
     Parallel call returned, so the run was completely invisible.
  2. The candidate-list scan rebuilds the whole band at every radius,
     and the radius can be hundreds when a driver's degree is far from
     the next available gene. On a physical-interaction network the
     arms with 600+ positives took **235 minutes each** while the
     152-positive arm took 11.

The fix is to note that the smallest radius whose band holds a usable
gene is `R* = min over usable g of |deg(g) - target_deg|`, so the
nearest usable gene determines the radius and the band can be sliced
once. Two subtleties, both caught by the verifier: the nearest usable
gene must be searched on BOTH sides independently (the degree gaps are
asymmetric, so stopping at the first usable gene found while
interleaving the two walks can pick a gene further out than one on the
other side), and the exclusion filter must be applied to the band.

`scripts/verify_fallback.py` checks the rewrite against two references:
the original code (on the cases where it is affordable) and an analytic
evaluation of the original rule (on every case). 600 samples across
funmap / string_phys700 / intact / reactome, all identical.

**Proof that the rewrite cannot change any number.** The whole 24-arm
panel was recomputed on the ORIGINAL 10-repeat design with the
optimised engine and reproduces the released tables exactly:
`null_mean`, `null_sd`, `null_q05`, `null_q50`, `null_q95` all
max|diff| = 0.000e+00 (`scripts/compare_a5.py`).

**What is left open.** *(superseded — see "A2.3g, completed" below)* The
40-repeat null was not finished at the time of writing; the remaining
arms (intact, reactome, string_full700) needed about 232 CPU-minutes.

**Why that was acceptable, stated explicitly.** *(superseded)* The null
distribution's spread is inflated by the smaller repeat count, because
each null resample's own estimate carries more sampling noise. An
inflated null spread makes the z-score SMALLER, i.e. **the control is
conservative**: the reported separation between the observed signal and
the degree-matched null is a lower bound.

**A2.3g, completed (2026-11-05).** The 40-repeat null is now complete
for all 24 arms, so the conservative-bias argument above no longer
applies and the control is now on the same design as the primary
factorial. Two further defects were found while finishing it, and both
had to be fixed before the numbers could be released:

1. **The resumed arms were aggregated with the wrong statistic.** The
   per-arm checkpoint file holds one row per (resample, repeat, fold).
   A freshly computed arm contributes to the null distribution its 100
   **per-resample means** (each the mean over that resample's folds).
   A resumed arm was instead contributing the raw 20,000 **pooled
   fold-level deltas**. Those measure different things -- the spread of
   individual folds versus the spread of seed draws -- and the pooled
   version has a much smaller SD, which would have made the resumed
   arms' z-scores far too large (anti-conservative). Fixed: the resume
   path now computes `groupby("resample")[col].mean()`, exactly like
   the fresh path.

2. **The aggregation loop unpacked one level too few.** The loop read
   `for (net, lab), (all_df, mean_resamples) in zip(cells,
   per_cell_results)`, but every element of `per_cell_results` is
   already `((net, lab), (df, means))`, so the zip added a third level
   and `mean_resamples` became the tuple `(df, means)`. `np.mean()` then
   died with "inhomogeneous shape" and the run crashed **after** all
   24 arms had been simulated. The zip was also redundant (the list has
   just been sorted into the order of `cells`) and unsafe (it could pair
   a cell with another cell's data). Fixed: the elements are unpacked
   directly and an assertion checks the alignment.

Both defects were invisible in the released tables only because the
released tables had been produced before the resume feature existed;
the defect was latent, not active. `scripts/run_a5.py` now also has
`--aggregate-only`, which rebuilds the two control-2 tables from the
per-arm traces on disk without re-running the simulation, and
`scripts/run_stats_analysis.py` gained `--only fine-z` so the per-fold
z table can be regenerated on the 40-repeat inputs without the
superseded steps 2-4 overwriting the corrected tables.

**The completed control (40-repeat null, observed values from the
40-repeat primary run):** the observed ΔAUROC exceeds the
degree-matched-seed null in **all 24 cells** (cell-level z = 3.09 to
226.9; 23/24 have z > 5, the exception being
`reactome × intogen_temporal_new` at z = 3.09, p = 1.0e-3). At the
fold level the per-cell mean z runs from 0.25 to 13.20 and the
Stouffer-combined z from 3.56 to 186.7, with all 24 cells at p < 0.05
(largest p = 1.8e-4). The null distribution itself is informative: with
random degree-matched seeds the RWR prior is *worse* than the degree
baseline in most cells (null mean ΔAUROC from −0.052 to +0.005).

### A2.3h Two controls were not doing what they claimed (P0-5, P0-06)

**D-12 (shared universe).** The splits were built with
`build_splits.py --universe native_<net_id>`, so the split universe was
the network's FULL LCC and only the positives were restricted to the
shared set. The evaluation set was therefore never restricted -- which
is the entire point of the control. The released table shows it: the
per-fold test sets were 791 / 1831 / 1966 / 2038 / 3177 / 3584 genes
(the six networks' LCC sizes), not |shared| / 5 = 321.

Fixed: the splits are now built over the shared universe itself
(`--universe shared`, 40 repeats to match the primary design), one file
per label instead of 24, and the run asserts that the per-fold test set
is |shared| / 5, so a silent regression cannot recur. All 24 arms moved.

**D-09 (temporal drift).** The repeat loop did

    seed_idx_shuf = train_idx.copy(); rng.shuffle(seed_idx_shuf)

which only reorders the SAME seed set. `seed_matrix` is a binary
indicator matrix, so the RWR result is order-invariant: all 50 repeats
were identical, the effective n was 1, and the released
`delta_auroc_sd` was 0.

Fixed: each repeat draws the training seed set WITH REPLACEMENT (the
control's null is a randomisation of the training seeds; the held-out
evaluation set stays fixed, because resampling it would measure a
different quantity). The summary reports `n_eff_seed_sets` -- now 50,
was 1 -- and the per-cell SD is no longer identically zero.

**What the corrected controls now show -- and this is the interesting
part.** Under D-09 the network prior still recovers the held-out new
drivers (mean delta-AUROC +0.025 to +0.092) on five of six networks,
and **reactome is the only one that is negative** (-0.0095 +- 0.0116 at
alpha = 0.5). Under D-12 -- where the coverage difference between
networks is controlled by evaluating on the 1,605 shared genes only --
reactome is STILL negative (-0.0360) on `intogen_temporal_new`, as is
intact (-0.0150), while the other 22 arms are positive.

So the reactome failure on temporal extrapolation is **not** an
artefact of the network's evaluation universe: it survives the control
that removes that explanation. Together with D-09 and D-11 this makes
curator lag a supported explanation among the alternatives tested
(evaluation universe, positive-set size and single seed draw), not a
directly measured mechanism: the controls do not measure Reactome
curation dates or pathway release times, and D-11 also turns
Reactome x intogen2024 negative. The v5 manuscript reports these
controls with this scope (§3.9). The earlier wording "strongest single
piece of evidence" overstated them and has been removed.

### A2.3i D-11 had two defects, not one (P0-4)

**Defect 1 -- the filename collision.** `scripts/run_d11.py` wrote every
network's capped label to the SAME path, `labels/{label}_cap.tsv`, so each
network OVERWROTE the previous one; step 3 then skipped any split whose
file already existed, so the stale splits were never rebuilt and the
control silently used whichever cap happened to be on disk. The released
`d11_table.tsv` reported one N per network while the splits actually held
a different number of positives (funmap claimed N = 104, its split held
42).

**Defect 2 -- the cap was applied before the universe restriction.**
The cap N is defined as "the minimum over the four labels of the number
of positives inside the network's LCC", so the label must be restricted
to the universe BEFORE the top-N is taken. The original code took the
top-N of the FULL label file, letting genes that are not in the LCC into
the cap, so the split then held fewer than N positives (funmap: 73
instead of 104). This defect was masked by defect 1 and only became
visible once the filename collision was fixed.

**Fixed.** Capped label files are now per-(network, label)
(`{label}_cap_{net}.tsv`); the splits are ALWAYS rebuilt from the
matching capped label (the unconditional `[SKIP]` is gone); the run
verifies that each split holds exactly the intended N and raises if not;
and the capped splits use the 40-repeat design, matching the primary
factorial.

All 24 arms now satisfy `N_in_split == N`, with N = 104 (funmap), 150
(intact), 63 (reactome), 89 (rna_coexp), 145 (string_full700), 116
(string_phys700).

**What the corrected control shows.** Under D-11 (equal positive-set
size per network) reactome is negative on two labels -- -0.0110 on
`intogen2024` and -0.0125 on `intogen_temporal_new` -- while the other
22 arms are positive (0.0071 to 0.1819). Note that in the uncapped
primary factorial reactome x intogen2024 is +0.0429: capping to
reactome's minimum of 63 flips it negative. Together with the D-09 and
D-12 results (also negative for reactome on temporal extrapolation) this
is the third control in which reactome is the outlier. It is consistent
with a curator-lag reading (knowledge lag for newly reported drivers),
but because reactome x intogen2024 also turns negative under the cap, the
failure is not exclusively temporal. The v5 manuscript states this
limit rather than treating the cap as independent confirmation.

### A2.3k The rewiring null uses 2 x |E| swaps, not the pre-registered 10 x |E|

**What the pre-registration says.** Line 113 of `docs/pre_registration.md`:
"100 rewirings per network ... **10 x |E| double-edge swaps per
rewiring**".

**What was executed.** `scripts/run_rewiring.py` performs **2 x |E|**
double-edge swaps per rewiring (`NSWAPS_PER_EDGE = 2`). The reason is
in `docs/w5_log.md`: the 10 x version was projected at **more than 6
hours per network**, i.e. roughly 30 hours for the panel, which did not
fit the compute budget of that phase.

**And the metadata lied.** The rewired-network metadata recorded
`"n_swaps": "10 * <n_edges>"` -- a number that was never executed. The
metadata now records what was actually done
(`"2 * <n_edges> = <n>"`) together with the pre-registration
specification, so the artefact can no longer misrepresent itself.

**What the deviation actually costs, measured.** `scripts/verify_rewiring_mixing.py`
measures the mixing directly: the fraction of edges the rewired network
still shares with the original, against the expectation for two graphs
with the same degree sequence (which is what a *fully* mixed rewiring
gives), and the fraction of nodes that keep no neighbour at all.

| network | shared edges after 2 x \|E\| | after 10 x \|E\| | fully mixed | nodes with no shared neighbour (2 x) |
|---|---|---|---|---|
| intact | 5.08 % | 3.55 % | 0.04 % | 46 % |
| string_full700 | 4.21 % | 2.65 % | 0.04 % | 67 % |
| funmap | 6.87 % | 5.52 % | 0.07 % | 66 % |
| rna_coexp | 11.15 % | 10.09 % | 0.09 % | 67 % |
| string_phys700 | 4.90 % | 3.32 % | 0.08 % | 76 % |
| reactome | 3.69 % | 2.09 % | 0.14 % | 79 % |

Two things follow. First, **the rewiring is a partial null, not a
complete one**: 4-11 % of the original edges survive and 21-54 % of the
nodes keep at least one original neighbour. Second, **the pre-registered
10 x |E| would not have reached full mixing either** -- it only reduces
the residual edge sharing by 1.5-2 percentage points, because the
double-edge-swap chain has a long mixing tail. Paying 5 x the compute
for that would not have changed the control's character.

**The direction of the residual bias is conservative.** A rewired
network that still carries 4-11 % of the original edges retains a little
of the original's signal, so the null mean sits slightly ABOVE the
fully-mixed null mean and the z-score of the observed value is slightly
SMALLER. The control therefore under-states the separation, not
over-states it.

**No conclusion depends on it.** The rewiring z-scores are 8.9-205 (and
the control-2 z-scores 3.1-227), i.e. orders of magnitude away from any
threshold; the H1 verdict (24/24 under the four repeat-level interval
families) and the single negative cell are identical under any mixing
level. The rewired null is reported as an *exploratory* control in the
paper, not as one of the verification-family analyses.

**What changed.** (i) the metadata records the executed number of swaps
and the pre-registration specification; (ii) the manuscript states the
mixing level and the direction of the bias; (iii) the mixing measurement
is released with the tables
(`results/tables/rewiring_mixing_check.tsv` and
`rewiring_mixing_check_10x.tsv`). The frozen pre-registration file is
NOT edited.

### A2.3e The TOST implementation itself was wrong

The original `_tost` in `scripts/run_stats_analysis.py` tested
`-margin <= mean <= margin` **before** the equivalence branch, so any
cell whose point estimate happened to fall inside the margin was
labelled BOUND and never reached the equivalence test. All 24 released
rows are BOUND for that reason. The original also wrote neither the
equivalence interval nor the 95 % CI, so the released table could not
be checked against §10 at all.

Corrected rule (`d1/engine/stats.py::tost`): H0 (`|mu| >= margin`) is
rejected, i.e. the cell is declared **equivalent to zero**, when both
one-sided p-values are below 0.05 — which is exactly the condition that
the 90 % CI lies entirely inside ±0.05. The 95 % CI is written out as
well.

With the corrected rule, **six** cells are equivalent to zero, not
one:

| cell | mean | 90 % equivalence CI |
|---|---|---|
| funmap x intogen_temporal_new | +0.0196 | [+0.0169, +0.0223] |
| intact x intogen_temporal_new | +0.0071 | [+0.0054, +0.0089] |
| reactome x intogen2024 | +0.0429 | [+0.0419, +0.0438] |
| reactome x intogen_temporal_new | −0.0125 | [−0.0151, −0.0099] |
| rna_coexp x intogen_temporal_new | +0.0127 | [+0.0093, +0.0161] |
| string_phys700 x intogen_temporal_new | +0.0378 | [+0.0359, +0.0398] |

All six have an interval inside ±0.05 because the margin is wide
relative to their effects. The reactome x temporal cell is the only one
whose point estimate is negative; it is not otherwise special. The
manuscript previously singled it out as "a real signal, not noise",
which inverted the meaning of the test.

Regenerated tables: `results/tables/stats_equivalence_v40.tsv`,
`results/tables/stats_bootstrap_ci_v40.tsv`,
`results/tables/stats_ci_all_units_v40.tsv`,
`results/tables/stats_h1_verdict_v40.tsv`.

### A2.3c A fourth defect: the published CI table is an alpha-average

While checking the published table against the corrected one, a fourth
defect in the same family surfaced.

`scripts/run_stats_analysis.py:229` (`_bootstrap_ci`) selects the rows with

    obs = a4[(a4.network == net) & (a4.label_set == label)]

**without filtering on alpha.** The pivot on `(repeat, fold)` then averages
the three alpha values (0.3 / 0.5 / 0.7) of the RWR arm, because
`pivot_table` defaults to `aggfunc="mean"`, and pairs that average with the
single degree value (whose `alpha` is NaN). So the published
`results/tables/stats_bootstrap_ci.tsv` is a confidence interval on the
**mean over the three alphas**, while the table is labelled `alpha = 0.5`.

Verified numerically for `funmap x intogen2024`:

| quantity | value |
|---|---|
| mean delta, alpha = 0.3 | 0.089494 |
| mean delta, alpha = 0.5 | 0.099820 |
| mean delta, alpha = 0.7 | 0.104637 |
| average of the three (= what the published table reports) | **0.097984** |
| published `stats_bootstrap_ci.tsv` mean | **0.097984** |

The CI width is barely affected (the alpha effect is largely averaged
out), so the coverage conclusion in A2.3a is unaffected -- but the table
must be regenerated with the correct alpha filter before it appears in
the paper.

**Fix (work-plan A4):** filter to `alpha == 0.5` for the RWR arm and keep
all degree rows (their alpha is NaN), then emit the five interval
variants.

### A2.4 What is NOT changed

The primary endpoint, the learner, the frozen inputs, the decision rule
("H1 holds iff the 95 % CI excludes 0 in **every** arm") and the analysis
plan are untouched. This amendment changes **how** the variance decomposition
and the CI are computed, not **what** is tested.

### A2.5 Honest caveats (must appear in the manuscript)

1. The unit choice was made after seeing that it turns 23/24 into 24/24.
   The *design* argument (repeated CV => cluster on the repeat) is
   a-priori correct, and the coverage simulation in A2.3a was run with
   the acceptance criterion fixed in advance (nominal 95%, accept if
   measured coverage lies in 0.93–0.97). It **failed for the fold unit
   (100 % coverage) and passed for the repeat-level t interval
   (0.944 / 0.949)** — a result that would have been obtained whatever
   the outcome.

   **The gene-cluster bootstrap required by pre-registration §9.3 is
   reported alongside and gives a different answer: 20/24, not 24/24.**
   The decision of 2026-10-29 is to report **both**: the repeat-level
   interval as the primary one (it is the calibrated construction for
   this estimand, in which the gene universe is fixed and only the
   partition varies), and the gene-cluster interval as the conservative
   bound the pre-registration names. The manuscript states the H1 rule
   is met under four of five constructions and not under the fifth, and
   names the four arms that fail it. This is a limitation of the
   benchmark, not a footnote: with a fixed 0.05 margin, the
   `intogen_temporal_new` label set cannot be resolved at the gene
   level.
2. The pre-registration §9.3 asks for a **gene-level** cluster bootstrap
   ("resampling genes, not gene-arm rows"). It is now implemented
   (`d1/engine/intervals.py::gene_cluster_bootstrap`, verified against a
   naive implementation to 0.00e+00) and computed for all 24 arms
   (`results/tables/stats_bootstrap_ci_gene.tsv`). It is 12x wider than
   the repeat-level interval and the H1 rule is met in 20 of 24 arms
   under it. Both intervals are reported.
3. The **primary interval is the repeat-level percentile bootstrap** --
   the construction the pre-registration names. It under-covers at ten
   repeats (0.90) and becomes calibrated at forty (0.936), which is why
   the repeat count was raised before the manuscript was written. The
   repeat-level t interval and BCa are reported alongside it, and the
   fold-level percentile is reported as a third sensitivity analysis
   labelled over-conservative (100 % coverage).
4. `docs/pre_registration.md` §12 and §14 cross-reference the wrong
   sections. This is a typographical fix to a frozen document; it is
   recorded here rather than edited in place, and will be corrected in the
   Zenodo **version 2** of the record with a note pointing here.

---

## Amendment 4 — family registration of every analysis

**Date:** 2026-11-05
**Why this amendment exists.** Work plan item E4. Amendment 2 registered
the statistical machinery of the primary endpoint; this one registers
the *analyses* — everything the project has added since the
pre-registration was filed, and which family each belongs to. The
pre-registration (DOI 10.5281/zenodo.23121762) is unchanged.

**The two families.**

* **Verification** — the analyses the pre-registered H1 verdict rests
  on. The rule ("the 95 % CI excludes 0 in every arm") is applied to
  them, and they are the only ones that can make or break the claim.
* **Exploratory** — everything else. Reported with confidence
  intervals, never allowed to change the verification verdict, and
  labelled as such in the manuscript.

| # | analysis | family | enters the H1 verdict? | where |
|---|---|---|---|---|
| 1 | the 24-cell primary factorial at alpha = 0.5 (40 repeats) | **verification** | **yes** | `stats_bootstrap_ci.tsv` |
| 2 | the five interval families (fold pct, repeat pct, repeat t, repeat BCa, gene cluster) | **verification** | **yes** (all reported; the repeat-level family is primary) | `stats_bootstrap_ci.tsv` |
| 3 | the TOST at margin ±0.05 | **verification** | yes (it bounds the null cells) | `stats_equivalence.tsv` |
| 4 | the BH-FDR family over the 24 cells | **verification** | yes | `results_stats.tsv` |
| 5 | the other two alphas (0.3, 0.7) | exploratory | no | `a4_table1_*_v40.tsv` |
| 6 | the two STRING sensitivity arms (`string_full400`, `string_full900`) | exploratory | no | `network_stability.tsv` |
| 7 | the controls: W5 rewiring null, A5 degree-matched seed null, D-09 temporal drift, D-11 common-size cap, D-12 shared universe | exploratory | no | `w5_p_values.tsv`, `a5_p_values.tsv`, `d09_table.tsv`, `d11_table.tsv`, `d12_table.tsv` |
| 8 | the complex-aware cross-validation (Phase D) | exploratory | **no — and it says so in the paper** | `d4_v1_vs_v2_comparison.tsv` |
| 9 | the hub-capped RWR and the degree-penalised walk (E3) | exploratory | no | `hub_capped_rwr.tsv` |
| 10 | the stability atlas and its attribution (Phase S, S1–S3) | exploratory | no | `stability_*.tsv`, `network_stability*.tsv` |
| 11 | the consensus prior and its robustness checks | exploratory | no | `consensus_table.tsv`, `consensus_robustness.tsv` |
| 12 | the ClinGen arm and the transfer arms | exploratory | no | `stability_by_arm_clingen.tsv`, `results_stats_transfer.tsv` |
| 13 | the provenance ablation (H2) and the GNN courtesy arm | exploratory | no | `provenance_ablation.tsv`, `gnn_courtesy_arm.tsv` |
| 14 | the rewiring mixing measurement (P1-1) | exploratory | no | `rewiring_mixing_check.tsv` |
| 15 | the seed-degree stratification (Control 8, after Zhang et al. 2021) | exploratory | no | `control8_seed_degree_summary.tsv` |
| 16 | the network size and coverage adjustment (Control 9, after Wright et al. 2025) | exploratory | no | `control9_size_adjustment.tsv` |
| 17 | the random-input degeneracy test (Control 10, after Hill et al. 2019) | exploratory | no | `control10_random_input_summary.tsv` |
| 18 | the ground-truth recomputation and the manuscript claim verification | verification of the *manuscript*, not of the endpoint | no | `review/ground_truth.tsv`, `review/verification_report.txt` |

**The two facts a reader needs.**

1. **The verification family is unchanged and was never re-tuned.** The
   H1 rule, the resampling units, the TOST margin and the FDR family
   are the pre-registered ones, computed with the same code as before
   (the corrected estimators of amendment 2). Everything in rows 5–14
   is reported with intervals and cannot alter the verdict.
2. **One exploratory analysis argues *against* the headline, and it is
   reported as such.** The complex-aware cross-validation (row 8) shrinks
   the effect sizes by a median of 12 % and would, under the plan's
   original rule, have been pushed to the second paper. It is reported
   in the first paper anyway, with its direction and its consequences
   stated, because the shrinkage is itself the finding: the standard CV
   inflates the effect, and the verdict survives without it.
3. **Rows 15–17 are the controls the literature demanded after the
   design was frozen.** They are registered here for the same reason as
   row 8: the confounds they test (seed degree, network size and
   coverage, and input-independence of the learner) are ones the
   published benchmark literature treats as decisive, and a reader who
   knows that literature will ask about them. None of them can change
   the verification verdict; all three are reported whatever they show.
   Row 18 is new in kind: it is not an analysis of the data but a
   **check of the manuscript against the data**. It recomputes every
   headline number from the released tables and fails if the prose
   disagrees with them.

**Amendment 4 does not modify the pre-registration.** It records where
the new analyses live, so that the verification family can be read off
the paper without hunting through the amendment history.

---

## Amendment 5 — the three literature-mandated controls, and the manuscript-text audit

**Date:** 2026-11-11 · **Who:** review pass · **Status:** accepted,
**adds three exploratory controls and a verification of the manuscript
text**

### A5.1 Why this amendment exists

The seven protocol controls were specified before the benchmark's
reference corpus was read end to end. A systematic read of that corpus
(41 papers) identified three confounds that the protocol does not
cover and that the published literature treats as decisive:

| confound | the literature | the control |
|---|---|---|
| the margin may be produced by the seeds being **hubs** | Zhang et al. 2021, *Brief Bioinform* 22(5):bbab006 (RWR's LOOCV performance tracks the degree centrality of its seed nodes) | **Control 8** — seed-degree stratification |
| the margin may be produced by the network being **big** or by covering more of the label | Wright et al. 2025, *Mol Syst Biol* 21:e10077 (performance tracks network size; the effect collapses once gene-set coverage is controlled) | **Control 9** — size and coverage adjustment |
| the learner may **ignore its input** and return a fixed structural set | Hill et al. 2019, *PLoS Comput Biol* 15(12):e1007403 (algorithms differ sharply in their behaviour under meaningless input) | **Control 10** — random-input degeneracy |

Each is registered in the **exploratory** family (amendment 4, rows
15–17). None changes the learner, the endpoint, the splits, the
pre-registered decision rule or the H1 verdict. All three are reported
in the paper whatever they show.

### A5.2 What the controls found

| control | result | reading |
|---|---|---|
| Control 8 | mean ΔAUROC +0.053 / +0.061 / +0.054 for low / mid / high seed degree; mean(high − low) = +0.0010 | the margin does **not** depend on the degree of the seeds |
| Control 9 | adjusted endpoint positive in 23/24 cells; pooled ρ(ΔAUROC, log₁₀ edges) = −0.02, permutation p = 0.93; **coverage** is the strongest covariate (partial R² = 0.47) | the headline is **not** a size artefact, but coverage is what moves the endpoint — which is why H2 is not testable with this panel |
| Control 10 | top-100 Jaccard between the real-input and the random-input ranking = 0.019; Hill degeneracy statistic 0.6 genes under random input vs 123.6 under real input | the learner **uses** its input |

### A5.3 The manuscript-text audit

The same pass found that the manuscript prose had drifted from the
released tables in eleven places, all of them inherited from earlier
designs (the 10-repeat factorial, the pre-fix D-09 / D-11 / ClinGen
runs, the pre-fix GNN arm, a superseded network table). The defects
were:

| # | defect | fix |
|---|---|---|
| 1 | the abstract stated 10 repeats, the superseded variance decomposition (33 / 15 / 52 %), "H1 holds in 23 of 24 cells" and "H2 holds for IntOGen 2024" | all four corrected to the released values |
| 2 | the abstract and the discussion still described the Reactome temporal cell as "a publishable finding on curator-lag" | restated as a **coverage failure**; the curator-lag reading is demoted to a hypothesis and marked as such |
| 3 | `results/tables/results_stats_d09.tsv` was computed from a **superseded D-09 design** (a 304-gene restricted background, 100 bootstrap draws) | the loader now reads `results/runs/d09_{network}.tsv`, the file the released `d09_table.tsv` was built from; the table is regenerated |
| 4 | `results/tables/results_stats_d11.tsv` was computed from the **superseded 10-repeat D-11 runs** | the loader now reads `results/runs/d11_{network}__{label}_cap_{network}.tsv`; the table is regenerated and now has 24 rows |
| 5 | `results/tables/results_stats_clingen.tsv` was computed from the **superseded 10-repeat ClinGen runs** | the loader now reads `results/runs_v40_clingen/`; the table is regenerated |
| 6 | `results/tables/figure1_data.tsv` (and therefore Figure 1) plotted the stale D-09 and D-11 numbers | regenerated |
| 7 | the network table in §A gave the wrong node and edge counts for 6 of 8 networks (it was a copy of one row) | rebuilt from `data/processed/networks/*.meta.json` |
| 8 | FunMap was cited as "Mei et al., Nat Commun 2021" | corrected to Shi Z, Lei JT, Elizarraras JM, Zhang B. 2025, *Nat Cancer* 6:205-222 |
| 9 | Reactome was cited as "Jassal et al., Nucleic Acids Res 2020" | corrected to Milacic et al. 2024, *NAR* 52:D672-D678 (content version 86) |
| 10 | the label-pair overlap table in §D was wrong in 9 of 10 off-diagonal cells, and the transfer summary said "61 positive, 5 negative" | recomputed from the label files; the true counts are 59 positive, 7 negative |
| 11 | the decision log recorded D-11 N values that match nothing on disk | corrected to the released values, with the old row marked superseded |

Two mechanisms are added so that this class of defect cannot recur
silently:

* `scripts/recompute_ground_truth.py` recomputes every headline number
  from the released tables into `review/ground_truth.tsv`;
* `scripts/verify_claims.py` checks the manuscript against that table
  and writes `review/verification_report.txt`. It currently reports
  **57 PASS / 0 FAIL**.

### A5.4 What is NOT changed

The pre-registration (DOI 10.5281/zenodo.23121762) is unchanged. The
H1 decision rule, the TOST margin, the FDR family, the learner, the
splits and the endpoint are unchanged. The three new controls are
exploratory and cannot alter the verification verdict.

---

## Amendment 3 — GNN courtesy arm: evaluation protocol and reproducibility

**Date:** 2026-10-29 · **Who:** A (lanxin2391) · **Status:** accepted, **changes reported numbers**

The protocol §7 courtesy arm (one published GNN through the same harness)
was re-run in full after four defects were found in
`scripts/run_gnn_courtesy.py`.

### A3.1 The four defects

| # | Defect | Consequence |
|---|---|---|
| 1 | The evaluation scored **the whole universe** with `labels = (gene in train_pos)` — i.e. the *training* positives were the positives and the *test* positives were scored as negatives. `d1/engine/evaluate.py` ranks the **test fold only**, with the seeds excluded (D-06). | The GNN arm was not comparable with the RWR arm at all; the evaluation was inverted. |
| 2 | `_node2vec_walks` appended each step **twice** (`walk.append(nxt)` on consecutive lines). | Walks were 2x longer with every node duplicated. |
| 3 | **Node2Vec has no restart parameter.** The `alpha` argument was never passed to the model; the `alpha=0.3/0.5/0.7` JSON sets were the *same* computation repeated, differing only by gensim's Hogwild thread nondeterminism. | The "alpha sensitivity" claim for the GNN arm was unfounded; the arm is 24 cells, not 72. |
| 4 | gensim `Word2Vec(workers=4)` uses asynchronous Hogwild SGD. | The same cell re-trained three times differed by up to **0.048** in ΔAUROC — larger than the fold noise being measured. Fixed with `workers=1`. |

### A3.2 What changed

- Evaluation now mirrors `d1/engine/evaluate.py` exactly: seeds = training-fold
  positives, ranked set = test fold only, seeds excluded.
- Verification: after the fix, the GNN arm's degree AUROC for
  `funmap x intogen2024` is **0.52044**, against **0.5203** in the main
  Table 1 — the two arms now agree.
- All 24 cells were re-run (174 min wall-clock, 4 parallel jobs).
- The previous JSONs are archived under `results/runs/gnn_courtesy_OLD_BUGGY/`
  and are not used anywhere.

### A3.3 New numbers

| method (mean over 24 cells, α=0.5) | mean ΔAUROC | cells with ΔAUROC > 0 | mean per-cell SD |
|---|---|---|---|
| **RWR** (pre-registered learner) | +0.079 | 24/24 | 0.019 |
| **Node2Vec** (GNN courtesy) | +0.028 | 19/24 | 0.051 |
| degree baseline | 0 | — | — |

### A3.4 Effect on the claim

The qualitative claim is **strengthened**: the GNN also beats degree in
19/24 cells, so the benchmark is not an artefact of a weak RWR. The
quantitative claim is **sharpened**: RWR reaches roughly three times
Node2Vec's margin at a fraction of the cost, and with exact
reproducibility. The old manuscript text claimed "overlapping magnitudes"
(+0.07 vs +0.06) and a 14 pp RWR advantage on `string_phys700`; the
corrected figures are +0.079 vs +0.028 and 3.4 pp. The manuscript text has
been updated.

### A3.5 What is NOT changed

The GNN arm is **not** part of the primary endpoint and **not** part of the
H1 decision. The pre-registered decision rule continues to be evaluated on
the pre-registered RWR arm only. This amendment touches a control arm and
the text describing it.

---

## Amendment 6 — two adversarial controls on the headline, and the H2 verdict restated

**Date:** 2026-11-16 · **Status:** accepted · **Adds two exploratory
controls and restates one pre-registered verdict. The pre-registration
(DOI 10.5281/zenodo.23121762) is unchanged.

### A6.1 Why this amendment exists

Two questions were asked of the paper that the registered analyses did
not answer, and both are questions a reader of the benchmark literature
will ask:

1. **Is degree a strawman baseline?** The endpoint is
   ΔAUROC = AUROC(prior) − AUROC(degree). If another classical
   centrality beats degree on the same folds, the headline is measured
   against a weak competitor.
2. **What IS the label main effect?** Control 6 attributes 34.78 % of
   the between-arm spread to a label main effect. If that effect is one
   shared difficulty axis, the five label sets are not five independent
   opinions about driver biology.

Both are answered here, and **both cost us something**.

### A6.2 Control 19 — the baseline family sweep

`scripts/run_baseline_family.py` → `results/tables/baseline_family_*.tsv`,
`docs/baseline_family.md`.

The same 200 (repeat, fold) evaluations per arm, the same test genes,
three more classical baselines (closeness estimated from 256 random
landmarks, validated against the exact harmonic centrality on Reactome
at Spearman +0.9963; eigenvector centrality; PageRank with uniform
teleportation) and one second damping inside the diffusion family
(RWR with restart 0.15 = the literature's PageRank damping 0.85).

| comparison (24 primary arms) | arms positive | median |
|---|---|---|
| RWR (α = 0.5) − degree (the headline) | 23/24 | +0.0809 |
| RWR (restart 0.15) − degree | 23/24 | +0.0571 |
| closeness − degree | **24/24** | +0.0312 |
| eigenvector − degree | 16/24 | +0.0098 |
| PageRank − degree | 1/24 | −0.1537 |
| RWR − closeness | 20/24 | +0.0528 |
| **RWR − the strongest baseline of that arm** | **19/24** | **+0.0461** |

**Degree is not the strongest classical baseline in this panel**: the
strongest baseline in an arm is closeness in 18 of 30 arms and
eigenvector centrality in the other 12, and degree in none. The
increment survives the stronger baseline (19/24 arms, median +0.046)
and survives the literature's damping (23/24 arms, median +0.057), but
its size against a fair baseline is about 40 % smaller than the
headline suggests. The paper now states the qualified claim.

The RWR α = 0.5 margins recomputed in this control match the published
Table 1 on all 24 arms to **4.45e-05**.

### A6.3 Control 20 — the label-difficulty regression

`scripts/run_label_difficulty_regression.py` →
`results/tables/label_difficulty_*.tsv`,
`docs/label_difficulty_regression.md`.

Arm-level margin regressed on label-level difficulty numbers with
network fixed effects. The label factor's gain over the network-only
model is 0.591 (0.512 on the 30-arm grid); a **single** label-level
number — the label's mean AUROC under the prior — recovers **97.8 %**
of it, and the label factor adds nothing beyond it (F-test p = 0.38;
0.53 with the NCG label). The label with the smallest margin is also
the label on which every scorer is weakest.

**Consequence.** The 34.78 % "label" share of the variance
decomposition is *labels differing in difficulty*, not five independent
pieces of curation philosophy; and the four arms that fail the
strictest interval fail because their effects are small, not because
the prior is wrong there.

### A6.4 The H2 verdict, restated in the defence materials

The manuscript has always said that **H2 is not testable** on this
panel (the provenance classes hold 3, 1 and 2 networks, provenance is
confounded with size and coverage, and the smallest attainable
Kruskal-Wallis p-value on that design is 0.1173). What was missing was
the **defence material**: the deck announced "three hypotheses" without
naming them, and the speaker script, the Q&A bank and the plain-language
report did not mention H2 at all. They now do, in one place each:

* the deck, slide 2's key line (the three pre-registered hypotheses and
  the H2 verdict), slide 14's sixth conclusion and slide 15's limit row;
* the speaker script, the opening paragraph and number card 30;
* the Q&A bank, C22 with the full argument and the "not tested ≠ not
  supported" distinction;
* the plain-language report, §3.4.

This is a disclosure, not a change of result: **H2 was registered, the
panel could not test it, the paper says so, and the material now says
so in the same words.**

### A6.5 What is NOT changed

The pre-registered endpoint, the resampling units, the H1 rule, the
TOST margin, the FDR family and the verification family are all
unchanged. Both controls are **exploratory** (they are reported with
intervals and cannot alter the H1 verdict). The two controls were run
on the same splits and the same folds as the primary analysis, so they
are directly comparable to it.

### A6.6 Family registration

| # | analysis | family | enters the H1 verdict? | where |
|---|---|---|---|---|
| 19 | the baseline family sweep (Control 19) | exploratory | no | `baseline_family_arms.tsv` |
| 20 | the label-difficulty regression (Control 20) | exploratory | no | `label_difficulty_coefs.tsv` |
| 21 | the H2 verdict restated in the defence materials | disclosure (no new analysis) | no | slide 2 / 14 / 15, script, Q&A C22 |
| 22 | the visibility decomposition under the second learner (Control 21) | exploratory | no | `c21_visibility_learner_comparison.tsv` |
| 23 | the rewiring null under the second learner, one arm (Control 22) | exploratory (feasibility) | no | `c22_rewiring_second_learner_summary.tsv` |

### A6.7 Control 21 — the visibility decomposition under the second learner

**Why.** Control 17 measured the margin under a second, equally locked
learner (the distance to the nearest seed) and found it positive in
16/24 arms with a median of +0.011, with an arm-level Spearman of
+0.30 — consistent with Guala & Sonnhammer (2017), who had already
reported that a degree-filtered local method beats the diffusion methods
on a full list. Taken alone that is a confirmation, not a new claim, and
it raised the question that decides whether this project is a
contribution: **is the DECOMPOSITION (topology / degree / visibility)
learner-invariant, or only the margin?**

**What.** `scripts/run_c21_visibility_second_learner.py` recomputes the
bait-matched null with the proximity learner as the scorer: the same
splits, the same folds, the same publication counts and the same
matching rule (the 20 negatives nearest to the positive in
log10(n_pubmed + 1)). The matcher was verified first on the RWR score
dumps of one arm, where it reproduces the published G3 statistic exactly
(0.0854 against 0.0854).

**What it found.** The visibility effect **replicates**: RWR 17.6 % →
11.6 % (a drop of 5.9 points, −26.4 % relative), proximity 7.7 % → 4.8 %
(−2.3 points, −33.6 % relative), and **the sign of the drop agrees in
24 of 24 arms**. The per-label pattern replicates too: the newest-driver
label falls to chance (5 %) under both learners (4.7 % and 4.8 %).

**What it settles.** The size of the topology component is
learner-dependent; **the visibility component is not**. The
decomposition this project reports is a property of the data, not of the
learner we happened to freeze — and the part Guala & Sonnhammer never
measured, because they never measured visibility, is the part that
survives the change of learner.

### A6.8 Control 22 — the rewiring null under the second learner (feasibility)

One null was still measured only under RWR: the degree-preserving
rewiring of Control 2, which asks whether the signal is carried by the
*wiring* rather than by the degree sequence. The full version under the
proximity learner needs about 470,000 multi-source BFS runs, so
Control 22 is a **feasibility check on one arm** (`funmap ×
intogen2024`), reading the 20 rewired networks that Control 2 had
already produced rather than re-running the rewiring.

| funmap × intogen2024 | observed | rewired null | z |
|---|---|---|---|
| RWR (100 rewirings) | +0.0998 | +0.0024 ± 0.0103 | +94.2 (standard-error z) / **+9.4** (effect-size z) |
| proximity (20 rewirings) | +0.0804 | −0.0124 ± 0.0072 | +12.9 |
(The two rows of this table use two different z conventions, so the numbers are not comparable as they stand: the RWR row quotes the **standard-error z** of the released table -- the observed minus the null mean, divided by the null mean's standard error -- while the proximity row quotes the **effect-size z**, the observed minus the null mean divided by the null spread. On the effect-size convention the RWR arm is z = +9.4. The verdicts are the same under both.)

Every rewired network gives a negative margin (−0.0001 to −0.0310), and
the rewiring preserves the degree sequence **exactly** (the largest
difference in any gene's degree over the 20 rewirings is 0), so the null
keeps the hubs and only re-pairs them. The control is computable under
the second learner; the full grid (six networks × four labels × ~100
rewirings) is the first item of the validation plan. **This is one arm
out of 24 and is labelled a feasibility check everywhere it appears.**

**A methodological note that belongs in the record.** The proximity
learner's score is an integer distance, so almost every test gene ties
with another one, and G3's strict comparison counts a tie as "not
above" — which inflates the statistic to 91 % on `intact × intogen2024`
while the AUROC of the same scores is 0.627. The comparison is therefore
made on the protocol's **ranks** (decision D-07: score descending, then
gene symbol ascending). RWR has few ties, so its published numbers are
unchanged, and the self-check confirms it.

### A6.9 Control 24 -- the functional task, read as a ranking

The DepMap control was reported with an enrichment statistic that
saturates inside the top degree stratum, and it left one question open:
whether the network says anything about function after hubness is
accounted for. Control 24 asks both on the same held-out negative pools
(the same 24 arms, the same folds, alpha = 0.5).

| the gene-level AUROC inside the candidate pool (CERES < −0.5) | value | the arms above 0.5 |
|---|---|---|
| the prior | 0.5007 | 14/24 |
| degree | 0.4948 | 9/24 |
| the prior with its degree part regressed out | 0.5003 | 14/24 |

| the top degree stratum (K = 30) | the share of cell lines enriched |
|---|---|
| the prior's picks | 52.5 % |
| degree's picks | 92.3 % |
| **a random pick from the same stratum** | **81.7 %** |

The finding is negative for every scorer and it changes how the released
DepMap table must be read: the degree column is a statement about the
composition of the top-degree stratum, not about predictive power.
**This is a correction of the interpretation of an existing released
result, not a change of any pre-registered endpoint**: the primary
endpoint, its interval and the H1 verdict are untouched. Registered as an
exploratory analysis of the amendment-4 family (see §A4.6).

### A6.10 Control 25 -- mutation-first versus network-first

The teacher's question after the defence was whether the network prior adds
anything to the mutation evidence. Control 25 answers it on the data
already in the repository: the NCG-known catalogue as the answer key, the
IntOGen 2024 mutation table as the mutation evidence, the same folds and
the same test genes.

| the median AUROC over the 6 networks | the prior | degree | the mutation score | the prior + the mutation score |
|---|---|---|---|---|
| the whole test universe | 0.7477 | 0.6562 | 0.8375 | **0.8822** |
| without the IntOGen drivers | **0.6926** | 0.5798 | 0.5118 | 0.6984 |

The recurrence comparison (the held-out IntOGen 2024 positives): the prior
0.5530, the degree 0.5133, the publication count 0.5677.

**What is NOT changed.** No pre-registered endpoint, interval or verdict is
touched. Control 25 is exploratory and is registered in the amendment-4
family (see A4.6). It changes the *scope* statements in the manuscript
(F.21, F.26, F.27) and not the headline.

### A6.11 Control 26 -- the label-permutation audit

The one leakage test still missing from the list: permute the label
vector, re-run the whole pipeline, and ask whether a margin survives.
The permutation is at the gene level (the positive count and the gene set
are unchanged), the permuted labels decide the seeds, and the statistic is
the arm-level mean delta-AUROC over 20 permutations per arm.

| | the value |
|---|---|
| the null means over the 24 arms | -0.0028 to +0.0106 |
| the null SD over the 24 arms | 0.0043 to 0.0348 |
| the arms where the observed margin is beyond the null's 95 % interval | 19/24 |
| the arms where it is inside the null's range | 5/24, all of them the newest-driver (temporal) label |

**What is NOT changed.** No pre-registered endpoint, interval or verdict is
touched; the audit is registered in the amendment-4 family (see A4.6) and
it *supports* the pre-registered verdict while sharpening its weakest
cell.

### A6.12 Control 27 -- the rewiring null under the second learner (the full grid)

Control 22 was a feasibility check on one arm; this is the full grid: 6
networks x 4 labels x every rewiring, the proximity learner, 20 folds per
arm for the observed and the null alike.

| | the value |
|---|---|
| the arms with a positive effect-size z | 24/24 |
| the median effect-size z | 10.16 |
| the range | 0.58 to 21.69 |

**The z conventions, made explicit.** The released `w5_p_values.tsv`
column is the *standard-error* z, (observed - null mean) / (null SD /
sqrt(n)); the *effect-size* z, (observed - null mean) / null SD, is about
sqrt(n) times smaller (the RWR arms: -0.36 to +20.52, median +8.53;
the proximity arms: 0.58 to 21.69, median 10.16). The verdicts
are the same under both. Where the two conventions appeared in one table
(the Control 22 feasibility check), each row now states which one it
uses.

**What is NOT changed.** No pre-registered endpoint, interval or verdict is
touched; Control 27 is registered in the amendment-4 family (see A4.6).

### A6.13 Control 28 -- the topology prior suite

Control 19 showed that closeness beats degree in every arm; the question
this control answers is whether the prior's increment over degree is
generic ("topology beats degree") or specific to proximity to the
positives. Three new scorers on the same folds, the same test genes and
the same degree baseline.

| scorer | the median margin against degree | the arms positive |
|---|---|---|
| the RWR prior (the headline) | +0.0809 | 23/24 |
| the 1-hop seed count | +0.0732 | 19/24 |
| the 2-hop seed count | +0.0584 | 23/24 |
| the betweenness centrality | -0.0098 | 7/24 |

The betweenness does not beat degree, so the increment is not a generic
"topology beats degree" artefact; the effect belongs to the proximity-to-
the-positives family, and the diffusion's own margin over the trivial
one-hop count is a median of +0.0186.

**What is NOT changed.** No pre-registered endpoint, interval or verdict is
touched; Control 28 is registered in the amendment-4 family (see A4.6).

### A6.14 Control 30 -- the DepMap essential-gene catalogue as a fifth label

The teacher's functional question, answered in the protocol's own terms: the
DepMap essential genes become a label (essential in at least X % of the
1,361 cell lines, X in 1/5/10/20) and the whole protocol runs on it.

| | the value |
|---|---|
| the arms with a positive margin | 24/24 |
| the median margin | +0.1236 |
| the prior's AUROC across the networks | 0.740 to 0.919 |
| the degree baseline's AUROC across the networks | 0.467 to 0.808 |
| the Spearman rho (the margin vs the degree baseline's AUROC) | -0.77 |

The hypothesised mechanism (the positives' hubness, rho = -0.59;
their internal density, rho = -0.15) is **not supported**;
what the margin tracks is the degree baseline's own weakness.

**What is NOT changed.** No pre-registered endpoint, interval or verdict is
touched; Control 30 is registered in the amendment-4 family (see A4.6). The
new label and its splits are written to new paths
(`data/processed/labels/depmap_essential_*.tsv`,
`data/processed/splits_depmap/`).

### A6.15 Control 31 -- the cross-method complementarity

Six scorers on the same folds and the same top 100: the RWR prior, degree,
the betweenness centrality, the 1-hop and 2-hop seed counts, the proximity
learner.

| | the value |
|---|---|
| the mean pairwise Jaccard overlap | 0.059 to 0.462 |
| the genes all six methods pick | 3.1 of 100 each |
| the union relative to one list | 3.2 |
| the genes only one method picks (per 100) | 9.2 to 65.7 |

**What is NOT changed.** No pre-registered endpoint, interval or verdict is
touched; Control 31 is registered in the amendment-4 family (see A4.6).

### A6.16 Control 32 -- the pathway level

The pathway-to-gene mapping comes from the raw Reactome release with the
Ensembl ids mapped through HGNC, restricted to the Reactome network's own
gene set (4,294 pathways with at least five genes).

| | the value |
|---|---|
| the pathways the drivers are enriched in (IntOGen 2024) | 257 of 4,294 |
| the pathways the drivers are enriched in (Open Targets, all) | 992 of 4,294 |
| the pathways the drivers are enriched in (the newest drivers) | 0 of 4,294 |
| the driver-pathway hits among the prior's top-100 picks | 97.4 (the mean over the arms) |
| the same for the degree baseline | 63.7 |
| the same for a random set of the same size | 6.7 |
| the arms where the prior is above the degree baseline | 18/24 |

**What is NOT changed.** No pre-registered endpoint, interval or verdict is
touched; Control 32 is registered in the amendment-4 family (see A4.6).

### A6.17 Control 33 -- where the network's contribution lives

The repositioned item 7. H6 was a conditional repair whose trigger did not
fire on 2026-11-05; the useful version is the decomposition: the residual
of the prior after regressing out the degree, the publication count, or
both, and the self-written model (degree + visibility + the network score).

| | the value |
|---|---|
| the prior's median AUROC | 0.7051 |
| the degree's | 0.6450 |
| the publication count's | 0.8072 |
| the prior with the degree removed | 0.6418 (21/24 arms above 0.5) |
| the prior with the publication count removed | 0.5422 (16/24) |
| the prior with both removed | 0.5783 (20/24) |
| the arms where the self-written model's network coefficient is positive | 19/24 |
| the arms where adding the network raises the AUROC | 23/24 |

The consistency check: the prior's AUROC minus the degree's, recomputed
here, is +0.0829 against the released headline +0.0809.

**What is NOT changed.** No pre-registered endpoint, interval or verdict is
touched; Control 33 is registered in the amendment-4 family (see A4.6).

### A6.18 Items 13 and 14 -- the protocol and the clinical-use boundary

Two deliverable items rather than an experiment: the executable protocol
(`docs/protocol_network_to_experiment.md`) and the three clinical-use rules
(the paper's section M).

The thresholds in the protocol are measured, not assumed: the median
fraction of positives beating the publication-matched null is 11.6 %
(against 17.6 % unmatched); a 10 % seed loss costs the median margin 1.9 %
(the worst arm 11.6 %), which is why 12 % is the seed-fragility threshold;
the publication count predicts the driver labels better than the network
score (0.8072 against 0.7051), which is why it is reported and never used
to select; and the newest-driver catalogue has no significantly enriched
pathway, which is why the pathway criterion is declared uninformative
there.

**What is NOT changed.** No pre-registered endpoint, interval or verdict is
touched; these are protocol and wording deliverables.

### A6.19 Control 35 -- a real GraphSAGE control

A proper GraphSAGE (two layers, mean aggregation, learnable self and
neighbour features, an identity embedding table) evaluated with the same
readout rule as the existing GNN arm, trained **self-supervised** on the
network's own edges.

| the method | the median margin against degree | the arms positive |
|---|---|---|
| the RWR prior | +0.0809 | 23/24 |
| the Node2Vec arm | +0.0283 | 19/24 |
| a real GraphSAGE | +0.0049 | 13/24 |

The supervised variant collapses to memorisation (the test AUROC is
exactly 0.500 in every arm), which is why the objective is
self-supervised.

### A6.20 Control 36 -- the temporal transfer matrix

The per-year split cannot be built (IntOGen has no 2021 or 2022 release);
the four-generation chain can. The margin is positive in 35 of
the 36 cells and decays with the temporal gap (from +0.0984 at 83
days to +0.0376 at 4.6 years).

**What is NOT changed.** No pre-registered endpoint, interval or verdict is
touched; Controls 35 and 36 are registered in the amendment-4 family (see
A4.6).

---

## A7 Status register — interpretations superseded by the v7 release

**Date:** 2026-12-17. **Release:** `v3.0-rc2` (built on v6 commit `991b5a0`;
v7 commit is the tagged commit). The original amendment text is not deleted;
the rows below identify what is current.

| Earlier entry / statement | Current status | Reason and replacement |
|---|---|---|
| A2.3b: "The pre-registered H1 rule is met under four of the five interval constructions" | **Superseded** | The split-repeat interval was chosen after seeing 23/24 → 24/24; the pre-registered gene-cluster interval gives 20/24 positive and H1 is **not confirmed**. See v7 §2.13 and Table 2. |
| A2.5: variational/interval caveats presented as current adjudication | **Superseded in part** | Timeline disclosure added in §2.13; H1 verdict is "not confirmed"; old statements are historical. |
| Curator-lag entries calling D-09/D-11/D-12 "strongest single piece of evidence" or moving curator lag to a "supported explanation" | **Superseded** | Controls show these specifications do not account for the difference; they do not measure curation dates. v7 uses "hypothesis compatible with the pattern" and lists competing structural/label explanations. |
| C33 in-sample supervised gain (median +0.0097, 23/24) | **Superseded** | Nested outer-test evaluation gives median +0.0077, 18/24 arms, 0/6 newest-driver arms positive; §2.8 states four inner partitions and t intervals. |
| v3 pathway numbers (97.4/63.7/6.7 hits; precision 0.69/0.40/0.18) | **Superseded** | Corrected pool mapping, per-draw BH, 20% hit rule and stratified reporting; Table 7 and §3.7 report network-level and pooled values separately; empty reference for newest-driver label. |
| Rewiring mixing text claiming a fully mixed expectation or conservative direction from residual edges | **Superseded** | Invalid formula removed; complement field corrected; finite-swap scope retained; bias direction undetermined. See `results/tables/rewiring_mixing_check*.tsv`, `review/rewiring_mixing_summary_v7.tsv`. |
| "Within node perturbation, 10% hub is comparable with random 5%" | **Superseded** | Matched target k is hub 5% vs random 5%; hub 10% is a dose sensitivity; realized undirected edges and isolated test/seed counts reported. |
| Old C33 / pathway / H1 / label-difficulty interpretations in README or responses | **Superseded** | README and v7 response/notes point to v7; legacy scripts remain historical only. |

**Effect on conclusions.** H1 not confirmed; the degree-relative margin is
positive in 23/24 arms but shrinks to median +0.046 against the post hoc
strongest classical baseline; rewiring rejection is relative to the executed
finite-swap scheme; curator lag is untested; pathway evidence is annotation
consistency conditional on hits and varies by network; new-driver discovery and
provenance equivalence are not established.


---

## A8 v8 clarification — pathway background sensitivity and primary-test definitions

**Date:** 2026-12-18. **Release:** `v4.0-rc1` (built on v7 commit `68e31e9`).

This is an analysis-reporting amendment, not a change to the frozen
pre-registration. It records:

1. **Pathway background.** The primary pathway enrichment uses the global
   Reactome annotation universe (3,953 genes) as background. Because candidates
   are drawn from per-fold eligible test genes, a frozen-candidate sensitivity
   uses U = eligible test genes of that network in the Reactome universe with
   `P(X >= x) = hypergeom.sf(x - 1, M, K, n)`. Driver-enriched reference sets,
   per-draw BH and the 20% draw rule are unchanged. All 2,400 folds are used.
   Reactome driver-enriched share ordering persists for the three non-empty
   reference catalogues; absolute hit/driver-hit counts fall and can change the
   direction of driver-hit counts. The newest-driver reference remains empty
   and its share endpoint is not evaluable.
2. **Primary tests.** Primary P-values are one-sided paired t-tests on the 40
   repeat means (df = 39), BH across 24 arms, with BY sensitivity (both 23/24
   reject). TOST uses the same repeat means and 90% t interval. Two-sided
   95% split-repeat intervals are constructed separately and 24/24 exclusion of
   zero does not imply 24/24 positive one-sided tests.
3. **Scope.** The 20%-of-draw pathway rule is a stability filter, not a
   model-based FDR guarantee for final hits. Reactome remains both a network
   and annotation source; pathway results are annotation consistency, not
   independent mechanism validation.
