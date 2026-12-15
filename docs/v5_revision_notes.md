# v5 revision notes (15 December 2026)

v5 responds to the post-v4 consistency review. No scientific result table was
recomputed except for adding the verification artifacts; the changes are to
version pinning, verification, wording, citations, figure layout and
presentation.

## Version pinning and verification

- The v4/v5 artifacts were first archived at tag `v2.0-rc1`; after the post-v5
  corrections below they are archived at tag `v2.0-rc2` (annotated, unsigned). The v3 snapshot `cafdc382...` was never tagged;
  the manuscript no longer claims a `v1.0-rc16` tag.
- `scripts/recompute_ground_truth_v5.py` recomputes 95 headline quantities
  from `results/tables/v4_*.tsv` into `review/ground_truth_v5.tsv` and
  `review/ground_truth_v5.json`.
- `scripts/verify_v5_claims.py` checks `manuscript/D1_manuscript_v5.md`
  against that ground truth, checks that old wording/numbers do not appear in
  the abstract, audits citations both ways and confirms every figure exists.
  Report: `review/verification_report_v5.txt` (81 PASS / 0 FAIL after the post-v5 corrections; 53 PASS / 0 FAIL at the earlier v2.0-rc1 commit).
- Legacy `scripts/verify_claims.py` and `scripts/verify_report.py` are kept
  for the v3 tables and explicitly marked as not used for v5 in README and
  in manuscript §2.14.

## Wording and table changes

- H1 is now stated as **not confirmed**: 23/24 arms positive under the
  split-repeat interval, 20/24 under the pre-registered gene-cluster
  interval, one arm significantly negative, six arms equivalent to zero at
  ±0.05. The phrase "partially supported" was removed from the main text.
- "Repeat-level" intervals are renamed **split-repeat intervals** throughout;
  table notes state that they reflect split-to-split variability only and do
  not include gene sampling, label uncertainty or measurement error.
- The rewiring null now reports its resolution: 20 of the 22 significant arms
  are at the attainable p-value floor (17 at 0.0099 with B = 100, 3 at
  0.0101 with B = 98); two are at 0.0396; null mean range −0.0165 to +0.0003
  and SD range 0.0037–0.0225 are in Table 7 and the text; z is called a
  standardized distance, not an effect size.
- Table 4 rows are ordered @50, @100, @500; the column name says
  "split-repeat 95% interval > 0".
- The definitional sentence "none was in the top 1% by degree" was removed
  from §3.3.
- Title changed from "beyond node degree" to "over a degree baseline".
- Abstract shortened to about 300 words with Background / Methods / Results /
  Conclusions labels.
- Funding placeholder replaced with "No specific funding was received for
  this work." Authors should confirm this statement before submission.

## Citations

- Reference 25 is now the ComplexPortal paper (Meldal et al. 2015), cited in
  §2.5 for complex-aware splits; the unrelated OpenML reference was removed.
- Added numeric citations for HGNC [17,18] and RefSeq [19] in §2.2;
  [27,29] random-effects; [26,37] multiplicity; [36] add-one p-value;
  [30] node2vec; [31] HotNet2; [32,33] DepMap; [5] GraphSAGE.
- Citation audit in `verify_v5_claims.py` passes: every reference is cited
  and every citation has a reference entry.

## Figures

- `scripts/make_v5_figures.py` redraws all three figures into `figures/v5/`
  with shared legends placed outside the data regions; labels in Fig. 2B are
  two-line tick labels and are not clipped. Figure 1 is no longer embedded in
  Results: all three figures and legends are now grouped under **Figures** at
  the end of the manuscript.
- Figure 2 y-axis/caption call z a standardized distance; Figure 3 uses a
  shared legend above the two panels, so no legend overlaps a bar.
- `manuscript/D1_manuscript_v5.md` uses repository-relative figure paths.

## Deliverables

- `manuscript/D1_manuscript_v5.md`
- `manuscript/D1_manuscript_v5.docx`
- `figures/v5/*.png`
- `review/ground_truth_v5.tsv`, `review/ground_truth_v5.json`,
  `review/verification_report_v5.txt`
- `docs/response_to_reviewers_v5.md`

---

## Post-v5 review corrections (same v5 manuscript, archived at tag v2.0-rc2)

The v5 manuscript was revised in place after a consistency review found three
things present in the repository but missing from, or contradicted by, the
manuscript.

### 1. Archived temporal controls D-09, D-11 and D-12

- D-09 (seed resampling with replacement; 50 effective seed sets), D-11
  (equal positive-set size cap) and D-12 (1,605-gene shared universe, 321 test
  genes per fold, 40 repeats) are now reported in §3.9 and referenced in §3.1
  and §4.3.
- D-12: Reactome × newest-driver = −0.0360 and IntAct × newest-driver =
  −0.0150; the other 22/24 shared-universe arms are positive.
- D-11: Reactome is negative on IntOGen 2024 (−0.0110) and newest-driver
  (−0.0125).
- D-09: Reactome is the only negative network on the temporal label
  (−0.0095 ± 0.0116 at α = 0.5); the other five range from +0.0247 to +0.0923.
- Scope word used consistently in manuscript and archive: curator lag is
  **a supported explanation among the alternatives tested** (evaluation
  universe, positive-set size and single seed draw), not a directly measured
  mechanism; because D-11 also turns Reactome × IntOGen 2024 negative, temporal
  specificity is not established. The over-strong phrases "strongest single
  piece of evidence in the project" and "moves curator lag ... to a supported
  explanation" were removed from `docs/pre_registration_amendments.md`.

### 2. Classical baseline family (Control 19)

- §2.4 now describes the exploratory baseline family; a new Table 4 in §3.1
  reports closeness, eigenvector, PageRank and the per-arm strongest baseline.
- Closeness beats degree in 24/24 arms (median +0.0312); the per-arm strongest
  classical baseline is closeness in 15/24 arms and eigenvector in 9/24 (degree
  in none). RWR beats that strongest baseline in 19/24 arms, median +0.0461
  (range −0.0245 to +0.1229), about 43% smaller than the +0.0809 margin against
  degree. RWR vs closeness: 20/24, median +0.0528. RWR (restart 0.15) vs
  degree: 23/24, median +0.0571.
- The Abstract, Results, Discussion, Table 9 (claims) and Conclusion all state
  the qualified effect size. The per-arm strongest comparator is selected on
  observed performance and is therefore oracle-optimistic/conservative.

### 3. Rewiring swap deviation and mixing diagnostics

- §2.7 and §4.4 now state that random graphs used 2|E| swaps per rewiring, not
  the pre-registered 10|E| (Amendment A2.3k).
- After 2|E| swaps, 3.5–11.2% of original edges remain (2.0–10.1% after 10|E|;
  0.04–0.14% under full mixing), and 46–79% of nodes keep at least one original
  neighbour (63–89% after 10|E|). Residual sharing biases the null mean upward
  and the observed-versus-null separation is conservative (understated).
- The rewiring null is described as a partial degree-preserving null; it is
  reported as exploratory, not a verification-family control.

### 4. Seed-null status

A2.3g re-ran the degree-matched seed null on the 40-repeat design. The
manuscript now reports: observed ΔAUROC exceeded the null in all 24 arms
(z = 3.09–226.9; 23/24 z > 5; exception Reactome × newest drivers z = 3.09,
p = 1.0 × 10⁻³), null mean −0.052 to +0.005. "Not re-run" was removed from
Table 2.

### 5. Figure 1 and new Figure 2

- Figure 1 now shows point estimates only; its caption no longer promises
  intervals.
- A new Figure 2 shows all split-repeat 95% intervals on an estimate-centred
  scale (each row shifted so the point estimate is at zero; segment length
  equals the full interval width), with vertical caps at both bounds.
- Figures are placed in the Results at the point of use (Fig. 1 and Fig. 2
  after Table 3; Fig. 3 after §3.6; Fig. 4 after Table 7), not collected at the
  end. Figure files: `fig1_main_endpoints.png`, `fig2_intervals.png`,
  `fig3_nulls_and_perturbation.png`, `fig4_pathway_landing.png`.
- The old files `fig2_nulls_and_perturbation.png` and
  `fig3_pathway_landing.png` were removed from the current tree.

### 6. Other consistency fixes

- §3.1 states explicitly that the same Reactome arm can be negative by the
  split-repeat interval, include zero by the gene-cluster interval and be
  equivalent to zero by TOST.
- The AI-use disclosure is specific (tool, date range, files and steps) and no
  longer claims AI "did not generate, alter or select" anything.
- Verification now recomputes baseline, temporal, mixing and seed-null
  quantities, records the manuscript DOCX SHA-256, and checks cross-document
  status wording (H1, curator lag, strongest baseline, 2|E| mixing).
- The release tag is `v2.0-rc2` (annotated, unsigned).
