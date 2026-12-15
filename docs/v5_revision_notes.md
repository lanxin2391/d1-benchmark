# v5 revision notes (15 December 2026)

v5 responds to the post-v4 consistency review. No scientific result table was
recomputed except for adding the verification artifacts; the changes are to
version pinning, verification, wording, citations, figure layout and
presentation.

## Version pinning and verification

- The v4/v5 artifacts are archived at tag `v2.0-rc1` (created on the v5
  commit, pushed to GitHub). The v3 snapshot `cafdc382...` was never tagged;
  the manuscript no longer claims a `v1.0-rc16` tag.
- `scripts/recompute_ground_truth_v5.py` recomputes 95 headline quantities
  from `results/tables/v4_*.tsv` into `review/ground_truth_v5.tsv` and
  `review/ground_truth_v5.json`.
- `scripts/verify_v5_claims.py` checks `manuscript/D1_manuscript_v5.md`
  against that ground truth, checks that old wording/numbers do not appear in
  the abstract, audits citations both ways and confirms every figure exists.
  Report: `review/verification_report_v5.txt` (53 PASS / 0 FAIL).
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
