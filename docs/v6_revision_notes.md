# v6 revision notes (15 December 2026)

v6 is a minor revision responding to the final consistency review of v5. No
analysis was recomputed and no result table changed; all v6 numbers are the
v5/v4 tables. v6 is archived at annotated tag `v2.0-rc5`.

## Changes from v5

1. **README release instructions.** The top of README now names the v6
   manuscript (`manuscript/D1_manuscript_v6.docx`) and tag `v2.0-rc5`. The
   three stale `v1.0-rc16` instructions were removed: §1 Setup now checks out
   `v2.0-rc5`; §5 describes the v6 verification and explicitly says the
   `v1.0-rc16` tag was never published; §6 cites tag `v2.0-rc5` rather than
   `v1.0-rc16`. README also points to `scripts/verify_v6_claims.py` and
   `review/verification_report_v6.txt`.
2. **Two standardized distances separated.** Table 8 now has an explicit note
   that the rewiring z and the seed-null z are not comparable: the rewiring z
   uses SD(T_null) of the full-fold mean T across B = 98–100 random graphs
   (null mean −0.0165 to +0.0003, SD 0.0037–0.0225), whereas the seed-null z
   uses the SD of the per-resample mean ΔAUROC across 100 resamples (null
   mean −0.052 to +0.005). §3.4 repeats the distinction in one sentence. All
   core statements remain: H1 is not confirmed; the strongest classical
   baseline reduces the median margin to +0.0461 (19/24 positive); the
   rewiring null uses 2|E| swaps rather than the pre-registered 10|E| and is
   a partial, conservative null; curator lag is a supported explanation among
   the alternatives tested, not a directly measured mechanism.
3. **Figure and table count.** The manuscript contains 4 figures and 10
   tables. `scripts/verify_v6_claims.py` checks those counts. No journal
   submission system limit was available to test; the authors should confirm
   the target journal's limit at submission. Nothing was moved to a supplement.

## Verification

`scripts/verify_v6_claims.py` runs `scripts/recompute_ground_truth_v5.py`
(155 quantities from `results/tables/v4_*.tsv` into `review/ground_truth_v5.tsv`)
and checks `manuscript/D1_manuscript_v6.md`, the README instructions, the
Table 8 distinction, the 10-table/4-figure counts, citations both ways,
figure existence and cross-document status wording. It records the v6 DOCX
SHA-256 in `review/verification_report_v6.txt`. `scripts/verify_v5_claims.py`
remains for the historical v5 tag `v2.0-rc2` and is not used for v6.

## Deliverables in this tag

- `manuscript/D1_manuscript_v6.md`
- `manuscript/D1_manuscript_v6.docx`
- `review/ground_truth_v5.tsv`, `review/ground_truth_v5.json` (unchanged numbers)
- `review/verification_report_v6.txt`
- `docs/response_to_reviewers_v6.md`, `docs/v6_revision_notes.md`
- README updated; existing `scripts/make_v5_figures.py` and `figures/v5/`
  unchanged (4 figures: fig1_main_endpoints, fig2_intervals,
  fig3_nulls_and_perturbation, fig4_pathway_landing).

## Post-v6 AI disclosure update (tag v2.0-rc5)

The author requested a generic AI-use statement and resending of the
uncorrupted v6 manuscript. §2.14 and "Use of AI tools" now carry the same
generic paragraph, beginning "Large language models were used in three
traceable ways", with no tool name, dates or specific file list. The v6
manuscript and DOCX were rebuilt from the repository source; the v6 checker
adds an automated identical-wording check. `v2.0-rc3` remains the prior
snapshot; this version is archived at annotated tag `v2.0-rc5`.
`review/verification_report_v6.txt` records the new DOCX SHA-256
(`e747ccd4…`). No analyses or numbers changed.

## Publication-style cleanup (tag v2.0-rc5, 16 December 2026)

The v6 manuscript was edited to read as a submitted paper rather than a revision
history. The "Code, splits and tables" header is now one line: "**Code and
data:** https://github.com/lanxin2391/d1-benchmark (release tag `v2.0-rc5`)."
The pre-registration header now gives only the DOI and a generic pointer to
the documented plan and amendments. Revision-history content was removed
throughout: §4.2 "What changed from the previous version and why" and the
former Table 10 (now the manuscript has 9 tables and 4 figures); phrases such
as "previous version", "withdrawn", "corrected", old numeric values and
internal control IDs (Control 19, D-09/D-11/D-12, A2.3g) in Methods, Results,
Discussion, Tables 2/4/8/9 and Data availability; and the legacy verification
and correction-log lists. Methods now describe only what was done, including
the 2|E| swap deviation and all exploratory labels. The Discussion has
subsections 4.1-4.4, and Data availability is a standard repository/pre-
registration/input-data statement. `scripts/verify_v6_claims.py` now expects
9 tables, 4 figures and tag `v2.0-rc5`; `review/verification_report_v6.txt`
is regenerated with the new DOCX SHA-256. No numbers or analyses changed.
