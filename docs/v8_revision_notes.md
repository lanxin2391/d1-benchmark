# v8 revision notes

**Release:** tag `v4.0-rc1`, built on v7 commit `68e31e9` (tag `v3.0-rc2`).
**Date:** 2026-12-18. No new biological datasets or main benchmark reruns were
added; the changes implement the targeted items N1–N5 of the 91-point review.

| Item | v8 change | Evidence / location |
|---|---|---|
| N1 pathway background | Added frozen-candidate eligible-pool background sensitivity using per-fold U = eligible test genes in the Reactome universe: P(X ≥ x) = hypergeom.sf(x − 1, M, K, n); driver-enriched reference sets, per-draw BH and 20% rule unchanged; all 2,400 folds used (M 401–857). Reactome share ordering persists; absolute hits fall, especially in STRING networks; driver-hit count direction can depend on background. | `scripts/run_v8_pathway_background.py`, `results/tables/v8_pathway_background_*.tsv`, §2.10, §3.7, new Table 8, §4.1, Table 10 |
| N2 pathway wording and Figure 4 | Replaced "all labels/every label" claims with the three non-empty reference catalogues; newest-driver endpoint marked not evaluable. Figure 4A random zero is a defined 0 count; Figure 4B notes random 0/0 undefined and shades newest-driver as not evaluable; pooled numerator/denominator printed. | Abstract, §3.7, Table 7, Fig. 4, Table 10 |
| N3 primary tests | Added full-precision one-sided paired t-test definition on 40 repeat means (df = 39), BH across 24, BY sensitivity (23/24; weakest positive p = 1.26e-7, BY q = 4.97e-7), distinction from two-sided split-repeat intervals, and TOST/90% t interval definition. Full table stored. | `scripts/run_v8_primary_pvalues.py`, `results/tables/v8_primary_pvalues_full.tsv`, §2.6, Table 2 |
| N4 wording/display | Removed lower-bound framing; baseline comparison described as post hoc descriptive sensitivity; Table 5 caption says third column; K=100 values and Table 6 range shown consistently (−0.575 to +35.730). | §3.1, Table 4 caption, Table 5 caption, §3.3, Table 6, Table 10 |
| N5 release | v8 manuscript, figures, tables, response and verification archived in a new tag; manifest hashes recorded on LF-normalised release bytes; verifier adds N1/N2/N3 semantic checks, table/figure counts and README/doc consistency. Large score matrices remain reproducible from frozen inputs and are not tracked in Git. | `review/verification_report_v8.txt`, `review/release_manifest_v8.json`, `docs/v8_response_to_reviewers.md` |

**Number impact.** Main endpoint and candidate values unchanged. New pathway
sensitivity and primary P/q/BY/TOST table are added. Table numbering: pathway
sensitivity is Table 8; robustness is Table 9; claim-evidence matrix is
Table 10.
