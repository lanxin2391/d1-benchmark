# Response to the post-v5 final consensus review (v6)

The v6 manuscript is `manuscript/D1_manuscript_v6.docx` (source
`manuscript/D1_manuscript_v6.md`), archived at annotated tag `v2.0-rc5`.
No analysis was recomputed and no result table changed from v5.

| Minor comment | v6 action | Where |
|---|---|---|
| README still had three stale `v1.0-rc16` instructions (§1 `git checkout`, §5 "release was regenerated", §6 citing) | §1 Setup now checks out `v2.0-rc5`; §5 describes v6 verification and states `v1.0-rc16` was never published and must not be used for checkout; §6 cites tag `v2.0-rc5` and the v6 manuscript. Top of README names v6/tag `v2.0-rc5` and the v6 verification report. | README |
| 4 figures / 9 tables: confirm journal layout limits | The manuscript contains 4 figures and 9 tables; the v6 checker asserts both counts. No journal-specific limit was supplied to the authors, so we confirm the internal counts and ask the authors to confirm the target journal's table/figure limit at submission. No content was moved to a supplement. | `docs/v6_revision_notes.md`; `scripts/verify_v6_claims.py` |
| Table 8 should distinguish rewiring z and seed-null z | Table 8 note now states the two standardized distances are not comparable and gives both nulls/denominators: rewiring z = (T_obs − mean T_null)/SD(T_null) with SD of the full-fold mean T across B = 98–100 random graphs (null mean −0.0165 to +0.0003, SD 0.0037–0.0225); seed-null z uses the SD of the per-resample mean ΔAUROC across 100 resamples (null mean −0.052 to +0.005). §3.4 repeats the distinction. | Table 8 note, §3.4 |

## Unchanged status of core statements

- H1 is not confirmed: 23/24 positive under split-repeat intervals, 20/24
  under the pre-registered gene-cluster interval, one arm significantly
  negative, six equivalent to zero at ±0.05.
- The strongest classical baseline per arm reduces the median margin to
  +0.0461 (19/24 positive), about 43% smaller than against degree.
- The rewiring null uses 2|E| swaps (pre-registered 10|E|) and is a partial,
  conservative null; the seed null was re-run on the 40-repeat design.
- Curator lag is a supported explanation among the alternatives tested, not a
  directly measured mechanism; provenance equivalence and new-driver
  discovery are not established.

## Verification

`python scripts/verify_v6_claims.py` writes
`review/verification_report_v6.txt` with the v6 DOCX SHA-256. The v5 checker
remains for the historical tag `v2.0-rc2`.

## Post-review author-requested change (tag v2.0-rc5)

The two AI-use paragraphs (§2.14 and "Use of AI tools") were replaced by
identical generic wording: "Large language models were used in three
traceable ways: (i) literature triage; (ii) adversarial reading of the
manuscript's claims against the repository's result tables and verification
outputs; and (iii) assistance with analysis and figure-generation scripts,
whose outputs are version-controlled and recomputed by the verification
scripts." Tool names, dates and specific file lists were removed. The v6
checker now asserts that both paragraphs are identical and contain none of
those specifics. `v2.0-rc5` archives this version; no analyses changed.

## Author-requested publication-style cleanup (tag v2.0-rc5)

The manuscript was made submission-ready: the "Code, splits and tables" header
is a one-line repository pointer; the pre-registration header gives only the
DOI and a pointer to documented amendments; revision-history text, old values,
internal control identifiers, the former "What changed from the previous
version" subsection and its corrections table were removed; Methods and
Results now describe only the analyses performed, with pre-registered,
amended and exploratory status retained in Table 2; Data availability is a
standard repository/pre-registration/input-data statement. The manuscript
now has 9 tables and 4 figures; all numbering and cross-references were
rechecked. Verification passes and records the new DOCX SHA-256.
