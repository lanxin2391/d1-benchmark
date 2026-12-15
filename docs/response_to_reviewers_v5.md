# Response to the post-v4 consistency review (v5)

The revised manuscript is `manuscript/D1_manuscript_v5.docx` (source
`manuscript/D1_manuscript_v5.md`), archived at tag `v2.0-rc1`.

| Comment | v5 action | Where |
|---|---|---|
| M1. Version pinning and verification badge | Created and pushed tag `v2.0-rc1` containing all v4/v5 scripts, tables, figures, manuscript and verification outputs. Removed the non-existent `v1.0-rc16` claim; the v3 snapshot is named by commit only. README now separates v5 verification (53 PASS / 0 FAIL, `scripts/verify_v5_claims.py`, report `review/verification_report_v5.txt`) from legacy v3 checks (63 PASS etc., explicitly not used for v5). | front matter, §2.14, Data availability, README, `scripts/verify_v5_claims.py` |
| M2. H1 wording and 24/24 | Abstract now states 23/24 positive under split-repeat intervals, 20/24 under the pre-registered gene-cluster interval, one arm significantly negative and six equivalent to zero; H1 is stated as **not confirmed**. Amendment 2 is dated 2026-10-29 and its role in choosing the interval is stated. | Abstract, §2.6, §3.1, Table 2, Table 3, Table 8 |
| M3. Interval naming and precision | "Repeat-level" renamed split-repeat everywhere. Methods and table notes state that the interval reflects split-to-split variability only and excludes gene sampling, label uncertainty and measurement error. Arm median and range are stated alongside the per-arm intervals as summary statistics of equal standing. | §2.6, Table 3 note, Table 4 note, §3.1 |
| M4. Rewiring resolution and z interpretation | Text and Table 7 now give B, the attainable p floor (0.0099; 0.0101 for B = 98), BH q floor (~0.012), how many arms sit at the floor (17 + 3 = 20), the two arms at p = 0.0396, null mean range (−0.0165 to +0.0003) and null SD range (0.0037–0.0225). z is defined and labelled as a standardized distance, not an effect size. The difference between permutation (19/24) and rewiring (22/24) is explained by their different nulls; shared failures on the newest-driver label are noted as unresolved. | §2.7, §3.4, Table 7, Fig. 2A and caption |
| M5. Citations | Reference 25 replaced by ComplexPortal (Meldal et al. 2015) and cited in §2.5; OpenML removed. Numeric citations added for HGNC [17,18], RefSeq [19], random-effects [27,29], multiplicity [26,37], add-one p [36], node2vec [30], HotNet2 [31], DepMap [32,33], GraphSAGE [5]. A two-way citation audit is part of `verify_v5_claims.py` and passes. | §1, §2.2, §2.5–2.7, §3.9, reference list |
| Minor 1. Funding placeholder | Replaced with "No specific funding was received for this work." Authors must confirm before submission. | Funding |
| Minor 2. Figure placement | Figure 1 removed from Results; all three figures and legends are grouped under **Figures** at the end. | Figures |
| Minor 3. Definitional top-1% statement | Removed the "none was in the top 1% by degree" clause; median degree percentile 0.815 and 15.6% in the bottom half are retained. | §3.3 |
| Minor 4. Abstract and title | Abstract shortened to about 300 words with Background / Methods / Results / Conclusions labels. Title changed to "over a degree baseline". | title, Abstract |
| Minor 5. Table 4 order and caption | Rows ordered @50, @100, @500; column renamed "Arms with split-repeat 95% interval > 0". | Table 4 |
| Figure text overlap | Figures redrawn by `scripts/make_v5_figures.py`; shared legends moved outside data regions, Fig. 2B labels set on two lines, Fig. 3 legend moved above panels. | `figures/v5/` |

## Not changed in v5

- No result table or statistical analysis was recomputed; all v5 numbers
  trace to the existing `results/tables/v4_*.tsv` files.
- B remains 98–100 for the rewiring null; increasing B to ≥1000 is stated as
  a limitation rather than performed, because it requires regenerating the
  random graphs and rerunning all arms.
- The per-cancer-type pathway landing and direct seed-enrichment baseline
  remain unmeasured and are stated as limitations.
