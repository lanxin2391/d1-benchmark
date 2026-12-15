# Response to the post-v4 consistency review (v5)

The revised manuscript is `manuscript/D1_manuscript_v5.docx` (source
`manuscript/D1_manuscript_v5.md`), archived at tag `v2.0-rc2` (the earlier `v2.0-rc1` tag is superseded).

| Comment | v5 action | Where |
|---|---|---|
| M1. Version pinning and verification badge | Created and pushed tag `v2.0-rc1` containing all v4/v5 scripts, tables, figures, manuscript and verification outputs (superseded by `v2.0-rc2` after the second consistency review). Removed the non-existent `v1.0-rc16` claim; the v3 snapshot is named by commit only. README now separates v5 verification (81 PASS / 0 FAIL after the post-v5 corrections, `scripts/verify_v5_claims.py`, report `review/verification_report_v5.txt`) from legacy v3 checks (63 PASS etc., explicitly not used for v5). | front matter, §2.14, Data availability, README, `scripts/verify_v5_claims.py` |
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

---

## Response to the second v5 consistency review (tag v2.0-rc2)

| Comment | Action |
|---|---|
| Major 1: D-09/D-11/D-12 absent from manuscript despite archive | §3.9 now reports all three controls with numbers and limits, and §3.1/§4.3 point to them. Curator lag is uniformly described as a **supported explanation among the alternatives tested**, not a proven mechanism; the over-strong amendment wording was removed. §4.5 future work no longer proposes a control that already exists. |
| Major 2: classical baseline family missing | New §2.4 paragraph and new Table 4 in §3.1. Abstract, Discussion, claim table and Conclusion now state that RWR beats the per-arm strongest classical baseline in 19/24 arms (median +0.0461, range −0.0245 to +0.1229), about 43% smaller than against degree; closeness beats degree in 24/24. |
| Major 3: 2|E| vs 10|E| swaps not disclosed | §2.7 and §4.4 give the executed 2|E| swaps, pre-registered 10|E|, residual edge share (3.5–11.2% vs 2.0–10.1% at 10|E|; 0.04–0.14% full mixing), residual-neighbour share (46–79% vs 63–89%) and the conservative direction; Table 8 and Table 10 also record it. |
| Major 4: Figure 1 intervals invisible | Figure 1 now shows points only and promises no intervals; new Figure 2 shows every split-repeat interval on an estimate-centred scale with caps; captions match content. Figures are placed in Results at point of use. |
| Minor: verify script scope | `verify_v5_claims.py` now records DOCX SHA-256 and checks cross-document status consistency in addition to manuscript strings and tables; report states its boundaries. |
| Minor: tag "immutable" | Wording changed to annotated tag `v2.0-rc2` (unsigned, not cryptographically signed); tag target is recorded by GitHub. |
| Minor: same arm negative and TOST-equivalent | §3.1 now states the split-repeat interval is negative, the gene-cluster interval includes zero and TOST declares equivalence, and that these are different intervals/tests. |
| Minor: seed null "not re-run" | Table 2 and §3.4 now report the completed 40-repeat A2.3g control: 24/24 above null, 23/24 z > 5, z 3.09–226.9, null mean −0.052 to +0.005. |
| Minor: AI disclosure | §2.14 and "Use of AI tools" now give the tool, date range, files and steps, and no absolute guarantee. |
