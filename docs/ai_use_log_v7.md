# Minimal AI-use log for the v7 release

**Date range:** 2026-12-13 to 2026-12-17.
**Assistant environment:** WorkBuddy desktop agent; model backend reported for
the sessions as DeepSeek-V4.1-Flash. No claim is made about hidden model
snapshots or deletion dates.

**Uses.** (i) Literature triage; (ii) adversarial reading of manuscript claims
against result tables and verification outputs; (iii) assistance with analysis
scripts, figure-generation scripts, verification scripts and document
formatting; (iv) consistency checks between manuscript, repository tables and
figures.

**Files with AI assistance.** Analysis and figure scripts under `scripts/`
(including `run_v4_*.py`, `verify_rewiring_mixing.py`, `make_v5_figures.py`,
`refresh_scores_manifest.py`, `recompute_ground_truth_v7.py`,
`verify_v7_claims.py`); derived tables under `results/tables/v4_*.tsv`,
`results/tables/rewiring_mixing_check*.tsv`,
`results/tables/stats_per_gene_scores_manifest.tsv`; verification artefacts under
`review/`; manuscript Markdown and DOCX files; correction notes and reviewer
response documents under `docs/`.

**Human review.** The authors checked the analysis design, code, output tables,
claims and wording and take responsibility for the manuscript. Automated checks
establish numerical/structural consistency only; statistical interpretation and
biological conclusions are the authors' responsibility.

**Manuscript disclosure.** The manuscript uses a generic statement without tool
names, dates or file lists, as requested: "Large language models were used in
three traceable ways ..." (§2.14 and "Use of AI tools"). This repository log
supplies the traceability detail behind that statement.
