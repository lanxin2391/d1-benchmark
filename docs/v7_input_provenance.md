# Input provenance for the v7 release

**Snapshot date:** 2026-12-17. **Release:** tag `v3.0-rc2`.

The analyses use processed networks, labels and splits stored in this repository.
Their bytes and SHA-256 checksums are listed in `review/input_manifest_v7.tsv`
(67 files: 9 networks, 5 label tables, 53 split files). Raw third-party files are
not stored in the archival worktree; the download record `data/manifest.tsv`
retains paths, bytes, MD5 checksums, dates and PASS flags for the raw inputs that
were processed. The table below separates confirmed descriptive metadata from
uncertainties that remain.

| Input | Release / version used | Acquired / recorded | Status |
|---|---|---|---|
| FunMap network | FunMap v1.0 | raw record 2026-09-26 | Recorded in `data/manifest.tsv`; processed SHA-256 in `review/input_manifest_v7.tsv` |
| FunMap expression matrices | Zenodo record 7948944 | raw record 2026-09-26 | Identified by Zenodo record |
| IntAct | 2024-09 | raw record 2026-09-26 | `intact.zip` release |
| STRING | v12.0, full and physical links | raw record 2026-09-26 | Release-numbered download URLs |
| Reactome interaction export | downloaded from `reactome.org/download/current/...`; labelled content version 86 in earlier documentation | raw record 2026-09-26 | **Unresolved:** current-path download cannot by itself confirm v86; exact content version not re-verified against an archived v86 export |
| IntOGen driver archives | files dated 2020-02-01, 2023-05-31, 2024-09-20 | raw record 2026-09-26 | **Unresolved:** the 2024-09-20 archive contains an internal header citing RELEASE 20230531; archive date is used as the file label, not as proof of internal release identity |
| Open Targets Platform | 26.06 | raw record 2026-09-26 | Versioned release path |
| ClinGen gene-disease validity | file created 2026-09-26 | raw record 2026-09-26 | Download date recorded; no stable release number |
| BioGRID curated network | `BIOGRID-ALL-LATEST.tab3.zip` physical interactions, size-matched to FunMap | raw record 2026-09-26 | **Unresolved:** the "Latest-Release" filename does not encode a release number and the download date was not preserved in the raw filename |
| DepMap CRISPR gene effect | two public files with 1,150 and 1,361 cell lines | raw record 2026-09-26 | **Unresolved:** exact quarterly release tags were not captured |
| ComplexPortal via UniProtKB | REST snapshot 2026-11-05 | 2026-11-05 | Snapshot date recorded; processed complex map checksummed |
| NCG supplementary files, HGNC, NCBI gene2pubmed | 2019 Genome Biology supplementary files; HGNC complete set; gene2pubmed dump | raw record 2026-09-26 | Recorded in `data/manifest.tsv` |

**Use in the manuscript.** The four unresolved labels (BioGRID release, Reactome
content version, IntOGen internal header, DepMap release tags) are stated as
limits in Data and code availability and in the Table 1 caption. No unverified
release identifier is assigned.
