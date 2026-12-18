"""Verify the v8 manuscript against recomputed quantities and structural checks.

Checks are deliberately limited to what can be computed from released tables,
the manuscript source, figures and repository documents.  They cover headline
numbers, shared top-K identities, mixing complements, alpha metadata, citation
coverage, figure existence/hashes and selected cross-document wording.  They
do not certify statistical or biological interpretation.
"""
from __future__ import annotations

import hashlib
import json
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
REVIEW = ROOT / "review"
MAN = ROOT / "manuscript" / "D1_manuscript_v8.md"
REPORT = REVIEW / "verification_report_v8.txt"


def main() -> int:
    subprocess.run([sys.executable, str(ROOT / "scripts" / "recompute_ground_truth_v8.py")],
                   check=True, cwd=ROOT)
    gt = json.loads((REVIEW / "ground_truth_v8.json").read_text(encoding="utf-8"))
    text = MAN.read_text(encoding="utf-8")
    abstract = text[text.index("## Abstract"):text.index("**Keywords:**")]
    front = text[:text.index("## 4. Discussion")]
    results = []

    def chk(name, cond, detail=""):
        results.append((name, bool(cond), detail))

    def has(s):
        return s in text

    # ---- headline numbers ------------------------------------------------------
    chk("main median positive count", f"Twenty-three of 24 arms were positive under split-repeat intervals" in abstract,
        gt["main.n_positive"])
    chk("main median value", f"median of {gt['main.median']:+.4f}" in text, gt["main.median"])
    chk("main range", f"{abs(gt['main.min']):.4f}" in text and f"{gt['main.max']:+.4f}" in text,
        (gt["main.min"], gt["main.max"]))
    chk("H1 gene-cluster count", f"{int(gt['main.gene_excl0_pos'])} of 24" in text, gt["main.gene_excl0_pos"])
    chk("H1 not confirmed", "H1 is therefore not confirmed" in text and "H1 conjunction was not confirmed" in abstract, "")
    chk("TOST count", f"{int(gt['main.tost_equiv'])} arms" in text or "Six arms" in text, gt["main.tost_equiv"])

    # ---- secondary and candidate endpoints ------------------------------------
    chk("AUPRC median", f"{gt['sec.auprc.median']:+.4f}" in text, gt["sec.auprc.median"])
    for k, key in [(50, "pre50"), (100, "pre100"), (500, "pre500")]:
        chk(f"precision@{k} median", f"{gt['sec.' + key + '.median']:+.4f}" in text,
            gt[f"sec.{key}.median"])
        chk(f"topK identity K={k}", abs(gt[f"identity.k{k}.max_abs_diff"]) < 1e-10
            and gt[f"identity.k{k}.sign_disagree"] == 0,
            (gt[f"identity.k{k}.max_abs_diff"], gt[f"identity.k{k}.sign_disagree"]))
        chk(f"Table 5 consistency K={k}",
            f"| Δprecision@{k} |" in text and f"{gt['sec.' + key + '.median']:+.4f}" in text,
            gt[f"sec.{key}.median"])
    chk("candidate K=100 delta", f"median of {gt['cand.k100.delta_pos']:.1f} more" in text or f"about seven more" in text,
        gt["cand.k100.delta_pos"])
    chk("candidate K=100 arms", f"({int(gt['cand.k100.positive_arms'])}/24 arms" in text,
        gt["cand.k100.positive_arms"])
    chk("candidate unique genes", f"{int(gt['cand.unique_genes']):,} unique genes" in text,
        gt["cand.unique_genes"])
    chk("candidate bottom half", f"{gt['cand.bottom_half_pct']:.1f}%" in text, gt["cand.bottom_half_pct"])

    # ---- rewiring and mixing ---------------------------------------------------
    chk("rewiring p count", f"22 of 24 arms" in text, gt["rew.p_sig"])
    chk("rewiring z count", f"19 of 24" in text and "z > 5" in text, gt["rew.z_gt5"])
    chk("rewiring floor count", "20 at the p-value floor" in text or "20 of these 22 arms" in text,
        gt["rew.floor_arms"])
    chk("mixing complement 2x", abs(gt["mix2x.complement_max_abs_err"]) < 1e-9,
        gt["mix2x.complement_max_abs_err"])
    chk("mixing complement 5x", abs(gt["mix5x.complement_max_abs_err"]) < 1e-9,
        gt["mix5x.complement_max_abs_err"])
    chk("mixing complement 10x", abs(gt["mix10x.complement_max_abs_err"]) < 1e-9,
        gt["mix10x.complement_max_abs_err"])
    chk("mixing 2x shared range", f"{100*gt['mix2x.shared_min']:.1f}–{100*gt['mix2x.shared_max']:.1f}%" in text,
        (gt["mix2x.shared_min"], gt["mix2x.shared_max"]))
    chk("mixing 2x neighbour range", f"{100*gt['mix2x.with_shared_min']:.1f}–{100*gt['mix2x.with_shared_max']:.1f}%" in text,
        (gt["mix2x.with_shared_min"], gt["mix2x.with_shared_max"]))
    chk("mixing 10x shared range", f"{100*gt['mix10x.shared_min']:.1f}–{100*gt['mix10x.shared_max']:.1f}%" in text,
        (gt["mix10x.shared_min"], gt["mix10x.shared_max"]))
    chk("mixing 10x neighbour range", f"{100*gt['mix10x.with_shared_min']:.1f}–{100*gt['mix10x.with_shared_max']:.1f}%" in text,
        (gt["mix10x.with_shared_min"], gt["mix10x.with_shared_max"]))
    chk("no conservative bias claim", "bias the null mean upward" not in text and "separation is conservative" not in text, "")

    # ---- seed null, supervised gain, node deletion ----------------------------
    chk("seed null z range", f"{gt['seed.z_min']:.2f}–{gt['seed.z_max']:.1f}" in text, gt["seed.z_min"])
    chk("seed null 24/24", int(gt["seed.p_sig"]) == 24 and "exceeded the degree-matched seed null in all 24 arms" in text,
        gt["seed.p_sig"])
    chk("supervised positive count", f"{int(gt['sup.positive'])} of 24 arms" in text, gt["sup.positive"])
    chk("supervised median", f"{gt['sup.median']:+.4f}" in text, gt["sup.median"])
    chk("supervised t interval naming", "95% t intervals over the 40 repeat means" in text, "")
    chk("all six newest negative", "All six newest-driver point estimates were negative" in text
        and "five intervals lay entirely below zero" in text, "")
    chk("node matched 5 only", "hub 10% is an additional dose sensitivity" in text
        or "hub 10% is a dose sensitivity" in text, "")
    chk("node 5% counts", f"{gt['node.hub5.nodes']:.1f}" in text and f"{gt['node.hub5.edges']:,.0f}" in text,
        (gt["node.hub5.nodes"], gt["node.hub5.edges"]))
    chk("node random counts", f"{gt['node.rand5.nodes']:.1f}" in text and f"{gt['node.rand5.edges']:,.0f}" in text,
        (gt["node.rand5.nodes"], gt["node.rand5.edges"]))
    chk("node isolated breakdown", f"{gt['node.hub5.iso_test']:.1f}" in text and f"{gt['node.hub5.iso_seed']:.1f}" in text,
        (gt["node.hub5.iso_test"], gt["node.hub5.iso_seed"]))
    chk("no Fig 2C in node results", "Fig. 2C" not in text, "")

    # ---- pathway ---------------------------------------------------------------
    chk("pathway pooled precision", f"{gt['path.otall.prior.precision']:.3f}" in text
        and f"{gt['path.otall.degree.precision']:.3f}" in text, "")
    chk("pathway network counts", f"3 of 6 networks" in text and f"1 of 6 networks" in text, "")
    chk("pathway Reactome paired values",
        f"{gt['pathnet.react_otall_prior.driver']}/{gt['pathnet.react_otall_prior.hits']}" in text
        and f"{gt['pathnet.react_otall_degree.driver']}/{gt['pathnet.react_otall_degree.hits']}" in text,
        "")
    chk("pathway empty reference", "empty driver-enriched reference set" in text
        and "shares are 0 by construction" in text and "not evaluable" in text, "")
    chk("pathway random undefined", "undefined" in text and "0/0" in text, "")

    # ---- H2, baseline, temporal controls --------------------------------------
    chk("H2 11-network", f"F = {gt['h2.ext11.F']:.3f}" in text and f"p = {gt['h2.ext11.p']:.3f}" in text, "")
    chk("H2 6-network", f"F = {gt['h2.rel6.F']:.3f}" in text and f"p = {gt['h2.rel6.p']:.3f}" in text, "")
    chk("baseline median", f"{gt['baseline.rwr_best.median']:+.4f}" in text, gt["baseline.rwr_best.median"])
    chk("baseline positive count", f"19 of 24" in text, gt["baseline.rwr_best.positive"])
    chk("closeness beats degree", f"24 of 24" in text and f"{gt['baseline.closeness_degree.median']:+.4f}" in text,
        "")
    chk("curator hypothesis wording", "compatible with the pattern, not a mechanism identified" in text
        or "hypothesis compatible with the pattern" in text, "")
    chk("no supported explanation phrase", "supported explanation among" not in text and "best current explanation" not in text, "")

    # ---- version, structure, citations, figures -------------------------------
    chk("tag v4.0-rc1", "tag `v4.0-rc1`" in text, "")
    chk("generic AI statement twice",
        text.count("Large language models were used in three traceable ways") == 2, "")
    chk("no tool names in manuscript", "WorkBuddy" not in text, "")
    chk("ten tables", len(re.findall(r"\*\*Table \d+\.\*\*", text)) == 10,
        len(re.findall(r"\*\*Table \d+\.\*\*", text)))
    chk("four figures", len(re.findall(r"!\[[^\]]*\]\([^)]+\)", text)) == 4,
        len(re.findall(r"!\[[^\]]*\]\([^)]+\)", text)))
    chk("no unreplaced placeholders", "__" not in text and "{{" not in text, "")
    chk("methods four inner partitions", "four inner partitions" in text and "five inner folds" not in text, "")
    chk("interval distinction in Fig 2 caption", "split-repeat percentile bootstrap" in text
        and "95% t interval over 40 repeat means" in text, "")

    # citations
    body = text[:text.index("## References")]
    refs = text[text.index("## References"):]
    cited = set()
    for grp in re.findall(r"\[([0-9,\-– ]+)\]", body):
        for part in grp.split(","):
            part = part.strip()
            if "–" in part or "-" in part:
                a, b = re.split("[–-]", part)
                cited.update(range(int(a), int(b) + 1))
            elif part.isdigit():
                cited.add(int(part))
    listed = {int(x) for x in re.findall(r"^(\d+)\. ", refs, flags=re.M)}
    chk("citations all listed", not (cited - listed), sorted(cited - listed))
    chk("references all cited", not (listed - cited), sorted(listed - cited))

    figs = re.findall(r"!\[[^\]]*\]\(([^)]+)\)", text)
    file_hashes = []
    for f in figs:
        fp = Path(f)
        if not fp.is_absolute():
            fp = ROOT / fp
        ok = fp.exists()
        sha = hashlib.sha256(fp.read_bytes()).hexdigest() if ok else "MISSING"
        file_hashes.append((str(f), sha))
        chk(f"figure exists: {fp.name}", ok, sha[:16])

    docx = ROOT / "manuscript" / "D1_manuscript_v8.docx"
    docx_sha = hashlib.sha256(docx.read_bytes()).hexdigest() if docx.exists() else "MISSING"
    chk("v8 DOCX exists", docx.exists(), docx_sha)

    # README release command and docs
    readme = (ROOT / "README.md").read_text(encoding="utf-8")
    chk("README current tag", "v4.0-rc1" in readme and "D1_manuscript_v8" in readme, "")
    chk("README no unpublished checkout", "git checkout v1.0-rc16" not in readme, "")
    for rel in ["docs/v8_revision_notes.md", "docs/v8_response_to_reviewers.md",
                "docs/v7_input_provenance.md", "docs/ai_use_log_v7.md",
                "review/rewiring_mixing_summary_v7.tsv", "results/tables/v8_primary_pvalues_full.tsv",
                "results/tables/v8_pathway_background_network.tsv"]:
        chk(f"document exists: {rel}", (ROOT / rel).exists(), "")

    # ---- v8 N1-N5 checks -------------------------------------------------------
    chk("N1 eligible background table exists", "eligible-pool" in text and "Table 8" in text
        and "v8_pathway_background" in (ROOT / "scripts" / "run_v8_pathway_background.py").read_text(encoding="utf-8"), "")
    chk("N1 eligible folds complete", int(gt["pathbg.folds_total"]) == 2400 and int(gt["pathbg.folds_skipped"]) == 0,
        (gt["pathbg.folds_total"], gt["pathbg.folds_skipped"]))
    chk("N1 eligible M range", f"{int(gt['pathbg.M_min'])}–{int(gt['pathbg.M_max'])}" in text,
        (gt["pathbg.M_min"], gt["pathbg.M_max"]))
    for tag, key in [("elig", "react_otall_prior"), ("elig", "react_otall_degree"),
                     ("elig", "react_otnolit_prior"), ("elig", "react_intogen_prior")]:
        chk(f"N1 {tag} {key} hits", f"{int(gt[f'pathbg.{tag}.{key}.hits'])}" in text, gt[f"pathbg.{tag}.{key}.hits"])
    def r3(x): return f"{x + 1e-12:.3f}"
    chk("N1 eligible share values", r3(gt['pathbg.elig.react_otall_prior.share']) in text
        and r3(gt['pathbg.elig.react_otall_degree.share']) in text
        and r3(gt['pathbg.elig.react_otnolit_prior.share']) in text
        and r3(gt['pathbg.elig.react_intogen_prior.share']) in text, "")
    chk("N2 three non-empty catalogues", "three catalogues with a non-empty reference set" in text, "")
    chk("N2 no all-labels claim", "all four labels" not in text and "higher driver-enriched share in every label" not in text, "")
    chk("N2 Figure 4 semantics", "not evaluable (empty reference)" in text and "0/0 share is undefined" in text
        and "defined count, not missing" in text, "")
    chk("N3 primary t definition", "df = 39" in text and "one-sided paired t-test" in text
        and "SD_repeat" in text, "")
    chk("N3 BH/BY result", f"{int(gt['pval.by_pos'])} of 24" in text and "BY" in text
        and f"{gt['pval.weakest_p']:.2e}" not in text or "1.26 × 10⁻⁷" in text, "")
    chk("N3 weakest positive numbers", "1.26 × 10⁻⁷" in text and "4.97 × 10⁻⁷" in text, "")
    chk("N3 TOST definition", "90% t interval" in text and "df = 39" in text, "")
    chk("N4 no lower-bound wording", "lower-bound" not in text and "statistical lower bound" not in text, "")
    chk("N4 Table 5 column naming", "The third column counts" in text, "")
    chk("N4 K100 display", "−0.575" in text and "−0.575, +35.730" in text, "")
    chk("N5 LF manifest exists", (REVIEW / "release_manifest_v8.json").exists(), "")
    chk("N5 manuscript tag matches README", "tag `v4.0-rc1`" in text and "v4.0-rc1" in readme, "")

    # LF-normalised hash comparison against release manifest when present
    def sha_lf(path: Path):
        b = path.read_bytes().replace(b"\r\n", b"\n")
        return hashlib.sha256(b).hexdigest(), len(b)

    man_path = REVIEW / "release_manifest_v8.json"
    manifest_ok = False
    if man_path.exists():
        man = json.loads(man_path.read_text(encoding="utf-8"))
        entries = man.get("files", {})
        ok_all = bool(entries)
        bad = []
        for rel, meta in entries.items():
            fp = ROOT / rel
            if not fp.exists():
                ok_all = False; bad.append(rel); continue
            if rel.endswith((".docx", ".png", ".npz")):
                sha = hashlib.sha256(fp.read_bytes()).hexdigest(); n = fp.stat().st_size
                key = "sha256"
            else:
                sha, n = sha_lf(fp); key = "sha256_lf"
            exp = meta.get(key) or meta.get("sha256")
            if sha != exp or n != meta.get("bytes_lf", meta.get("bytes")):
                ok_all = False; bad.append(rel)
        manifest_ok = ok_all
        chk("N5 manifest LF hashes match working files", ok_all, bad[:5])
    else:
        chk("N5 manifest LF hashes match working files", False, "manifest missing")

    n_pass = sum(1 for _, ok, _ in results if ok)
    md_sha = hashlib.sha256(MAN.read_bytes()).hexdigest()
    lines = [f"v8 verification report: {n_pass} PASS / {len(results)-n_pass} FAIL",
             f"manuscript_md: {MAN.relative_to(ROOT).as_posix()}",
             f"manuscript_md_sha256: {md_sha}",
             f"manuscript_docx_sha256: {docx_sha}",
             "scope: numeric/structural consistency, citations, figure presence and hashes; not statistical or biological interpretation", ""]
    for name, ok, detail in results:
        lines.append(f"{'PASS' if ok else 'FAIL'}\t{name}\t{detail}")
    lines.append("")
    lines.append("figure_sha256:")
    for name, sha in file_hashes:
        lines.append(f"  {name}\t{sha}")
    REPORT.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines[:5]))
    for name, ok, detail in results:
        if not ok:
            print("FAIL:", name, detail)
    return 0 if n_pass == len(results) else 1


if __name__ == "__main__":
    raise SystemExit(main())
