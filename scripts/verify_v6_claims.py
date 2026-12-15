"""Verify the v5 manuscript against the v5 ground truth and repository artifacts.

Runs scripts/recompute_ground_truth_v5.py first, then checks the manuscript
source manuscript/D1_manuscript_v6.md.  Writes review/verification_report_v6.txt
and exits non-zero if any check fails.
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
MAN = ROOT / "manuscript" / "D1_manuscript_v6.md"


def main():
    subprocess.run([sys.executable, str(ROOT / "scripts/recompute_ground_truth_v5.py")],
                   check=True, cwd=ROOT)
    gt = json.loads((REVIEW / "ground_truth_v5.json").read_text(encoding="utf-8"))
    text = MAN.read_text(encoding="utf-8")
    front = text[:text.index("## 4. Discussion")]
    abstract = text[text.index("## Abstract"):text.index("**Keywords:**")]
    results = []
    failures = []

    def chk(name, cond, detail=""):
        results.append((name, bool(cond), detail))
        if not cond:
            failures.append((name, detail))

    # ---- values derived from the tables, formatted as they appear in prose ----
    chk("main median/min/max",
        f"Median ΔAUROC was {gt['main.median']:+.3f} (range −{abs(gt['main.min']):.4f} to {gt['main.max']:+.3f})." in text,
        f"{gt['main.median']:+.3f}, {gt['main.min']:+.4f}, {gt['main.max']:+.3f}")
    chk("main positive count", f"Twenty-three of {int(gt['main.n_arms'])} arms were positive" in text,
        gt["main.n_positive"])
    chk("gene-cluster count", f"{int(gt['main.gene_excl0_pos'])} of 24 under the pre-registered gene-cluster interval" in text,
        gt["main.gene_excl0_pos"])
    chk("split-repeat positive count", f"{int(gt['main.repeat_pos_excl0'])} of 24 arms therefore had a positive estimate with an interval above zero" in text,
        gt["main.repeat_pos_excl0"])
    chk("one negative arm", gt["main.repeat_neg_excl0"] == 1 and "one arm was significantly negative" in text,
        gt["main.repeat_neg_excl0"])
    chk("TOST count", f"Six arms were practically equivalent to zero" in text and gt["main.tost_equiv"] == 6,
        gt["main.tost_equiv"])
    chk("H1 not confirmed", "The pre-registered H1 conjunction was not confirmed." in text
        and "**H1 is therefore not confirmed.**" in text, "")
    chk("secondary AUPRC median", f"median ΔAUPRC {gt['sec.auprc.median']:+.3f}" in text, gt["sec.auprc.median"])
    chk("secondary precision@100 median", f"Δprecision@100 {gt['sec.pre100.median']:+.3f}" in text, gt["sec.pre100.median"])
    chk("candidate K=100 delta", f"RWR recovered {gt['cand.k100.delta_pos']:.1f} more catalogue positives per fold" in text,
        gt["cand.k100.delta_pos"])
    chk("candidate K=100 arms", f"({int(gt['cand.k100.positive_arms'])}/24 arms)" in text,
        gt["cand.k100.positive_arms"])
    chk("candidate degree percentile", f"median degree percentile {gt['cand.degree_pct_median']:.3f}" in text,
        gt["cand.degree_pct_median"])
    chk("candidate unique genes", f"{int(gt['cand.unique_genes']):,} unique genes" in text, gt["cand.unique_genes"])
    chk("candidate bottom half", f"{gt['cand.bottom_half_pct']:.1f}% were in the bottom half" in text,
        gt["cand.bottom_half_pct"])
    chk("rewiring p count", f"p < 0.05 in {int(gt['rew.p_sig'])} of 24 arms" in text, gt["rew.p_sig"])
    chk("rewiring z count", f"{int(gt['rew.z_gt5'])}/24 standardized distance z > 5" in text, gt["rew.z_gt5"])
    chk("rewiring floor", f"{int(gt['rew.floor_arms'])} at the p-value floor" in text and gt["rew.floor_arms"] == 20,
        gt["rew.floor_arms"])
    chk("rewiring z median", f"median of {gt['rew.z_median']:.1f}" in text, gt["rew.z_median"])
    chk("rewiring null range", f"−{abs(gt['rew.null_mean_min']):.4f} to +{gt['rew.null_mean_max']:.4f}" in text,
        (gt["rew.null_mean_min"], gt["rew.null_mean_max"]))
    chk("supervised median", f"median {gt['sup.median']:+.4f}" in text, gt["sup.median"])
    chk("supervised arms", f"outer-test AUROC improved in {int(gt['sup.positive'])} of 24 arms" in text, gt["sup.positive"])
    chk("supervised temporal", f"none of six newest-driver arms" in text and gt["sup.temporal_positive"] == 0,
        gt["sup.temporal_positive"])
    chk("node hub 5% bound", f"+{gt['node.hub 5%.max']:.3f}" in text and f"−{abs(gt['node.hub 10%.min']):.3f}" in text,
        (gt["node.hub 5%.max"], gt["node.hub 10%.min"]))
    chk("node random bound", f"−{abs(gt['node.random 5%.min']):.4f}" in text, gt["node.random 5%.min"])
    chk("pathway prior precision", f"pooled precision {gt['path.otall.prior.precision']:.3f} versus {gt['path.otall.degree.precision']:.3f}" in text,
        (gt["path.otall.prior.precision"], gt["path.otall.degree.precision"]))
    chk("pathway no-lit precision", f"precision {gt['path.otnolit.prior.precision']:.3f}" in text and f"precision {gt['path.otnolit.degree.precision']:.3f}" in text,
        (gt["path.otnolit.prior.precision"], gt["path.otnolit.degree.precision"]))
    chk("pathway prior hits per network", f"{gt['path.otall.prior.hits_per_network']:.1f} versus {gt['path.otall.degree.hits_per_network']:.1f}" in text,
        (gt["path.otall.prior.hits_per_network"], gt["path.otall.degree.hits_per_network"]))
    chk("pathway random zero", all(gt[f"path.{l}.random.hits"] == 0 for l in
        ["intogen2024", "ot_all", "ot_nolit", "intogen_temporal_new"]), "all zero")
    chk("pathway 3/6 networks", f"{int(gt['path.otall.prior.networks_with_hits'])} of 6 networks" in text,
        gt["path.otall.prior.networks_with_hits"])
    chk("H2 F and p", f"F = {gt['h2.ext11.F']:.3f} with permutation p = {gt['h2.ext11.p']:.3f}" in text,
        (gt["h2.ext11.F"], gt["h2.ext11.p"]))
    chk("H2 released panel", f"F = {gt['h2.rel6.F']:.3f} with p = {gt['h2.rel6.p']:.3f}" in text,
        (gt["h2.rel6.F"], gt["h2.rel6.p"]))
    chk("tag v2.0-rc5 present", "tag `v2.0-rc5`" in text, "v2.0-rc5")
    chk("funding filled", "No specific funding was received for this work." in text, "")
    chk("split-repeat naming", "split-repeat" in text and "repeat-level" not in front, "no repeat-level before Discussion")

    # ---- old wording/numbers must not appear before Discussion ----------------
    forbidden = ["97.4", "63.7", "0.69/0.40/0.18", "F = 4.129", "Partially supported",
                 "partially supported", "effect z", "tag `v1.0-rc16`", "repeat-level"]
    for f in forbidden:
        chk(f"forbidden in Abstract: {f}", f not in abstract, "absent" if f not in abstract else "FOUND")

    # ---- table self-consistency ----------------------------------------------
    for label, tag in [("ot_all", "otall"), ("ot_nolit", "otnolit"), ("intogen2024", "intogen")]:
        ph = gt[f"path.{tag}.prior.hits"]
        pdh = gt[f"path.{tag}.prior.driver_hits"]
        dh = gt[f"path.{tag}.degree.hits"]
        ddh = gt[f"path.{tag}.degree.driver_hits"]
        chk(f"pathway precision self-check {tag}",
            abs(pdh / ph - gt[f"path.{tag}.prior.precision"]) < 1e-9
            and abs(ddh / dh - gt[f"path.{tag}.degree.precision"]) < 1e-9, "")
    chk("candidate unique row count", gt["cand.unique_rows"] == 11348 and gt["cand.unique_genes"] == 4367,
        (gt["cand.unique_rows"], gt["cand.unique_genes"]))
    chk("rewiring floor decomposition",
        gt["rew.floor_b100"] + gt["rew.floor_b98"] + gt["rew.p_0396"] + 2 == 24,
        (gt["rew.floor_b100"], gt["rew.floor_b98"], gt["rew.p_0396"]))

    # ---- baseline family (Control 19) -----------------------------------------
    bb = gt
    chk("baseline headline median/positive",
        f"{bb['baseline.rwr_best.positive']:.0f}/24" in text
        and f"{bb['baseline.rwr_best.median']:+.4f}" in text,
        (bb["baseline.rwr_best.positive"], bb["baseline.rwr_best.median"]))
    chk("baseline abstract qualification",
        f"median margin was {bb['baseline.rwr_best.median']:+.3f} ({int(bb['baseline.rwr_best.positive'])}/24 positive), about 43% smaller" in abstract,
        f"{bb['baseline.rwr_best.median']:+.3f}")
    chk("baseline closeness beats degree 24/24",
        f"{bb['baseline.closeness_degree.positive']:.0f}/24" in text
        and f"{bb['baseline.closeness_degree.median']:+.4f}" in text,
        (bb["baseline.closeness_degree.positive"], bb["baseline.closeness_degree.median"]))
    chk("baseline strongest counts",
        f"closeness in {int(bb['baseline.best_closeness_count'])} of 24 arms" in text
        and f"eigenvector in {int(bb['baseline.best_eigen_count'])} of 24" in text,
        (bb["baseline.best_closeness_count"], bb["baseline.best_eigen_count"]))
    rng = f"[{bb['baseline.rwr_best.min']:+.4f}, {bb['baseline.rwr_best.max']:+.4f}]".replace("-", "−")
    chk("baseline range", rng in text, (bb["baseline.rwr_best.min"], bb["baseline.rwr_best.max"]))

    # ---- temporal / shared-universe controls ----------------------------------
    chk("D-12 shared genes", f"{int(gt['d12.shared_genes']):,} shared genes" in text, gt["d12.shared_genes"])
    chk("D-12 reactome/intact temporal",
        f"{abs(gt['d12.reactome_temporal']):.4f}" in text and f"{abs(gt['d12.intact_temporal']):.4f}" in text,
        (gt["d12.reactome_temporal"], gt["d12.intact_temporal"]))
    chk("D-12 positive arms", f"{gt['d12.positive_arms']:.0f} of 24 shared-universe arms are positive" in text,
        gt["d12.positive_arms"])
    chk("D-11 reactome two labels",
        f"{abs(gt['d11.reactome_intogen']):.4f}" in text and f"{abs(gt['d11.reactome_temporal']):.4f}" in text,
        (gt["d11.reactome_intogen"], gt["d11.reactome_temporal"]))
    chk("D-09 reactome and range",
        f"{abs(gt['d09.reactome_temporal']):.4f} ± {gt['d09.reactome_sd']:.4f}" in text
        and f"+{gt['d09.min_positive']:.4f} to +{gt['d09.max_positive']:.4f}" in text,
        (gt["d09.reactome_temporal"], gt["d09.reactome_sd"]))
    chk("curator lag scope word",
        "supported explanation among the alternatives tested" in text
        and "curator lag is a supported, not proven, explanation" in text, "")
    chk("no 'not run' temporal claim", "temporal test was not run" not in text, "")

    # ---- rewiring mixing -------------------------------------------------------
    chk("mixing swap deviation", "2|E| swaps" in text and "10|E|" in text, "")
    chk("mixing residual edges range",
        f"{100*gt['mix.shared_min']:.1f}–{100*gt['mix.shared_max']:.1f}%" in text,
        (gt["mix.shared_min"], gt["mix.shared_max"]))
    chk("mixing 10x residual range",
        f"{100*gt['mix10.shared_min']:.1f}–{100*gt['mix10.shared_max']:.1f}%" in text,
        (gt["mix10.shared_min"], gt["mix10.shared_max"]))
    chk("mixing nodes range",
        f"{100*gt['mix.nodes_no_neigh_min']:.0f}–{100*gt['mix.nodes_no_neigh_max']:.0f}% of nodes" in text,
        (gt["mix.nodes_no_neigh_min"], gt["mix.nodes_no_neigh_max"]))
    chk("mixing conservative direction", "conservative (understated), not inflated" in text, "")

    # ---- seed-null status ------------------------------------------------------
    chk("seed null z range",
        f"z = {gt['seed.z_min']:.2f}–{gt['seed.z_max']:.1f}; {int(gt['seed.z_gt5'])}/24 z > 5" in text,
        (gt["seed.z_min"], gt["seed.z_max"], gt["seed.z_gt5"]))
    chk("seed null 24/24", gt["seed.p_sig"] == 24 and "exceeded the degree-matched seed null in all 24 arms" in text,
        gt["seed.p_sig"])
    chk("seed null mean range",
        f"−{abs(gt['seed.null_mean_min']):.3f} to +{gt['seed.null_mean_max']:.3f}" in text,
        (gt["seed.null_mean_min"], gt["seed.null_mean_max"]))
    chk("seed null not re-run removed", "Retained from the released tables with caveats; not re-run" not in text, "")

    # ---- cross-document status consistency ------------------------------------
    def norm(x):
        return re.sub(r"\s+", " ", x)
    nt = norm(text)
    n_notes = norm((ROOT / "docs" / "v6_revision_notes.md").read_text(encoding="utf-8"))
    n_amend = norm((ROOT / "docs" / "pre_registration_amendments.md").read_text(encoding="utf-8"))
    n_resp = norm((ROOT / "docs" / "response_to_reviewers_v6.md").read_text(encoding="utf-8"))
    chk("cross-doc H1 status", "H1 is therefore not confirmed" in nt and "not confirmed" in n_notes,
        "")
    chk("cross-doc curator scope",
        "a supported explanation among the alternatives tested" in n_amend
        and "supported explanation" in n_notes and "supported explanation" in n_resp
        and "strongest single piece of evidence in the project" not in n_amend,
        "")
    chk("cross-doc baseline status",
        "strongest classical baseline" in nt and "strongest classical baseline" in n_notes
        and "strongest classical baseline" in n_resp, "")
    chk("cross-doc mixing status",
        "2|E| swaps" in nt and "2|E| swaps" in n_notes and "2|E| swaps" in n_resp, "")
    chk("amendments no false manuscript claim",
        "the manuscript states the mixing level" in n_amend
        and "the paper now states the qualified claim" in n_amend.lower(), "")

    # ---- v6 minor-comment checks ---------------------------------------------
    readme = (ROOT / "README.md").read_text(encoding="utf-8")
    chk("README no unpublished checkout", "git checkout v1.0-rc16" not in readme, "")
    chk("README no v1.0-rc16 regeneration claim",
        "The v1.0-rc16 release was regenerated" not in readme, "")
    chk("README no v1.0-rc16 citation recommendation",
        "* The v1.0-rc16 release" not in readme, "")
    chk("README points to v2.0-rc5", "git checkout v2.0-rc5" in readme and "`v2.0-rc5`" in readme, "")
    chk("README verification pointer",
        "verify_v6_claims.py" in readme and "verification_report_v6.txt" in readme, "")
    chk("Table 8 z definitions distinguished",
        "Two standardized distances appear and are not comparable" in text
        and "per-resample mean ΔAUROC across 100 resamples" in text
        and "SD(T_null) of the full-fold mean T" in text, "")
    chk("nine tables", len(re.findall(r"\*\*Table \d+\.\*\*", text)) == 9,
        len(re.findall(r"\*\*Table \d+\.\*\*", text)))
    chk("four figures", len(re.findall(r"!\[[^\]]*\]\([^)]+\)", text)) == 4,
        len(re.findall(r"!\[[^\]]*\]\([^)]+\)", text)))

    # ---- generic AI disclosure, identical in §2.14 and Use of AI tools --------
    ai_paras = [p.strip() for p in text.split("\n\n")
                if p.strip().startswith("Large language models were used in three traceable ways")]
    chk("AI disclosure in two places and identical",
        len(ai_paras) == 2 and ai_paras[0] == ai_paras[1], len(ai_paras))
    bad_tokens = ["WorkBuddy", "13–15 December 2026", "desktop agent", "scripts/", "results/", "review/", "manuscript/"]
    chk("AI disclosure generic (no tool, date, file list)",
        bool(ai_paras) and not any(tok in ai_paras[0] for tok in bad_tokens),
        [tok for tok in bad_tokens if ai_paras and tok in ai_paras[0]])

    # ---- citations: all refs cited, all citations listed ----------------------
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
    chk("citations all in reference list", not (cited - listed), sorted(cited - listed))
    chk("reference list all cited", not (listed - cited), sorted(listed - cited))

    # ---- figure files exist ----------------------------------------------------
    for m in re.findall(r"!\[[^\]]*\]\(([^)]+)\)", text):
        fp = Path(m)
        if not fp.is_absolute():
            fp = ROOT / fp
        chk(f"figure exists: {Path(m).name}", fp.exists(), m)

    n_pass = sum(1 for _, ok, _ in results if ok)
    md_sha = hashlib.sha256(MAN.read_bytes()).hexdigest()
    docx = ROOT / "manuscript" / "D1_manuscript_v6.docx"
    docx_sha = hashlib.sha256(docx.read_bytes()).hexdigest() if docx.exists() else "MISSING"
    chk("manuscript DOCX exists", docx.exists(), docx_sha)
    n_pass = sum(1 for _, ok, _ in results if ok)
    lines = [f"v6 verification report: {n_pass} PASS / {len(results) - n_pass} FAIL",
             f"manuscript: {MAN.relative_to(ROOT).as_posix()}",
             f"manuscript_md_sha256: {md_sha}",
             f"manuscript_docx_sha256: {docx_sha}", ""]
    for name, ok, detail in results:
        lines.append(f"[{'PASS' if ok else 'FAIL'}] {name}  {detail}")
    REPORT = REVIEW / "verification_report_v6.txt"
    REPORT.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(lines[0])
    for name, detail in failures:
        print("FAIL:", name, detail)
    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
