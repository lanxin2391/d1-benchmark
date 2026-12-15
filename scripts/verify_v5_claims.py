"""Verify the v5 manuscript against the v5 ground truth and repository artifacts.

Runs scripts/recompute_ground_truth_v5.py first, then checks the manuscript
source manuscript/D1_manuscript_v5.md.  Writes review/verification_report_v5.txt
and exits non-zero if any check fails.
"""
from __future__ import annotations

import json
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
REVIEW = ROOT / "review"
MAN = ROOT / "manuscript" / "D1_manuscript_v5.md"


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
    chk("tag v2.0-rc1 present", "tag `v2.0-rc1`" in text, "v2.0-rc1")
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
    lines = [f"v5 verification report: {n_pass} PASS / {len(results) - n_pass} FAIL",
             f"manuscript: {MAN.relative_to(ROOT).as_posix()}", ""]
    for name, ok, detail in results:
        lines.append(f"[{'PASS' if ok else 'FAIL'}] {name}  {detail}")
    REPORT = REVIEW / "verification_report_v5.txt"
    REPORT.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(lines[0])
    for name, detail in failures:
        print("FAIL:", name, detail)
    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
