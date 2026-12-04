"""Keep the whole project's figure set in one place, and keep the
provenance of every number in the repository rather than on the figure.

1. the figures that already existed in figures/ are copied into
   figures/post_defence/ with a P prefix, so the paper's figure set is
   one folder;
2. the "Source:" part of every caption (which the figures no longer
   print) is written to results/tables/figure_provenance.tsv.
"""
from __future__ import annotations

import pathlib
import re
import shutil

ROOT = pathlib.Path(__file__).resolve().parents[1]
FIGDIR = ROOT / "figures"
POST = FIGDIR / "post_defence"
SRC = ROOT / "scripts/make_post_defence_figures.py"
OUT = ROOT / "results/tables/figure_provenance.tsv"

# the figures that already existed, in the paper's order
EXISTING = [
    ("figure1_pilot_overview.png", "P01", "the pilot overview of the benchmark"),
    ("figure2_main_heatmap.png", "P02", "the 24-arm margin heatmap"),
    ("figure2_d09_d11_d12.png", "P03", "the transfer grids"),
    ("figure2_d09_temporal_strip.png", "P04", "the temporal transfer strip"),
    ("figure4_depmap_validation.png", "P05", "the DepMap validation"),
    ("figure5_split_design.png", "P06", "the split-design comparison"),
    ("figure5_stability_atlas.png", "P07", "the stability atlas"),
    ("figure5b_stability_attribution.png", "P08", "the stability attribution"),
    ("figure6_network_stability.png", "P09", "the network stability"),
    ("figure7_consensus_prior.png", "P10", "the consensus prior"),
    ("figure8_stability_tradeoff.png", "P11", "the stability trade-off"),
    ("figure9_pauc_top10.png", "P12", "the precision at 10"),
    ("cancer_type_forest.png", "P13", "the cancer-type arbitration"),
    ("deck_main_heatmap.png", "P14", "the main deck heatmap"),
    ("deck_stability.png", "P15", "the main deck stability panel"),
    ("deck_research_map.png", "P16", "the research map"),
]


def main() -> int:
    POST.mkdir(parents=True, exist_ok=True)
    rows = []
    for name, tag, what in EXISTING:
        src = FIGDIR / name
        if not src.exists():
            print(f"missing: {name}")
            continue
        dst = POST / f"{tag}_{name}"
        shutil.copy2(src, dst)
        rows.append((tag, dst.name, what, "the project's own figure set"))

    # the provenance of the new figures: the part of the caption that the
    # figure no longer prints
    text = SRC.read_text(encoding="utf-8")
    for m in re.finditer(r'\ndef (fig\d+)\(\) -> str:', text):
        name = m.group(1)
        start = m.start()
        nxt = text.find("\ndef ", start + 5)
        seg = text[start:nxt if nxt > 0 else len(text)]
        cap = re.search(r'caption\(fig,\s*(".*?")\)\s*$', seg, re.S)
        if not cap:
            continue
        body = cap.group(1)
        strings = re.findall(r'"([^"]*)"', body)
        full = " ".join(strings)
        src_txt = ""
        if "Source:" in full:
            src_txt = full.split("Source:", 1)[1].strip().rstrip('"')
        title = re.search(r'(?:ax\.set_title|fig\.suptitle)\(\s*"([^"]*)"', seg)
        rows.append((name, f"{name}_*.png",
                     (title.group(1) if title else "")[:80], src_txt))

    with OUT.open("w", encoding="utf-8", newline="\n") as fh:
        fh.write("figure\tfile\twhat it shows\twhere the numbers come from\n")
        for r in sorted(rows):
            fh.write("\t".join(x.replace("\t", " ") for x in r) + "\n")
    print(f"wrote {OUT.name} ({len(rows)} figures)")
    print(f"the figure set: {len(list(POST.glob('*.png')))} files in "
          f"{POST.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
