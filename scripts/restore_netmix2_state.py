"""Restore the NetMix2 working state (the Temp was cleaned): the code
clone, the MC3 SNV file and the per-network score files."""
from __future__ import annotations

import pathlib
import subprocess
import sys
import time

sys.stdout.reconfigure(encoding="utf-8")
ROOT = pathlib.Path(r"D:\Grade3\swxxx\final\D1\d1-benchmark")
sys.path.insert(0, str(ROOT))

WORK = pathlib.Path(r"C:\Users\PC\AppData\Local\Temp\opencode\netmix2_run")
REPO = pathlib.Path(r"C:\Users\PC\AppData\Local\Temp\opencode\netmix2")
NETS_DIR = ROOT / "data/processed/networks"


def log(msg: str) -> None:
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def main() -> int:
    WORK.mkdir(parents=True, exist_ok=True)
    if not (REPO / "run_netmix2.py").exists():
        log("cloning NetMix2")
        subprocess.run(["git", "clone", "--depth", "1",
                        "https://github.com/raphael-group/netmix2.git",
                        str(REPO)], check=True, capture_output=True)
    # the upstream's syntax error (a stray colon) and its Python-3 needs
    f = REPO / "run_netmix2_cut.py"
    if f.exists():
        t = f.read_text(encoding="utf-8")
        t = t.replace("time_limit=3600*args.time_limit):",
                      "time_limit=3600*args.time_limit)")
        f.write_text(t, encoding="utf-8")

    log("building the MC3 SNV file")
    import gzip
    import numpy as np
    import pandas as pd
    from scipy import stats as sps
    maf = ROOT / "data/raw/cohorts/mc3.v0.2.8.PUBLIC.maf.gz"
    keep, samples = [], set()
    for chunk in pd.read_csv(maf, sep="\t", compression="gzip",
                             usecols=["Hugo_Symbol", "Tumor_Sample_Barcode",
                                      "Variant_Classification"],
                             chunksize=500_000, low_memory=False):
        chunk = chunk[~chunk.Variant_Classification.isin(
            ["Silent", "Intron", "3'UTR", "5'UTR", "RNA", "IGR",
             "Splice_Region", "5'Flank", "3'Flank", "Downstream",
             "Upstream"])]
        chunk = chunk[chunk.Hugo_Symbol.notna() & (chunk.Hugo_Symbol != "")
                      & chunk.Tumor_Sample_Barcode.notna()]
        keep.append(chunk[["Tumor_Sample_Barcode", "Hugo_Symbol"]])
        samples.update(chunk.Tumor_Sample_Barcode.unique().tolist())
    df = pd.concat(keep, ignore_index=True).drop_duplicates()
    wide = (df.groupby("Tumor_Sample_Barcode")["Hugo_Symbol"]
            .apply(lambda s: "\t".join(sorted(set(s)))).reset_index())
    wide.to_csv(WORK / "mc3_snvs.tsv", sep="\t", index=False,
                header=False)
    (WORK / "mc3_samples.txt").write_text(
        "\n".join(sorted(samples)), encoding="utf-8")
    log(f"  the SNV file: {len(wide):,} samples")

    # the per-network score files (the upstream needs one that covers
    # every gene of the network) and the edge lists
    counts = {}
    for genes in df.genes.dropna():
        for g in str(genes).split("\t"):
            counts[g] = counts.get(g, 0) + 1
    heat = pd.DataFrame({"gene": list(counts), "heat": list(counts.values())})
    h = heat.heat.values.astype(float)
    order = np.argsort(h, kind="mergesort")
    ranks = np.empty(len(h), dtype=float)
    ranks[order] = np.arange(1, len(h) + 1)
    rng = np.random.default_rng(20261126)
    jitter = rng.uniform(0.0, 1.0, size=len(h))
    pmap = dict(zip(heat.gene, np.clip((ranks + jitter - 0.5) / len(h),
                                      1e-12, 1.0)))
    from d1.networks.io import load_network
    for net in ("reactome", "funmap", "string_full700", "string_phys700",
                "rna_coexp", "intact"):
        nf = NETS_DIR / f"{net}.tsv"
        if not nf.exists():
            continue
        genes, A = load_network(str(nf))
        (WORK / f"{net}_scores.tsv").write_text(
            "".join(f"{g}\t{pmap.get(g, 1.0):.6g}\n" for g in genes),
            encoding="utf-8")
        with (WORK / f"{net}_edges.tsv").open("w", encoding="utf-8") as fh:
            fh.write(nf.read_text(encoding="utf-8"))
    log("the working state is restored")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
