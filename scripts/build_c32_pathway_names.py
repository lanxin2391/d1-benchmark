"""B7 -- attach Reactome names / upper-level biological processes to the
Control-32 pathway identifiers.

The `Interaction context` column of the raw Reactome interactor export is
a MIX of Event levels (Reaction, Complex, ...), not Pathway ids.  This
script resolves every id used by `c32_pathway_enrichment_drivers.tsv`
against the Reactome ContentService (current release), joins the
reaction->parent-pathway mapping from `reactome_reaction_exporter.txt`,
and maps parent pathways to top-level biological processes (Topics) via
`LowerLevelPathway2Topic_Human.txt`.

It is a pure LOOKUP: it never recomputes any Control-32 statistic and never
writes to an existing released table.  Its only output is a NEW table
`results/tables/c32_pathway_name_map.tsv` plus a raw cache under data/raw/.

Version note (TO CONFIRM, docs/datasets_sources.md:101-105): the local
interactor export is content version 86 (Sept 2023) but was downloaded from
`current`; the dictionaries and the API are the current release (2026-03).
ID coverage is therefore reported explicitly instead of being assumed.
"""
from __future__ import annotations

import json
import sys
import time
import urllib.error
import urllib.request
from collections import Counter
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw" / "networks" / "reactome"
TABLES = ROOT / "results" / "tables"
CACHE = RAW / "c32_id_contentservice_cache.jsonl"
OUT = TABLES / "c32_pathway_name_map.tsv"
API = "https://reactome.org/ContentService/data/query/ids"
BATCH = 20


def log(msg: str) -> None:
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def fetch(batch: list[str]) -> list[dict]:
    data = ",".join(batch).encode()
    req = urllib.request.Request(
        API, data=data,
        headers={"Content-Type": "text/plain", "User-Agent": "Mozilla/5.0"},
    )
    for attempt in range(4):
        try:
            with urllib.request.urlopen(req, timeout=60) as fh:
                obj = json.load(fh)
            if isinstance(obj, list):
                return obj
            log(f"  unexpected API response: {str(obj)[:120]}")
        except (urllib.error.URLError, TimeoutError, ValueError,
                ConnectionError, OSError) as e:
            log(f"  retry {attempt + 1} for {len(batch)} ids: "
                f"{type(e).__name__}: {e}")
            time.sleep(2 + 2 * attempt)
    return []


def resolve_all(ids: list[str]) -> dict[str, dict]:
    """Resolve ids with a resumable jsonl cache."""
    cache: dict[str, dict] = {}
    if CACHE.exists():
        for line in CACHE.read_text(encoding="utf-8").splitlines():
            try:
                d = json.loads(line)
                cache[d["stId"]] = d
            except (ValueError, KeyError):
                continue
    todo = [i for i in ids if i not in cache]
    log(f"cached {len(cache)} ids; {len(todo)} to resolve")
    with CACHE.open("a", encoding="utf-8") as fh:
        for k in range(0, len(todo), BATCH):
            batch = todo[k:k + BATCH]
            res = fetch(batch)
            for d in res:
                sid = d.get("stId")
                if not sid:
                    continue
                rec = {"stId": sid,
                       "displayName": d.get("displayName") or "",
                       "schemaClass": d.get("schemaClass") or "",
                       "speciesName": d.get("speciesName") or ""}
                cache[sid] = rec
                fh.write(json.dumps(rec, ensure_ascii=False) + "\n")
            if (k // BATCH) % 25 == 0:
                log(f"  {k + len(batch)}/{len(todo)} resolved "
                    f"(cache={len(cache)})")
            time.sleep(0.08)
    return cache


def main() -> int:
    c = pd.read_csv(TABLES / "c32_pathway_enrichment_drivers.tsv", sep="\t")
    ids = sorted({p.replace("reactome:", "") for p in c.pathway})
    log(f"c32 uses {len(ids)} distinct Reactome ids")

    # ---- 1. resolve every id against the current Reactome release --------
    resolved = resolve_all(ids)
    log(f"resolved {len(resolved)} / {len(ids)} ids "
        f"({100 * len(resolved) / len(ids):.2f}%)")
    classes = Counter(v["schemaClass"] for v in resolved.values())
    log("  schemaClass: " + str(dict(classes)))

    # ---- 2. reaction -> parent pathway ----------------------------------
    r2parent: dict[str, str] = {}
    exp = RAW / "reactome_reaction_exporter.txt"
    if exp.exists():
        with exp.open(encoding="utf-8", errors="replace") as fh:
            fh.readline()
            for line in fh:
                q = line.rstrip("\n").split("\t")
                if len(q) >= 3 and q[1].startswith("R-HSA-"):
                    r2parent.setdefault(q[1], q[0])
    log(f"reaction exporter: {len(r2parent)} reactions -> "
        f"{len(set(r2parent.values()))} parent pathways")

    # ---- 3. pathway id -> name, subpathway -> Topic ----------------------
    p2name: dict[str, str] = {}
    f_path = RAW / "ReactomePathways.txt"
    if f_path.exists():
        for line in f_path.open(encoding="utf-8", errors="replace"):
            q = line.rstrip("\n").split("\t")
            if len(q) >= 2 and q[0].startswith("R-HSA-"):
                p2name[q[0]] = q[1]
    t2topic: dict[str, str] = {}
    f_topic = RAW / "LowerLevelPathway2Topic_Human.txt"
    if f_topic.exists():
        t = pd.read_csv(f_topic, sep="\t")
        t2topic = dict(zip(t.SubPathwayID, t.TopicName))
    log(f"pathway names: {len(p2name)} | subpathway->topic: {len(t2topic)}")

    # ---- 4. build the lookup table (pure outer join, no statistics) -----
    rows = []
    for i in ids:
        r = resolved.get(i, {})
        parent = r2parent.get(i, "")
        rows.append({
            "pathway": "reactome:" + i,
            "id": i,
            "name": r.get("displayName", ""),
            "class": r.get("schemaClass", "unresolved"),
            "species": r.get("speciesName", ""),
            "parent_pathway_id": parent,
            "parent_pathway_name": p2name.get(parent, ""),
            "topic": t2topic.get(parent, ""),
        })
    out = pd.DataFrame(rows)
    out.to_csv(OUT, sep="\t", index=False, lineterminator="\n")
    log(f"wrote {OUT} ({len(out)} rows)")

    # ---- 5. coverage report (hard requirement of B7-3) ------------------
    named = out[out.name != ""]
    sig = c[(c.label == "intogen2024") & (c.q < 0.05)]
    sig_ids = {p.replace("reactome:", "") for p in sig.pathway}
    sig_named = out[(out.id.isin(sig_ids)) & (out.name != "")]
    log("=== B7-3 coverage ===")
    log(f"  all {len(ids)} ids: {len(named)} named "
        f"({100 * len(named) / len(ids):.2f}%)")
    log(f"  intogen2024 q<0.05 {len(sig_ids)} ids: {len(sig_named)} named "
        f"({100 * len(sig_named) / len(sig_ids):.2f}%)")
    for lab, g in c.groupby("label"):
        s = {p.replace("reactome:", "") for p in g.loc[g.q < 0.05, "pathway"]}
        n = out[(out.id.isin(s)) & (out.name != "")]
        log(f"  {lab}: {len(n)}/{len(s)} named")
    byclass = Counter(out.loc[out.name != "", "class"])
    log("  named by class: " + str(dict(byclass)))
    withtopic = out[(out.topic != "")]
    log(f"  ids with an upper-level Topic: {len(withtopic)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
