#!/usr/bin/env python
"""OMA's Metazoa root HOGs of the 11 shared genomes (Fig 2B): members and completeness from the OMA browser API.

For every OMA root HOG at Metazoa that has genes in the 11 genomes (figure_sources/oma_benchmark/data/oma11/genes.tsv.gz), fetch
  /api/hog/HOG:<id>/                    completeness_score (OMA: fraction of the level's genomes with a member)
  /api/hog/HOG:<id>/members/?level=Metazoa   the members: species (taxon id) of each gene
Raw answers are cached in data/cache/oma_hogs/<id>.json (one file per HOG; reruns fetch only what is missing).
Writes figure_sources/oma_benchmark/data/oma11/oma_metazoa_hogs.tsv.gz: hog, completeness, genes, species, and the species per animal group
(sponges, ctenophores, placozoans, cnidarians, bilaterians), the species of the 11 genomes, other species.

    python pipeline/04_oma_benchmark/fetch_oma_metazoa_hogs.py [--workers 6]
"""
from __future__ import annotations

import argparse
import json
import sys
import time
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pandas as pd

REPO = next(p for p in Path(__file__).resolve().parents if (p / "eukfig" / "config.py").exists())
sys.path.insert(0, str(REPO))
from eukfig import config  # noqa: E402
from eukfig.taxonomy import ncbi  # noqa: E402

API = "https://omabrowser.org/api"
CACHE = REPO / "data" / "cache" / "oma_hogs"
DATA = REPO / "figure_sources/oma_benchmark" / "data" / "oma11"
ELEVEN = {"9606", "7955", "7227", "6239", "45351", "10228", "400682", "27923", "81824", "4932", "3055"}
OMA_TAXID = {"-2589": 8839}   # OMA's own id for the duck (Anas platyrhynchos); NCBI does not know negative ids
GROUPS = {"sponges": 6040, "ctenophores": 10197, "placozoans": 10226, "cnidarians": 6073, "bilaterians": 33213}


def get(url: str, tries: int = 4):
    for i in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "eukfig/1.0"}), timeout=120) as r:
                return json.load(r)
        except Exception:  # noqa: BLE001
            if i == tries - 1:
                raise
            time.sleep(2 * (i + 1))


def fetch(hog: str):
    f = CACHE / f"{hog}.json"
    if f.exists():
        return
    info = get(f"{API}/hog/HOG:{hog}/")
    info = info[0] if isinstance(info, list) else info
    mem = get(f"{API}/hog/HOG:{hog}/members/?level=Metazoa")
    out = {"hog": hog, "level": info.get("level"), "completeness": info.get("completeness_score"),
           "members": [[m["omaid"], str(m["species"]["taxon_id"])] for m in mem["members"]]}
    f.write_text(json.dumps(out))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--workers", type=int, default=6)
    a = ap.parse_args(argv)
    CACHE.mkdir(parents=True, exist_ok=True)
    g = pd.read_csv(DATA / "genes.tsv.gz", sep="\t", dtype=str).fillna("")
    hogs = sorted(set(g.oma_roothog[g.oma_level == "Metazoa"]))
    todo = [h for h in hogs if not (CACHE / f"{h}.json").exists()]
    print(f"{len(hogs)} OMA Metazoa root HOGs; {len(todo)} to fetch")
    with ThreadPoolExecutor(a.workers) as ex:
        for i, _ in enumerate(ex.map(fetch, todo), 1):
            if i % 250 == 0:
                print(f"  {i}/{len(todo)}", flush=True)
    db = ncbi(config.load().path("ncbi_taxonomy_db", required=False))
    rows, taxa = [], set()
    recs = [json.loads((CACHE / f"{h}.json").read_text()) for h in hogs]
    for r in recs:
        taxa |= {t for _, t in r["members"]}
    lin = {}
    for t in taxa:
        try:
            lin[t] = set(db.get_lineage(OMA_TAXID.get(t, int(t))))
        except ValueError:
            print(f"WARNING: taxon {t} not in the NCBI database (no animal group)")
            lin[t] = set()
    for r in recs:
        sp = {t for _, t in r["members"]}
        row = {"hog": r["hog"], "oma_level": r["level"], "completeness": r["completeness"], "genes": len(r["members"]),
               "species": len(sp), "species_in_11": len(sp & ELEVEN), "species_not_in_11": len(sp - ELEVEN)}
        for k, v in GROUPS.items():
            row[k] = sum(v in lin[t] for t in sp)
        row["species_list"] = ",".join(sorted(sp, key=int))
        rows.append(row)
    out = pd.DataFrame(rows)
    out.to_csv(DATA / "oma_metazoa_hogs.tsv.gz", sep="\t", index=False)
    print(f"wrote {DATA / 'oma_metazoa_hogs.tsv.gz'} ({len(out)} HOGs)")


if __name__ == "__main__":
    main()
