#!/usr/bin/env python
"""OMA taxonomy for the Fig 4 profiles: the path from LUCA of every OMA genome.

OMA gives pseudo-taxids (negative) to the genomes it does not place with an NCBI taxid: in
All.May2026 every prokaryote (GTDB taxonomy) and a few eukaryotes. The local NCBI taxonomy does
not know them, so the clade bins of Fig 4 resolve them through this path to their nearest
ancestor known to NCBI (Bacteria, Archaea, or a eukaryotic species/genus).

One request (~0.7 MB) to the OMA REST API; writes data/cache/oma_taxonomy.tsv:
taxon_id, code, name, path (taxon ids LUCA -> genome, comma-separated), oma_release, fetched.
Needs internet. Skipped when the cache is already of the current OMA release.

    python pipeline/04_oma_benchmark/fetch_oma_taxonomy.py
    python pipeline/04_oma_benchmark/fetch_oma_taxonomy.py --force
"""
from __future__ import annotations

import argparse
import datetime as dt
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(next(p for p in Path(__file__).resolve().parents if (p / "eukfig" / "config.py").exists())))

from eukfig import config  # noqa: E402

API = "https://omabrowser.org/api"
CACHE = config.CACHE_DIR / "oma_taxonomy.tsv"


def get_json(url: str):
    import requests  # installed with omadb
    r = requests.get(url, timeout=300)
    r.raise_for_status()
    return r.json()


def genome_paths(tree: dict) -> list[tuple[str, str, str, str]]:
    """(taxon_id, code, name, path) of every leaf of the taxonomy dictionary of the API."""
    rows, stack = [], [(tree, [])]
    while stack:
        node, path = stack.pop()
        path = path + [str(node["id"])]
        if node.get("children"):
            stack += [(c, path) for c in node["children"]]
        else:
            rows.append((str(node["id"]), node.get("code", ""), node.get("name", ""), ",".join(path)))
    return sorted(rows)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--force", action="store_true", help="fetch even if the cache is of the current release")
    ap.add_argument("--out", default=str(CACHE))
    a = ap.parse_args(argv)
    out = Path(a.out)
    release = get_json(f"{API}/version/")["oma_version"]
    if out.exists() and not a.force:
        have = pd.read_csv(out, sep="\t", dtype=str, usecols=["oma_release"])["oma_release"]
        if len(have) and (have == release).all():
            print(f"{out.name}: {len(have):,} genomes of {release} already cached")
            return 0
    rows = genome_paths(get_json(f"{API}/taxonomy/?type=dictionary"))
    t = pd.DataFrame(rows, columns=["taxon_id", "code", "name", "path"])
    t["oma_release"] = release
    t["fetched"] = dt.date.today().isoformat()
    out.parent.mkdir(parents=True, exist_ok=True)
    t.to_csv(out, sep="\t", index=False)
    neg = t["taxon_id"].str.startswith("-")
    print(f"{len(t):,} genomes of {release} ({neg.sum():,} with an OMA pseudo-taxid) -> {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
