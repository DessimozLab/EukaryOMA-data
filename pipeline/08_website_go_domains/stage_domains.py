#!/usr/bin/env python
"""Domains of the human genes (Fig 3: domain architectures new in Metazoa) -> figure_sources/ancestral_metazoa/data/domains/.

CATH/Gene3D regions of every human protein of the run, from the EukaryOMA website (/api/protein/<entry>/domains/, the
annotation of the website's protein pages; the cache data/cache/eukaryoma_web/web_cache.json.gz is shared with
pipeline/07_literature/stage_older_support.py). The human proteins and their website entries come from the website's genome listing.

  human_domains.tsv.gz   prot_id (run id), omaid, entry_nr, length, architecture (CATH superfamilies in sequence order,
                         consecutive repeats collapsed), superfamilies (the set, sorted), regions (id:start-end;...)
  cath_names.tsv         superfamily id -> name (as the website gives it)

    python pipeline/08_website_go_domains/stage_domains.py [--offline] [--workers 6]
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd

REPO = next(p for p in Path(__file__).resolve().parents if (p / "eukfig" / "config.py").exists())
sys.path.insert(0, str(REPO))
from eukfig import config  # noqa: E402
from eukfig.website import Site  # noqa: E402

OUT = REPO / "figure_sources/ancestral_metazoa" / "data" / "domains"
DOM_CACHE = config.CACHE_DIR / "eukaryoma_web" / "web_cache.json.gz"
HUMAN = "X2091"   # the website's genome code of Homo sapiens


def parse(v):
    """website domains answer -> [(superfamily, name, start, end)] in sequence order (CATH/Gene3D only)"""
    out = []
    for r in (v or {}).get("regions") or []:
        if r.get("source") != "CATH/Gene3D" or not r.get("domainid"):
            continue
        for seg in str(r.get("location") or "").split(","):
            if ":" in seg:
                a, b = seg.split(":")[:2]
                out.append((r["domainid"], r.get("name") or "", int(a), int(b)))
    return sorted(out, key=lambda x: x[2])


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--offline", action="store_true")
    ap.add_argument("--workers", type=int, default=6)
    a = ap.parse_args(argv)
    cfg = config.load()
    base = (cfg.laptop.get("eukaryoma_website") or "https://eukaryoma.unil.ch").rstrip("/")
    listing = Site(base, a.offline).all_pages(f"/api/genome/{HUMAN}/proteins/", f"genome_proteins_entry:{HUMAN}",
                                              per_page=5000, keep=["canonicalid", "omaid", "entry_nr",
                                                                   "sequence_md5", "oma_hog_id"])
    print(f"human proteins on the website: {len(listing):,}")
    dom = Site(base, a.offline, cache=DOM_CACHE)
    res = dom.many([(f"dom:{r['entry_nr']}", f"/api/protein/{r['entry_nr']}/domains/") for r in listing],
                   a.workers, "domains")
    rows, names = [], {}
    for r in listing:
        v = res.get(f"dom:{r['entry_nr']}")
        d = parse(v)
        for sf, nm, _, _ in d:
            names.setdefault(sf, nm)
        arch = []
        for sf, *_ in d:
            if not arch or arch[-1] != sf:
                arch.append(sf)
        rows.append({"prot_id": r["canonicalid"], "omaid": r["omaid"], "entry_nr": r["entry_nr"],
                     "length": (v or {}).get("length"), "architecture": " ".join(arch),
                     "superfamilies": " ".join(sorted(set(arch))),
                     "regions": ";".join(f"{sf}:{s}-{e}" for sf, _, s, e in d),
                     "annotated": v is not None})
    OUT.mkdir(parents=True, exist_ok=True)
    t = pd.DataFrame(rows)
    t.to_csv(OUT / "human_domains.tsv.gz", sep="\t", index=False)
    pd.DataFrame(sorted(names.items()), columns=["superfamily", "name"]).to_csv(OUT / "cath_names.tsv", sep="\t",
                                                                                 index=False)
    print(f"written {OUT / 'human_domains.tsv.gz'}: {len(t):,} proteins, {int((t.architecture != '').sum()):,} with a "
          f"CATH domain, {int((~t.annotated).sum())} not answered; {len(names):,} superfamilies")
    return 0


if __name__ == "__main__":
    sys.exit(main())
