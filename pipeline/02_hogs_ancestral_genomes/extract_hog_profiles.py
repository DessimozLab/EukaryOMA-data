#!/usr/bin/env python
"""Genes per species of selected root HOGs (Fig 4 phylogenetic profiles), streamed from the
orthoXML (memory bounded by one root HOG; no pyham). Takes minutes, not hours.

    python pipeline/02_hogs_ancestral_genomes/extract_hog_profiles.py                     # HOGs of the Fig 4 families
    python pipeline/02_hogs_ancestral_genomes/extract_hog_profiles.py --hogs HOG:0016046 HOG:0153750
    python pipeline/02_hogs_ancestral_genomes/extract_hog_profiles.py --orthoxml X.orthoxml --out profiles.tsv

HOG ids may be given with or without the _<taxonId> suffix of FastOMA (HOG:0016046_51 = HOG:0016046).
With hogs: reroot the re-rooted orthoXML is read: a re-rooted HOG keeps its number, and the parts
split off it are other rootHOGs (HOG:0016046.r1_...).
Default HOG list: main_rootHOGs of figure_sources/families/data/family_reports/families.tsv, the rootHOGs of every
families/<family>/roothogs.tsv, and the eukaryoma_hogs column of config/fig4_families.tsv.
Writes <cluster.results_dir>/hog_profiles.tsv: hog_id, hog_id_run, root_level, species, n_genes.
"""
from __future__ import annotations

import argparse
import re
import sys
from collections import Counter
from pathlib import Path

import pandas as pd

REPO = next(p for p in Path(__file__).resolve().parents if (p / "eukfig" / "config.py").exists())
sys.path.insert(0, str(REPO))

from eukfig import config  # noqa: E402

NS = "{http://orthoXML.org/2011/}"


def strip(h: str) -> str:
    return re.sub(r"_\d+$", "", str(h).strip())


def wanted_hogs(cfg, extra=()) -> set[str]:
    want = {strip(h) for h in extra}
    kit = REPO / "figure_sources/families" / "data" / "family_reports"
    fam = kit / "families.tsv"
    if fam.exists():
        t = pd.read_csv(fam, sep="\t", dtype=str).fillna("")
        for col in ("main_rootHOGs", "main_rootHOG"):
            if col in t:
                for v in t[col]:
                    want |= {strip(x) for x in re.split(r"[,;]", v) if x.strip().startswith("HOG:")}
    for rh in (kit / "families").glob("*/roothogs.tsv"):
        want |= {strip(x) for x in pd.read_csv(rh, sep="\t", dtype=str)["rootHOG"] if str(x).startswith("HOG:")}
    table = REPO / cfg.fig.get("fig4", {}).get("families_table", "config/fig4_families.tsv")
    if table.exists():
        t = pd.read_csv(table, sep="\t", dtype=str).fillna("")
        for v in t.get("eukaryoma_hogs", []):
            want |= {strip(x) for x in re.split(r"[,;]", v) if x.strip()}
    return want


def gene_species(orthoxml) -> dict[str, str]:
    from lxml import etree
    mapping, current = {}, None
    for event, elem in etree.iterparse(str(orthoxml), events=("start", "end"),
                                       tag=(NS + "species", NS + "gene", NS + "groups")):
        if elem.tag == NS + "groups":
            break
        if elem.tag == NS + "species":
            if event == "start":
                current = elem.get("name")
            else:
                elem.clear()
        elif event == "end":
            mapping[elem.get("id")] = current
            elem.clear()
    return mapping


def profiles(orthoxml, want: set[str]) -> pd.DataFrame:
    from lxml import etree
    sp_of = gene_species(orthoxml)
    rows, found = [], set()
    for _event, elem in etree.iterparse(str(orthoxml), events=("end",), tag=NS + "orthologGroup"):
        parent = elem.getparent()
        if parent is None or parent.tag != NS + "groups":
            continue  # nested group: handled with its root
        rid = elem.get("id")
        sid = strip(rid)
        if sid in want:
            level = next((p.get("value") for p in elem.findall(NS + "property") if p.get("name") == "TaxRange"), "")
            counts = Counter(sp_of.get(g.get("id"), "?") for g in elem.iter(NS + "geneRef"))
            rows += [(sid, rid, level, sp, n) for sp, n in sorted(counts.items())]
            found.add(sid)
        elem.clear()
        while elem.getprevious() is not None:
            del parent[0]
        if found >= want:
            break
    missing = sorted(want - found)
    if missing:
        print(f"  not found in {Path(orthoxml).name}: {len(missing)} {missing[:10]}")
    return pd.DataFrame(rows, columns=["hog_id", "hog_id_run", "root_level", "species", "n_genes"])


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--orthoxml", help="default: the orthoXML of the HOGs of the config (FastOMA's, or the re-rooted copy)")
    ap.add_argument("--hogs", nargs="*", default=[], help="extra root HOG ids")
    ap.add_argument("--only", action="store_true", help="only the --hogs ids, not the Fig 4 families")
    ap.add_argument("--out", help="default: <cluster.results_dir>/hog_profiles.tsv")
    a = ap.parse_args(argv)
    cfg = config.load()
    ox = Path(a.orthoxml) if a.orthoxml else cfg.hogs_orthoxml()
    if not ox.exists():
        sys.exit(f"not found: {ox} (hogs: {cfg.hogs}; the re-rooted orthoXML is made by pipeline/02_hogs_ancestral_genomes/run_reroot.sbatch)")
    want = {strip(h) for h in a.hogs} if a.only else wanted_hogs(cfg, a.hogs)
    print(f"{len(want)} root HOGs requested; streaming {ox}")
    df = profiles(ox, want)
    out = Path(a.out) if a.out else cfg.cluster_results() / "hog_profiles.tsv"
    out.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(out, sep="\t", index=False)
    print(f"{df['hog_id'].nunique()} HOGs, {len(df)} rows -> {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
