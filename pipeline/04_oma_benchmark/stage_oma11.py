#!/usr/bin/env python
"""The 11 genomes that OMA and EukaryOMA share (Fig 2): the OMA and the EukaryOMA root level of every gene.

Sources:
  the genes        the website's protein list of each genome (the run's proteome; run ids = canonicalid)
  OMA              the analysis kit (paths.yaml oma11_dir): run2oma.tsv matches every run protein by sequence MD5 to its
                   current OMA entry and OMA root HOG; oma_root_levels.json.gz gives each OMA root HOG's level (OMA API)
  EukaryOMA        the kit's roothogs_oma11.tsv.gz (paths.yaml oma11_roothogs: the rootHOG of each protein in the HOGs
                   of the figures) and hog_stats.tsv.gz of the cluster step (root level and completeness of each
                   rootHOG); a protein in no rootHOG is a singleton
Writes figure_sources/oma_benchmark/data/oma11/:
  genes.tsv.gz     taxid, genome, protein, oma_entry, match (unique / same root: matched; none / ambiguous: left out of
                   the comparisons), oma_roothog, oma_level, oma_level_taxid, euk_roothog, euk_level (node of the run
                   tree), euk_cs, website_hog
  relatives.tsv    per genome, the other species of its genus, family, order, class and phylum in OMA (the release
                   FastOMA used, data/cache/oma_taxonomy.tsv) and in EukaryOMA

    python pipeline/04_oma_benchmark/stage_oma11.py [--offline]
"""
from __future__ import annotations

import argparse
import gzip
import json
import sys
import warnings
from pathlib import Path

import pandas as pd

REPO = next(p for p in Path(__file__).resolve().parents if (p / "eukfig" / "config.py").exists())
sys.path.insert(0, str(REPO))
from eukfig import config  # noqa: E402
from eukfig.io import manifest_row, write_manifest  # noqa: E402
from eukfig.taxonomy import ncbi  # noqa: E402
from eukfig.website import Site  # noqa: E402

OUT = REPO / "figure_sources/oma_benchmark" / "data" / "oma11"
GENOMES = {"9606": "human", "7955": "zebrafish", "7227": "fly", "6239": "nematode", "45351": "sea anemone",
           "10228": "placozoan", "400682": "sponge", "27923": "ctenophore", "81824": "Monosiga", "4932": "yeast",
           "3055": "Chlamydomonas"}
RANKS = ["genus", "family", "order", "class", "phylum"]


def lineage(db, t):
    try:
        return db.get_lineage(int(t))
    except (ValueError, TypeError):
        return []


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--offline", action="store_true")
    a = ap.parse_args(argv)
    warnings.filterwarnings("ignore")
    cfg = config.load()
    base = (cfg.laptop.get("eukaryoma_website") or "https://eukaryoma.unil.ch").rstrip("/")
    site = Site(base, a.offline)
    genomes = site.get("/api/genome/?per_page=2000") or []
    code = {str(g["taxon_id"]): g["code"] for g in genomes if str(g["taxon_id"]) in GENOMES}
    web = []
    for t, c in code.items():
        rows = site.all_pages(f"/api/genome/{c}/proteins/", f"genome_proteins:{c}", per_page=5000,
                              keep=["canonicalid", "sequence_md5", "oma_hog_id", "omaid"])
        web.append(pd.DataFrame(rows).assign(taxid=t))
    web = pd.concat(web)
    src = cfg.path("oma11_dir")
    r2o = pd.read_csv(src / "run2oma.tsv", sep="\t", dtype=str).fillna("")
    levels = json.load(gzip.open(src / "oma_root_levels.json.gz", "rt"))["root"]
    rh = pd.read_csv(cfg.path("oma11_roothogs"), sep="\t", header=None, names=["euk_roothog", "protein", "omamer_root"],
                     dtype=str)
    hs = pd.read_csv(cfg.intermediate("unfiltered") / "hog_stats.tsv.gz", sep="\t",
                     usecols=["hog_id", "qual", "root_level"], dtype={"root_level": str})
    hs["euk_roothog"] = hs.hog_id.str.replace(r"_\d+$", "", regex=True)
    d = web.merge(r2o, left_on=["taxid", "canonicalid"], right_on=["taxid", "protein"], how="left")
    miss = d.protein.isna().sum()
    if miss:
        print(f"WARNING: {miss} website proteins are not in the kit's run2oma.tsv (another proteome?)")
    d = d.merge(rh[["protein", "euk_roothog"]], on="protein", how="left")
    d = d.merge(hs[["euk_roothog", "qual", "root_level"]], on="euk_roothog", how="left")
    bad = d.euk_roothog.notna() & d.root_level.isna()
    if bad.any():
        print(f"WARNING: {int(bad.sum())} rootHOGs of the kit are not in hog_stats (another run?)")
    d["oma_level"] = d.oma_roothog.map(levels).fillna("")
    db = ncbi(cfg.path("ncbi_taxonomy_db", required=False))
    names = sorted({x for x in d.oma_level if x and x != "LUCA"})
    tr = db.get_name_translator(names) if db is not None else {}
    # a name can be several NCBI taxa (OMA's "Vertebrata" is also a red-alga genus, "Drosophila" a fungus genus): take the
    # taxon on the lineage of the gene's own genome (an OMA root level is an ancestor of every member)
    lin_of = {t: set(lineage(db, t)) for t in sorted(set(d.taxid))} if db is not None else {}

    def level_taxid(name, genome):
        if name == "LUCA":
            return "1"
        cands = tr.get(name, [])
        on = [c for c in cands if c in lin_of.get(genome, set())]
        return str((on or cands or [""])[0])
    pairs = {(x, t): level_taxid(x, t) for x, t in set(zip(d.oma_level, d.taxid)) if x}
    d["oma_level_taxid"] = [pairs.get((x, t), "") for x, t in zip(d.oma_level, d.taxid)]
    unknown = sorted({x for x in d.oma_level if x and x != "LUCA" and x not in tr})
    if unknown:
        print(f"WARNING: OMA levels unknown to the NCBI taxonomy: {unknown[:8]}")
    out = pd.DataFrame({"taxid": d.taxid, "genome": d.taxid.map(GENOMES), "protein": d.canonicalid,
                        "oma_entry": d.omaid_y if "omaid_y" in d else d.omaid, "match": d.match,
                        "oma_roothog": d.oma_roothog, "oma_level": d.oma_level, "oma_level_taxid": d.oma_level_taxid,
                        "euk_roothog": d.euk_roothog.fillna(""), "euk_level": d.root_level.fillna(""),
                        "euk_cs": d.qual.round(4), "website_hog": d.oma_hog_id.fillna("")})
    OUT.mkdir(parents=True, exist_ok=True)
    out.to_csv(OUT / "genes.tsv.gz", sep="\t", index=False)
    # relatives in OMA (the release FastOMA used) and in EukaryOMA
    tax = pd.read_csv(config.CACHE_DIR / "oma_taxonomy.tsv", sep="\t", dtype=str)
    oma_lins = []
    for p in tax.path:
        ids = [int(x) for x in str(p).split(",") if x.lstrip("-").isdigit() and int(x) > 0]
        oma_lins.append(lineage(db, ids[-1]) if ids else [])
    run = [x.strip() for x in open(cfg.run_file("run_species.txt")) if x.strip()]
    euk_lins = [lineage(db, t) for t in run if t.isdigit()]
    rows = []
    for t, n in GENOMES.items():
        lin = lineage(db, t)
        rk = db.get_rank(lin)
        r = {"taxid": t, "genome": n}
        for R in RANKS:
            node = next((x for x in lin if rk.get(x) == R), None)
            r[f"oma_{R}"] = sum(node in x for x in oma_lins) - 1 if node else ""
            r[f"euk_{R}"] = sum(node in x for x in euk_lins) - 1 if node else ""
        rows.append(r)
    rel = pd.DataFrame(rows)
    rel.to_csv(OUT / "relatives.tsv", sep="\t", index=False)
    man = [manifest_row(src / "run2oma.tsv", OUT / "genes.tsv.gz", "derived (pipeline/04_oma_benchmark/stage_oma11.py)"),
           manifest_row(src / "oma_root_levels.json.gz", OUT / "genes.tsv.gz", "derived (pipeline/04_oma_benchmark/stage_oma11.py)"),
           manifest_row(cfg.path("oma11_roothogs"), OUT / "genes.tsv.gz", "derived (pipeline/04_oma_benchmark/stage_oma11.py)"),
           manifest_row(config.CACHE_DIR / "oma_taxonomy.tsv", OUT / "relatives.tsv", "derived (pipeline/04_oma_benchmark/stage_oma11.py)")]
    write_manifest(man, REPO / "figure_sources/oma_benchmark" / "data" / "MANIFEST.tsv")
    m = out[out.match.isin(["unique", "same root"])]
    print(f"written {OUT}: {len(out):,} genes of {out.taxid.nunique()} genomes ({len(m):,} matched to OMA); "
          f"EukaryOMA singletons {int((out.euk_roothog == '').sum()):,}, OMA no HOG {int((m.oma_roothog == '').sum()):,}")
    print(rel.to_string(index=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
