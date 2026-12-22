#!/usr/bin/env python3
"""Is a panel species (or its genus) already in a reference? The same question as for EukaryOMA, asked of the OMA
database and of each BUSCO dataset, so the comparison is fair to all three tools (omark_eukaryoma/README.md, step 6).

  python3 ref_membership.py --panel omark_eukaryoma/panel.tsv --db oma=OUT/db/oma/taxonomy.tsv \
      --db euk=OUT/db/euk/taxonomy.tsv --busco-download /path/busco_downloads -e taxa.sqlite \
      -o OUT/results/reference_membership.tsv

--db LABEL=taxonomy.tsv (db_info.py): the database's species are its leaves (species > 0 below them only themselves),
with their TaxIDs. BUSCO: <download>/lineages/<dataset>/info/species.info (odb10 'taxid<TAB>name', odb12 'taxid name').
Columns per reference R: in_R (the panel taxid is a species of R) and genus_in_R (a species of R in the same NCBI
genus; needs ete3).
"""
import argparse
import csv
import glob
import os
import sys
import warnings


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--panel", required=True)
    ap.add_argument("--db", action="append", default=[], help="LABEL=taxonomy.tsv of db_info.py (repeat)")
    ap.add_argument("--busco-download", help="BUSCO --download_path (lineages/<dataset>/info/species.info)")
    ap.add_argument("-e", "--ete-db")
    ap.add_argument("-o", "--out", required=True)
    a = ap.parse_args()
    warnings.filterwarnings("ignore")
    refs = {}
    for x in a.db:
        lab, p = x.split("=", 1)
        rows = list(csv.DictReader(open(p), delimiter="\t"))
        parents = {r["parent"] for r in rows}
        refs[lab] = {int(r["taxid"]) for r in rows if r["name"] not in parents and r["taxid"].lstrip("-").isdigit()
                     and int(r["taxid"]) > 0}
    if a.busco_download:
        for f in sorted(glob.glob(os.path.join(a.busco_download, "lineages", "*", "info", "species.info"))):
            ds = f.split(os.sep)[-3]
            refs[ds] = set()
            for line in open(f):
                t = line.split(None, 1)[0] if line.strip() else ""
                if t.isdigit():
                    refs[ds].add(int(t))
    ncbi = None
    try:
        from ete3 import NCBITaxa
        ncbi = NCBITaxa(dbfile=a.ete_db) if a.ete_db else NCBITaxa()
    except Exception as e:   # noqa: BLE001 - genus columns are optional
        print(f"no genus columns: {e}", file=sys.stderr)
    genus_cache = {}

    def genus(t):
        if ncbi is None or not t:
            return None
        if t not in genus_cache:
            try:
                lin = ncbi.get_lineage(t)
                rk = ncbi.get_rank(lin)
                genus_cache[t] = next((x for x in lin if rk.get(x) == "genus"), None)
            except ValueError:
                genus_cache[t] = None
        return genus_cache[t]

    ref_genera = {lab: {genus(t) for t in ts} - {None} for lab, ts in refs.items()} if ncbi else {}
    labs = sorted(refs)
    with open(a.out, "w") as fh:
        fh.write("name\ttaxid\tset\t" + "\t".join(f"in_{x}\tgenus_in_{x}" for x in labs) + "\n")
        for r in csv.DictReader(open(a.panel), delimiter="\t"):
            t = int(r["taxid"]) if r["taxid"].isdigit() else None
            g = genus(t)
            cells = []
            for lab in labs:
                cells.append(str(int(t in refs[lab])) if t else "")
                cells.append(str(int(g in ref_genera.get(lab, set()))) if g else "")
            fh.write(f"{r['name']}\t{r['taxid']}\t{r['set']}\t" + "\t".join(cells) + "\n")
    print(f"{len(labs)} references ({', '.join(labs)}) -> {a.out}", file=sys.stderr)


if __name__ == "__main__":
    main()
