#!/usr/bin/env python3
"""What an omamer v2 database holds, as tables (omark_eukaryoma/README.md, step 4): every HOG with its level, parent,
family, member genes and CompletenessScore, the taxonomy with its NCBI TaxIDs, and a check of what OMArk needs from
that taxonomy.

  python3 db_info.py --db EukaryOMA.h5 -o OUT/db/euk [-e ~/.etetoolkit/taxa.sqlite] [--ids <browser>.ids.tsv.gz]

Layout read (omamer 2.x, database.py): /HOG (IDBufferOff, IDLen, FamOff, TaxOff, ParentOff, NrMemberGenes,
CompletenessScore, MedianSeqLen), /HOGIDBuffer, /Taxonomy (ID, TaxID, ParentOff, SpeOff, Level), /Species (ID, TaxOff).
Writes:
  hogs.tsv.gz      hog, level, parent, family (root HOG id), members (NrMemberGenes), completeness, median_len
                   (+ run_roothog with --ids: the run's rootHOG of the family, from orthoxml_browser_ids.py's
                   <out>.ids.tsv.gz: new id -> input id; the browser keeps the family number of HOG:<7 digits>)
  taxonomy.tsv     name, taxid, parent, species (leaves below), ncbi (ok / unknown / none), ncbi_name
  SUMMARY.md       counts, and the taxonomy check: OMArk (0.5) maps the clade it starts from to NCBI with ete3
                   (get_lineage of its TaxID), so a clade with TaxID <= 0 or one unknown to the -e database can stop
                   it; the check lists the clades OMArk could start from that would fail.
Needs PyTables (or h5py) and numpy; ete3 for the NCBI check (skipped without it).
"""
import argparse
import collections
import csv
import gzip
import os
import re
import sys


def dec(x):
    return x.decode() if isinstance(x, bytes) else str(x)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--db", required=True)
    ap.add_argument("-o", "--out", required=True)
    ap.add_argument("-e", "--ete-db", help="ete3 taxa.sqlite to check the TaxIDs against (as omark -e)")
    ap.add_argument("--ids", help="<browser orthoXML>.ids.tsv.gz of orthoxml_browser_ids.py (new id -> run id)")
    a = ap.parse_args()
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from h5io import DB
    os.makedirs(a.out, exist_ok=True)
    db = DB(a.db)
    hog, buf, tax, sp = (db.read(x) for x in ("/HOG", "/HOGIDBuffer", "/Taxonomy", "/Species"))
    attrs = {k: dec(v) for k, v in db.attrs().items()}
    db.close()
    names = hog.dtype.names
    tname = [dec(x) for x in tax["ID"]]
    ttaxid = [int(x) for x in tax["TaxID"]] if "TaxID" in tax.dtype.names else [0] * len(tax)
    tparent = [int(x) for x in tax["ParentOff"]]

    # species below each taxon
    nsp = collections.Counter()
    for s in sp:
        t = int(s["TaxOff"])
        while t >= 0:
            nsp[t] += 1
            t = tparent[t]

    off, ln = hog["IDBufferOff"].tolist(), hog["IDLen"].tolist()
    raw = buf.tobytes()
    ids = [raw[o:o + n].decode("ascii") for o, n in zip(off, ln)]
    parent = hog["ParentOff"].tolist()
    taxoff = hog["TaxOff"].tolist()
    members = hog["NrMemberGenes"].tolist() if "NrMemberGenes" in names else None
    compl = hog["CompletenessScore"].tolist() if "CompletenessScore" in names else None
    medl = hog["MedianSeqLen"].tolist() if "MedianSeqLen" in names else None
    root = list(range(len(hog)))
    for i in range(len(hog)):   # parents come before their children within a family; walk up otherwise
        r = i
        while parent[r] >= 0:
            r = parent[r]
        root[i] = r
    run_of = {}
    if a.ids:
        with gzip.open(a.ids, "rt") as fh:
            rd = csv.reader(fh, delimiter="\t")
            next(rd)
            for r in rd:
                m = re.search(r"(\d{7})", r[0])
                if m:
                    run_of[int(m.group(1))] = r[1]
    with gzip.open(os.path.join(a.out, "hogs.tsv.gz"), "wt") as fh:
        cols = ["hog", "level", "parent", "family", "members", "completeness", "median_len"]
        if run_of:
            cols.append("run_roothog")
        fh.write("\t".join(cols) + "\n")
        for i in range(len(hog)):
            p = parent[i]
            row = [ids[i], tname[taxoff[i]], ids[p] if p >= 0 else "", ids[root[i]],
                   str(members[i]) if members else "", f"{compl[i]:.4f}" if compl else "",
                   str(medl[i]) if medl else ""]
            if run_of:
                m = re.search(r"(\d{7})", ids[root[i]])
                row.append(run_of.get(int(m.group(1)), "") if m else "")
            fh.write("\t".join(row) + "\n")

    ncbi = None
    if a.ete_db or os.path.exists(os.path.expanduser("~/.etetoolkit/taxa.sqlite")):
        try:
            import warnings
            warnings.filterwarnings("ignore")
            from ete3 import NCBITaxa
            ncbi = NCBITaxa(dbfile=a.ete_db) if a.ete_db else NCBITaxa()
        except Exception as e:   # noqa: BLE001 - the check is optional
            print(f"NCBI check skipped: {e}", file=sys.stderr)
    status, nname = [], []
    for t in ttaxid:
        if t <= 0:
            status.append("none"), nname.append("")
            continue
        if ncbi is None:
            status.append("unchecked"), nname.append("")
            continue
        try:
            ncbi.get_lineage(t)
            status.append("ok"), nname.append(ncbi.get_taxid_translator([t]).get(t, ""))
        except ValueError:
            status.append("unknown"), nname.append("")
    with open(os.path.join(a.out, "taxonomy.tsv"), "w") as fh:
        fh.write("name\ttaxid\tparent\tspecies\tncbi\tncbi_name\n")
        for i, n in enumerate(tname):
            fh.write(f"{n}\t{ttaxid[i]}\t{tname[tparent[i]] if tparent[i] >= 0 else ''}\t{nsp[i]}\t{status[i]}"
                     f"\t{nname[i]}\n")

    # levels of HOGs = clades OMArk can start from (the most frequent hoglevel of the query's placements)
    hog_levels = collections.Counter(tname[t] for t in taxoff)
    bad = [(n, ttaxid[i], status[i], hog_levels[n]) for i, n in enumerate(tname)
           if status[i] in ("none", "unknown") and hog_levels[n] > 0]
    fam = sum(1 for p in parent if p < 0)
    L = [f"# omamer database {a.db}\n", f"attributes: {attrs}\n" if attrs else "",
         f"- {len(hog):,} HOGs in {fam:,} families; {len(sp):,} species; {len(tax):,} taxonomy nodes",
         f"- TaxIDs: {status.count('ok')} known to NCBI, {status.count('unknown')} unknown, "
         f"{status.count('none')} <= 0, {status.count('unchecked')} unchecked",
         f"- {len(bad)} taxonomy nodes that are the level of a HOG have no usable TaxID (OMArk may stop when a query's"
         " placements start from one of them):"]
    for n, t, s, k in sorted(bad, key=lambda x: -x[3])[:40]:
        L.append(f"  - {n} (TaxID {t}, {s}): level of {k:,} HOGs")
    if len(bad) > 40:
        L.append(f"  - ... {len(bad) - 40} more in taxonomy.tsv")
    open(os.path.join(a.out, "SUMMARY.md"), "w").write("\n".join(x for x in L if x) + "\n")
    print("\n".join(x for x in L if x), file=sys.stderr)


if __name__ == "__main__":
    main()
