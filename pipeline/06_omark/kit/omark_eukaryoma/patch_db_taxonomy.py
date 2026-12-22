#!/usr/bin/env python3
"""A copy of an omamer database whose /Taxonomy TaxIDs all resolve in a given ete3 NCBI database, so that OMArk
(0.5, automatic mode) cannot stop on them (omark_eukaryoma/README.md, step 4).

OMArk walks up the database's own taxonomy (ParentOff) but calls ete3 get_lineage() on the TaxID of the clade it starts
from (the most frequent level of the query's placements): a TaxID of 0 raises "TypeError: 'NoneType' object is not
iterable", an unknown or negative one ValueError. Other TaxIDs only feed the rank shown in logs and the -r option
(run_omark.sh --rank). The cases: custom clades of the EukaryOMA tree (Opimoda_plus, internal_N, ...), the root LUCA
of OMA's LUCA.h5 (TaxID 0: proteomes placed mostly at LUCA stop), and taxids newer than the NCBI dump.

  python3 patch_db_taxonomy.py --db EukaryOMA.h5 --out EukaryOMA.taxfix.h5 -e taxa.sqlite
  python3 patch_db_taxonomy.py --db LUCA.h5 --out LUCA.taxfix.h5 -e taxa.sqlite --root-taxid 131567

Rows fixed, in this order: a name that is itself a valid taxid ("2611352") takes it; otherwise the TaxID of the nearest
ancestor (ParentOff) that resolves; otherwise --root-taxid (default 2759, Eukaryota: EukaryOMA's root; 131567, cellular
organisms, for OMA's LUCA). Names, parents, HOGs and the k-mer index are not touched, so placements and OMArk's walk
are the same as with the original file; only OMArk's NCBI look-ups change. Writes <out>, <out>.taxid_changes.tsv (name,
old TaxID, new TaxID, how) and <out>.source (the original file: run_omark.sh takes the copy as the same database, so
proteomes that failed can be redone with it on the placements already made). Update the ete3 database first
(python -c "from ete3 import NCBITaxa; NCBITaxa(dbfile='taxa.sqlite').update_taxonomy_database()" on a node with
internet) so that recent species keep their own TaxID. Needs PyTables (or h5py) and ete3.
"""
import argparse
import shutil
import sys
import warnings


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--db", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("-e", "--ete-db", help="ete3 taxa.sqlite (the one given to omark -e)")
    ap.add_argument("--root-taxid", type=int, default=2759,
                    help="TaxID of a clade with no valid TaxID and no ancestor with one, i.e. the root (default 2759, "
                         "Eukaryota; 131567, cellular organisms, for OMA's LUCA)")
    a = ap.parse_args()
    warnings.filterwarnings("ignore")
    import os
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from h5io import DB
    from ete3 import NCBITaxa
    ncbi = NCBITaxa(dbfile=a.ete_db) if a.ete_db else NCBITaxa()

    def ok(t):
        if t is None or t <= 0:
            return False
        try:
            return bool(ncbi.get_lineage(int(t)))
        except ValueError:
            return False

    if not ok(a.root_taxid):
        sys.exit(f"--root-taxid {a.root_taxid} is not in the ete3 database")
    if os.path.realpath(a.out) != os.path.realpath(a.db):
        shutil.copyfile(a.db, a.out)
        with open(a.out + ".source", "w") as fh:
            fh.write(os.path.realpath(a.db) + "\n")
    changes = []
    db = DB(a.out, write=True)
    tab = db.read("/Taxonomy")
    names = [x.decode() if isinstance(x, bytes) else str(x) for x in tab["ID"]]
    tid = [int(x) for x in tab["TaxID"]]
    par = [int(x) for x in tab["ParentOff"]]
    valid = [ok(t) for t in tid]
    new = list(tid)
    for i, n in enumerate(names):
        if valid[i]:
            continue
        if n.isdigit() and ok(int(n)):
            new[i], how = int(n), "name"
        else:
            j, how = par[i], "ancestor"
            while j >= 0 and not valid[j] and not (names[j].isdigit() and ok(int(names[j]))):
                j = par[j]
            if j >= 0:
                new[i] = tid[j] if valid[j] else int(names[j])
            else:
                new[i], how = a.root_taxid, "default"
        changes.append((n, tid[i], new[i], how))
    if changes:
        db.set_column("/Taxonomy", "TaxID", new)
    db.close()
    with open(a.out + ".taxid_changes.tsv", "w") as fh:
        fh.write("name\told_taxid\tnew_taxid\thow\n")
        for c in changes:
            fh.write("\t".join(map(str, c)) + "\n")
    print(f"{len(changes)} of {len(names)} taxonomy rows changed -> {a.out} ({a.out}.taxid_changes.tsv)",
          file=sys.stderr)


if __name__ == "__main__":
    main()
