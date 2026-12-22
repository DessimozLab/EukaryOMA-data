#!/usr/bin/env python
"""ete3's NCBI database restricted to the taxa a program asks for.

1. Build the figures (EukaryOMA-figures, with the full database configured in config/paths.yaml) with
   EUKFIG_TAXONOMY_RECORD=<dir>: eukfig/taxonomy.py records every taxid and name that ete3 is asked about
   (record_<pid>.tsv files; with sitecustomize.py on PYTHONPATH and EUKFIG_AUDIT_DIR=<dir> every file read is logged
   too, which gives the list of the figures' inputs).
2. python taxa_subset.py <record dir> <full taxa.sqlite> <out.sqlite>: copies those taxa, all their ancestors, the
   merged ids among them and the synonyms of the names asked for, with ete3's schema and version, so that
   NCBITaxa(dbfile=<out.sqlite>) answers those queries as the full database does.
"""
import sqlite3
import sys
from pathlib import Path


def main(rec, full, out) -> None:
    ids, names = set(), set()
    for f in Path(rec).glob("record_*.tsv"):
        for line in open(f):
            kind, key, val = line.rstrip("\n").split("\t")
            if kind == "name":
                names.add(key)
            else:
                ids.add(int(key))
            ids.update(int(x) for x in val.split(";") if x)
    src = sqlite3.connect(full)
    q = lambda sql, args=(): src.execute(sql, args).fetchall()  # noqa: E731
    merged = [r for t in sorted(ids) for r in q("SELECT taxid_old, taxid_new FROM merged WHERE taxid_old = ?", (t,))]
    rows, todo = {}, ids | {new for _, new in merged}
    while todo:
        t = todo.pop()
        r = q("SELECT taxid, parent, spname, common, rank, track FROM species WHERE taxid = ?", (t,))
        if r:
            rows[t] = r[0]
            todo |= {int(x) for x in str(r[0][5] or "").split(",") if x} - set(rows)
    syn = [r for n in sorted(names) for r in q("SELECT taxid, spname FROM synonym WHERE spname = ?", (n,))]
    Path(out).unlink(missing_ok=True)
    dst = sqlite3.connect(out)
    for (sql,) in q("SELECT sql FROM sqlite_master WHERE sql IS NOT NULL"):
        dst.execute(sql)
    dst.executemany("INSERT INTO stats VALUES (?)", q("SELECT version FROM stats"))
    dst.executemany("INSERT INTO species VALUES (?, ?, ?, ?, ?, ?)", sorted(rows.values()))
    dst.executemany("INSERT OR IGNORE INTO synonym VALUES (?, ?)", syn)
    dst.executemany("INSERT INTO merged VALUES (?, ?)", merged)
    dst.commit()
    dst.execute("VACUUM")
    print(f"{len(rows):,} taxa, {len(merged)} merged ids, {len(syn)} synonyms -> {out}")


if __name__ == "__main__":
    main(*sys.argv[1:4])
