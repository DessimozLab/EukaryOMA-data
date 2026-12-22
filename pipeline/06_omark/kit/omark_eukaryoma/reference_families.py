#!/usr/bin/env python3
"""EukaryOMA families with and without an OMA counterpart, on the reference side (omark_eukaryoma/README.md, step R).

FastOMA builds each rootHOG either from one OMA family (the proteins' omamer placement in the OMA database: column
OMAmerRootHOG = HOG:F...) or, for proteins with no accepted placement, from an MMseqs linclust cluster (HOG:clust...).
A linclust rootHOG is therefore a family that the OMA database does not have (no member placed in OMA). This script
crosses that origin with how robust the family is in EukaryOMA: size, species, CompletenessScore (FastOMA's
definition: its species / the species under its level; recomputed by orthoxml_reroot.py for trimmed groups) and the
kind of clade it is rooted in (protists only, mixed, no protist).

  python3 omark_eukaryoma/reference_families.py \
      --roothogs-tsv reports/<run>/reroot_reports_<..>/RootHOGs.tsv \
      --audit reports/<run>/reroot_reports_<..>/dup_audit_<..>/roothogs.tsv.gz \
      --tree  reports/<run>/reroot_reports_<..>/dup_audit_<..>/species_tree_checked.nwk \
      --panel omark_eukaryoma/panel.tsv --names taxonomy/euk_taxid_names.tsv.gz \
      [--protein-species protein_species.tsv.gz] -o reports/<run>/omark_eukaryoma/reference_families

Writes roothogs.tsv.gz (one row per rootHOG), summary.tsv (counts per origin x size x CompletenessScore x level
kind), clades.tsv (per level: families by origin) and SUMMARY.md. With --protein-species (protein, taxid; written by
proteomes.sh on the cluster), also species.tsv: per run species, its proteins in OMA-derived and in linclust
families, robust or not.
In an omamer database: >= 6 genes OR CompletenessScore >= 0.5 (omamer mkdb's family filter, --min_fam_size 6
--min_fam_completeness 0.5 --logic OR, as nf-oma-browser-build runs it; --db-genes/--db-score).
Robust (default): >= 6 genes AND >= 3 species AND CompletenessScore >= 0.5 (--min-genes/--min-species/--min-score).
"""
import argparse
import collections
import csv
import gzip
import os
import sys

SCORE_BINS = [(0, 0.1), (0.1, 0.3), (0.3, 0.5), (0.5, 0.8), (0.8, 1.01)]
SIZE_BINS = [(1, 2), (2, 6), (6, 20), (20, 100), (100, 10 ** 9)]


def opener(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def bin_of(x, bins, fmt):
    for lo, hi in bins:
        if lo <= x < hi:
            return fmt(lo, hi)
    return "?"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--roothogs-tsv", required=True, help="RootHOGs.tsv (RootHOG, Protein, OMAmerRootHOG)")
    ap.add_argument("--audit", required=True, help="dup_audit roothogs.tsv.gz (roothog, taxrange, score, genes, species)")
    ap.add_argument("--tree", required=True, help="the run's species tree (taxid leaves)")
    ap.add_argument("--panel", required=True, help="panel.tsv (reference protists)")
    ap.add_argument("--names", help="taxonomy/euk_taxid_names.tsv.gz (taxid -> clade name)")
    ap.add_argument("--protein-species", help="protein -> taxid table (cluster: proteomes.sh)")
    ap.add_argument("--db-genes", type=int, default=6, help="omamer mkdb --min_fam_size")
    ap.add_argument("--db-score", type=float, default=0.5, help="omamer mkdb --min_fam_completeness (logic OR)")
    ap.add_argument("--min-genes", type=int, default=6)
    ap.add_argument("--min-species", type=int, default=3)
    ap.add_argument("--min-score", type=float, default=0.5)
    ap.add_argument("-o", "--out", required=True)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    from ete3 import Tree

    protists = {int(r["run_fasta"][:-3]) for r in csv.DictReader(open(a.panel), delimiter="\t")
                if r["set"] == "reference" and r["run_fasta"]}
    names = {}
    if a.names:
        with opener(a.names) as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                names[r["taxid"]] = r["name"]
    tree = Tree(a.tree, format=1)
    kind, nsp, label = {}, {}, {}
    for node in tree.traverse():
        lv = {int(x) for x in node.get_leaf_names()}
        p = len(lv & protists)
        kind[node.name] = "protists only" if p == len(lv) else ("no protist" if p == 0 else "mixed")
        nsp[node.name] = len(lv)
        label[node.name] = names.get(node.name, node.name)

    # origin per rootHOG, from the proteins' OMAmerRootHOG (FastOMA seeds a rootHOG from one source)
    origin = collections.defaultdict(lambda: [0, 0])
    members = collections.defaultdict(list) if a.protein_species else None
    with opener(a.roothogs_tsv) as fh:
        next(fh)
        for line in fh:
            rh, prot, seed = line.rstrip("\n").split("\t")[:3]
            origin[rh][0 if seed.startswith("HOG:F") else 1] += 1
            if members is not None:
                members[rh].append(prot)
    print(f"{len(origin):,} rootHOGs read from {a.roothogs_tsv}", file=sys.stderr)

    rows = []
    with opener(a.audit) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            o = origin.get(r["roothog"])
            if o is None:
                continue
            g, s = int(r["genes"]), int(r["species"])
            sc = float(r["score"]) if r["score"] not in ("", "nan") else float("nan")
            org = "OMA" if o[0] and not o[1] else ("linclust" if o[1] and not o[0] else "mixed")
            lvl = r["taxrange"]
            robust = g >= a.min_genes and s >= a.min_species and sc >= a.min_score
            in_db = g >= a.db_genes or sc >= a.db_score
            rows.append({"roothog": r["roothog"], "level": lvl, "level_name": label.get(lvl, lvl),
                         "level_kind": kind.get(lvl, "species" if lvl.isdigit() else "?"),
                         "level_species": nsp.get(lvl, 1), "genes": g, "species": s, "score": sc,
                         "origin": org, "in_db": int(in_db), "robust": int(robust)})
    with gzip.open(os.path.join(a.out, "roothogs.tsv.gz"), "wt") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)

    # summary: origin x genes bin x score bin x level kind
    cnt = collections.Counter()
    for r in rows:
        cnt[(r["origin"], bin_of(r["genes"], SIZE_BINS, lambda lo, hi: f"{lo}" if hi - lo == 1 else
                                  (f">={lo}" if hi > 10 ** 8 else f"{lo}-{hi - 1}")),
             bin_of(r["score"], SCORE_BINS, lambda lo, hi: f"[{lo},{min(hi, 1)}{']' if hi > 1 else ')'}"),
             r["level_kind"])] += 1
    with open(os.path.join(a.out, "summary.tsv"), "w") as fh:
        fh.write("origin\tgenes\tscore\tlevel_kind\troothogs\n")
        for k, v in sorted(cnt.items()):
            fh.write("\t".join(k) + f"\t{v}\n")

    # per level: families by origin (all / in an omamer database / robust)
    per = collections.defaultdict(collections.Counter)
    for r in rows:
        c = per[r["level"]]
        c[f"{r['origin']}_all"] += 1
        if r["in_db"]:
            c[f"{r['origin']}_db"] += 1
        if r["robust"]:
            c[f"{r['origin']}_robust"] += 1
    with open(os.path.join(a.out, "clades.tsv"), "w") as fh:
        cols = [f"{o}_{t}" for t in ("all", "db", "robust") for o in ("OMA", "linclust")]
        fh.write("level\tlevel_name\tlevel_kind\tlevel_species\t" + "\t".join(cols) + "\n")
        for lvl, c in sorted(per.items(), key=lambda kv: -sum(kv[1].values())):
            fh.write(f"{lvl}\t{label.get(lvl, lvl)}\t{kind.get(lvl, 'species')}\t{nsp.get(lvl, 1)}\t"
                     + "\t".join(str(c[x]) for x in cols) + "\n")

    # per species (cluster only)
    sp_rows = []
    if a.protein_species:
        sp_of = {}
        with opener(a.protein_species) as fh:
            for line in fh:
                p, t = line.rstrip("\n").split("\t")[:2]
                sp_of[p] = t
        info = {r["roothog"]: r for r in rows}
        per_sp = collections.defaultdict(collections.Counter)
        for rh, prots in members.items():
            r = info.get(rh)
            if r is None:
                continue
            for p in prots:
                t = sp_of.get(p)
                if t is None:
                    continue
                c = per_sp[t]
                c[f"{r['origin']}"] += 1
                if r["robust"]:
                    c[f"{r['origin']}_robust"] += 1
                    if r["level_kind"] == "protists only":
                        c[f"{r['origin']}_robust_protist_level"] += 1
        tot = collections.Counter(sp_of.values())
        cols = ["OMA", "linclust", "OMA_robust", "linclust_robust", "OMA_robust_protist_level",
                "linclust_robust_protist_level"]
        with open(os.path.join(a.out, "species.tsv"), "w") as fh:
            fh.write("taxid\tprotist\tproteins\tin_roothogs\t" + "\t".join(cols) + "\n")
            for t in sorted(tot, key=int):
                c = per_sp.get(t, collections.Counter())
                fh.write(f"{t}\t{int(int(t) in protists)}\t{tot[t]}\t{c['OMA'] + c['linclust']}\t"
                         + "\t".join(str(c[x]) for x in cols) + "\n")
                sp_rows.append((t, c))

    # SUMMARY.md
    n = collections.Counter(r["origin"] for r in rows)
    db = collections.Counter(r["origin"] for r in rows if r["in_db"])
    dbg = collections.Counter()
    for r in rows:
        if r["in_db"]:
            dbg[r["origin"]] += r["genes"]
    rb = collections.Counter(r["origin"] for r in rows if r["robust"])
    rbk = collections.Counter((r["origin"], r["level_kind"]) for r in rows if r["robust"])
    gen = collections.Counter()
    for r in rows:
        gen[r["origin"]] += r["genes"]
    L = ["# EukaryOMA families with and without an OMA counterpart\n",
         f"RootHOGs: {len(rows):,} ({a.roothogs_tsv}). Robust: >= {a.min_genes} genes, >= {a.min_species} species, "
         f"CompletenessScore >= {a.min_score}.\n",
         "| | OMA-derived | linclust (no OMA family) |", "|---|---:|---:|",
         f"| rootHOGs | {n['OMA']:,} | {n['linclust']:,} |",
         f"| proteins in them | {gen['OMA']:,} | {gen['linclust']:,} |",
         f"| rootHOGs in an omamer database (>= {a.db_genes} genes or CompletenessScore >= {a.db_score}) | "
         f"{db['OMA']:,} | {db['linclust']:,} |",
         f"| proteins in them | {dbg['OMA']:,} | {dbg['linclust']:,} |",
         f"| robust rootHOGs | {rb['OMA']:,} | {rb['linclust']:,} |"]
    for k in ("protists only", "mixed", "no protist", "species"):
        L.append(f"| robust, rooted in a clade with {k} | {rbk[('OMA', k)]:,} | {rbk[('linclust', k)]:,} |"
                 if k != "species" else
                 f"| robust, rooted in one species | {rbk[('OMA', k)]:,} | {rbk[('linclust', k)]:,} |")
    if n.get("mixed"):
        L.append(f"\n{n['mixed']:,} rootHOGs mix OMA-derived and linclust proteins.")
    L.append("\nFiles: roothogs.tsv.gz (per rootHOG), summary.tsv (origin x genes x score x level kind), "
             "clades.tsv (per level)" + (", species.tsv (per species)" if sp_rows else "") + ".")
    open(os.path.join(a.out, "SUMMARY.md"), "w").write("\n".join(L) + "\n")
    print("\n".join(L), file=sys.stderr)


if __name__ == "__main__":
    main()
