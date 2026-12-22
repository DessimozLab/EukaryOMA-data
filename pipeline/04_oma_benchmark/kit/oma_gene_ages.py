#!/usr/bin/env python3
"""Gene ages of the 11 OMA genomes of a run against OMA's own root levels (README 3.24, 3.26).

  python3 oma_gene_ages.py match --proteomes DIR --oma-shared oma_shared/oma_shared_main.tsv.gz --out run2oma.tsv
  python3 oma_gene_ages.py fetch --table run2oma.tsv --cache oma_root_levels.json.gz
  python3 oma_gene_ages.py compare --table run2oma.tsv --cache oma_root_levels.json.gz --tree species_tree_checked.nwk \
      --version before ROWS AUDIT --version reroot ROWS AUDIT

match: the run's proteins of the OMA proteomes (DIR/<taxid>.fa, copied from the run's proteome folder) -> current OMA
entry by sequence MD5, with its OMA root HOG. fetch: OMA's level of every OMA root HOG of the table, from the OMA API
(/api/protein/bulk_retrieve/: the last of hog_levels, one member per root HOG, 100 per request, with a pause;
resumable). compare: per version, ROWS are the rootHOG rows of the 11 genomes from its RootHOGs.tsv (a grep of their
ids) and AUDIT its dup_audit folder (TaxRange of each rootHOG, and whether it keeps genes at 0.3). Over the proteins
in a rootHOG of the first version:
  our age    TaxRange of the protein's rootHOG; with the 0.3 filter the species when the rootHOG keeps no gene; a
             protein in no rootHOG of a version is species-specific there (a singleton)
  OMA's age  the root level of its OMA root HOG, mapped onto our tree as the MRCA of the dataset species of that NCBI
             taxon, as a range down to just above the next OMA level of the species (OMA's Opisthokonta = our
             Opisthokonta to Choanozoa); species-specific when OMA has it in no HOG
  measures   root genome precision / recall / F1 against OMA's Eukaryota/LUCA root HOGs; ages in OMA's range, older,
             younger. OMA splits families, so its level is a lower bound: 'younger' is the clean error.
Needs ete3 and its NCBI taxonomy database (taxa.sqlite) for compare.
"""
import argparse
import collections
import csv
import gzip
import hashlib
import json
import os
import sys
import time
import urllib.error
import urllib.request

CODES = ("HUMAN", "AMPQE", "CAEEL", "CHLRE", "DANRE", "DROME", "MNELE", "MONBE", "NEMVE", "TRIAD", "YEAST")
ROOT_NAMES = ("LUCA", "Eukaryota", "cellular organisms")
API = "https://omabrowser.org/api/protein/bulk_retrieve/"


def opener(p, mode="rt"):
    return gzip.open(p, mode) if str(p).endswith(".gz") else open(p, mode)


def load_cache(path):
    if path and os.path.exists(path):
        with opener(path) as fh:
            return json.load(fh)
    return {"root": {}, "lineage": {}}


def save_cache(cache, path):
    tmp = path + ".part"
    with opener(tmp, "wt") as fh:
        json.dump(cache, fh)
    os.replace(tmp, path)


def match(proteomes, oma_shared, out):
    oma = collections.defaultdict(list)          # (taxid, md5) -> [(omaid, roothog)]
    with opener(oma_shared) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            oma[(r["taxid"], r["md5"])].append((r["omaid"], r["roothog"]))
    stats = collections.Counter()
    with open(out, "w") as fo:
        fo.write("taxid\tprotein\tmd5\tomaid\toma_roothog\tmatch\n")
        for fn in sorted(os.listdir(proteomes)):
            if not fn.endswith(".fa"):
                continue
            tx = fn[:-3]

            def emit(pid, seq):
                m = hashlib.md5("".join(seq).encode()).hexdigest()
                hits = oma.get((tx, m), [])
                kind = ("none" if not hits else "unique" if len(hits) == 1
                        else "same root" if len({h[1] for h in hits}) == 1 else "ambiguous")
                stats[kind] += 1
                h = hits[0] if hits else ("", "")
                fo.write(f"{tx}\t{pid}\t{m}\t{h[0]}\t{h[1] if kind != 'ambiguous' else ''}\t{kind}\n")
            pid, seq = None, []
            with open(os.path.join(proteomes, fn)) as fh:
                for line in fh:
                    if line.startswith(">"):
                        if pid:
                            emit(pid, seq)
                        pid, seq = line[1:].split()[0], []
                    else:
                        seq.append(line.strip())
            if pid:
                emit(pid, seq)
    print(f"matched to OMA by MD5: {dict(stats)}", file=sys.stderr)


def fetch(table, cache_path, pause=0.3):
    rep = {}
    with open(table) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["oma_roothog"] and r["omaid"]:
                rep.setdefault(r["oma_roothog"], r["omaid"])
    cache = load_cache(cache_path)
    todo = [r for r in rep if r not in cache["root"]]
    print(f"{len(rep):,} OMA root HOGs, {len(todo):,} to fetch", file=sys.stderr, flush=True)

    def post(ids):
        for i in range(8):
            try:
                req = urllib.request.Request(API, data=json.dumps({"ids": ids}).encode(), headers={
                    "Content-Type": "application/json", "Accept": "application/json",
                    "User-Agent": "the analysis kit/1.0"})
                with urllib.request.urlopen(req, timeout=300) as r:
                    return json.load(r)
            except (urllib.error.URLError, TimeoutError) as e:
                if i == 7:
                    raise
                print(f"  retry ({e})", file=sys.stderr, flush=True)
                time.sleep(5 * (i + 1))
    for k in range(0, len(todo), 100):
        chunk = todo[k:k + 100]
        by_id = {rep[r]: r for r in chunk}
        for hit in post(list(by_id)):
            t = hit.get("target") or {}
            root = by_id.get(hit.get("query_id")) or by_id.get(t.get("omaid"))
            lv = t.get("hog_levels") or []
            if root:
                cache["root"][root] = lv[-1] if lv else ""
                sp = str((t.get("species") or {}).get("taxon_id", ""))
                if len(lv) > len(cache["lineage"].get(sp, [])):
                    cache["lineage"][sp] = lv
        for r in chunk:
            cache["root"].setdefault(r, "")
        if (k // 100) % 20 == 19:
            save_cache(cache, cache_path)
            print(f"  {k + len(chunk):,} / {len(todo):,}", file=sys.stderr, flush=True)
        time.sleep(pause)
    save_cache(cache, cache_path)
    print(f"{sum(1 for v in cache['root'].values() if v):,} root levels in {cache_path}", file=sys.stderr)


class Ages:
    """OMA's age range of every OMA-matched protein, and our age of a protein in a version, as positions on the
    protein's species lineage in our tree (0 = the root)."""

    def __init__(self, table, cache, tree_path):
        from ete3 import NCBITaxa, Tree
        self.ncbi = NCBITaxa()
        self.cache = load_cache(cache) if isinstance(cache, str) else cache
        self.tree = Tree(tree_path, format=1)
        self.root = self.tree.get_tree_root().name
        self.node = {n.name: n for n in self.tree.traverse()}
        self.leaves = [lf.name for lf in self.tree.iter_leaves()]
        self.leaf_lin = {}
        for lf in self.leaves:
            try:
                self.leaf_lin[lf] = set(self.ncbi.get_lineage(int(lf)))
            except Exception:
                self.leaf_lin[lf] = set()
        self.G = set(self.cache["root"].values()) | {x for lv in self.cache["lineage"].values() for x in lv}
        self._lin, self._olin, self._node = {}, {}, {}
        self.oma = {}          # protein -> (taxid, lo, hi)
        self.skipped = collections.Counter()
        with open(table) as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                if r["match"] in ("none", "ambiguous") or r["taxid"] not in self.node:
                    self.skipped["not matched to OMA"] += 1
                    continue
                rng = self.range_of(r["oma_roothog"], r["taxid"])
                if rng is None:
                    self.skipped["no OMA level on the lineage"] += 1
                    continue
                self.oma[r["protein"]] = (r["taxid"],) + rng

    def lineage(self, s):
        if s not in self._lin:
            n = self.node[s]
            lin = [a.name for a in n.get_ancestors()[::-1]] + [s]
            self._lin[s] = (lin, {x: i for i, x in enumerate(lin)})
        return self._lin[s]

    def oma_lineage(self, s):
        """OMA's levels of species s, LUCA ... species: its NCBI lineage restricted to the level names OMA uses"""
        if s not in self._olin:
            tx = self.ncbi.get_lineage(int(s))
            nm = self.ncbi.get_taxid_translator(tx)
            self._olin[s] = ["LUCA"] + [nm[x] for x in tx if nm[x] in self.G and nm[x] not in ("cellular organisms", "LUCA")]
        return self._olin[s]

    def oma_node(self, level, s):
        if (level, s) not in self._node:
            if level in ROOT_NAMES:
                res = self.root
            else:
                tx = self.ncbi.get_name_translator([level]).get(level, [])
                tx = [x for x in tx if x in self.leaf_lin.get(s, set())] or tx
                members = {lf for lf in self.leaves if tx and tx[0] in self.leaf_lin[lf]} | {s}
                res = self.tree.get_common_ancestor(*[self.node[m] for m in members]).name if len(members) > 1 else s
            self._node[(level, s)] = res
        return self._node[(level, s)]

    def level_range(self, level, s):
        """our positions (lo, hi) covered by OMA level `level` on species s's lineage, or None"""
        lin, pos = self.lineage(s)
        leaf = len(lin) - 1
        olin = self.oma_lineage(s)
        if level and level not in olin and level == (self.cache["lineage"].get(s) or [None])[0]:
            return leaf, leaf                      # OMA's species level under a strain name (yeast S288c)
        if not level or level not in olin:
            return None
        k = olin.index(level)
        lo = pos[self.oma_node(level, s)]
        hi = max(lo, pos[self.oma_node(olin[k + 1], s)] - 1) if k + 1 < len(olin) else leaf
        return lo, hi

    def range_of(self, oma_root, s):
        if not oma_root:                            # OMA has the protein in no HOG: species-specific
            leaf = len(self.lineage(s)[0]) - 1
            return leaf, leaf
        return self.level_range(self.cache["root"].get(oma_root, ""), s)

    def positions(self, rows, audit):
        """protein -> (position unfiltered, position at 0.3) in one version; a protein not in rows is absent"""
        tr, kept = {}, {}
        with gzip.open(os.path.join(audit, "roothogs.tsv.gz"), "rt") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                tr[r["roothog"]] = r["taxrange"]
                kept[r["roothog"]] = int(r.get("n_0.3") or 0) > 0
        out = {}
        with opener(rows) as fh:
            for line in fh:
                p = line.rstrip("\n").split("\t")
                if len(p) < 2 or p[0] == "RootHOG" or p[1] not in self.oma:
                    continue
                s = self.oma[p[1]][0]
                lin, pos = self.lineage(s)
                lev = tr.get(p[0])
                if lev in pos:
                    out[p[1]] = (pos[lev], pos[lev] if kept.get(p[0]) else len(lin) - 1)
                else:
                    out[p[1]] = None               # TaxRange not on the species' lineage
        return out

    def score(self, versions):
        """versions: [(label, rows, audit)]; the proteins are those in a rootHOG of the first version. Returns
        ({label: {filter: measures}}, number of proteins)"""
        pos = [(lab, self.positions(rows, audit)) for lab, rows, audit in versions]
        first = pos[0][1]
        prots = [p for p, v in first.items() if v is not None and all(d.get(p, ()) is not None for _, d in pos)]
        self.skipped["TaxRange not on the lineage"] += len(first) - len(prots)
        res = {}
        for lab, d in pos:
            res[lab] = {}
            for fi, f in enumerate(("unfiltered", "0.3")):
                c = collections.Counter()
                for p in prots:
                    s, lo, hi = self.oma[p]
                    leaf = len(self.lineage(s)[0]) - 1
                    ours = d[p][fi] if p in d else leaf
                    c["older" if ours < lo else "younger" if ours > hi else "consistent"] += 1
                    c["ours root"] += ours == 0
                    c["oma root"] += lo == 0
                    c["both root"] += ours == 0 and lo == 0
                    c["singleton"] += p not in d
                n = len(prots)
                pr, rc = c["both root"] / max(1, c["ours root"]), c["both root"] / max(1, c["oma root"])
                res[lab][f] = {"n": n, "consistent": c["consistent"] / max(1, n), "older": c["older"] / max(1, n),
                               "younger": c["younger"] / max(1, n), "root genes": c["ours root"],
                               "root precision": pr, "root recall": rc, "root F1": 2 * pr * rc / max(1e-9, pr + rc),
                               "singletons": c["singleton"]}
        return res, len(prots)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    m = sub.add_parser("match")
    m.add_argument("--proteomes", required=True)
    m.add_argument("--oma-shared", required=True)
    m.add_argument("--out", required=True)
    f = sub.add_parser("fetch")
    f.add_argument("--table", required=True)
    f.add_argument("--cache", required=True)
    c = sub.add_parser("compare")
    c.add_argument("--table", required=True)
    c.add_argument("--cache", required=True)
    c.add_argument("--tree", required=True)
    c.add_argument("--version", nargs=3, action="append", required=True, metavar=("LABEL", "ROWS", "AUDIT"))
    a = ap.parse_args()
    if a.cmd == "match":
        match(a.proteomes, a.oma_shared, a.out)
    elif a.cmd == "fetch":
        fetch(a.table, a.cache)
    else:
        ages = Ages(a.table, a.cache, a.tree)
        res, n = ages.score([tuple(v) for v in a.version])
        print(f"{n:,} proteins in a rootHOG of '{a.version[0][0]}'; skipped: {dict(ages.skipped)}")
        print("version\tfilter\tconsistent\tolder\tyounger\troot_genes\troot_precision\troot_recall\troot_F1\tsingletons")
        for lab, d in res.items():
            for fl, x in d.items():
                print(f"{lab}\t{fl}\t{x['consistent']:.3f}\t{x['older']:.3f}\t{x['younger']:.3f}\t{x['root genes']}\t"
                      f"{x['root precision']:.3f}\t{x['root recall']:.3f}\t{x['root F1']:.3f}\t{x['singletons']}")


if __name__ == "__main__":
    main()
