#!/usr/bin/env python3
"""Checks before omamer mkdb --oma_path (build_db.sh runs it; seconds): the names mkdb will match, read as mkdb reads
them (omamer branch 3-pr-merge, omamer/_runners.py and database.py).

1. The species tree DIR/speciestree.nwk, read with omamer's own reader (omamer.species_tree): below the root taxon,
   names must be unique and non-empty (mkdb stops otherwise), and ASCII (mkdb encodes them).
2. DIR/OmaServer.h5:
   - every leaf must be a genome's SciName or UniProtSpeciesCode (/Genome): mkdb takes a genome's proteins only then;
   - every name must be a /Taxonomy Name or a UniProtSpeciesCode: mkdb looks up the NCBI TaxIDs this way at the very
     end of the build, and stops on a name it cannot find;
   - genomes that are no leaf are left out of the database: counted.

    python3 check_oma_path.py --oma-path DIR [--root LEVEL]
Exit code 0 if mkdb can start, 3 otherwise. Without omamer (import), the tree is read with newick_quotes.labels.
"""
import argparse
import os
import sys
from collections import Counter

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))


def dec(x):
    return x.decode() if isinstance(x, bytes) else str(x)


def tree_names(path, root):
    """[(name, is_leaf)] below root (included), and a note on how the tree was read."""
    try:
        from omamer.species_tree import SpeciesTree, SpeciesTreeError
    except ImportError:
        from newick_quotes import labels
        leaves, internal = labels(open(path, encoding="utf-8").read())
        return [(x, True) for x in leaves] + [(x, False) for x in internal], "newick_quotes (omamer not importable)"
    t = SpeciesTree.read(path)
    r = root or t.root
    try:
        sub = t.subtree(r)
    except SpeciesTreeError as e:
        print(f"FAILED: omamer's reader: {e}")
        sys.exit(3)
    return [(x[0], bool(x[4])) for x in sub.taxa()], f"omamer.species_tree, root taxon {r}"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--oma-path", required=True, help="folder holding OmaServer.h5 and speciestree.nwk")
    ap.add_argument("--root", help="root taxon (default: the tree's root)")
    a = ap.parse_args()
    nwk, h5 = os.path.join(a.oma_path, "speciestree.nwk"), os.path.join(a.oma_path, "OmaServer.h5")
    nodes, how = tree_names(nwk, a.root)
    names = [n for n, _ in nodes]
    leaves = {n for n, leaf in nodes if leaf}
    problems = []
    print(f"species tree: {len(names)} taxa, {len(leaves)} leaves (read with {how})")
    dup = sorted(n for n, k in Counter(names).items() if k > 1)
    if dup:
        problems.append(f"{len(dup)} names used more than once: {dup[:10]}")
    empty = sum(1 for n in names if not n)
    if empty:
        problems.append(f"{empty} taxa without a name")
    nonascii = [n for n in names if n and not n.isascii()]
    if nonascii:
        problems.append(f"{len(nonascii)} names are not ASCII: {nonascii[:10]}")
    try:
        from h5io import DB
        db = DB(h5)
        gen, tax = db.read("/Genome"), db.read("/Taxonomy")
        db.close()
    except Exception as e:   # noqa: BLE001  (any reading problem: report, do not stop)
        print(f"warning: {h5} not read ({type(e).__name__}: {e}); names not compared with it")
        gen = tax = None
    if gen is not None:
        sci = {dec(x) for x in gen["SciName"]}
        code = {dec(x) for x in gen["UniProtSpeciesCode"]}
        taxn = {dec(x) for x in tax["Name"]}
        no_genome = sorted(x for x in leaves if x not in sci and x not in code)
        no_taxon = sorted(x for x in names if x and x not in taxn and x not in code and x != "LUCA")
        outside = sum(1 for s, c in zip(gen["SciName"], gen["UniProtSpeciesCode"])
                      if dec(s) not in leaves and dec(c) not in leaves)
        print(f"OmaServer.h5: {len(gen)} genomes, {len(tax)} taxonomy rows; {len(leaves) - len(no_genome)} leaves "
              f"match a genome; {outside} genomes are no leaf (left out of the database)")
        if no_genome:
            problems.append(f"{len(no_genome)} leaves match no genome SciName / UniProtSpeciesCode: {no_genome[:10]}")
        if no_taxon:
            problems.append(f"{len(no_taxon)} names are no Taxonomy Name (mkdb's TaxID lookup would stop at the end): "
                            f"{no_taxon[:10]}")
    for p in problems:
        print("FAILED: " + p)
    if not problems:
        print("ok: mkdb can read these names")
    return 3 if problems else 0


if __name__ == "__main__":
    sys.exit(main())
