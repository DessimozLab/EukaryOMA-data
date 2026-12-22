#!/usr/bin/env python3
"""The browser's species tree for omamer >= the branch 3-pr-merge (omark_eukaryoma/README.md, step 4a).

pyoma (oma-build generate-aux-files) writes speciestree.nwk with scientific names and puts a name in double quotes
when it holds whitespace, ' ( ) [ or ] (pyoma/browser/db.py, Taxonomy.newick(quoted=True)); it escapes nothing.
Newick quotes with single quotes. omamer up to 2.1.2 read the tree with ete3 (quoted_node_names=True: both quote
characters); the branch reads it with Bio.Phylo, which takes a double quote as part of a name and splits the name at
its spaces and commas ('acuminata"', 'sapiens"', ...), so that mkdb stops: "taxon names ... must be unique".

This writes the tree with each "name" as 'name', a ' inside a name doubled ('' : the Newick rule, which Bio.Phylo
1.88 undoes; e.g. NCBI's "Ostreococcus sp. 'lucimarinus'" -> 'Ostreococcus sp. ''lucimarinus'''). Bio.Phylo then
reads the names as pyoma wrote them, i.e. as the SciName / Taxonomy names of OmaServer.h5 that mkdb matches them
with (check_oma_path.py checks that it does).

    python3 newick_quotes.py speciestree.nwk fixed/speciestree.nwk
"""
import argparse
import sys


def _single_quoted_end(text, i):
    """Index of the ' closing the single-quoted name that starts at i ('' inside is a quote of the name)."""
    j = i + 1
    while True:
        j = text.find("'", j)
        if j < 0:
            raise ValueError(f"unclosed single quote at character {i}")
        if text.startswith("''", j):
            j += 2
            continue
        return j


def requote(text):
    """(text with "x" written as 'x' (' in x doubled), number of names changed, names holding a single quote)."""
    out, changed, apos, i, n = [], 0, [], 0, len(text)
    while i < n:
        c = text[i]
        if c == '"':
            j = text.find('"', i + 1)
            if j < 0:
                raise ValueError(f"unclosed double quote at character {i}")
            name = text[i + 1:j]
            if "'" in name:
                apos.append(name)
            out.append("'" + name.replace("'", "''") + "'")
            changed += 1
            i = j + 1
        elif c == "'":   # a single-quoted name: copied as it is
            j = _single_quoted_end(text, i)
            out.append(text[i:j + 1])
            i = j + 1
        elif c == "[":   # a comment: copied as it is
            j = text.find("]", i + 1)
            if j < 0:
                raise ValueError(f"unclosed [ at character {i}")
            out.append(text[i:j + 1])
            i = j + 1
        else:
            out.append(c)
            i += 1
    return "".join(out), changed, apos


def labels(text):
    """(leaf names, internal node names) of a newick string, quotes removed ('x' or "x")."""
    leaves, internal, i, n, prev = [], [], 0, len(text), ""
    while i < n:
        c = text[i]
        if c == "'":
            j = _single_quoted_end(text, i)
            name, i = text[i + 1:j].replace("''", "'"), j + 1
        elif c == '"':
            j = text.find(c, i + 1)
            name, i = text[i + 1:j], j + 1
        elif c == "[":
            i = text.index("]", i) + 1
            continue
        elif c == ":":   # branch length
            i += 1
            while i < n and text[i] not in ",);[":
                i += 1
            continue
        elif c in "(),;":
            prev, i = c, i + 1
            continue
        elif c.isspace():
            i += 1
            continue
        else:
            j = i
            while j < n and text[j] not in "():,;[" and not text[j].isspace():
                j += 1
            name, i = text[i:j], j
        (internal if prev == ")" else leaves).append(name)
        prev = "name"
    return leaves, internal


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("tree")
    ap.add_argument("out")
    a = ap.parse_args()
    text = open(a.tree, encoding="utf-8").read()
    new, changed, apos = requote(text)
    with open(a.out, "w", encoding="utf-8") as fh:
        fh.write(new)
    leaves, internal = labels(new)
    print(f"{a.tree}: {len(leaves)} leaves, {len(internal)} named internal nodes; {changed} names moved from double "
          f"to single quotes -> {a.out}", file=sys.stderr)
    if apos:
        print(f"{len(apos)} of them hold a single quote, written '' (the Newick rule): {apos[:10]}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
